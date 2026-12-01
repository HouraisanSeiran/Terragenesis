"""Optional CUDA acceleration for independent mountain raster operations."""

import sys
import time

import numpy as np
from scipy.ndimage import gaussian_filter as cpu_gaussian_filter


_CORRELATE = r'''
extern "C" __global__ void correlate(
    const PIXEL* input, PIXEL* output, const double* weights,
    int rows, int columns, int radius, int axis
) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= rows * columns) return;
    int coord = axis == 0 ? index / columns : index % columns;
    int end = (axis == 0 ? rows : columns) - 1;
    int stride = axis == 0 ? columns : 1;
    double sum = (double)input[index] * weights[radius];
    for (int distance = radius; distance > 0; --distance) {
        int before = max(0, coord - distance) - coord;
        int after = min(end, coord + distance) - coord;
        double pair = (double)input[index + before * stride]
                    + (double)input[index + after * stride];
        sum += pair * weights[radius - distance];
    }
    output[index] = (PIXEL)sum;
}
'''


_RECEIVERS = r'''
extern "C" __global__ void select_receivers(
    const bool* outlet, const long long* offsets, const int* neighbors,
    const double* lengths, const unsigned long long* keys,
    const double* filled, const long long* rank, long long* receiver, int count
) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= count) return;
    int best = -1;
    double best_slope = -1.0;
    if (!outlet[cell] && rank[cell] >= 0) {
        for (long long edge = offsets[cell]; edge < offsets[cell + 1]; ++edge) {
            int other = neighbors[edge];
            if (rank[other] < 0 || rank[other] >= rank[cell] || filled[other] > filled[cell]) continue;
            double slope = (filled[cell] - filled[other]) / lengths[edge];
            bool earlier = best < 0 || keys[other] < keys[best]
                || (keys[other] == keys[best] && other < best);
            if (slope > best_slope || (slope == best_slope && earlier)) {
                best = other;
                best_slope = slope;
            }
        }
        if (best < 0) best = -2;
    }
    receiver[cell] = best;
}
'''


def _parse_device(device):
    if device in ('cpu', 'auto', 'cuda'):
        return device, 0
    prefix, _, index = device.partition(':')
    if prefix == 'cuda' and index.isascii() and index.isdecimal():
        return prefix, int(index)
    raise ValueError('device must be cpu, auto, cuda, or cuda:N (zero-based)')


def _load_cupy():
    import cupy
    return cupy


class MountainDevice:
    """Choose a device per run. A failed GPU operation is retried on the CPU."""

    def __init__(self, requested, cells):
        mode, index = _parse_device(requested)
        self.requested = requested
        self.active = 'cpu'
        self.reason = None
        self.gpu_name = None
        self.initialization_s = 0.0
        self.phases = {}
        self.pool_peak_bytes = 0
        self._weights = {}
        self._kernels = {}
        if mode == 'cpu':
            return
        if mode == 'auto' and cells < 256:
            self._fallback('window below the automatic GPU threshold (256 cells per side)')
            return

        started = time.perf_counter()
        try:
            cp = _load_cupy()
            self._errors = (cp.cuda.runtime.CUDARuntimeError, cp.cuda.driver.CUDADriverError,
                            cp.cuda.memory.OutOfMemoryError, cp.cuda.compiler.CompileException,
                            OSError, RuntimeError)
            if cp.cuda.runtime.is_hip:
                self._fallback('this backend requires NVIDIA CUDA')
                return
            count = cp.cuda.runtime.getDeviceCount()
            if index >= count:
                self._fallback(f'CUDA device {index} unavailable ({count} visible)')
                return
            self._cp = cp
            self._device = cp.cuda.Device(index)
            with self._device:
                probe = cp.zeros(1, dtype=cp.float64)
                probe.get()
                name = cp.cuda.runtime.getDeviceProperties(index)['name']
                self.gpu_name = name.decode(errors='replace') if isinstance(name, bytes) else name
            self.active = f'cuda:{index}'
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            self._fallback(f'{type(error).__name__}: {error}')
        finally:
            self.initialization_s = time.perf_counter() - started

    def _fallback(self, reason):
        self.reason = reason
        self.active = 'cpu'
        self._weights.clear()
        self._kernels.clear()
        print(f'GPU -> CPU: {reason}', file=sys.stderr)

    def _gpu_or_cpu(self, gpu, cpu):
        if self.active != 'cpu':
            try:
                with self._device:
                    return gpu()
            except self._errors as error:
                self._fallback(f'{type(error).__name__}: {error}')
        return cpu()

    def _elapsed(self, phase, name, started):
        timings = self.phases.setdefault(phase, {})
        timings[name] = timings.get(name, 0.0) + time.perf_counter() - started

    def _transfer(self, phase, name, operation):
        started = time.perf_counter()
        result = operation()
        self._cp.cuda.get_current_stream().synchronize()
        self._elapsed(phase, name, started)
        return result

    def _compute(self, phase, operation):
        result = self._transfer(phase, 'compute_s', operation)
        timings = self.phases[phase]
        timings['gpu_calls'] = timings.get('gpu_calls', 0) + 1
        self.pool_peak_bytes = max(self.pool_peak_bytes, self._cp.get_default_memory_pool().total_bytes())
        return result

    def _cpu(self, phase, operation):
        started = time.perf_counter()
        result = operation()
        self._elapsed(phase, 'cpu_s', started)
        timings = self.phases[phase]
        timings['cpu_calls'] = timings.get('cpu_calls', 0) + 1
        return result

    def gaussian_filter(self, values, sigma, mode='nearest'):
        def cpu():
            return self._cpu('gaussian', lambda: cpu_gaussian_filter(values, sigma, mode=mode))

        radius = int(4.0 * sigma + 0.5)
        if (mode != 'nearest' or values.ndim != 2 or values.dtype not in (np.float32, np.float64)
                or radius < 1 or (self.requested == 'auto' and min(values.shape) < 256)):
            return cpu()
        return self._gpu_or_cpu(lambda: self._gaussian(values, sigma, radius), cpu)

    def _gaussian(self, values, sigma, radius):
        cp = self._cp
        phase = 'gaussian'
        if sigma not in self._weights:
            offsets = np.arange(-radius, radius + 1)
            weights = np.exp((-0.5 / (sigma * sigma)) * offsets ** 2)
            weights /= weights.sum()
            self._weights[sigma] = self._transfer(phase, 'upload_s', lambda: cp.asarray(weights))
        weights_gpu = self._weights[sigma]
        data = self._transfer(phase, 'upload_s', lambda: cp.asarray(np.ascontiguousarray(values)))

        if values.dtype not in self._kernels:
            pixel = 'float' if values.dtype == np.float32 else 'double'
            # Keep the same summation order and intermediate dtype as the CPU.
            kernel = cp.RawKernel(_CORRELATE.replace('PIXEL', pixel), 'correlate', options=('--fmad=false',))
            started = time.perf_counter()
            kernel.compile()
            self._elapsed(phase, 'kernel_load_s', started)
            self._kernels[values.dtype] = kernel
        kernel = self._kernels[values.dtype]

        def calculate():
            temp = cp.empty_like(data)
            result = cp.empty_like(data)
            grid = ((data.size + 127) // 128,)
            dims = np.int32(values.shape[0]), np.int32(values.shape[1]), np.int32(radius)
            kernel(grid, (128,), (data, temp, weights_gpu, *dims, np.int32(0)))
            kernel(grid, (128,), (temp, result, weights_gpu, *dims, np.int32(1)))
            return result

        filtered = self._compute(phase, calculate)
        return self._transfer(phase, 'download_s', filtered.get)

    def shade(self, height, land, spacing, vmax, light, terrain, cpu):
        return self._gpu_or_cpu(lambda: self._shade(height, land, spacing, vmax, light, terrain),
                                lambda: self._cpu('hillshade', cpu))

    def _shade(self, height, land, spacing, vmax, light, terrain):
        cp = self._cp
        phase = 'hillshade'
        lookup = terrain(np.arange(terrain.N))
        data, mask, colors = self._transfer(phase, 'upload_s', lambda: tuple(
            cp.asarray(array) for array in (height, land, lookup)))

        def calculate():
            slope_z, slope_x = (slope.astype(cp.float64, copy=False) for slope in
                                cp.gradient(2 * data, -spacing, spacing))
            east, north, up = light.direction
            length = cp.sqrt(slope_x ** 2 + slope_z ** 2 + 1)
            intensity = (-slope_x * east - slope_z * north + up) / length
            lower = intensity.min()
            span = intensity.max() - lower
            stretched = (intensity - lower) / cp.where(span > 1e-6, span, 1)
            intensity = cp.clip(cp.where(span > 1e-6, stretched, intensity), 0, 1)[..., None]
            indices = cp.minimum(cp.clip(data / vmax, 0, 1) * terrain.N, terrain.N - 1).astype(cp.int32)
            rgba = colors[indices]
            rgb = rgba[..., :3]
            rgb[...] = 2 * intensity * rgb + (1 - 2 * intensity) * rgb ** 2
            rgb[~mask] = (0.62, 0.72, 0.82)
            return rgba

        rgba = self._compute(phase, calculate)
        return self._transfer(phase, 'download_s', rgba.get)

    def prepare_receivers(self, mesh, outlets, keys, edge_lengths):
        return self._gpu_or_cpu(lambda: self._prepare_receivers(mesh, outlets, keys, edge_lengths), lambda: None)

    def select_receivers(self, select, filled, rank, receiver, cpu):
        if select is None:
            self._cpu('receivers', cpu)
        else:
            select(filled, rank, receiver, cpu)

    def _prepare_receivers(self, mesh, outlets, keys, edge_lengths):
        cp = self._cp
        phase = 'receivers'
        started = time.perf_counter()
        kernel = cp.RawKernel(_RECEIVERS, 'select_receivers')
        kernel.compile()
        self._elapsed(phase, 'kernel_load_s', started)
        lengths = self._cpu(phase, lambda: edge_lengths(mesh.node_x_m, mesh.node_z_m, mesh.indptr, mesh.indices))
        static = self._transfer(phase, 'upload_s', lambda: (
            cp.asarray(outlets), cp.asarray(mesh.indptr, dtype=cp.int64),
            cp.asarray(mesh.indices, dtype=cp.int32), cp.asarray(lengths), cp.asarray(keys)))
        filled_gpu = cp.empty(outlets.size, dtype=cp.float64)
        rank_gpu = cp.empty(outlets.size, dtype=cp.int64)
        receiver_gpu = cp.empty_like(rank_gpu)
        grid = ((outlets.size + 127) // 128,)

        def select(filled, rank, receiver, cpu):
            def on_gpu():
                self._transfer(phase, 'upload_s', lambda: (filled_gpu.set(filled), rank_gpu.set(rank)))
                self._compute(phase, lambda: kernel(grid, (128,), (
                    *static, filled_gpu, rank_gpu, receiver_gpu, np.int32(receiver.size))))
                self._transfer(phase, 'download_s', lambda: receiver_gpu.get(out=receiver))
                if np.any(receiver == -2):
                    raise ValueError('Non-outlet node has no downstream neighbor')

            self._gpu_or_cpu(on_gpu, lambda: self._cpu(phase, cpu))

        return select

    def timings(self):
        return dict(requested_device=self.requested, active_device=self.active,
                    fallback_reason=self.reason, gpu_name=self.gpu_name,
                    initialization_s=self.initialization_s, gpu_pool_peak_bytes=self.pool_peak_bytes,
                    phases=self.phases)
