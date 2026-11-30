"""Single-layer world-coordinate 3D Perlin noise for offline volume geometry.

Uses the project's pinned FastNoiseLite binding; no custom noise kernel.
The analytic constants below apply to unrotated, non-fractal 3D Perlin only.
"""

from dataclasses import dataclass
from importlib.metadata import version

import numpy as np

from terrain_pipeline.common_infra import WORLD_SEED, seed_mountains_v1

CATEGORY = "C"
ALGORITHM_VERSION = "volume-perlin-fastnoiselite-1"
ENGINE_VERSION = "0.0.6"
# Gradient entries are 0,+/-1 with two nonzero components; quintic fade has
# |u'|<=1.875, |u''|<6. With the upstream output factor <1:
# |N|<=2, |partial N|<=1+4*1.875=8.5, |partial_jj N|<=4*6+4*1.875=31.5.
# Round these upwards. The second bound gives global Euclidean Lipschitz 16.
VALUE_BOUND = 2.0
LIPSCHITZ_BOUND = 16.0
DIAGONAL_SECOND_BOUND = 32.0
MAX_LATTICE_COORDINATE = 2**16


@dataclass(frozen=True)
class PerlinNoise3D:
    """Metre-valued perturbation A*N(world_xyz/wavelength); no octaves/warp.

    amplitude_m is a scale factor. A conservative magnitude bound is 2*A,
    rather than a claim that the sampled extrema equal +/-A. Engine input is
    float32; coordinate/evaluation allowance is recorded with frozen fields.
    """

    amplitude_m: float = 0.25
    wavelength_m: float = 16.0
    world_seed: int = WORLD_SEED
    purpose: str = "adaptive-volume/field-perlin"

    def __post_init__(self):
        for name in ("amplitude_m", "wavelength_m"):
            value = getattr(self, name)
            if (isinstance(value, (bool, np.bool_)) or not np.isscalar(value)
                    or not np.isfinite(value) or value < 0
                    or (name == "wavelength_m" and value == 0)):
                raise ValueError("finite nonnegative amplitude and positive wavelength required")
            object.__setattr__(self, name, float(value))
        if not isinstance(self.purpose, str) or not self.purpose.strip():
            raise ValueError("noise purpose must be nonempty")
        seed_mountains_v1(self.world_seed, self.purpose)
        object.__setattr__(self, "world_seed", int(self.world_seed))

    @property
    def noise_seed(self):
        return seed_mountains_v1(self.world_seed, self.purpose) % 2**31

    @property
    def magnitude_bound_m(self):
        return VALUE_BOUND * self.amplitude_m

    @property
    def lipschitz_bound(self):
        return LIPSCHITZ_BOUND * self.amplitude_m / self.wavelength_m

    def _coordinates(self, points_xyz_m):
        points = np.asarray(points_xyz_m, dtype=np.float64)
        if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
            raise ValueError("noise points must be finite Nx3 world coordinates")
        coordinates = points / self.wavelength_m
        if np.any(np.abs(coordinates) > MAX_LATTICE_COORDINATE):
            raise ValueError("noise coordinate exceeds the declared float32 lattice domain")
        return coordinates

    def evaluation_allowance_m(self, points_xyz_m):
        """Conservative float32 coordinate/arithmetic allowance, not measured noise."""
        coordinates = self._coordinates(points_xyz_m)
        extent = float(np.max(np.abs(coordinates), initial=0))
        return float(self.amplitude_m * 512 * np.finfo(np.float32).eps * (1 + extent))

    def interpolation_error_bound_m(self, size_m, evaluation_allowance_m):
        radius = np.sqrt(3) * size_m / 2
        first_order = self.lipschitz_bound * radius
        second_order = (3 / 8 * DIAGONAL_SECOND_BOUND * self.amplitude_m
                        * (size_m / self.wavelength_m)**2)
        return min(2 * self.magnitude_bound_m,
                   min(first_order, second_order) + 2 * evaluation_allowance_m)

    def metadata(self):
        if version("pyfastnoiselite") != ENGINE_VERSION:
            raise RuntimeError(f"3D Perlin bounds require pyfastnoiselite=={ENGINE_VERSION}")
        return {
            "algorithm_version": ALGORITHM_VERSION, "engine": "pyfastnoiselite",
            "engine_version": ENGINE_VERSION, "noise_type": "Perlin3D",
            "fractal": "None", "rotation": "None", "input_dtype": "float32",
            "amplitude_m": self.amplitude_m, "wavelength_m": self.wavelength_m,
            "world_seed": self.world_seed, "purpose": self.purpose,
            "noise_seed": self.noise_seed,
            "seed_derivation": "common_infra.seed_mountains_v1(world_seed,purpose) % 2**31",
            "magnitude_bound_m": self.magnitude_bound_m,
            "lipschitz_bound": self.lipschitz_bound,
            "max_abs_lattice_coordinate": MAX_LATTICE_COORDINATE,
            "float32_allowance": "512*eps32*amplitude*(1+max_abs_lattice_coordinate_in_root)",
        }

    def sample(self, points_xyz_m):
        coordinates = self._coordinates(points_xyz_m)
        if self.amplitude_m == 0 or len(coordinates) == 0:
            return np.zeros(len(coordinates), dtype=np.float64)
        self.metadata()  # The derivative constants are tied to the pinned engine.
        from pyfastnoiselite.pyfastnoiselite import (
            FastNoiseLite, FractalType, NoiseType, RotationType3D,
        )

        engine = FastNoiseLite()
        engine.noise_type = NoiseType.NoiseType_Perlin
        engine.rotation_type_3d = RotationType3D.RotationType3D_None
        engine.fractal_type = FractalType.FractalType_None
        engine.frequency = 1.0
        engine.seed = self.noise_seed
        values = engine.gen_from_coords(np.ascontiguousarray(coordinates.T, dtype=np.float32))
        # Projection cannot increase error relative to the exact function,
        # whose loose analytic range is [-2,2].
        return self.amplitude_m * np.clip(values.astype(np.float64), -VALUE_BOUND, VALUE_BOUND)
