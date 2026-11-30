"""Conservative implicit vapor transport on a shared cut-cell air graph.

The caller owns temperature, soil/energy inventories, and each step's available
evaporation cap. All stocks/transfers are kg; specific humidity is kg/kg.
True air volumes are retained, including thin cells. This module neither clips
humidity nor introduces a minimum volume or a soil/energy feedback model.
"""
from __future__ import annotations

from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, gmres, spilu, splu


def _nonnegative_vector(value, name, size=None):
    array = np.array(value, dtype=np.float64, copy=True)
    if (array.ndim != 1 or (size is not None and array.size != size)
            or not np.isfinite(array).all() or np.any(array < 0.)):
        raise ValueError(f'{name} must be a matching finite nonnegative vector')
    return array


def _indices(value, name, count, size=None):
    array = np.asarray(value)
    if (array.ndim != 1 or (array.size and array.dtype.kind not in 'iu')
            or (size is not None and array.size != size)
            or np.any(array < 0) or np.any(array >= count)):
        raise ValueError(f'{name} must contain matching valid integer cell indices')
    return array.copy() if array.size else np.empty(0, dtype=np.int32)


class LayeredMoistureStep:
    """Reuse transport and active-set factors while the air flow stays fixed.

    Backward Euler solves transport, condensation, and surface exchange at the
    same new q. Condensation is dt*k*M*max(q-RH*qsat, 0). Surface exchange is
    E=min(cap, alpha*max(qsat_surface-q_bottom, 0)), with alpha fixed here and
    cap supplied afresh to ``advance``. Off/Robin/capped branches are solved
    together with condensation. Robin contributes +alpha/M to the diagonal
    and +alpha*qsat_surface/M to the right-hand side.

    ``mass_kg`` uses true cut-cell volumes. ``boundary_in_kg`` is the fixed
    per-step boundary inflow; returned outflow uses the same solved q as rain.
    A failed solve leaves the caller's q and cap arrays unchanged.
    """

    _DIRECT_CELL_LIMIT = 20000
    _MAX_ACTIVE_ITERATIONS = 64
    _ACCEPTED_RESIDUAL_Q = 2e-12

    def __init__(self, flow, *, dt_s, density_kg_m3,
                 exterior_specific_humidity, saturation_specific_humidity,
                 surface_indices, surface_saturation_specific_humidity,
                 surface_exchange_kg, condensation_rate_s_inv=1./21600.,
                 condensation_relative_humidity=.82):
        scalars = np.asarray([dt_s, density_kg_m3, condensation_rate_s_inv,
                              condensation_relative_humidity], dtype=float)
        if (scalars.shape != (4,) or not np.isfinite(scalars).all()
                or dt_s <= 0. or density_kg_m3 <= 0.
                or condensation_rate_s_inv < 0.
                or not 0. <= condensation_relative_humidity <= 1.):
            raise ValueError('Positive finite dt/density, nonnegative condensation rate and RH in [0,1] required')
        self.dt_s = float(dt_s)
        self.density_kg_m3 = float(density_kg_m3)
        self.condensation_rate_s_inv = float(condensation_rate_s_inv)
        volume = _nonnegative_vector(flow['cell_volume_m3'], 'cell_volume_m3')
        count = volume.size
        if count == 0 or np.any(volume <= 0.):
            raise ValueError('Positive actual air-cell volumes required')
        self.mass_kg = self.density_kg_m3*volume
        saturation = _nonnegative_vector(saturation_specific_humidity,
                                          'saturation_specific_humidity', count)
        self._threshold = float(condensation_relative_humidity)*saturation
        left = _indices(flow['face_left'], 'face_left', count)
        right = _indices(flow['face_right'], 'face_right', count, left.size)
        flux = np.array(flow['face_volume_m3_s'], dtype=float, copy=True)
        if (flux.shape != left.shape or not np.isfinite(flux).all()
                or np.any(left == right)):
            raise ValueError('Finite shared-face fluxes between distinct air cells required')
        self._boundary_cell = _indices(flow['boundary_cell'], 'boundary_cell', count)
        boundary_flux = np.array(flow['boundary_outward_m3_s'], dtype=float, copy=True)
        if boundary_flux.shape != self._boundary_cell.shape or not np.isfinite(boundary_flux).all():
            raise ValueError('Finite boundary fluxes matching boundary cells required')
        exterior = _nonnegative_vector(exterior_specific_humidity,
                                        'exterior_specific_humidity', boundary_flux.size)
        self._boundary_flux = boundary_flux
        self._surface = _indices(surface_indices, 'surface_indices', count)
        if np.unique(self._surface).size != self._surface.size:
            raise ValueError('Each surface must map to a distinct actual air cell')
        self._surface_qsat = _nonnegative_vector(surface_saturation_specific_humidity,
            'surface_saturation_specific_humidity', self._surface.size)
        self._alpha = _nonnegative_vector(surface_exchange_kg,
                                           'surface_exchange_kg', self._surface.size)
        self._beta = self._alpha/self.mass_kg[self._surface]
        donor = np.where(flux >= 0., left, right)
        receiver = np.where(flux >= 0., right, left)
        magnitude = np.abs(flux)
        diagonal = np.ones(count)+self.dt_s*np.bincount(donor,
            weights=magnitude/volume[donor], minlength=count)
        boundary = self._boundary_cell
        diagonal += self.dt_s*np.bincount(boundary,
            weights=np.maximum(boundary_flux, 0.)/volume[boundary], minlength=count)
        ids = np.arange(count)
        self._matrix = coo_matrix((np.r_[diagonal, -self.dt_s*magnitude/volume[receiver]],
            (np.r_[ids, receiver], np.r_[ids, donor])), shape=(count, count)).tocsc()
        self._transport_diagonal = self._matrix.diagonal()
        self._inflow_q = self.dt_s*np.bincount(boundary,
            weights=np.maximum(-boundary_flux, 0.)*exterior/volume[boundary], minlength=count)
        self.boundary_in_kg = (self.dt_s*self.density_kg_m3
                              *np.maximum(-boundary_flux, 0.)*exterior)
        self._cached_active = None
        self._cached_regimes = None
        self._factor = None
        self._linear_matrix = None
        self._rhs_scale = 1.
        self.factorizations = 0
        self.linear_iterations = 0
        self.active_set_iterations = 0
        self.factor_seconds = 0.
        self.linear_seconds = 0.
        self.maximum_accepted_scaled_residual_q = 0.

    def _regimes(self, q, cap):
        demand = self._alpha*np.maximum(self._surface_qsat-q[self._surface], 0.)
        regime = np.zeros(self._surface.size, dtype=np.int8)
        allowed = (cap > 0.) & (self._alpha > 0.)
        regime[allowed & (q[self._surface] < self._surface_qsat)] = 1
        regime[allowed & (demand >= cap)] = 2
        return regime

    def _factorize(self, active, regime):
        if (self._cached_active is not None
                and np.array_equal(active, self._cached_active)
                and np.array_equal(regime, self._cached_regimes)):
            return
        extra = self.dt_s*self.condensation_rate_s_inv*active.astype(float)
        extra[self._surface] += self._beta*(regime == 1)
        matrix = self._matrix+diags(extra, format='csc')
        started = perf_counter()
        try:
            if self.mass_kg.size <= self._DIRECT_CELL_LIMIT:
                factor = splu(matrix)
                linear_matrix = None
                rhs_scale = 1.
            else:
                # Normalize stiff thin-cell rows without changing their volume.
                rhs_scale = 1./matrix.diagonal()
                linear_matrix = (diags(rhs_scale)@matrix).tocsc()
                factor = spilu(linear_matrix, drop_tol=1e-5, fill_factor=4.,
                    diag_pivot_thresh=0., permc_spec='COLAMD')
        except RuntimeError as error:
            raise RuntimeError(f'Layered moisture factorization failed: {error}') from error
        self.factor_seconds += perf_counter()-started
        self._factor = factor
        self._linear_matrix = linear_matrix
        self._rhs_scale = rhs_scale
        self._cached_active = active.copy()
        self._cached_regimes = regime.copy()
        self.factorizations += 1

    def advance(self, q, evaporation_cap_kg):
        """Return one solved step; consume only actual ET from the caller's cap.

        All returned transfers use new q. Unused cap never enters the air or
        advances a soil inventory. Cache keys are recomputed with this cap;
        changing a capped source's value updates its RHS without a stale cap.
        """
        old = _nonnegative_vector(q, 'q', self.mass_kg.size)
        cap = _nonnegative_vector(evaporation_cap_kg,
                                  'evaporation_cap_kg', self._surface.size)
        rhs = old+self._inflow_q
        active = old > self._threshold
        regime = self._regimes(old, cap)
        for iteration in range(self._MAX_ACTIVE_ITERATIONS):
            self.active_set_iterations += 1
            self._factorize(active, regime)
            actual_rhs = rhs+self.dt_s*self.condensation_rate_s_inv*self._threshold*active
            actual_rhs[self._surface] += (
                self._beta*self._surface_qsat*(regime == 1)
                +cap/self.mass_kg[self._surface]*(regime == 2))
            started = perf_counter()
            if self._linear_matrix is None:
                final = self._factor.solve(actual_rhs)
            else:
                preconditioner = LinearOperator((old.size, old.size), matvec=self._factor.solve)

                def count_iteration(_):
                    self.linear_iterations += 1

                final, info = gmres(self._linear_matrix, actual_rhs*self._rhs_scale,
                    x0=old, M=preconditioner, rtol=2e-13, atol=1e-15,
                    restart=40, maxiter=100, callback=count_iteration, callback_type='pr_norm')
                if info != 0:
                    raise RuntimeError(f'Layered moisture GMRES failed: info={info}, active iteration={iteration+1}')
            self.linear_seconds += perf_counter()-started
            if not np.isfinite(final).all():
                raise RuntimeError('Layered moisture solve produced nonfinite humidity')
            et = np.minimum(cap, self._alpha*np.maximum(self._surface_qsat-final[self._surface], 0.))
            residual = (self._matrix@final
                +self.dt_s*self.condensation_rate_s_inv*np.maximum(final-self._threshold, 0.)-rhs)
            residual[self._surface] -= et/self.mass_kg[self._surface]
            next_active = final > self._threshold
            next_regime = self._regimes(final, cap)
            actual_diagonal = (self._transport_diagonal
                +self.dt_s*self.condensation_rate_s_inv*next_active.astype(float))
            actual_diagonal[self._surface] += self._beta*(next_regime == 1)
            scaled = float(np.max(np.abs(residual)/actual_diagonal))
            if scaled < self._ACCEPTED_RESIDUAL_Q:
                break
            if np.array_equal(active, next_active) and np.array_equal(regime, next_regime):
                raise RuntimeError(f'Layered moisture fixed active sets with excessive backward error {scaled:g}')
            # A tiny cell can jump across the finite Robin interval. Pivot
            # through that branch instead of cycling between off and capped.
            skipped = ((regime == 0) & (next_regime == 2)) | ((regime == 2) & (next_regime == 0))
            next_regime[skipped] = 1
            active, regime = next_active, next_regime
        else:
            raise RuntimeError(f'Layered moisture active sets did not converge in {self._MAX_ACTIVE_ITERATIONS} iterations')
        if np.any(final < 0.):
            raise RuntimeError('Layered moisture solve lost nonnegative vapor')
        self.maximum_accepted_scaled_residual_q = max(self.maximum_accepted_scaled_residual_q, scaled)
        rain = self.dt_s*self.condensation_rate_s_inv*self.mass_kg*np.maximum(final-self._threshold, 0.)
        outgoing = (self.dt_s*self.density_kg_m3*np.maximum(self._boundary_flux, 0.)
                    *final[self._boundary_cell])
        return dict(q=final, rain_kg=rain, boundary_out_kg=outgoing,
            actual_surface_et_kg=et, unused_surface_cap_kg=cap-et,
            et_regimes=next_regime, condensation_active=next_active,
            active_set_iterations=iteration+1, factorizations=self.factorizations,
            gmres_iterations=self.linear_iterations,
            maximum_unscaled_residual_q=float(np.max(np.abs(residual))),
            maximum_scaled_residual_q=scaled)
