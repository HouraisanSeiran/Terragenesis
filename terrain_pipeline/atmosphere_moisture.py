"""Unsplit positive finite-volume column transport with simultaneous rain sinks.

All faces are flow-to velocities (X east, Z south). Stocks are kg/m2, time is
seconds, and the four boundary ledgers are kg/m2 summed over edge cells.
The caller supplies evaporation before advancing and owns soil recycling.
Horizontal air divergence is closed through the top of a fixed-density slab.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu


class MoistureStep:
    """Reuse a monthly transport operator and condensation active-set factors.

Backward Euler solves transport and the continuous sinks together:
W' + dt*div(u*W') + dt*ascent*W'
   + dt*kconv*max(W'-threshold,0) + dt*koro*max(W'-Slocal,0)
   = W + dt*descent*Wtop_reference.
The physical removal rates are not timestep-dependent exponential fractions.
Boundary outflow, top export and all rain components use this same W' so the caller can
independently close its finite-column ledger, even at large Courant numbers.
``advance`` retains its five transport/thermal-rain outputs. The simultaneous
top exchange and ascent rain are exposed as named last-step arrays, because
ascent vapor export is an external loss, while ascent condensate joins rain.
"""

    def __init__(self, east_faces_m_s, south_faces_m_s, spacing_m, dt_s,
                 exterior_water_kg_m2, condensation_threshold_kg_m2,
                 orographic_rate_s_inv, condensation_rate_s_inv, *,
                 orographic_threshold_kg_m2,
                 top_reference_water_kg_m2, top_saturation_water_kg_m2):
        self.east = np.asarray(east_faces_m_s, dtype=np.float64)
        self.south = np.asarray(south_faces_m_s, dtype=np.float64)
        self.exterior = np.asarray(exterior_water_kg_m2, dtype=np.float64)
        self.threshold = np.asarray(condensation_threshold_kg_m2, dtype=np.float64)
        self.orographic_rate = np.asarray(orographic_rate_s_inv, dtype=np.float64)
        self.orographic_threshold = np.asarray(orographic_threshold_kg_m2, dtype=np.float64)
        self.top_reference = np.asarray(top_reference_water_kg_m2, dtype=np.float64)
        self.top_saturation = np.asarray(top_saturation_water_kg_m2, dtype=np.float64)
        self.dt = float(dt_s)
        self.c = self.dt / float(spacing_m)
        self.condensation_rate = float(condensation_rate_s_inv)
        shape = self.threshold.shape
        if len(shape) != 2 or min(shape) < 1:
            raise ValueError('Two-dimensional moisture columns required')
        rows, columns = shape
        if (self.east.shape != (rows, columns+1) or self.south.shape != (rows+1, columns)
                or self.exterior.shape != shape or self.orographic_rate.shape != shape
                or self.orographic_threshold.shape != shape
                or self.top_reference.shape != shape or self.top_saturation.shape != shape):
            raise ValueError('Moisture fields and shared faces must match column shape')
        if (not np.isfinite([spacing_m, self.dt, self.condensation_rate]).all()
                or spacing_m <= 0 or self.dt <= 0 or self.condensation_rate < 0):
            raise ValueError('Finite positive spacing/time and nonnegative condensation rate required')
        for field in (self.east, self.south, self.exterior, self.threshold, self.orographic_rate,
                      self.orographic_threshold, self.top_reference, self.top_saturation):
            if not np.isfinite(field).all():
                raise ValueError('Finite moisture fields required')
        if any(np.any(field < 0) for field in (self.exterior, self.threshold, self.orographic_rate,
                                             self.orographic_threshold, self.top_reference, self.top_saturation)):
            raise ValueError('Nonnegative moisture sources, thresholds and rain rates required')
        self.air_divergence_s_inv = (self.east[:, 1:]-self.east[:, :-1]
            + self.south[1:]-self.south[:-1]) / float(spacing_m)
        self.ascent_rate_s_inv = np.maximum(-self.air_divergence_s_inv, 0.)
        self.descent_rate_s_inv = np.maximum(self.air_divergence_s_inv, 0.)
        self.top_water_input_kg_m2 = self.dt * self.descent_rate_s_inv * self.top_reference
        index = np.arange(self.threshold.size).reshape(shape)
        diagonal = 1.0 + self.dt * self.ascent_rate_s_inv
        diagonal += self.c * (np.maximum(self.east[:, 1:], 0) - np.minimum(self.east[:, :-1], 0)
            + np.maximum(self.south[1:], 0) - np.minimum(self.south[:-1], 0))
        matrix_rows = np.concatenate((index.ravel(), index[:, 1:].ravel(), index[:, :-1].ravel(),
            index[1:].ravel(), index[:-1].ravel()))
        matrix_columns = np.concatenate((index.ravel(), index[:, :-1].ravel(), index[:, 1:].ravel(),
            index[:-1].ravel(), index[1:].ravel()))
        values = np.concatenate((diagonal.ravel(),
            (-self.c * np.maximum(self.east[:, 1:-1], 0)).ravel(),
            (self.c * np.minimum(self.east[:, 1:-1], 0)).ravel(),
            (-self.c * np.maximum(self.south[1:-1], 0)).ravel(),
            (self.c * np.minimum(self.south[1:-1], 0)).ravel()))
        self.matrix = coo_matrix((values, (matrix_rows, matrix_columns)),
            shape=(self.threshold.size, self.threshold.size)).tocsc()
        self.matrix.eliminate_zeros()
        self.inflow = np.zeros(shape)
        self.inflow[:, 0] += self.c * np.maximum(self.east[:, 0], 0) * self.exterior[:, 0]
        self.inflow[:, -1] -= self.c * np.minimum(self.east[:, -1], 0) * self.exterior[:, -1]
        self.inflow[0] += self.c * np.maximum(self.south[0], 0) * self.exterior[0]
        self.inflow[-1] -= self.c * np.minimum(self.south[-1], 0) * self.exterior[-1]
        self.incoming = self.c * np.array([
            np.sum(np.maximum(self.east[:, 0], 0) * self.exterior[:, 0]),
            np.sum(-np.minimum(self.east[:, -1], 0) * self.exterior[:, -1]),
            np.sum(np.maximum(self.south[0], 0) * self.exterior[0]),
            np.sum(-np.minimum(self.south[-1], 0) * self.exterior[-1])])
        self.active = None
        self.orographic_active = None
        self.factor = None
        self.factorizations = 0

    def advance(self, water_kg_m2):
        water = np.asarray(water_kg_m2, dtype=np.float64)
        if water.shape != self.threshold.shape or not np.isfinite(water).all() or np.any(water < 0):
            raise ValueError('Finite nonnegative water columns matching the monthly operator required')
        active = water > self.threshold if self.active is None else self.active
        orographic_active = (water > self.orographic_threshold
            if self.orographic_active is None else self.orographic_active)
        for _ in range(64):
            if (self.active is None or not np.array_equal(active, self.active)
                    or not np.array_equal(orographic_active, self.orographic_active)):
                self.factor = splu(self.matrix + diags(
                    (self.dt * (self.condensation_rate * active
                                + self.orographic_rate * orographic_active)).ravel(), format='csc'))
                self.active = active.copy()
                self.orographic_active = orographic_active.copy()
                self.factorizations += 1
            rhs = (water + self.inflow + self.top_water_input_kg_m2
                   + self.dt * (self.condensation_rate * self.threshold * active
                                + self.orographic_rate * self.orographic_threshold * orographic_active))
            final = self.factor.solve(rhs.ravel()).reshape(water.shape)
            next_active = final > self.threshold
            next_orographic_active = final > self.orographic_threshold
            if (np.array_equal(next_active, active)
                    and np.array_equal(next_orographic_active, orographic_active)):
                break
            active = next_active
            orographic_active = next_orographic_active
        else:
            raise RuntimeError('Implicit moisture condensation active set did not converge')
        if not np.isfinite(final).all() or np.any(final < 0):
            raise RuntimeError('Implicit moisture solve lost finite nonnegative column water')
        convective = self.dt * self.condensation_rate * np.maximum(final-self.threshold, 0)
        orographic = self.dt * self.orographic_rate * np.maximum(final-self.orographic_threshold, 0)
        self.last_top_vapor_output_kg_m2 = (self.dt * self.ascent_rate_s_inv
            * np.minimum(final, self.top_saturation))
        self.last_ascent_precipitation_mm = (self.dt * self.ascent_rate_s_inv
            * np.maximum(final-self.top_saturation, 0.))
        outgoing = self.c * np.array([
            np.sum(-np.minimum(self.east[:, 0], 0) * final[:, 0]),
            np.sum(np.maximum(self.east[:, -1], 0) * final[:, -1]),
            np.sum(-np.minimum(self.south[0], 0) * final[0]),
            np.sum(np.maximum(self.south[-1], 0) * final[-1])])
        return final, self.incoming, outgoing, convective, orographic


CATEGORY = "D"
STEADY_BUDGET_VERSION = "steady-moisture-budget-1"
#: Parametric effective condensation scale height for the coarse steady solve.
#: This is a single tunable scale, not a per-edge lifting-condensation-level test.
DEFAULT_LIFT_SCALE_M = 800.0
STEADY_BUDGET_EDGES = ("west", "east", "north", "south")


def _directed_fluxes(velocity_m_s, upstream, downstream, upstream_height_m,
                     downstream_height_m, spacing_m, lift_scale_m):
    """Split a face velocity into one directed src->dst flux with terrain lift.

    The upwind cell donates the whole ``c = |u|/dx`` outward flux; the lift
    fraction ``phi = 1-exp(-max(h_dst-h_src,0)/H)`` of it condenses and is the
    only water the downwind cell does not receive.
    """
    forward = velocity_m_s > 0.
    src = np.where(forward, upstream, downstream)
    dst = np.where(forward, downstream, upstream)
    h_src = np.where(forward, upstream_height_m, downstream_height_m)
    h_dst = np.where(forward, downstream_height_m, upstream_height_m)
    c = np.abs(velocity_m_s) / spacing_m
    lift = np.maximum(h_dst - h_src, 0.)
    phi = 1. - np.exp(-lift / lift_scale_m)
    return src.ravel(), dst.ravel(), c.ravel(), phi.ravel()


def steady_moisture_budget(bed_m, east_faces_m_s, south_faces_m_s, spacing_m,
                           evaporation_kg_m2_s, exterior_water_kg_m2,
                           background_rain_rate_s_inv, *,
                           lift_scale_m=DEFAULT_LIFT_SCALE_M, open_faces=(),
                           row_width_factor=None, face_width_factor=None,
                           exterior_height_m=None,
                           max_orographic_rate_s_inv=None, periodic_x=False, _solve_linear=None):
    """Solve one steady two-dimensional column water budget on a coarse grid.

    Simplified explicit finite-volume steady state, not a 3-D air model and not
    a multi-year spin-up. Unknowns are cell water columns ``W`` (kg/m2); each
    cell balances evaporation ``E`` (kg/m2/s), advective inflow/outflow across
    its four faces (kg/m2/s per unit area, i.e. ``|u|*W/dx``) and rain sinks.

    Faces carry flow-to velocities (X east, Z south) exactly as ``MoistureStep``
    does: ``east_faces_m_s`` has shape (rows, columns+1) and
    ``south_faces_m_s`` has shape (rows+1, columns). The field needs a strictly
    positive ``background_rain_rate_s_inv`` (1/s) so the steady system stays
    nonsingular even where terrain lift is zero.

    Directed-edge discretization (the sign convention that is easy to invert):

    - Every face is split into one directed edge ``src -> dst`` selected by the
      face velocity sign, so the donor cell is always the upwind cell.
    - Terrain height is ``h = max(bed_m, 0)``; sea floor below sea level adds no
      lift. Windward upslope lift is ``max(h_dst - h_src, 0)`` in metres -- never
      ``h_src - h_dst``, which would rain on downslopes.
    - ``phi = 1 - exp(-lift/H)`` with ``H = lift_scale_m``.
    - ``src`` loses the complete outward flux ``c*W_src`` with ``c = |u|/dx``.
    - ``dst`` receives only the remaining ``(1-phi)*c*W_src``.
    - The condensed part ``phi*c*W_src`` is rain recorded exactly once, assigned
      in full to ``dst`` (so every edge's rain is spread over one cell area).
      It is never added to the receiver diagonal and deducted again.

    Boundary sides listed in ``open_faces`` (subset of ``STEADY_BUDGET_EDGES`` =
    ``(west, east, north, south)``) let water cross the domain edge: inflow uses
    the scalar ``exterior_water_kg_m2`` column, outflow uses the border cell
    column. Sides not listed are no-flow faces and their face velocities are
    forced to zero. With ``periodic_x``, the matching west/east faces instead
    form one interior face. The default is a closed domain.

    ``exterior_water_kg_m2`` may instead be a mapping ``{side: column array}``
    with one finite nonnegative kg/m2 value per edge cell (``rows`` long for
    west/east, ``columns`` long for north/south) and exactly the open sides as
    keys. This is the per-cell inflow a partitioned solve takes from the
    neighbouring tile's border columns (``atmosphere_moisture_partition``).
    With such a mapping, ``exterior_height_m`` may give the matching exterior
    bed heights (same keys and lengths; ``max(bed, 0)`` is applied). An inflow
    face then condenses ``phi`` of the entering water exactly like an interior
    upslope edge, booked as terrain rain on the receiving edge cell, so a tile
    border behaves like the shared face of the whole-domain solve. Without it
    boundary inflow carries no lift (the historical behaviour).

    Optional spherical metric (equirectangular planet rows): ``row_width_factor``
    (rows,) in (0, 1] is the east-west length of each cell row relative to
    ``spacing_m`` and ``face_width_factor`` (rows+1,) in [0, 1] that of each
    east-west face row (0 at a pole). Cell area is ``spacing**2*f_row``; a
    north/south face is ``spacing*f_face`` long and a west/east face ``spacing``.
    Every edge moves the same mass out of ``src`` and into ``dst`` (rain is
    ``phi`` of that mass booked at ``dst``), so the whole-domain identity holds
    with unequal cell areas. Both factors must be given together; omitting them
    keeps the uniform grid and its exact arithmetic.

    Returns a dict (units in the key names):

    - ``water_kg_m2``, ``evaporation_kg_m2_s``, ``cell_area_m2`` (m2)
    - ``background_rain_kg_m2_s`` = ``k*W`` and ``terrain_rain_kg_m2_s`` (the
      ``phi*c*W_src`` transfer booked at ``dst``); ``precipitation_kg_m2_s`` is
      their sum.
    - ``boundary_in_kg_s`` / ``boundary_out_kg_s``: 4-vectors in
      ``STEADY_BUDGET_EDGES`` order, area-integrated over the edge (kg/s).
    - ``evaporation_kg_s``, ``background_rain_kg_s``, ``terrain_rain_kg_s``,
      ``precipitation_kg_s``: area-integrated (kg/s).
    - ``residual_kg_s`` = precipitation + boundary_out - evaporation -
      boundary_in; zero at steady state up to solve tolerance.
    - ``column_divergence_s_inv``: horizontal air divergence diagnostic only;
      it is not claimed as a complete aerodynamic closure.

    Steady state means no initial or final storage change, so the whole-domain
    identity is ``sum(P*area) = sum(E*area) + in - out``.

    Limitations kept explicit: no noise input, no top-of-column exchange or
    three-dimensional structure, no cloud or radiative coupling, and no nodata
    cells -- every input must be finite. Monthly totals are the caller's job
    (multiply by the month's seconds).
    """
    bed = np.asarray(bed_m, dtype=np.float64)
    east = np.asarray(east_faces_m_s, dtype=np.float64)
    south = np.asarray(south_faces_m_s, dtype=np.float64)
    evaporation = np.asarray(evaporation_kg_m2_s, dtype=np.float64)
    if bed.ndim != 2 or min(bed.shape) < 1:
        raise ValueError('Two-dimensional coarse grid required')
    rows, columns = bed.shape
    shape = (rows, columns)
    if east.shape != (rows, columns + 1):
        raise ValueError('East face velocities must have shape (rows, columns+1)')
    if south.shape != (rows + 1, columns):
        raise ValueError('South face velocities must have shape (rows+1, columns)')
    if evaporation.shape != shape:
        raise ValueError('Evaporation source must match the cell shape')
    spacing = float(spacing_m)
    lift_scale = float(lift_scale_m)
    rain_rate = float(background_rain_rate_s_inv)
    max_oro_rate = None if max_orographic_rate_s_inv is None else float(max_orographic_rate_s_inv)
    if max_oro_rate is not None and (not np.isfinite(max_oro_rate) or max_oro_rate < 0.):
        raise ValueError('Finite nonnegative max_orographic_rate_s_inv required')
    open_sides = frozenset(open_faces)
    exterior_sides = None
    if isinstance(exterior_water_kg_m2, dict):
        exterior_sides = _exterior_columns(exterior_water_kg_m2, open_sides, rows, columns)
        exterior = 0.
    else:
        exterior = float(exterior_water_kg_m2)
    exterior_heights = None
    if exterior_height_m is not None:
        if exterior_sides is None:
            raise ValueError('exterior_height_m requires per-cell exterior water')
        exterior_heights = _exterior_columns(exterior_height_m, open_sides, rows, columns, signed=True)
    metric = _row_metric(row_width_factor, face_width_factor, rows)
    if not np.isfinite([spacing, lift_scale, rain_rate, exterior]).all():
        raise ValueError('Finite spacing, lift scale, rain rate and exterior water required')
    if spacing <= 0 or lift_scale <= 0:
        raise ValueError('Positive spacing and lift scale required')
    if rain_rate <= 0:
        raise ValueError('Positive background rain rate keeps the steady solve solvable')
    if exterior < 0:
        raise ValueError('Nonnegative exterior water column required')
    fields = (('bed', bed), ('east faces', east), ('south faces', south),
              ('evaporation', evaporation))
    for name, field in fields:
        if not np.isfinite(field).all():
            raise ValueError('Finite %s required; nodata cells are not supported' % name)
    if np.any(evaporation < 0):
        raise ValueError('Nonnegative evaporation source required')
    unknown = open_sides.difference(STEADY_BUDGET_EDGES)
    if unknown:
        raise ValueError('Unknown open boundary sides: %s' % sorted(unknown))
    if periodic_x and (open_sides & {'west', 'east'} or not np.array_equal(east[:, 0], east[:, -1])):
        raise ValueError('Periodic x requires a shared west/east face and no west/east exterior')

    east = east.copy()
    south = south.copy()
    if not periodic_x and 'west' not in open_sides:
        east[:, 0] = 0.
    if not periodic_x and 'east' not in open_sides:
        east[:, -1] = 0.
    if 'north' not in open_sides:
        south[0] = 0.
    if 'south' not in open_sides:
        south[-1] = 0.

    height = np.maximum(bed, 0.)
    index = np.arange(rows * columns).reshape(shape)
    parts = [
        _directed_fluxes(east[:, 1:-1], index[:, :-1], index[:, 1:],
                         height[:, :-1], height[:, 1:], spacing, lift_scale),
        _directed_fluxes(south[1:-1], index[:-1], index[1:],
                         height[:-1], height[1:], spacing, lift_scale)]
    if periodic_x:
        parts.append(_directed_fluxes(east[:, 0], index[:, -1], index[:, 0],
                                      height[:, -1], height[:, 0], spacing, lift_scale))
    src = np.concatenate([part[0] for part in parts])
    dst = np.concatenate([part[1] for part in parts])
    coefficient = np.concatenate([part[2] for part in parts])
    phi = np.concatenate([part[3] for part in parts])
    # Per-area rates: the donor loses coefficient_src*W_src, the receiver gains
    # (1-phi)*coefficient_dst*W_src; equal on a uniform grid.
    coefficient_src = coefficient_dst = coefficient
    if metric is not None:
        f_row, f_face = metric
        length = np.concatenate([np.ones(rows * (columns - 1)),
                                 np.repeat(f_face[1:-1], columns),
                                 np.ones(rows if periodic_x else 0)])
        coefficient_src = coefficient * length / f_row[src // columns]
        coefficient_dst = coefficient * length / f_row[dst // columns]
    if max_oro_rate is not None:
        # Cap per-edge orographic condensation rate (phi * c_dst <= max_oro_rate) so
        # fine-grid steep slopes do not blow up while preserving exact mass balance.
        phi = np.where(coefficient_dst > 0.,
                       np.minimum(phi, max_oro_rate / np.maximum(coefficient_dst, 1e-300)),
                       0.)

    diagonal = np.full(rows * columns, rain_rate)
    diagonal += np.bincount(src, weights=coefficient_src, minlength=rows * columns)
    rhs = evaporation.ravel().copy()

    west = np.zeros(rows) if periodic_x else east[:, 0]
    east_edge = west if periodic_x else east[:, -1]
    north = south[0]
    south_edge = south[-1]
    west_in = np.maximum(west, 0.)
    east_in = np.maximum(-east_edge, 0.)
    north_in = np.maximum(north, 0.)
    south_in = np.maximum(-south_edge, 0.)
    if exterior_sides is None:
        ext_west = ext_east = ext_north = ext_south = exterior
    else:
        ext_west, ext_east = exterior_sides['west'], exterior_sides['east']
        ext_north, ext_south = exterior_sides['north'], exterior_sides['south']
    boundary_lift = None
    if exterior_heights is not None:
        # Same phi as an interior edge: windward rise from the exterior cell.
        def lift(outside, inside, c_side):
            val = 1. - np.exp(-np.maximum(inside - np.maximum(outside, 0.), 0.) / lift_scale)
            if max_oro_rate is not None:
                val = np.where(c_side > 0., np.minimum(val, max_oro_rate / np.maximum(c_side, 1e-300)), 0.)
            return val
        if metric is None:
            west_b_scale = east_b_scale = north_b_scale = south_b_scale = 1.
        else:
            west_b_scale = east_b_scale = 1. / f_row
            north_b_scale, south_b_scale = f_face[0] / f_row[0], f_face[-1] / f_row[-1]
        boundary_lift = dict(west=lift(exterior_heights['west'], height[:, 0], west_in / spacing * west_b_scale),
                             east=lift(exterior_heights['east'], height[:, -1], east_in / spacing * east_b_scale),
                             north=lift(exterior_heights['north'], height[0], north_in / spacing * north_b_scale),
                             south=lift(exterior_heights['south'], height[-1], south_in / spacing * south_b_scale))
        ext_west = ext_west * (1. - boundary_lift['west'])
        ext_east = ext_east * (1. - boundary_lift['east'])
        ext_north = ext_north * (1. - boundary_lift['north'])
        ext_south = ext_south * (1. - boundary_lift['south'])
    if metric is None:
        rhs[index[:, 0]] += west_in * ext_west / spacing
        rhs[index[:, -1]] += east_in * ext_east / spacing
        rhs[index[0]] += north_in * ext_north / spacing
        rhs[index[-1]] += south_in * ext_south / spacing
        diagonal[index[:, 0]] += np.maximum(-west, 0.) / spacing
        diagonal[index[:, -1]] += np.maximum(east_edge, 0.) / spacing
        diagonal[index[0]] += np.maximum(-north, 0.) / spacing
        diagonal[index[-1]] += np.maximum(south_edge, 0.) / spacing
    else:
        # Boundary face length / cell area relative to the uniform 1/spacing.
        west_scale = east_scale = 1. / f_row
        north_scale, south_scale = f_face[0] / f_row[0], f_face[-1] / f_row[-1]
        rhs[index[:, 0]] += west_in * ext_west / spacing * west_scale
        rhs[index[:, -1]] += east_in * ext_east / spacing * east_scale
        rhs[index[0]] += north_in * ext_north / spacing * north_scale
        rhs[index[-1]] += south_in * ext_south / spacing * south_scale
        diagonal[index[:, 0]] += np.maximum(-west, 0.) / spacing * west_scale
        diagonal[index[:, -1]] += np.maximum(east_edge, 0.) / spacing * east_scale
        diagonal[index[0]] += np.maximum(-north, 0.) / spacing * north_scale
        diagonal[index[-1]] += np.maximum(south_edge, 0.) / spacing * south_scale

    matrix = coo_matrix((np.concatenate((diagonal, -(1. - phi) * coefficient_dst)),
                         (np.concatenate((np.arange(rows * columns), dst)),
                          np.concatenate((np.arange(rows * columns), src)))),
                        shape=(rows * columns, rows * columns)).tocsc()
    solution = splu(matrix).solve(rhs) if _solve_linear is None else _solve_linear(matrix, rhs)
    water = solution.reshape(shape)
    scale = max(float(np.max(np.abs(water))) if water.size else 0., 1e-30)
    if not np.isfinite(water).all():
        raise RuntimeError('Steady moisture solve produced non-finite columns')
    if np.any(water < -1e-9 * scale):
        raise RuntimeError('Steady moisture solve produced negative columns')
    water = np.maximum(water, 0.)

    terrain_rain = np.bincount(dst, weights=phi * coefficient_dst * water.ravel()[src],
                              minlength=rows * columns).reshape(shape)
    if boundary_lift is not None:
        # Condensed share of boundary inflow, per unit area of the edge cell.
        if metric is None:
            west_scale = east_scale = north_scale = south_scale = 1.
        sides = (('west', (slice(None), 0), west_in, west_scale), ('east', (slice(None), -1), east_in, east_scale),
                 ('north', (0, slice(None)), north_in, north_scale), ('south', (-1, slice(None)), south_in, south_scale))
        for side, cells, inflow, scale in sides:
            terrain_rain[cells] += (inflow * exterior_sides[side] * boundary_lift[side] / spacing * scale)
    background_rain = rain_rate * water
    precipitation = background_rain + terrain_rain

    if exterior_sides is None and metric is None:
        boundary_in_kg_s = np.array([np.sum(west_in), np.sum(east_in),
                                     np.sum(north_in), np.sum(south_in)]) * exterior * spacing
    else:
        north_length = 1. if metric is None else f_face[0]
        south_length = 1. if metric is None else f_face[-1]
        # Full entering mass (before any boundary condensation, which is rain).
        boundary_in_kg_s = np.array([np.sum(west_in * _exterior_value(exterior_sides, 'west', exterior)),
                                     np.sum(east_in * _exterior_value(exterior_sides, 'east', exterior)),
                                     np.sum(north_in * _exterior_value(exterior_sides, 'north', exterior)) * north_length,
                                     np.sum(south_in * _exterior_value(exterior_sides, 'south', exterior)) * south_length]) * spacing
    boundary_out_kg_s = np.array([
        np.sum(np.maximum(-west, 0.) * water[:, 0]),
        np.sum(np.maximum(east_edge, 0.) * water[:, -1]),
        np.sum(np.maximum(-north, 0.) * water[0]),
        np.sum(np.maximum(south_edge, 0.) * water[-1])]) * spacing
    if metric is not None:
        boundary_out_kg_s[2] *= f_face[0]
        boundary_out_kg_s[3] *= f_face[-1]
        area = spacing * spacing * f_row[:, None]
        divergence = ((east[:, 1:] - east[:, :-1])
                      + (south[1:] * f_face[1:, None] - south[:-1] * f_face[:-1, None])) / (spacing * f_row[:, None])
        return _budget_record(water, evaporation, background_rain, terrain_rain, precipitation, area,
                              boundary_in_kg_s, boundary_out_kg_s, divergence)
    area = spacing * spacing
    return {
        'water_kg_m2': water,
        'evaporation_kg_m2_s': evaporation,
        'background_rain_kg_m2_s': background_rain,
        'terrain_rain_kg_m2_s': terrain_rain,
        'precipitation_kg_m2_s': precipitation,
        'cell_area_m2': area,
        'boundary_in_kg_s': boundary_in_kg_s,
        'boundary_out_kg_s': boundary_out_kg_s,
        'evaporation_kg_s': float(np.sum(evaporation) * area),
        'background_rain_kg_s': float(np.sum(background_rain) * area),
        'terrain_rain_kg_s': float(np.sum(terrain_rain) * area),
        'precipitation_kg_s': float(np.sum(precipitation) * area),
        'residual_kg_s': float((np.sum(precipitation) * area
                                + np.sum(boundary_out_kg_s)
                                - np.sum(evaporation) * area
                                - np.sum(boundary_in_kg_s))),
        'column_divergence_s_inv': (east[:, 1:] - east[:, :-1]
                                    + south[1:] - south[:-1]) / spacing,
    }


def _exterior_value(exterior_sides, side, scalar):
    return scalar if exterior_sides is None else exterior_sides[side]


def _exterior_columns(columns_by_side, open_sides, rows, columns, signed=False):
    """Validate a per-edge-cell exterior mapping (exactly the open sides).

    Water columns must be nonnegative; ``signed`` allows bed heights below sea level.
    """
    sides = set(columns_by_side)
    if sides != set(open_sides):
        raise ValueError('Per-cell exterior water must list exactly the open sides')
    lengths = dict(west=rows, east=rows, north=columns, south=columns)
    out = dict(west=0., east=0., north=0., south=0.)
    for side in sides:
        column = np.asarray(columns_by_side[side], dtype=np.float64)
        if column.shape != (lengths[side],):
            raise ValueError('Exterior water for %s must have %d edge cells' % (side, lengths[side]))
        if not np.isfinite(column).all() or (not signed and np.any(column < 0)):
            raise ValueError('Finite nonnegative per-cell exterior water required' if not signed
                             else 'Finite per-cell exterior heights required')
        out[side] = column
    return out


def _row_metric(row_width_factor, face_width_factor, rows):
    """None (uniform grid) or validated (f_row[rows], f_face[rows+1])."""
    if row_width_factor is None and face_width_factor is None:
        return None
    if row_width_factor is None or face_width_factor is None:
        raise ValueError('row_width_factor and face_width_factor must be given together')
    f_row = np.asarray(row_width_factor, dtype=np.float64)
    f_face = np.asarray(face_width_factor, dtype=np.float64)
    if f_row.shape != (rows,) or f_face.shape != (rows + 1,):
        raise ValueError('Metric factors must have shapes (rows,) and (rows+1,)')
    if not (np.isfinite(f_row).all() and np.isfinite(f_face).all()):
        raise ValueError('Finite metric factors required')
    if np.any(f_row <= 0) or np.any(f_row > 1) or np.any(f_face < 0) or np.any(f_face > 1):
        raise ValueError('Metric factors must be row widths in (0, 1] and face widths in [0, 1]')
    return f_row, f_face


def _budget_record(water, evaporation, background_rain, terrain_rain, precipitation, area,
                   boundary_in_kg_s, boundary_out_kg_s, divergence):
    """Result dict of the metric path; ``cell_area_m2`` is then a per-row (rows, 1) array."""
    return {
        'water_kg_m2': water,
        'evaporation_kg_m2_s': evaporation,
        'background_rain_kg_m2_s': background_rain,
        'terrain_rain_kg_m2_s': terrain_rain,
        'precipitation_kg_m2_s': precipitation,
        'cell_area_m2': area,
        'boundary_in_kg_s': boundary_in_kg_s,
        'boundary_out_kg_s': boundary_out_kg_s,
        'evaporation_kg_s': float(np.sum(evaporation * area)),
        'background_rain_kg_s': float(np.sum(background_rain * area)),
        'terrain_rain_kg_s': float(np.sum(terrain_rain * area)),
        'precipitation_kg_s': float(np.sum(precipitation * area)),
        'residual_kg_s': float(np.sum(precipitation * area) + np.sum(boundary_out_kg_s)
                               - np.sum(evaporation * area) - np.sum(boundary_in_kg_s)),
        'column_divergence_s_inv': divergence,
    }
