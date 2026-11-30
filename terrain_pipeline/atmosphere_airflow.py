"""Reusable absolute-height air geometry and an explicitly selected dry flow solve.

Coordinates are east X, south Z, and upward (axis 2). True cut-cell volumes
carry material; nominal layer midplanes carry algebraic pressure coefficients.
Input winds are transport winds, without a second 2D thermal-pressure proxy.
"""

from time import perf_counter
from types import MappingProxyType

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg


VERSION = "nominal-pressure-dry-airflow-1"
MAX_CELLS = 2_000_000
MAX_FACES = 6_500_000  # Internal and open boundary faces together.
CG_RTOL = 1e-13
MAX_CG_ITERATIONS = 3000


def _positive(value, name, *, zero=False):
    if np.ndim(value) != 0 or not np.isfinite(value) or (value < 0 if zero else value <= 0):
        raise ValueError(f"{name} must be finite and {'nonnegative' if zero else 'positive'}")
    return float(value)


def _budget(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def _maximum(values):
    return float(np.max(np.abs(values), initial=0.))


class AirDomain:
    """Construct bounded geometry once; solve independent monthly dry forcings.

    Lateral masks are bool vectors: west/east indexed by Z, north/south by X.
    Omitted mask entries are open. Closed faces are omitted and carry no flow.
    The top strictly covers the bed, so all retained cells form one connected
    component. If no pressure boundary remains, pin one pressure coefficient;
    this removes the nullspace without adding any mass boundary.
    """

    def __init__(self, bed_m, *, spacing_m, layer_edges_m, open_masks=None,
                 top_open=True, max_cells=MAX_CELLS, max_faces=MAX_FACES):
        started = perf_counter()
        bed = np.array(bed_m, dtype=np.float64, copy=True)
        edges = np.array(layer_edges_m, dtype=np.float64, copy=True)
        if bed.ndim != 2 or min(bed.shape) < 1 or not np.isfinite(bed).all():
            raise ValueError("finite nonempty bed[z,x] required")
        if (edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all()
                or edges[0] != 0. or np.any(np.diff(edges) <= 0.)):
            raise ValueError("layer_edges_m must strictly increase from zero")
        height = np.maximum(bed, 0.)
        if edges[-1] <= height.max():
            raise ValueError("top must strictly cover highest bed")
        dx = _positive(spacing_m, "spacing_m")
        if not isinstance(top_open, (bool, np.bool_)):
            raise ValueError("top_open must be boolean")
        cell_budget = _budget(max_cells, "max_cells")
        face_budget = _budget(max_faces, "max_faces")
        rows, columns = bed.shape
        layers = len(edges) - 1
        int_limit = np.iinfo(np.int32).max
        if layers > int_limit or max(rows, columns) > int_limit:
            raise ValueError("grid indices exceed int32 range")
        if open_masks is not None and (not hasattr(open_masks, "keys")
                or set(open_masks) - {"west", "east", "north", "south"}):
            raise ValueError("open_masks keys must be west/east/north/south")
        masks = {}
        for side, length in (("west", rows), ("east", rows), ("north", columns), ("south", columns)):
            supplied = None if open_masks is None else open_masks.get(side)
            mask = np.ones(length, dtype=bool) if supplied is None else np.asarray(supplied)
            if mask.dtype != np.bool_ or mask.shape != (length,):
                raise ValueError(f"{side} mask must be a bool vector of length {length}")
            masks[side] = mask.copy()

        # Count using 2D temporaries before allocating any layered ids or graph.
        cells = internal = boundaries = 0
        previous_active = None
        for low, high in zip(edges[:-1], edges[1:]):
            active = height < high
            cells += int(np.count_nonzero(active))
            internal += int(np.count_nonzero(active[:, :-1] & active[:, 1:]))
            internal += int(np.count_nonzero(active[:-1] & active[1:]))
            if previous_active is not None:
                internal += int(np.count_nonzero(previous_active & active))
            for side, edge_active in (("west", active[:, 0]), ("east", active[:, -1]),
                                      ("north", active[0]), ("south", active[-1])):
                boundaries += int(np.count_nonzero(edge_active & masks[side]))
            previous_active = active
            if cells > cell_budget or internal + boundaries > face_budget:
                raise ValueError("air geometry exceeds max_cells/max_faces budget before graph allocation")
        if top_open:
            boundaries += rows * columns
        if cells > min(cell_budget, int_limit) or internal + boundaries > min(face_budget, int_limit):
            raise ValueError("air geometry exceeds max_cells/max_faces or int32 budget before graph allocation")
        # The dense lookup has at most layers*rows*columns entries even if bed
        # removes cells. Bound it too rather than hiding a huge sparse-bed grid.
        if layers * rows * columns > cell_budget:
            raise ValueError("layered cell lookup exceeds max_cells budget before graph allocation")

        lower = np.maximum(edges[:-1, None, None], height[None])
        upper = np.broadcast_to(edges[1:, None, None], lower.shape)
        thickness = np.maximum(upper - lower, 0.)
        active = thickness > 0.
        ids = np.full(active.shape, -1, dtype=np.int32)
        ids[active] = np.arange(cells, dtype=np.int32)
        kzx = np.argwhere(active).astype(np.int32)
        center = .5 * (lower + upper)
        pressure_height = (.5 * (edges[:-1] + edges[1:]))[kzx[:, 0]]
        geometry = dict(bed_m=bed, layer_edges_m=edges, cell_kzx=kzx,
            cell_height_m=center[active], cell_thickness_m=thickness[active],
            cell_volume_m3=dx * dx * thickness[active], pressure_point_height_m=pressure_height)
        face_parts = {key: [] for key in ("left", "right", "axis", "area_m2", "distance_m", "height_m")}
        boundary_parts = {key: [] for key in ("cell", "axis", "side", "area_m2", "distance_m", "height_m",
                                             "pressure_point_height_m")}

        def append(parts, values):
            count = len(values[0])
            for key, value in zip(parts, values):
                dtype = np.int32 if key in ("left", "right", "cell") else np.int8 if key in ("axis", "side") else np.float64
                parts[key].append(np.broadcast_to(np.asarray(value, dtype=dtype), (count,)).copy())

        for axis, lo, hi in ((0, (slice(None), slice(None), slice(None, -1)),
                                (slice(None), slice(None), slice(1, None))),
                             (1, (slice(None), slice(None, -1), slice(None)),
                                (slice(None), slice(1, None), slice(None)))):
            bottom = np.maximum(lower[lo], lower[hi])
            top = np.minimum(upper[lo], upper[hi])
            opening = np.maximum(top - bottom, 0.)
            valid = opening > 0.
            append(face_parts, (ids[lo][valid], ids[hi][valid], axis, dx * opening[valid], dx,
                                (.5 * (bottom + top))[valid]))
        valid = active[:-1] & active[1:]
        left, right = ids[:-1][valid], ids[1:][valid]
        append(face_parts, (left, right, 2, dx * dx, pressure_height[right] - pressure_height[left],
                            np.broadcast_to(edges[1:-1, None, None], valid.shape)[valid]))
        for side, axis, selector, name in (
                (0, 0, (slice(None), slice(None), 0), "west"),
                (1, 0, (slice(None), slice(None), -1), "east"),
                (2, 1, (slice(None), 0, slice(None)), "north"),
                (3, 1, (slice(None), -1, slice(None)), "south")):
            valid = active[selector] & masks[name][None]
            cell = ids[selector][valid]
            append(boundary_parts, (cell, axis, side, dx * thickness[selector][valid], dx / 2.,
                                    center[selector][valid], pressure_height[cell]))
        if top_open:
            cell = ids[-1].ravel()
            append(boundary_parts, (cell, 2, 4, dx * dx, edges[-1] - pressure_height[cell],
                                    edges[-1], edges[-1]))
        for prefix, parts in (("face_", face_parts), ("boundary_", boundary_parts)):
            for key, values in parts.items():
                dtype = np.int32 if key in ("left", "right", "cell") else np.int8 if key in ("axis", "side") else np.float64
                geometry[prefix + key] = np.concatenate(values) if values else np.empty(0, dtype=dtype)
        assert len(geometry["face_left"]) == internal
        assert len(geometry["boundary_cell"]) == boundaries
        for value in geometry.values():
            value.setflags(write=False)
        self.geometry = MappingProxyType(geometry)
        self.spacing_m = dx
        self.shape_kzx = (layers, rows, columns)
        self.open_masks = MappingProxyType(masks)
        for mask in masks.values():
            mask.setflags(write=False)
        self.top_open = bool(top_open)
        self.max_cells = cell_budget
        self.max_faces = face_budget
        self.geometry_seconds = perf_counter() - started

    def solve(self, wind_x_m_s, wind_z_m_s, reference_temperature_c, surface_temperature_c, *,
              damping_s_inv=8e-5, lapse_rate_c_per_m=.0065, thermal_decay_depth_m=2200.,
              thermal_forcing=True, neutral=False):
        """Return geometry, conservative volume transport, and dry mechanical ledgers.

        Geometry arrays are shared read-only across solves. Supplied forcing
        arrays are copied. Each solve owns its solution arrays and metadata.
        """
        started = perf_counter()
        r = _positive(damping_s_inv, "damping_s_inv")
        lapse = _positive(lapse_rate_c_per_m, "lapse_rate_c_per_m", zero=True)
        depth = _positive(thermal_decay_depth_m, "thermal_decay_depth_m")
        if not isinstance(thermal_forcing, (bool, np.bool_)) or not isinstance(neutral, (bool, np.bool_)):
            raise ValueError("thermal_forcing and neutral must be boolean")
        graph = self.geometry
        shape = graph["bed_m"].shape
        fields = []
        for name, value in (("wind_x_m_s", wind_x_m_s), ("wind_z_m_s", wind_z_m_s),
                            ("reference_temperature_c", reference_temperature_c), ("surface_temperature_c", surface_temperature_c)):
            try:
                field = np.broadcast_to(np.asarray(value, dtype=np.float64), shape).copy()
            except ValueError as error:
                raise ValueError(f"{name} must broadcast to bed shape") from error
            if not np.isfinite(field).all():
                raise ValueError(f"{name} must be finite")
            fields.append(field)
        ux, uz, reference, surface = fields
        if np.min(reference + 273.15 - lapse * graph["layer_edges_m"][-1]) <= 0.:
            raise ValueError("reference profile must stay above absolute zero")
        if np.min(surface + 273.15) <= 0.:
            raise ValueError("surface temperature must stay above absolute zero")
        kzx = graph["cell_kzx"]
        left, right, bc = graph["face_left"], graph["face_right"], graph["boundary_cell"]
        axis, baxis = graph["face_axis"], graph["boundary_axis"]
        vertical, top = axis == 2, baxis == 2
        n = len(kzx)
        stable_gradient = max(9.81 / 1005. - lapse, 0.)
        height = np.maximum(graph["bed_m"], 0.)
        anomaly = surface - (reference - lapse * height)

        def profile(cell, elevation):
            z, x = kzx[cell, 1], kzx[cell, 2]
            tk = reference[z, x] + 273.15 - lapse * elevation
            n2 = np.zeros_like(elevation) if neutral else 9.81 / tk * stable_gradient
            mobility = 1. / (r + n2 / r)
            buoyancy = (9.81 * anomaly[z, x] / tk * np.exp(-(elevation - height[z, x]) / depth)
                        if thermal_forcing else np.zeros_like(elevation))
            return mobility, buoyancy

        mobility = np.full(len(left), 1. / r)
        bmobility = np.full(len(bc), 1. / r)
        buoyancy = np.zeros(len(left))
        bbuoyancy = np.zeros(len(bc))
        mobility[vertical], buoyancy[vertical] = profile(left[vertical], graph["face_height_m"][vertical])
        bmobility[top], bbuoyancy[top] = profile(bc[top], graph["boundary_height_m"][top])
        area, barea = graph["face_area_m2"], graph["boundary_area_m2"]
        distance, bdistance = graph["face_distance_m"], graph["boundary_distance_m"]
        c, cb = area * mobility / distance, barea * bmobility / bdistance
        qbg, qbbg = np.zeros(len(left)), np.zeros(len(bc))
        for dim, wind in ((0, ux), (1, uz)):
            on_face, on_boundary = axis == dim, baxis == dim
            z, x = kzx[:, 1], kzx[:, 2]
            cell_wind = wind[z, x]
            qbg[on_face] = .5 * (cell_wind[left[on_face]] + cell_wind[right[on_face]]) * area[on_face]
            sign = np.where(graph["boundary_side"][on_boundary] % 2 == 0, -1., 1.)
            qbbg[on_boundary] = sign * cell_wind[bc[on_boundary]] * barea[on_boundary]
        qt, qbt = area * mobility * buoyancy, barea * bmobility * bbuoyancy
        free, freeb = qbg + qt, qbbg + qbt

        def divergence(q, qb):
            return (np.bincount(left, q, minlength=n) - np.bincount(right, q, minlength=n)
                    + np.bincount(bc, qb, minlength=n))

        rhs = -divergence(free, freeb)
        diag = (np.bincount(left, c, minlength=n) + np.bincount(right, c, minlength=n)
                + np.bincount(bc, cb, minlength=n))
        matrix_c = c
        gauge = not len(bc)
        if gauge:
            # All columns meet in the full top layer: exactly one component.
            # Eliminate row/column 0 symmetrically (pi[0]=0); leave original
            # conductances for physical fluxes. No fictitious leakage edge.
            matrix_c = np.where((left == 0) | (right == 0), 0., c)
            diag[0] = 1.
            rhs[0] = 0.
        ids = np.arange(n, dtype=np.int32)
        matrix = coo_matrix((np.concatenate((diag, -matrix_c, -matrix_c)),
            (np.concatenate((ids, left, right)), np.concatenate((ids, right, left)))), shape=(n, n)).tocsr()
        matrix.eliminate_zeros()
        iterations = 0

        def iteration(_):
            nonlocal iterations
            iterations += 1

        pressure_started = perf_counter()
        if np.any(rhs):
            preconditioner = LinearOperator((n, n), matvec=lambda value: value / diag, dtype=np.float64)
            pressure, info = cg(matrix, rhs, M=preconditioner, rtol=CG_RTOL, atol=0.,
                                maxiter=MAX_CG_ITERATIONS, callback=iteration)
            if info != 0 or not np.isfinite(pressure).all():
                raise RuntimeError(f"bounded air pressure CG failed: info={info}, iterations={iterations}")
        else:
            pressure = np.zeros(n)
        pressure_seconds = perf_counter() - pressure_started
        q = free + c * (pressure[left] - pressure[right])
        qb = freeb + cb * pressure[bc]
        net = divergence(q, qb)
        gross = (np.bincount(left, np.abs(q), minlength=n) + np.bincount(right, np.abs(q), minlength=n)
                 + np.bincount(bc, np.abs(qb), minlength=n))
        volume = graph["cell_volume_m3"]
        velocities = []
        for dim in range(3):
            fi, bi = axis == dim, baxis == dim
            sign = np.where(graph["boundary_side"][bi] % 2 == 0, -1., 1.) if dim != 2 else np.ones(np.count_nonzero(bi))
            numerator = (np.bincount(left[fi], q[fi], minlength=n) + np.bincount(right[fi], q[fi], minlength=n)
                         + np.bincount(bc[bi], sign * qb[bi], minlength=n))
            denominator = (np.bincount(left[fi], area[fi], minlength=n) + np.bincount(right[fi], area[fi], minlength=n)
                           + np.bincount(bc[bi], barea[bi], minlength=n))
            velocities.append(np.divide(numerator, denominator, out=np.zeros(n), where=denominator > 0.))
        speed = np.sqrt(sum(v * v for v in velocities))
        effective_dissipation = float(np.sum(q * q / c) + np.sum(qb * qb / cb))
        background_work = float(np.sum(q * qbg / c) + np.sum(qb * qbbg / cb))
        thermal_work = float(np.sum(q * buoyancy * distance) + np.sum(qb * bbuoyancy * bdistance))
        drag = float(r * (np.sum(distance / area * q * q) + np.sum(bdistance / barea * qb * qb)))
        delta = pressure[right] - pressure[left]
        pressure_loss = float(np.sum(c * delta * delta) + np.sum(cb * pressure[bc] ** 2))
        forcing_work = float(np.dot(free, delta) - np.dot(freeb, pressure[bc]))
        mechanical_residual = background_work + thermal_work - effective_dissipation
        pressure_below = np.maximum(height[kzx[:, 1], kzx[:, 2]] - graph["pressure_point_height_m"], 0.)
        result = dict(graph)
        result.update(wind_x_m_s=ux, wind_z_m_s=uz, reference_temperature_c=reference,
            surface_temperature_c=surface, surface_thermal_anomaly_k=anomaly,
            face_mobility_s=mobility, boundary_mobility_s=bmobility,
            face_background_volume_m3_s=qbg, boundary_background_outward_m3_s=qbbg,
            face_equilibrium_buoyancy_m_s2=buoyancy, boundary_equilibrium_buoyancy_m_s2=bbuoyancy,
            face_thermal_forcing_volume_m3_s=qt, boundary_thermal_forcing_outward_m3_s=qbt,
            face_preprojection_volume_m3_s=free, boundary_preprojection_outward_m3_s=freeb,
            face_volume_m3_s=q, boundary_outward_m3_s=qb, pressure_potential_m2_s2=pressure,
            cell_net_volume_m3_s=net, cell_divergence_s_inv=net / volume,
            cell_velocity_x_m_s=velocities[0], cell_velocity_z_m_s=velocities[1], cell_velocity_up_m_s=velocities[2])
        result["metadata"] = dict(version=VERSION, kind="explicit-linear-damped-dry-airflow",
            coordinates="X east, Z south, axis 2 upward; all distances SI metres",
            spacing_m=self.spacing_m, shape_kzx=list(self.shape_kzx), layer_edges_m=graph["layer_edges_m"].tolist(),
            cells=n, internal_faces=len(left), boundaries=len(bc), top_open=self.top_open,
            open_masks={key: value.tolist() for key, value in self.open_masks.items()},
            geometry="true absolute-height cut cells above max(bed,0); exact shared apertures; impermeable rock",
            pressure_point_definition="nominal layer midplane; below-bed points are algebraic extensions, not air or rock pressure",
            pressure_distance_definition="horizontal dx, side dx/2; nominal midplane vertical separation and nominal-to-top distance",
            thermal_sampling="actual physical face height; material stocks and temperature use true cell centroids",
            pressure_points_below_bed=int(np.count_nonzero(pressure_below)),
            maximum_pressure_point_below_bed_m=_maximum(pressure_below),
            maximum_pressure_point_centroid_offset_m=_maximum(graph["pressure_point_height_m"] - graph["cell_height_m"]),
            pressure="A*pi=-div(Qfree); open boundaries pi=0; closed boundaries absent; Q=Qfree-C*delta(pi)",
            pressure_gauge_cell=0 if gauge else None,
            damping_s_inv=r, buoyancy_damping_s_inv=r, lapse_rate_c_per_m=lapse,
            stable_gradient_k_m=stable_gradient, thermal_decay_depth_m=depth,
            thermal_forcing=bool(thermal_forcing), neutral=bool(neutral),
            thermal_equations="r*w=b-dz(pi); r_b*b+N2*w=r_b*b_eq; b_eq=g*deltaT_surface/TrefK(z)*exp(-(z-h)/H)",
            wind_input="height-uniform transport wind; omit old 2D thermal-pressure wind when using explicit buoyancy",
            limits=dict(max_cells=self.max_cells, max_faces=self.max_faces, max_cg_iterations=MAX_CG_ITERATIONS),
            geometry_bytes=sum(v.nbytes for v in graph.values()), geometry_seconds=self.geometry_seconds,
            matrix_nnz=int(matrix.nnz), matrix_csr_bytes=matrix.data.nbytes + matrix.indices.nbytes + matrix.indptr.nbytes,
            cg_iterations=iterations, cg_rtol=CG_RTOL, pressure_seconds=pressure_seconds,
            linear_l2_relative_residual=float(np.linalg.norm(matrix @ pressure - rhs) / max(np.linalg.norm(rhs), 1.)),
            maximum_cell_net_volume_m3_s=_maximum(net), maximum_cell_divergence_s_inv=_maximum(net / volume),
            maximum_gross_scaled_cell_net=_maximum(net / np.maximum(gross, 1.)),
            net_boundary_volume_m3_s=float(qb.sum()),
            boundary_volume_in_m3_s=float(np.maximum(-qb, 0.).sum()),
            boundary_volume_out_m3_s=float(np.maximum(qb, 0.).sum()),
            velocity_statistics=dict(maximum_horizontal_face_m_s=_maximum(q[~vertical] / area[~vertical]),
                maximum_vertical_face_m_s=_maximum(q[vertical] / area[vertical]),
                maximum_boundary_face_m_s=_maximum(qb / barea),
                volume_weighted_cell_mean_speed_m_s=float(np.dot(volume, speed) / volume.sum()),
                volume_weighted_cell_rms_speed_m_s=float(np.sqrt(np.dot(volume, speed * speed) / volume.sum())),
                volume_weighted_cell_mean_velocity_m_s=[float(np.dot(volume, v) / volume.sum()) for v in velocities],
                mass_weighting="same as volume for constant-density Boussinesq carrier; not stratified-density mass wind",
                reconstruction="area-weighted signed incident face velocities per cell axis; missing closed faces omitted; not a 10m wind observation",
                extrema="unclipped, including true thin-aperture faces"),
            thermal_work_ledger=dict(units="m5/s3 per unit constant density; multiply rho for watts",
                background_wind_external_work=background_work, thermal_external_work=thermal_work,
                drag_dissipation=drag, stable_relaxation_dissipation=effective_dissipation - drag,
                total_effective_dissipation=effective_dissipation, balance=mechanical_residual,
                relative_balance=abs(mechanical_residual) / max(abs(background_work), abs(thermal_work), effective_dissipation, 1.)),
            pressure_work_ledger=dict(forcing_pressure_work=forcing_work, positive_projection_loss=pressure_loss,
                relative_balance=abs(forcing_work - pressure_loss) / max(abs(forcing_work), pressure_loss, 1.)),
            wall_seconds=perf_counter() - started,
            limitations=["steady linear dry engineering model, not observational validation or a full GCM",
                "nominal pressure points reproduce affine gradients; curved pressure at physical cut apertures remains approximate",
                "no evolved air enthalpy, latent heat, nonlinear momentum, perturbation Coriolis, turbulence or transients",
                "prescribed thermal source is external work; dual-distance mechanical power is not a thermodynamic heat budget",
                "height-uniform transport wind, damping and decay depth are declared uncalibrated assumptions",
                "open pressure boundaries influence finite-window flow; no infinite-domain equivalence established"])
        return result
