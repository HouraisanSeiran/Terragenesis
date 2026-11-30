"""Explicit critical-slope experiments, retaining the historical talus default."""
import numpy as np

from .world_terrain import talus_relax


def relax_surface(height, exits, texture_weight, spacing_m, *, talus_slope=0.1, talus_steps=8,
                  channel_sink_mask=None, transport_report=None):
    """Apply the existing eight-pass exchange with max drop = slope * spacing.

    ``talus_slope`` is tan(theta), dimensionless; zero steps disables transport.
    This edits height in place, matching the original candidate's arithmetic.
    """
    if not np.isfinite(talus_slope) or talus_slope < 0:
        raise ValueError("talus_slope must be finite and nonnegative")
    if not isinstance(talus_steps, (int, np.integer)) or talus_steps < 0:
        raise ValueError("talus_steps must be a nonnegative integer")
    if channel_sink_mask is not None:
        return _relax_channel_sinks(height, exits, texture_weight, spacing_m,
                                    talus_slope, talus_steps, channel_sink_mask, transport_report)
    for _ in range(talus_steps):
        relaxed = talus_relax(height, exits | (texture_weight == 0), spacing_m * talus_slope, .88)
        height += texture_weight * (relaxed - height)
        del relaxed
    return height


def _relax_channel_sinks(height, exits, weight, spacing_m, slope, steps, channel_mask, report):
    """Fixed-height channels accept hillslope material and export it externally.

    Channels never donate. Ordinary pairs retain the historical simultaneous
    four-neighbour exchange and texture weighting. Export records actual donor
    loss, after weighting; unequal ordinary weights are accounted separately.
    """
    channel = np.asarray(channel_mask, dtype=bool)
    if channel.shape != height.shape:
        raise ValueError("channel sink mask must match height")
    active = ~(exits | (weight == 0))
    channel = channel & active
    channel_before = height[channel].copy()
    exported = 0.
    initial_sum = float(np.sum(height, dtype=np.float64))
    for _ in range(steps):
        delta = np.zeros_like(height, dtype=np.float64)
        for axis in (0, 1):
            a = (slice(None, -1), slice(None)) if axis == 0 else (slice(None), slice(None, -1))
            b = (slice(1, None), slice(None)) if axis == 0 else (slice(None), slice(1, None))
            diff = height[a] - height[b]
            allowed = active[a] & active[b] & ~np.where(diff > 0, channel[a], channel[b])
            exchange = np.where(allowed, np.sign(diff) * np.maximum(np.abs(diff)-spacing_m*slope, 0.), 0.) * (.88*.25)
            exported += float(np.sum(np.where((exchange > 0) & channel[b], exchange*weight[a], 0.), dtype=np.float64))
            exported += float(np.sum(np.where((exchange < 0) & channel[a], -exchange*weight[b], 0.), dtype=np.float64))
            delta[a] -= np.where(channel[a], 0., exchange)
            delta[b] += np.where(channel[b], 0., exchange)
        height += weight * delta
    if report is not None:
        final_sum = float(np.sum(height, dtype=np.float64))
        report.update(channel_cells=int(channel.sum()), passes=steps,
                      channel_elevation_bitwise=height[channel].tobytes() == channel_before.tobytes(),
                      channel_max_change_m=float(np.max(np.abs(height[channel]-channel_before), initial=0.)),
                      exported_volume_m3=exported*spacing_m**2,
                      net_terrain_volume_m3=(final_sum-initial_sum)*spacing_m**2,
                      weighted_exchange_balance_m3=(final_sum-initial_sum+exported)*spacing_m**2,
                      channel_rule="fixed elevation; accept and export; never donate")
    return height
