"""Explicit finite travel-time transition behind the P3a incision front."""
import numpy as np


def compose_transition(steady, residual, support, travel, age, delta):
    """Retain the residual ahead of the front; finish transition at age-travel=delta."""
    if not np.isfinite(age) or age <= 0 or not np.isfinite(delta) or delta <= 0:
        raise ValueError("age and transition duration must be finite and positive")
    result = steady.copy()
    fraction = np.clip((age-travel[support])/delta, 0., 1.)
    weight = fraction*fraction*(3.-2.*fraction)
    floor = np.minimum(steady[support], residual[support])
    result[support] = residual[support] - weight*(residual[support]-floor)
    return result
