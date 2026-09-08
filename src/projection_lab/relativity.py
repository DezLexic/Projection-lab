"""Four-vector arithmetic, calibration benchmarks, and planned boost helpers.

Use plain arrays Q = (E/c, px, py, pz), metric (+---), and momentum units in
every component. Boosts are active: rest boosted by +v has momentum +gamma*m*v.
In Experiment 01 c = 1, so the invariant is M^2. Boosts remain unimplemented.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def _scalar(value: float, name: str, *, nonnegative: bool = False) -> float:
    result = np.asarray(value, dtype=np.float64)
    if result.ndim != 0 or not np.isfinite(result):
        raise ValueError(f"{name} must be a finite scalar.")
    if nonnegative and result < 0.0:
        raise ValueError(f"{name} must be nonnegative.")
    return float(result)


def four_vector(a: float, b: NDArray[np.float64]) -> NDArray[np.float64]:
    """Represent finite scalar A = E/c and spatial B of shape (3,) as (4,)."""
    a = _scalar(a, "a")
    b = np.asarray(b, dtype=np.float64)
    if b.shape != (3,) or not np.all(np.isfinite(b)):
        raise ValueError("b must be a finite vector of shape (3,).")
    return np.concatenate(([a], b))


def minkowski_norm_squared(q: NDArray[np.float64]) -> float:
    """Return signed Q0^2 - |Q_spatial|^2 for one finite (4,) four-vector.

    No clipping is applied, including small negative roundoff near null states.
    """
    q = np.asarray(q, dtype=np.float64)
    if q.shape != (4,) or not np.all(np.isfinite(q)):
        raise ValueError("q must be a finite vector of shape (4,).")
    return float(q[0] * q[0] - np.dot(q[1:], q[1:]))


def lorentz_boost(
    q: NDArray[np.float64], beta: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Plan: actively boost a (4,) vector by dimensionless (3,) beta = v/c.

    TODO: enforce |beta| < 1 and handle beta = 0. In Experiment 02 this must be
    applied to individual directional contributions, not only their total.
    The density's angular measure transformation remains separate work.
    """
    raise NotImplementedError("Lorentz boosts are not implemented.")


def opposing_beam_invariant(p_plus: float, p_minus: float) -> float:
    """Return analytic (mc)^2 = 4*p_plus*p_minus for opposite null beams.

    Inputs are nonnegative integrated momentum magnitudes, not rho samples.
    """
    p_plus = _scalar(p_plus, "p_plus", nonnegative=True)
    p_minus = _scalar(p_minus, "p_minus", nonnegative=True)
    return 4.0 * p_plus * p_minus


def boosted_rest_four_vector(
    mass: float, velocity: NDArray[np.float64], c: float
) -> NDArray[np.float64]:
    """Plan: independent benchmark Q' = (gamma*m*c, gamma*m*v).

    TODO: document units, require c > 0 and |v| < c, and keep this analytic
    comparison independent of the distribution-transformation implementation.
    """
    raise NotImplementedError("The boosted-rest benchmark is not implemented.")
