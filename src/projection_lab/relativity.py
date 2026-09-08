"""Planned special-relativity helpers and analytic comparisons.

Use plain arrays Q = (E/c, px, py, pz), metric (+---), and momentum units in
every component. Boosts are active: rest boosted by +v has momentum +gamma*m*v.
These are interfaces only; no transformation or invariant is computed yet.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


def four_vector(a: float, b: NDArray[np.float64]) -> NDArray[np.float64]:
    """Plan: represent scalar A = E/c and spatial B of shape (3,) as a (4,) array."""
    raise NotImplementedError("Four-vector construction is not implemented.")


def minkowski_norm_squared(q: NDArray[np.float64]) -> float:
    """Plan: return Q0^2 - |Q_spatial|^2 for one (4,) four-vector.

    TODO: preserve the signed value; do not hide errors by clipping it to zero.
    """
    raise NotImplementedError("Minkowski norms are not implemented.")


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
    """Plan: analytic benchmark (mc)^2 = 4*p_plus*p_minus for opposite null beams.

    Inputs are nonnegative integrated momentum magnitudes, not rho samples.
    """
    raise NotImplementedError("The opposing-beam benchmark is not implemented.")


def boosted_rest_four_vector(
    mass: float, velocity: NDArray[np.float64], c: float
) -> NDArray[np.float64]:
    """Plan: independent benchmark Q' = (gamma*m*c, gamma*m*v).

    TODO: document units, require c > 0 and |v| < c, and keep this analytic
    comparison independent of the distribution-transformation implementation.
    """
    raise NotImplementedError("The boosted-rest benchmark is not implemented.")
