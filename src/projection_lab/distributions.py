"""Planned nonnegative directional distributions; no numerical implementation.

Density-valued functions return rho samples, not rho times quadrature weights.
The explicit point-beam interface instead returns integrated momentum weights.
Keep these two representations distinct in later integrations.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


def isotropic(directions: NDArray[np.float64], total: float) -> NDArray[np.float64]:
    """Plan: constant rho on (N, 3) directions, with sphere integral A = total.

    TODO: define nonnegative normalization and return (N,) density samples.
    """
    raise NotImplementedError("Isotropic distributions are not implemented.")


def dipole_biased(
    directions: NDArray[np.float64],
    total: float,
    axis: NDArray[np.float64],
    bias: float,
) -> NDArray[np.float64]:
    """Plan: (N,) dipole-biased rho with integral total and a unit (3,) axis.

    TODO: document the bias parameterization and enforce nonnegativity without
    silently clipping values or concealing changes in normalization.
    """
    raise NotImplementedError("Dipole-biased distributions are not implemented.")


def opposing_directions(
    axis: NDArray[np.float64], p_plus: float, p_minus: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Plan: two unit directions (2, 3) and integrated momentum weights (2,).

    Inputs are a unit (3,) axis and nonnegative beam momenta. This is a discrete
    point measure, not a sampled density: do not multiply by quadrature weights.
    TODO: retain both contributions even when their net vector vanishes.
    """
    raise NotImplementedError("Opposing point beams are not implemented.")


def angular_perturbation(
    baseline: NDArray[np.float64], profile: NDArray[np.float64], strength: float
) -> NDArray[np.float64]:
    """Plan: perturb (N,) density samples with a configurable (N,) angular profile.

    TODO: specify additive normalization and units when Experiment 03 is scoped;
    reject negative densities. Preserving A or B requires explicit constraints
    on the profile and matching quadrature; it must not be assumed automatically.
    """
    raise NotImplementedError("Angular perturbations are not implemented.")
