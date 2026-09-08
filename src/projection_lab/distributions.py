"""Nonnegative directional densities and integrated point-beam contributions.

Density-valued functions return rho samples, not rho times quadrature weights.
The explicit point-beam interface instead returns integrated momentum weights.
Keep these two representations distinct in later integrations.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def _directions(directions: NDArray[np.float64]) -> NDArray[np.float64]:
    result = np.asarray(directions, dtype=np.float64)
    if result.ndim != 2 or result.shape[1] != 3 or result.shape[0] == 0:
        raise ValueError("directions must have nonempty shape (N, 3).")
    if not np.all(np.isfinite(result)):
        raise ValueError("directions must be finite.")
    if not np.allclose(np.linalg.norm(result, axis=1), 1.0, atol=1e-12, rtol=0.0):
        raise ValueError("directions must be unit vectors within absolute tolerance 1e-12.")
    return result


def _axis(axis: NDArray[np.float64]) -> NDArray[np.float64]:
    result = np.asarray(axis, dtype=np.float64)
    if result.shape != (3,) or not np.all(np.isfinite(result)):
        raise ValueError("axis must be a finite vector of shape (3,).")
    if not np.isclose(np.linalg.norm(result), 1.0, atol=1e-12, rtol=0.0):
        raise ValueError("axis must be a unit vector within absolute tolerance 1e-12.")
    return result


def _nonnegative_scalar(value: float, name: str) -> float:
    result = np.asarray(value, dtype=np.float64)
    if result.ndim != 0 or not np.isfinite(result) or result < 0.0:
        raise ValueError(f"{name} must be a finite nonnegative scalar.")
    return float(result)


def isotropic(directions: NDArray[np.float64], total: float) -> NDArray[np.float64]:
    """Return constant density total/(4*pi), whose continuum integral is total."""
    directions = _directions(directions)
    total = _nonnegative_scalar(total, "total")
    return np.full(len(directions), total / (4.0 * np.pi), dtype=np.float64)


def dipole_biased(
    directions: NDArray[np.float64],
    total: float,
    axis: NDArray[np.float64],
    bias: float,
) -> NDArray[np.float64]:
    """Return total/(4*pi) * (1 + bias * n dot axis) for |bias| <= 1.

    The continuum integral is total; its sampled quadrature need not equal total
    exactly. Inputs and output are checked without renormalizing or clipping.
    At |bias| = 1, floating-point input directions may yield a tiny negative
    density; this is rejected explicitly rather than silently altered.
    """
    directions = _directions(directions)
    axis = _axis(axis)
    total = _nonnegative_scalar(total, "total")
    bias_value = np.asarray(bias, dtype=np.float64)
    if bias_value.ndim != 0 or not np.isfinite(bias_value) or abs(bias_value) > 1.0:
        raise ValueError("bias must be a finite scalar in [-1, 1].")
    rho = total / (4.0 * np.pi) * (1.0 + float(bias_value) * (directions @ axis))
    if not np.all(np.isfinite(rho)) or np.any(rho < 0.0):
        raise ValueError("Computed density must be finite and nonnegative; no clipping is applied.")
    return rho


def opposing_directions(
    axis: NDArray[np.float64], p_plus: float, p_minus: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return two unit directions (2, 3) and integrated momentum weights (2,).

    Inputs are a unit (3,) axis and nonnegative beam momenta. This is a discrete
    point measure, not a sampled density: do not multiply by quadrature weights.
    Both contributions are retained even when one is zero or they balance.
    """
    axis = _axis(axis)
    p_plus = _nonnegative_scalar(p_plus, "p_plus")
    p_minus = _nonnegative_scalar(p_minus, "p_minus")
    return np.stack((axis, -axis)), np.array((p_plus, p_minus), dtype=np.float64)


def angular_perturbation(
    baseline: NDArray[np.float64], profile: NDArray[np.float64], strength: float
) -> NDArray[np.float64]:
    """Plan: perturb (N,) density samples with a configurable (N,) angular profile.

    TODO: specify additive normalization and units when Experiment 03 is scoped;
    reject negative densities. Preserving A or B requires explicit constraints
    on the profile and matching quadrature; it must not be assumed automatically.
    """
    raise NotImplementedError("Angular perturbations are not implemented.")
