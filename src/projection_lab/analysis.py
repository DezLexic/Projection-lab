"""Sphere integration, point-measure summation, and explicit error comparisons.

Keep geometric solid-angle weights separate from momentum density samples.
The routines neither normalize data nor clip signed invariant results.
"""

from __future__ import annotations

from numbers import Integral

import numpy as np
from numpy.typing import NDArray


def _samples(values: NDArray[np.float64], name: str) -> NDArray[np.float64]:
    result = np.asarray(values, dtype=np.float64)
    if result.ndim != 1 or result.size == 0 or not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must be a nonempty finite array of shape (N,).")
    return result


def _directions(directions: NDArray[np.float64]) -> NDArray[np.float64]:
    result = np.asarray(directions, dtype=np.float64)
    if result.ndim != 2 or result.shape[1] != 3 or result.shape[0] == 0:
        raise ValueError("directions must have nonempty shape (N, 3).")
    if not np.all(np.isfinite(result)):
        raise ValueError("directions must be finite.")
    if not np.allclose(np.linalg.norm(result, axis=1), 1.0, atol=1e-12, rtol=0.0):
        raise ValueError("directions must be unit vectors within absolute tolerance 1e-12.")
    return result


def _point_measure(
    directions: NDArray[np.float64], contributions: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    directions = _directions(directions)
    contributions = _samples(contributions, "contributions")
    if len(directions) != len(contributions):
        raise ValueError("directions and contributions must have matching lengths.")
    if np.any(contributions < 0.0):
        raise ValueError("contributions must be nonnegative.")
    return directions, contributions


def _finite_scalar(value: float, name: str) -> float:
    result = np.asarray(value, dtype=np.float64)
    if result.ndim != 0 or not np.isfinite(result):
        raise ValueError(f"{name} must be a finite scalar.")
    return float(result)


def integrate_scalar(
    values: NDArray[np.float64], weights: NDArray[np.float64]
) -> float:
    """Sum finite (N,) samples times matching nonnegative quadrature weights.

    Scalar values may have either sign. Weights are not normalized here, so this
    primitive also supports a partial solid-angle domain. Full-sphere density
    integration with unit-vector checks uses directional_moments instead.
    """
    values = _samples(values, "values")
    weights = _samples(weights, "weights")
    if values.shape != weights.shape:
        raise ValueError("values and weights must have matching shapes.")
    if np.any(weights < 0.0):
        raise ValueError("weights must be nonnegative.")
    return float(np.dot(values, weights))


def directional_moments(
    directions: NDArray[np.float64],
    rho: NDArray[np.float64],
    weights: NDArray[np.float64],
) -> tuple[float, NDArray[np.float64]]:
    """Return A = integral rho and B = integral rho*n_hat with c = 1.

    Inputs have shapes (N, 3), (N,), (N,). Densities and solid-angle weights
    must be nonnegative; weights must sum to 4*pi within absolute tolerance
    1e-12. Discrete beams use sum_null_momenta without solid-angle weights.
    """
    directions = _directions(directions)
    rho = _samples(rho, "rho")
    weights = _samples(weights, "weights")
    if len(directions) != len(rho) or rho.shape != weights.shape:
        raise ValueError("directions, rho, and weights must have matching lengths.")
    if np.any(rho < 0.0) or np.any(weights < 0.0):
        raise ValueError("rho and weights must be nonnegative.")
    if not np.isclose(np.sum(weights), 4.0 * np.pi, atol=1e-12, rtol=0.0):
        raise ValueError("Full-sphere solid-angle weights must sum to 4*pi within 1e-12.")
    return sum_null_momenta(directions, rho * weights)


def sum_null_momenta(
    directions: NDArray[np.float64], contributions: NDArray[np.float64]
) -> tuple[float, NDArray[np.float64]]:
    """Sum integrated null contributions p_i*(1, n_i) into (A, B).

    Contributions have momentum units: a density must first be multiplied by
    its solid-angle quadrature weights. Directions are checked, not normalized.
    """
    directions, contributions = _point_measure(directions, contributions)
    return float(np.sum(contributions)), np.sum(contributions[:, None] * directions, axis=0)


def pairwise_invariant(
    directions: NDArray[np.float64],
    contributions: NDArray[np.float64],
    *,
    block_size: int = 256,
) -> float:
    """Compute sum_ij p_i*p_j*(1 - n_i dot n_j) in bounded square blocks.

    This independent O(N^2) check uses at most block_size by block_size pair
    arrays, rather than a full N by N matrix. Off-diagonal blocks are doubled
    by symmetry. The signed floating-point result is retained without clipping.
    """
    directions, contributions = _point_measure(directions, contributions)
    if isinstance(block_size, (bool, np.bool_)) or not isinstance(block_size, Integral):
        raise ValueError("block_size must be a positive integer.")
    if block_size <= 0:
        raise ValueError("block_size must be a positive integer.")
    block_size = int(block_size)
    total = 0.0
    for start in range(0, len(directions), block_size):
        stop = start + block_size
        left_directions = directions[start:stop]
        left_p = contributions[start:stop]
        for other_start in range(start, len(directions), block_size):
            other_stop = other_start + block_size
            right_directions = directions[other_start:other_stop]
            right_p = contributions[other_start:other_stop]
            kernel = 1.0 - left_directions @ right_directions.T
            block_total = float(np.sum(kernel * left_p[:, None] * right_p[None, :]))
            total += block_total if start == other_start else 2.0 * block_total
    return total


def compare_values(actual: float, expected: float, *, atol: float, rtol: float) -> dict:
    """Report scalar errors and abs(error) <= atol + rtol*abs(expected).

    Relative error is None when expected is zero; the absolute tolerance then
    decides agreement. Nonfinite inputs and negative tolerances are rejected.
    """
    actual = _finite_scalar(actual, "actual")
    expected = _finite_scalar(expected, "expected")
    atol = _finite_scalar(atol, "atol")
    rtol = _finite_scalar(rtol, "rtol")
    if atol < 0.0 or rtol < 0.0:
        raise ValueError("atol and rtol must be nonnegative.")
    absolute_error = abs(actual - expected)
    return {
        "actual": actual,
        "expected": expected,
        "absolute_error": absolute_error,
        "relative_error": None if expected == 0.0 else absolute_error / abs(expected),
        "passed": bool(absolute_error <= atol + rtol * abs(expected)),
    }


def check_invariant(
    before: NDArray[np.float64], after: NDArray[np.float64], *, atol: float, rtol: float
) -> dict:
    """Plan: compare Minkowski norms of two (4,) vectors under a proposed transform.

    TODO: report both signed norms, residuals, and the chosen tolerances.
    """
    raise NotImplementedError("Invariant checks are not implemented.")


def result_summary(*, experiment: str, parameters: dict, measurements: dict) -> dict:
    """Plan: assemble a JSON-serializable record from actual run data.

    TODO: follow results/README.md for provenance, conventions, errors, and
    outcome labels. This helper will not invent measurements or write files.
    """
    raise NotImplementedError("Result summaries are not implemented.")
