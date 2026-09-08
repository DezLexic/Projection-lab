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


def _sphere_density(
    rho: NDArray[np.float64], weights: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Validate a real, nonnegative density and its full-sphere quadrature."""
    if np.iscomplexobj(rho) or np.iscomplexobj(weights):
        raise ValueError("rho and weights must be real.")
    rho = _samples(rho, "rho")
    weights = _samples(weights, "weights")
    if rho.shape != weights.shape:
        raise ValueError("rho and weights must have matching shapes.")
    if np.any(rho < 0.0) or np.any(weights < 0.0):
        raise ValueError("rho and weights must be nonnegative.")
    if not np.isclose(np.sum(weights), 4.0 * np.pi, atol=1e-12, rtol=0.0):
        raise ValueError("Full-sphere solid-angle weights must sum to 4*pi within 1e-12.")
    return rho, weights


def spherical_harmonic_coefficients(
    directions: NDArray[np.float64],
    rho: NDArray[np.float64],
    weights: NDArray[np.float64],
    l_max: int = 6,
) -> dict[tuple[int, int], complex]:
    """Integrate rho*conjugate(Y_lm) for every 0 <= ell <= l_max.

    Uses SciPy's orthonormal complex harmonics with Condon–Shortley phase and
    arguments (ell, m, theta polar, phi azimuth). The returned dictionary includes
    every m from -ell to ell. Densities and quadrature weights are not normalized
    or clipped. Small forbidden-mode coefficients are retained as measured
    quadrature error. The scalar l_max must be a nonnegative integer.

    See https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html
    for the convention. The angular power is a mathematical diagnostic only.
    """
    from scipy.special import sph_harm_y

    if isinstance(l_max, (bool, np.bool_)) or not isinstance(l_max, Integral) or l_max < 0:
        raise ValueError("l_max must be a nonnegative integer.")
    if np.iscomplexobj(directions):
        raise ValueError("directions must be real.")
    directions = _directions(directions)
    rho, weights = _sphere_density(rho, weights)
    if len(directions) != len(rho):
        raise ValueError("directions, rho, and weights must have matching lengths.")
    # atan2 avoids clipping a z coordinate marginally outside [-1, 1] because of
    # the explicitly tolerated unit-length roundoff; no samples are modified.
    theta = np.arctan2(np.hypot(directions[:, 0], directions[:, 1]), directions[:, 2])
    phi = np.mod(np.arctan2(directions[:, 1], directions[:, 0]), 2.0 * np.pi)
    contributions = rho * weights
    return {
        (ell, m): complex(np.sum(contributions * np.conjugate(sph_harm_y(ell, m, theta, phi))))
        for ell in range(int(l_max) + 1)
        for m in range(-ell, ell + 1)
    }


def angular_power(coefficients: dict[tuple[int, int], complex]) -> dict[int, float]:
    """Return P_ell = sum_m |a_ell,m|^2, preserving all supplied mode power.

    Sparse coefficient dictionaries are permitted; only supplied orders are
    summed. Keys must be integer (ell, m) pairs with ell >= 0 and |m| <= ell,
    and values must be finite scalars. An empty dictionary returns {}.
    """
    powers: dict[int, float] = {}
    for key, coefficient in coefficients.items():
        if not isinstance(key, tuple) or len(key) != 2:
            raise ValueError("Coefficient keys must be (ell, m) pairs.")
        ell, m = key
        if any(isinstance(index, (bool, np.bool_)) or not isinstance(index, Integral)
               for index in (ell, m)) or ell < 0 or abs(m) > ell:
            raise ValueError("Mode indices must be integers with ell >= 0 and |m| <= ell.")
        value = np.asarray(coefficient, dtype=np.complex128)
        if value.ndim != 0 or not np.isfinite(value):
            raise ValueError("Coefficients must be finite complex scalars.")
        ell = int(ell)
        powers[ell] = powers.get(ell, 0.0) + float(abs(complex(value)) ** 2)
    return dict(sorted(powers.items()))


def distribution_distance(
    left: NDArray[np.float64],
    right: NDArray[np.float64],
    weights: NDArray[np.float64],
) -> dict[str, float | None]:
    """Compare two nonnegative densities sampled on the same spherical grid.

    Return the weighted L2 distance, the maximum difference over sampled points,
    and the normalized weighted inner product. The latter is None if either
    density has zero weighted norm. The sampled maximum is not claimed to be
    the continuum supremum. No density normalization or correlation clipping
    is applied; quadrature weights must sum to 4*pi within 1e-12.
    """
    left, weights = _sphere_density(left, weights)
    right, _ = _sphere_density(right, weights)
    difference = left - right
    left_norm = float(np.sqrt(np.sum(weights * left * left)))
    right_norm = float(np.sqrt(np.sum(weights * right * right)))
    inner_product = float(np.sum(weights * left * right))
    return {
        "l2_distance": float(np.sqrt(np.sum(weights * difference * difference))),
        "sampled_max_difference": float(np.max(np.abs(difference))),
        "normalized_inner_product": (
            None if left_norm == 0.0 or right_norm == 0.0
            else inner_product / (left_norm * right_norm)
        ),
    }
