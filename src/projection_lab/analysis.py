"""Planned integration, error checks, and summaries; no results are computed.

Keep geometric solid-angle weights separate from momentum density samples.
Report tolerances and numerical error explicitly when these stubs are implemented.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


def integrate_scalar(
    values: NDArray[np.float64], weights: NDArray[np.float64]
) -> float:
    """Plan: integrate (N,) sphere samples with matching (N,) solid-angle weights.

    TODO: validate matching shapes and finite inputs, then form the weighted sum.
    """
    raise NotImplementedError("Sphere integration is not implemented.")


def directional_moments(
    directions: NDArray[np.float64],
    rho: NDArray[np.float64],
    weights: NDArray[np.float64],
) -> tuple[float, NDArray[np.float64]]:
    """Plan: return A = integral rho and B = integral rho*n_hat.

    Inputs have shapes (N, 3), (N,), (N,). TODO: validate nonnegative densities,
    unit directions, and quadrature normalization. Discrete point beams should
    be summed directly in Experiment 01, without reusing density quadrature.
    """
    raise NotImplementedError("Directional moments are not implemented.")


def compare_values(actual: float, expected: float, *, atol: float, rtol: float) -> dict:
    """Plan: report absolute/relative errors and agreement at explicit tolerances.

    TODO: define behavior for zero reference values and nonfinite inputs before
    recording any pass/fail judgments; use absolute error for zero benchmarks.
    """
    raise NotImplementedError("Error comparisons are not implemented.")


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
