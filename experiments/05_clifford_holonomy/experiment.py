"""Experiment 05 — Clifford Holonomy (documentation scaffold only).

Intended inputs:
    Ordered time-space transformations and their parameters, using metric
    signature (+---). A future convention record must fix bivector generator
    normalization, parameter-to-rapidity mapping, transformation representation,
    active/passive action, product order, frame, and boost/rotation decomposition.
    Independent Lorentz benchmarks, controls, and error tolerances are required.

Intended outputs, only after a future implementation:
    results/05_clifford_holonomy/summary.json with conventions, scalar balance and
    closure diagnostics, composition residuals, actual boost/rotation components,
    Wigner/Thomas comparisons, and an outcome classification.
    results/05_clifford_holonomy/figures/ with order and parameter comparisons.

TODOs:
    - Fix conventions before implementing the generators or their exponentials.
    - Distinguish scalar cancellation from geometric closure or group identity.
    - Compare ordered products using independent Clifford and matrix approaches.
    - Check metric preservation, inverses, and zero/collinear controls.
    - Decompose the actual finite loop without assuming it is a pure rotation.
    - Compare its rotational component with the corresponding Wigner/Thomas case.
    - Record any rotor lift and representation assumptions for Experiment 06.

This file has no numerical implementation, generated results, or claimed outcome.
"""


def main() -> None:
    """Report scaffold status without performing calculations or writing files."""
    print("05 Clifford Holonomy: scaffold only. No calculations were run or results written.")


if __name__ == "__main__":
    main()
