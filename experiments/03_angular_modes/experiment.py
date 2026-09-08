"""Experiment 03 - Angular Modes: documentation-only scaffold.

Purpose:
    Plan comparisons between nonnegative directional densities with the same
    total four-momentum but different higher angular content.

Planned inputs:
    Density families with matched A and B, separate sphere quadrature weights,
    harmonic basis conventions and cutoff, rotation controls, normalization,
    convergence settings, and tolerances for matched moments and reconstruction.

Planned outputs:
    results/03_angular_modes/summary.json containing distribution definitions,
    basis conventions, integrated quantities, matching residuals, coefficients,
    angular observables, reconstruction errors, and outcome category.
    results/03_angular_modes/figures/ containing density and mode-spectrum plots.

Conventions:
    Q = (E/c, p_x, p_y, p_z) = (A, B), metric (+---). rho is density per solid
    angle; quadrature weights are separate. Specify harmonic normalization and
    real or complex basis choices before implementing a decomposition.

TODO:
    - Specify nonnegative equal-A-and-B density pairs with higher-mode changes.
    - Compare independently integrated moments and mass invariants.
    - Implement monopole, dipole, higher-mode, and reconstruction comparisons.
    - Define candidate observables and test their orientation dependence.
    - Record numerical tolerances before running; add outputs after calculation.

No density construction, decomposition, or physics conclusion is implemented.
"""


def main() -> None:
    """Report the scaffold status without running an experiment."""
    print(
        "Experiment 03 - Angular Modes: scaffold only. "
        "No calculations were run or results written."
    )


if __name__ == "__main__":
    main()
