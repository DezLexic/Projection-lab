"""Experiment 02 - Directional Boost: documentation-only scaffold.

Purpose:
    Plan a distribution-level Lorentz transformation and compare its integrated
    quantities with established boosted-rest-state kinematics.

Planned inputs:
    A nonnegative rest density, sphere directions and quadrature weights,
    subluminal boost velocities, optional equal-four-momentum angular controls,
    units, normalization, sampling refinement, and numerical tolerances.

Planned outputs:
    results/02_directional_boost/summary.json containing conventions, inputs,
    transformed integrated quantities, benchmark and inverse-boost errors,
    retained-angular-structure comparisons, and outcome category.
    results/02_directional_boost/figures/ containing distribution and error plots.

Conventions:
    Q = (E/c, p_x, p_y, p_z), metric (+---). Use an active +v boost, under which
    a rest state has p' = gamma * m * v. rho is density per solid angle;
    quadrature weights and discrete integrated contribution weights differ.

TODO:
    - Derive the density, direction, and measure transformation consistently.
    - Transform the full distribution before integrating it.
    - Use a separately boosted final Q only as an independent benchmark.
    - Specify inverse-boost, convergence, and equal-Q angular comparisons.
    - Add outputs only once the experiment has an implemented calculation.

No transformation law is implemented and no results are produced here.
"""


def main() -> None:
    """Report the scaffold status without running an experiment."""
    print(
        "Experiment 02 - Directional Boost: scaffold only. "
        "No calculations were run or results written."
    )


if __name__ == "__main__":
    main()
