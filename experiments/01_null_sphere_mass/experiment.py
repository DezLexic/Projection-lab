"""Experiment 01 - Null Sphere Mass: documentation-only scaffold.

Purpose:
    Calibrate a nonnegative directional momentum representation against the
    established invariant mass of a collection of null four-momenta.

Planned inputs:
    Sphere directions and separate solid-angle quadrature weights; isotropic
    and increasingly aligned density parameters; opposing point contributions
    with integrated weights p_plus and p_minus; units and normalization;
    resolution sweep, error tolerances, and a seed if randomness is introduced.

Planned outputs:
    results/01_null_sphere_mass/summary.json containing inputs, A, B, invariant,
    analytic benchmark errors, convergence information, and outcome category.
    results/01_null_sphere_mass/figures/ containing density and error plots.

Conventions:
    Q = (E/c, p_x, p_y, p_z), metric (+---). rho is density per solid angle.
    A discrete point contribution uses its integrated weight p_i so that
    q_i = p_i * (1, n_hat_i); it is not a density sample.

TODO:
    - Specify deterministic sphere sampling and integration validation.
    - Implement only this experiment's density and point-contribution cases.
    - Compare direct and pairwise mass invariants with analytic benchmarks.
    - Declare tolerances before running and document convergence failures.
    - Add result serialization and plots only after calculations exist.

No calculations, result artifacts, or physics conclusions are produced here.
"""


def main() -> None:
    """Report the scaffold status without running an experiment."""
    print(
        "Experiment 01 - Null Sphere Mass: scaffold only. "
        "No calculations were run or results written."
    )


if __name__ == "__main__":
    main()
