"""Experiment 04 — Phase Winding (documentation scaffold only).

Intended inputs:
    Calibrated sphere directions and integration weights; a balanced directional
    magnitude; a candidate complex phase field; declared phase domain, loops,
    regularity, zeros/defects, branch conventions, and state-equivalence rule.
    The mapping from complex state to physical directional weight must be fixed
    explicitly. Resolution settings and acceptance tolerances belong to the
    future experiment configuration.

Intended outputs, only after a future implementation:
    results/04_phase_winding/summary.json with conventions, momentum residuals,
    phase diagnostics, benchmark comparisons, convergence, and classification.
    results/04_phase_winding/figures/ with phase/magnitude maps and loop traces.

TODOs:
    - Specify admissible phase fields and loop/defect topology before calculations.
    - Define what a nontrivial distinction means under the chosen equivalence.
    - Compare a candidate against a constant-phase control and analytic benchmark.
    - Check zero momentum independently and test refinement/branch sensitivity.
    - Define an evolution before making any claim about persistence.
    - Preserve the distinction between phase/rotation and demonstrated spin.

This file has no numerical implementation, generated results, or claimed outcome.
"""


def main() -> None:
    """Report scaffold status without performing calculations or writing files."""
    print("04 Phase Winding: scaffold only. No calculations were run or results written.")


if __name__ == "__main__":
    main()
