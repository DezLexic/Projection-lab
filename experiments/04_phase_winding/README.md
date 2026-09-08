## Assumption:

**SPECULATIVE:** Extending a directional magnitude with phase may preserve
structure in a balanced state that is invisible to its total momentum. A minimal
candidate is

```text
psi(n_hat) = rho(n_hat) exp(i chi(n_hat)).
```

Here `rho` is provisionally the nonnegative directional magnitude used in earlier
experiments. Before implementation, specify how the complex state determines the
physical directional weight used to compute `A` and `B`. Do not silently replace
`rho` with `|psi|^2` or change the energy convention. This experiment assumes
neither spin nor a particular topology for the phase field.

## Prediction:

A precisely specified phase construction may distinguish states with identical
directional magnitude and zero integrated spatial momentum. The candidate
prediction is that some declared measure of winding, circulation, or rotational
structure remains nontrivial under an explicitly defined comparison or evolution.
Persistence is an open question until the comparison or dynamics is specified.

Questions to investigate:

- Can phase wind around the directional sphere while amplitude remains isotropic?
- Which winding numbers or other topological structures are admissible for the
  chosen domain and field assumptions?
- Can any rotational structure survive while translational momentum is zero?
- Which distinctions are ordinary complex phase, and which require additional
  geometric or algebraic structure?

## Standard result to compare against:

**ESTABLISHED:** Ordinary complex phase, phase differences, and winding measured
along a specified closed loop provide the comparison language. Benchmarks must
use the same domain, regularity assumptions, permitted zeros or defects, and
equivalence relation as the proposed construction.

Earlier experiments supply the four-momentum and angular-structure comparisons.
Use a constant-phase state as a control and, only after declaring the admissible
domain, choose a phase example with a known analytic loop result. An ordinary
phase effect is a useful identification of known structure; it is not by itself
evidence of spin.

## What result would falsify this version of the idea:

Once a candidate and its admissibility rules are fixed, this version fails if its
claimed phase distinction disappears under the declared equivalence relation,
depends on numerical branch choices, or vanishes as resolution improves. A
claimed balanced example fails that claim if its independently computed momentum
does not converge to zero within a tolerance fixed before running it.

A claim of persistent structure fails if the proposed measure does not survive
the declared comparison or evolution. If the construction needs an excluded
defect, domain restriction, amplitude zero, or added degree of freedom, record
that as requiring extra assumptions. Failure of one construction does not settle
all possible phase extensions.

## Why this experiment matters

The scalar directional distribution retains magnitude and angular structure but
has no independent phase. This experiment asks whether a minimal extension adds
distinguishable information to a state with balanced momentum. **INTERPRETATION:**
Such information may support the intuition that zero net translation need not
erase internal relationships. Its physical significance remains to be tested.

## Method

1. Reuse a calibrated sphere discretization and balanced magnitude from the
   earlier experiments after those implementations have been validated.
2. Write down the state space, the mapping to directional energy/momentum, and
   the equivalence relation for comparing states, including global phase.
3. Decide whether the phase is defined on all of `S^2`, on selected loops, or on a
   domain with excluded points or patches. Specify smoothness, permitted zeros
   and defects, loop placement, and patch or branch conventions. The possible
   topology is a question for implementation, not a result assumed here.
4. Define a minimal candidate phase field and a constant-phase control with the
   same magnitude. State the proposed invariant or diagnostic explicitly.
5. Evaluate phase differences and the chosen loop diagnostics; independently
   evaluate `A` and `B` using the declared physical weight.
6. Test resolution, loop sampling, coordinate choice, and phase-unwrapping
   sensitivity. Add a persistence test only after specifying the relevant
   transformation or evolution and what it must preserve.
7. Compare with the corresponding ordinary complex-phase benchmark and classify
   the outcome without relabeling rotation or circulation as spin.

## Measurements

- Integrated `A`, the components of `B`, and the residual `|B|`.
- Magnitude uniformity and deviations from the constant-phase control.
- Phase differences and any winding or circulation defined on each named loop.
- Residuals against analytic controls, plus convergence under sphere and loop
  refinement.
- Dependence on branches, coordinates, defects, and the state-equivalence rule.
- If an evolution is later justified, changes in the declared structure measure
  and in momentum over that evolution.

Before running, record numerical tolerances, admissible configurations, and the
criterion for a nontrivial distinction. Do not choose them after inspecting the
candidate result.

## Expected plots / outputs

Planned outputs, to be created only by a future implemented run:

- `results/04_phase_winding/summary.json`: configuration, phase-domain and
  equivalence conventions, loop definitions, numerical tolerances, diagnostics,
  convergence information, benchmark residuals, and an outcome classification.
- `results/04_phase_winding/figures/`: directional magnitude and phase maps,
  declared-loop phase traces, and refinement or persistence plots when applicable.

Classify a run as reproducing established physics, mathematically equivalent to
known physics, failing the tested claim, requiring extra assumptions, or producing
an unresolved structure. No result or figure is supplied by this scaffold.

## Status

Not implemented / not run.

The Python file is a documentation stub. It performs no calculations and writes
no results.

## Notes

- Use “phase winding,” “circulation,” or “rotational structure” until an exact
  connection to a more specific physical quantity is established.
- A phase-valued expression is not automatically a globally admissible field.
  Resolve the loop and defect scope before interpreting a computed diagnostic.
- Record added assumptions where introduced, so Experiment 06 can audit their
  role in any later periodicity claim.
