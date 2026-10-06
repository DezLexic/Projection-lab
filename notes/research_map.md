# Research map

The map separates a known representation from proposed physical connections.
`[E]` marks an established relation under stated mathematical definitions; `[I]`
marks an interpretation; `?` marks a bridge not established by this project.
An established benchmark is not a completed numerical experiment.

```text
temporal progression
        |
        ?  No map from a progression field to rho has been defined.
        v
directional relationships / distribution
        |
        +--> amplitude modes
        |       |
        |       +--> l = 0 --> total content / energy A [E]
        |       +--> l = 1 --> net momentum B [E]
        |       |                 |
        |       |                 +--> with A: sqrt(A^2-|B|^2) [E]
        |       |                 ?  Progression-to-motion bridge remains open.
        |       +--> l >= 2 --> hidden angular structure [Experiment 03]
        |                           |
        |                           +--> low-order coupling: invisible
        |                           +--> matching higher-order coupling and probe
        |                                   -> detectable [Experiment 04]
        |
        +--> scalar phase [explicit state extension, Experiment 05]
        |       |
        |       +--> global phase -> no local gradient
        |       +--> relative phase -> interference sensitivity
        |       +--> gradients -> directional current-like structure
        |       |       -> smooth nonvanishing scalar phase: zero loop winding
        |       +--> defects / winding -> opposite charges, zeros at cores
        |       |
        |       +--> commuting state variable [U(1) control, Experiment 06]
        |
        +--> orientation-valued state [explicit Lorentz extension, Experiment 06]
                |
                +--> noncommuting directions [E]
                |
                +--> ordered-history memory [E]
                |
                +--> closed-loop holonomy [group word; zero scalar totals]
                |
                +--> spatial rotation generator [E; finite boosts also retained]
                        |
                        v
                 SO+(1,3) state [Experiment 06]
                        |
                        v
                   2pi vector return [Experiment 06 negative control]
                        |
                        |  Explicit standard representation extension [07]
                        v
                   spin-group lift [E]
                Spin+(1,3) ~= SL(2,C)
                     /       \
                   +S         -S
                     \       /
                     same Lambda
                        |
                        v
                 4pi lifted return [Experiment 07]
                        |
                        ?  Why should the physical state live in the lift?
                        v
                 physical spin state?
                        |
                        ?  No field dynamics derived.
                        v
                    Dirac field
```

The mass branch uses nonnegative directional null contributions and the standard
Minkowski invariant. Its analytic equivalence is the supplied calibration result,
with Experiment 01 implemented and its [recorded calibration](../results/01_null_sphere_mass/runs/20260908T064539_900881Z/summary.json)
passing the declared analytic and convergence checks.
It does not derive `rho` from
progression. Higher angular structure is information discarded by reduction to
the zeroth and first moments. Experiment 03 measures distinct densities with
matched moments; Experiment 04 demonstrates their operational distinction under
a specified quadrupole coupling. A low-order kernel cannot resolve that information.
Its physical role remains a separate question: no fundamental interaction or
conservative time-evolution generator is inferred from the response functional.

Experiment 05 uses `psi=sqrt(rho)*exp(i*chi)`. Phase is an added state variable,
not a consequence inferred from amplitude modes. Its
[recorded run](../results/05_phase_winding/runs/20260908T215531_256900Z/report.md)
demonstrates equal rho/E/p/M with opposite phase gradients and defect winding,
and finite fixed-probe overlap contrasts. Smooth nonvanishing scalar phase on
S² cannot have nonzero closed-loop winding. Vortex zeros permit circulation;
the unweighted gradient norm diverges even though the density-weighted current
is smooth and finite. Handedness here means orientation relative to a declared
axis, without an intrinsic parity-chirality or particle-spin identification.

The motivating `chi~Omega*tau` or `delta chi~Omega*delta tau` relation remains
**SPECULATIVE**. Experiment 05 does not generate phase from accumulated local
progression, identify tau with proper time, or introduce a time-evolution law.
Whether that generation is possible remains an explicit future question.

Experiment 06 reproduces known Lorentz/Clifford structure in a real 4x4 vector
representation. Zero signed directional totals can retain different ordered
transformations; the small-loop generator follows `J(n1 cross n2)`. Finite loops
retain higher-order boost components, which are measured explicitly. Ordinary
orientation returns at 2pi, so this is not spinor 4pi behavior. See the
[method and results](../experiments/06_clifford_holonomy/README.md).

The separate **PROJECT INTERPRETATION / TOY MAPPING**, `a=kappa*delta_tau`, is
imposed, not established physics. Neither phase nor the Lorentz state has been
derived from progression. Experiment 07 deliberately introduces the standard
spin-group lift and reproduces its double cover, exact holonomy mapping, and
2pi/4pi return distinction. See its
[recorded report](../results/07_spinor_emergence/runs/20260909T170659_695247Z/report.md).
Ordinary vector/bilinear observables forget the global sign; coherent relative
phase can affect recombination. This is known mathematics, not spin emerging
from delta_tau. If delta_tau drives a continuous Lorentz path, that path admits
the standard lift once an initial lift is chosen. The question marks now follow
the known double-cover structure: what independent physical principle would
select the lifted state S rather than only Lambda(S), and connect it to intrinsic
particle spin? Experiment 07 supplies no such principle or Dirac field dynamics.
Experiment 10 separately tests mass substitution in an already-supplied Dirac equation.

## Revised experiment sequence

Experiment 08 is a separate return to the original directional-mass branch:
the sphere is an effective directional state space, with no claim about literal
particle interior structure. Stable surface patterns are not particle constituents.

```text
effective directional sphere
             |
             v
       rho(n_hat) >= 0
          /       \
       total A   net B
          \       /
           v     v
       M[rho] = sqrt(A^2-|B|^2) [Experiment 01]

rho(n_hat) -- local surface dynamics [Experiment 08]
                         |
                         v
               stable pattern families?
                  /             \
                 no             yes
                 |               |
        continuous /         evaluate existing
        single state         M[rho_k] only after selection
                                  |
                                  v
                          discrete masses?
                           /            \
                          no            yes
                          |              |
                     no mass gap    candidate toy gap
                                    (vacuum, exclusion,
                                     scale and resolution tests)
                                          |
                                          v
                                  insert m_k into standard
                                  KG / Dirac mass parameter
```

The mass formula is a diagnostic, not an evolution generator. The causal order
is pattern → dynamical selection → mass evaluation. This branch has no direct
connection to the spin-lift branch. Experiment 08 tests diffusion and one local
cubic reaction term. Both erase angular structure; diffusion retains arbitrary
constant scaling, while cubic reaction selects `rho=sqrt(a/b)`. The cubic zero
equilibrium is unstable. The recorded outcome is continuous masses / a single
isotropic attractor, with no qualifying gap or discrete angular mass spectrum.
See the [method](../experiments/08_stable_directional_modes/README.md) and
[evidence index](../results/08_stable_directional_modes/README.md).

| Experiment | Independent question | Planned comparison |
| --- | --- | --- |
| [01 Null Sphere Mass](../experiments/01_null_sphere_mass/README.md) | Can numerical directional sums reproduce the supplied invariant? | Standard null four-momentum addition |
| [02 Directional Boost](../experiments/02_directional_boost/README.md) | How does the full distribution transform? | Lorentz transformation of its integrated four-momentum |
| [03 Angular Modes](../experiments/03_angular_modes/README.md) | What distinguishes distributions with identical `A` and `B`? | Angular decomposition and moment matching |
| [04 Hidden Structure Dynamics](../experiments/04_hidden_structure_dynamics/README.md) | Which interactions can detect the retained information? | Low-order blindness versus an `l=2` coupling with known probe overlap; measured convergence |
| [05 Phase Winding](../experiments/05_phase_winding/README.md) | What does phase add at fixed density? | Implemented: relative interference, opposite currents and defect charges; smooth scalar phase excludes defect-free winding |
| [06 Clifford Holonomy](../experiments/06_clifford_holonomy/README.md) | What information survives an ordered transformation loop? | Implemented: known Lorentz/Clifford holonomy, cross-product generator, ordered history, finite boost terms, and 2pi vector return |
| [07 Spinor Lift and the Double Cover](../experiments/07_spinor_emergence/README.md) | What does the standard spin lift add? | Implemented: same Lorentz motion, sign kernel, 2pi/4pi returns, bilinear blindness, coherent relative sign, exact Experiment 06 lift |
| [08 Stable Directional Modes](../experiments/08_stable_directional_modes/README.md) | Do simple local positive dynamics select stable angular families before evaluating M? | Diffusion and cubic reaction: continuous amplitude family / single isotropic attractor; no qualifying mass gap; scaling, vacuum, parameter and resolution controls |
| [09 Klein-Gordon Directional-Mass Equivalence](../experiments/09_kg_directional_mass/README.md) | Can the directional invariant represent the ordinary KG mass term? | Same invariant gives the same free KG dispersion, field and energy; changed invariant gives the ordinary changed-mass predictions; massless limit and independent numerical controls |
| [10 Dirac Directional-Mass Equivalence](../experiments/10_dirac_directional_mass/README.md) | Can the same invariant represent the ordinary Dirac mass term? | Gamma calibration, both energy branches/projectors, H squared, exact four-component evolution, observables/spin, rest phases, conservation, changed mass and massless controls |

Each experiment has its own falsification criterion and may end in a negative or
equivalence result. The sequence is a research roadmap, not a claim that each
step implies the next. Experiments 01, 03, 04, 05, 06, and 07 are implemented and
pass their declared checks. Experiment 02 remains a scaffold. Experiment 05 stops
at scalar phase; Experiment 06 introduces ordinary Lorentz orientation with a
2pi return; Experiment 07 adds and tests its standard spin-group lift. No physical
particle-spin model has been derived. Experiment 08 returns independently to
directional mass and local surface dynamics. Implementation stops after
Experiment 10; no stress-energy experiment is implemented. Experiment 09's
[evidence index](../results/09_kg_directional_mass/README.md) records the
equivalence calibration separately from Experiment 08's dynamical-selection test.

## Directional mass into standard Klein-Gordon: Experiment 09

```text
directional sphere rho(n) >= 0 [effective directional state space]
              |
              v
       A and B moments [Experiment 01]
              |
              v
      m_rho^2 = A^2 - |B|^2
              |
              v
       standard KG mass term [algebraic substitution, Experiment 09]
              |
        +-----+------+
        |            |
    same invariant   different invariant
        |            |
        v            v
    same KG       changed KG
    evolution     evolution
        |
        v
    interpretation compatible
        |
        ?  Equivalence does not establish literal internal structure.
        v
    can rho be physically literal?
        |
        ?  No physical higher-angular coupling has been established here.
        v
    stress-energy / Pi_ij test
```

Experiment 09 only supplies a fixed scalar invariant to the existing free KG
equation. The six positive density families retain substantial full-state and
angular differences while their matched-mass fields agree to roundoff. This
connects to Experiment 03: standard KG discards higher angular information
when the full state is compressed to mass. Fixed-continuum sphere quadrature
refinement is distinct from sampled invariant matching, which already reaches
roundoff. Deliberate mass mismatch and an analytic aligned-beam massless limit
confirm ordinary KG sensitivity. These results support a compatible mass
representation, not a KG derivation or a requirement for additional physical
degrees of freedom. No mass spectrum, Yang-Mills gap, gravity, spin, or Dirac
result is inferred. The question marks remain open.

## Directional invariant into KG and Dirac: Experiments 09 and 10

```text
directional sphere rho(n)
              |
              v
          A and B
              |
              v
    m_rho^2 = A^2 - |B|^2
              |
        +-----+-----+
        |           |
        v           v
       KG         Dirac
        |           |
      PASS        PASS
       [09]        [10]
        |           |
        +-----+-----+
              |
              v
     compatible interpretation
          of invariant mass
              |
              ?
              v
     can rho be physically literal?
              |
              ?
              v
        second moment
        Pi_ij / stress
              |
              ?
              v
      stress-energy consistency
```

Experiment 10's [evidence index](../results/10_dirac_directional_mass/README.md)
records its free-Dirac equivalence calibration. The directional construction is
compatible with both standard free scalar relativistic dynamics and standard
free spin-1/2 relativistic dynamics when used solely as a representation of
invariant mass. Both equations retain their existing structure. Dirac's spin,
signed energy branches, and matrices were supplied as standard inputs; none
was derived from rho. Compressing rho to m_rho discards higher angular information.

This result belongs to the mass branch, independently of the physical-state
selection questions in the Experiment 07 spin-lift branch. It supplies no
evidence that rho is an additional physical degree of freedom or a literal
interior structure. The question marks remain. No Pi_ij dynamics, stress-energy,
or later experiment is implemented.

## Separate future branch: gravity

```text
spatially varying progression
        |
        ?  No propagation law or spacetime metric has been derived.
        v
propagation / curvature
        |
        ?  No link to gravitational observables has been demonstrated.
        v
       gravity
```

This branch is outside the initial scaffold's experiment scope. It introduces no
gravity simulation or field equation here.
