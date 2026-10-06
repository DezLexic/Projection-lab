# Glossary

**ESTABLISHED** terms describe standard mathematical objects or benchmarks.
**PROJECT** terms describe provisional interpretations and choices. Definitions
do not imply that proposed connections between these objects have been shown.

## Conventions

Use metric signature `(+---)` and four-momentum `Q = (E/c, p)`, so all four
components have momentum units and `Q^2 = (mc)^2`. Keep `c` explicit unless an
experiment declares a different unit convention.

For a sampled sphere, `rho_i` is a density sample and `w_i` is a solid-angle
quadrature weight: `A ~= sum_i w_i rho_i`. An integrated directional point weight
`p_i` already has momentum units and is summed directly. Do not apply a second
solid-angle weight to it or identify it with a density sample.

## Terms

| Term | Category | Meaning in this project |
| --- | --- | --- |
| Progression | PROJECT | The motivating notion of local temporal advancement; its mathematical definition and measurement rule are open. |
| `tau` | PROJECT | A tentative scalar local progression value. It is not automatically standard proper time, which denotes elapsed time along a timelike worldline. No units or conversion to proper time have been derived. |
| `delta tau` | PROJECT | A difference between progression values at specified points or steps. Its directional interpretation, units, and dynamics must be declared before use. |
| Directional distribution | ESTABLISHED object / PROJECT use | A function or measure on the direction sphere `S^2`, retaining more information than its integrated four-momentum. |
| `rho(n_hat)` | PROJECT convention | Nonnegative momentum density per unit solid angle at unit spatial direction `n_hat`. It is a scalar density used in the initial null-momentum representation. |
| `dOmega` | ESTABLISHED | Solid-angle measure on `S^2`; numerical quadrature approximates this measure using separate weights. |
| Isotropic | ESTABLISHED | Independent of direction; a constant density on the sphere. |
| Anisotropic | ESTABLISHED | Dependent on direction. Zero net momentum alone does not imply isotropy. |
| `A` | PROJECT convention | Zeroth moment, `integral rho dOmega`, interpreted as `E/c`. |
| `B` / net momentum | ESTABLISHED quantity / PROJECT notation | First vector moment, `integral rho n_hat dOmega`, interpreted as total spatial momentum `p`. |
| Invariant mass | ESTABLISHED | Mass defined by `(mc)^2 = (E/c)^2 - |p|^2` for the total four-momentum in the chosen convention. |
| Null four-momentum | ESTABLISHED | A four-momentum with zero Minkowski norm. A positive directional contribution has the form `p_i (1, n_hat_i)` with `|n_hat_i| = 1`. |
| Monopole | ESTABLISHED | The `l = 0` angular component, controlling the sphere average. |
| Dipole | ESTABLISHED | The `l = 1` angular components, encoding the first directional moment. |
| Higher angular mode | ESTABLISHED | A component with `l >= 2`; it is absent from the reduction to only `A` and `B`. |
| Phase / `chi(n_hat)` | ESTABLISHED object / PROJECT extension | The angle of a proposed complex directional amplitude; the initial nonnegative density carries no complex phase. |
| Phase winding | ESTABLISHED | Phase variation around a specified closed path. Any winding label requires a declared domain, continuity conditions, and treatment of zeros or defects. |
| Bivector | ESTABLISHED | An oriented plane element, such as an exterior product `t wedge x`; time-space bivectors can represent boost generators under stated algebra conventions. |
| Rotor | ESTABLISHED | An element of the appropriate Clifford algebra acting on vectors through a sandwich action to represent a rotation or Lorentz transformation. Normalization and sign conventions must be specified. |
| Holonomy | ESTABLISHED | The transformation accumulated through transport around a loop, with the transport law and loop specified. Ordered products retain information that a scalar sum may lose. |
| Lorentz boost | ESTABLISHED | A transformation between inertial frames with relative velocity that preserves the Minkowski metric. Active/passive and velocity-sign conventions must be declared. |
| Wigner rotation | ESTABLISHED | A spatial rotation associated with composing non-collinear Lorentz boosts, after specifying the boost/rotation decomposition. It is a benchmark for ordered transformations. |
| Spinor | ESTABLISHED | An object transforming under a spin representation; for the candidate spin-half behavior, a `2pi` rotation changes the state sign and a `4pi` rotation restores it. State return and observable equivalence must be distinguished. |

## Experiment 05 phase convention

Experiment 05 fixes `psi(n_hat)=sqrt(rho(n_hat))*exp(i*chi(n_hat))`, so the
earlier directional momentum density is `rho=|psi|²`. All states have unit
continuum norm squared; finite-grid normalization errors are retained. Global
phase is irrelevant to intrinsic gradient and overlap-magnitude diagnostics;
interference with a fixed reference depends on relative phase.

The mathematical current-like diagnostic is `j=rho*grad_S chi`, not a physical
probability current. Winding is `integral_C dchi/(2*pi)` on an oriented loop
avoiding zeros. The vortex field vanishes at both cores; its scalar phase is
undefined there. Opposite charges have sum zero. `H=integral n cross j` tracks
orientation relative to a declared axis, without establishing intrinsic parity
chirality or a spin interpretation.
