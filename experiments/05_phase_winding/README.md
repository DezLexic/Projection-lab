# Experiment 05 — Phase Winding

## Assumption

**PROJECT EXTENSION:** `psi=sqrt(rho)*exp(i*chi)` on the unit sphere. The
existing directional momentum density is explicitly `rho=|psi|²`; the new
amplitude is `sqrt(rho)`. This preserves earlier integration conventions.
Phase is dimensionless; amplitude has square-root density units. Use `c=1`,
`E=A`, `p=B`, metric `(+---)`. All fields have continuum norm squared 1.

**SPECULATIVE MOTIVATION:** accumulated local progression might generate
phase-like history, `chi~Omega*tau` or `delta chi~Omega*delta tau`. This
experiment does not test that claim or define an evolution law.

## Prediction

Equal rho preserves all amplitude-derived quantities, including four-momentum
and amplitude multipoles. Relative phase can change fixed-reference overlaps.
Conjugate states have opposite gradients and current-like structure. Smooth
scalar phase has zero closed-loop winding; phase defects allow nonzero local
winding with compensating signed charges in this construction.

## Standard result to compare against

**ESTABLISHED:** scalar complex interference and winding. A smooth nonvanishing
field on simply connected S² has a global real phase lift, so every closed
integral of dchi is zero. See [Hatcher, covering-space lifting criterion,
Proposition 1.33](https://pi.math.cornell.edu/~hatcher/AT/ATch1.pdf).
By [Stokes' theorem](https://math.mit.edu/~djk/18_022/chapter10/section02.html),
removing small core disks and integrating the closed phase one-form over the
remaining sphere gives total signed defect charge zero. This is a complex
scalar field, not the index theorem for a tangent vector field.

## What result would falsify this version of the idea

FAIL if amplitude-matched states have unequal blind responses, phase contrasts
vanish under refinement, smooth phase retains spurious winding, or vortex
charges depend on branch choice or fail independent circulation checks.
A complex-array difference alone is insufficient. Numerical discrepancies
must be resolved before interpreting them as a physical failure.

Predeclared `TOLERANCES`: matched quantities `2e-12`; finest continuum moments
and normalization `1e-5`; relative gradient/current-integral errors `5e-4`;
circulation error `2e-3` radians; winding `1e-10`; overlap error `1e-5`;
contrast >=`.5`, stable within `.01` across N. Gradient, circulation, norm and
momentum errors must improve at least threefold. Maximum edge phase must be
below `pi/2`. The JSON retains every acceptance check.

## Why this experiment matters

Experiment 03 retained amplitude information beyond four-momentum; Experiment
04 detected it through a controlled angular interaction. Here rho itself is
identical within each family. Phase must supply the distinction. The test
separates global phase, relative phase, gradient and genuine winding.

## Method

With `x=n_x`, `y=n_y`, `z=n_z`, `a0=1/sqrt(4*pi)`:

| State | Exact complex field | Density family |
| --- | --- | --- |
| constant | `a0` | uniform |
| global | `a0*exp(i*pi/3)` | uniform |
| smooth_plus / smooth_minus | `a0*exp(±2i*z)` | uniform |
| mixed_plus / mixed_minus | `a0*exp(±i*(2z+0.7xy))` | uniform |
| vortex_right / vortex_left | `sqrt(3/(8*pi))*(x±i*y)` | defect |

The six uniform states share `rho=1/(4*pi)`. The vortex pair shares
`rho=3*(1-z²)/(8*pi)`. Amplitudes match **within** families; introducing defects
requires zeros and changes the amplitude family. All continuum states have
E=M=1, p=0. No grid normalization, clipping or moment correction is applied.

Reuse existing Fibonacci sphere sampling, `4*pi/N` weights, isotropic density
construction, integration, directional moments, Minkowski invariant, distances
and harmonic utilities. Default N=500,2000,10000; density and amplitude powers
are measured through l=6. `projection_lab.phase` holds the new phase utilities.

### Gradients and analytic predictions

Centered differences of the **complex field** at geodesic offsets ±h along
two Cartesian tangent directions estimate grad_S psi, with h=1/sqrt(N).
Then `j=Im(conj(psi)*grad_S psi)` and `grad_S chi=j/rho` away from zeros.
No derivative of wrapped phase is taken. j is a mathematical diagnostic,
with no probability-current law or physical dynamics assumed.

For chi=kz, independently:

```text
grad_S chi = k*(e_z-z*n)
integral |grad_S chi|² = 8*pi*k²/3
integral |j|² = k²/(6*pi)
integral j = (0,0,2*k/3)
```

For chi=kz+bxy, project `(b*y,b*x,k)` onto the tangent plane. Orthogonality
gives `integral |grad_S chi|²=8*pi*k²/3+8*pi*b²/5`.
For vortex_right, away from the cores:

```text
grad_S chi = (-y,x,0)/(x²+y²)
j = 3*(-y,x,0)/(8*pi)
integral |j|² = 3/(8*pi)
integral rho*|grad_S chi|² = 3/2
H = integral n cross j = (0,0,1)
```

Conjugation reverses gradients, j and H. H_z measures orientation relative to
the declared +z axis, not intrinsic parity chirality. Vector and tensor
moments `integral j` and `integral n_i*j_j` are recorded.

### Defects and loops

The vortex is a smooth Cartesian polynomial restricted to S², vanishing at
±z. Phase is undefined at those zeros. Positively oriented boundaries use the
outward sphere normal: right has +1 at +z and -1 at -z. Conjugation reverses
both signs. The opposite local signs follow the sphere orientation, not an
inserted branch cut. Total charge is zero.

Although psi and j are smooth, the unweighted phase-gradient squared integral
diverges logarithmically at the cores. Its continuum value is JSON null with
an explanation; sampled values are retained without claiming convergence.
The vortex density has continuum powers P0=1/(4*pi), P2=1/(20*pi), others zero.
The amplitude sqrt(rho) has further even modes; both conventions are measured.

Seven paths: north/south caps of radii .35 and .65 radians; a tilted great
circle normal to normalized `(.4,.3,1)`; a wobbly cap about normalized
`(.7,.2,.5)` with radius `.4+.09*sin(3t+.2)`; and the reversed boundary of a
.45-radian +x cap. That last path bounds the **complement** of a defect-free
cap, whose interior contains both defects: W=0. S² has no preferred interior.
The tilted hemisphere contains one defect and correctly has vortex W=±1.

Wrapped increments `angle(conj(psi_i)*psi_(i+1))`, including the closing edge,
measure winding. Independently, geodesic midpoint quadrature integrates the
numerical gradient. Loop vertices track floor(4*sqrt(N)); an independent
32/128/512 refinement holds finest N and h fixed.

Direct field evaluation on loops is distinguished from reconstruction using
eight nearest sphere neighbors and inverse squared chord-distance weights on
**complex values**. No phase-angle interpolation is used. Branch rotation by
2.17 radians and loop reversal are checked. Tests also rotate defects away
from coordinate poles and reject loops hitting zeros. Integer winding alone
does not exclude aliasing; maximum edge phase and refinement are necessary.
Nearest-core angle and samples in each .35-radian cap track core resolution.
Exact zeros are checked separately because midpoint sampling omits the poles.

### Fixed probes

Blind response: `integral [1+.3x+.2P2(z)]rho`, tending to 1 in the uniform
family and .96 in the defect family. Two probes, smooth_plus and vortex_right,
are each held fixed against all eight states. `C=integral conj(probe)*psi`;
`|C|²` removes global target phase. Relative overlap phase and
`integral |psi+probe|²/2` explicitly refer to the fixed reference.
Phase is null below overlap magnitude 1e-6. No norm correction is made, so
sampled self-overlap may slightly exceed 1 through quadrature error.

Writing sinc(q)=sin(q)/q, the smooth probe gives C=1 for smooth_plus,
sinc(4) for smooth_minus, sinc(2) for constant, and
exp(i*pi/3)*sinc(2) for global. The vortex probe gives C=1 for vortex_right
and 0 for vortex_left by azimuthal orthogonality. Global phase can affect
reference-relative interference while leaving gradients and |C|² unchanged.
These are transparent measurements, not simulated dynamics.

## Measurements

All states: A, Bx/By/Bz, M²/M, normalization, density/amplitude L2 norms,
density coefficients, both angular-power conventions, gradient/current norms,
weighted gradient norm, current vector/tensor moments, H, local/total winding,
core coverage where applicable. Pairs: amplitude/density distances, moment
differences, projective distance, current correlations. Loops: both integrals,
reconstructed winding, edge phases, branch crossings, minimum amplitude,
branch and reversal residuals. All fixed responses and convergence are saved.

## Results

The [final recorded run](../../results/05_phase_winding/runs/20260908T215531_256900Z/report.md)
passes **28 declared checks**. Its [summary](../../results/05_phase_winding/runs/20260908T215531_256900Z/summary.json)
contains full precision evidence and provenance. Across all N, maximum matched
four-momentum/mass difference is 2.22e-16; amplitude L2 distance is 1.49e-16.
Continuum E=M=1, p=0 for every state; the finest maximum momentum residual is
9.28e-7. The report gives every component separately.

At N=10,000, smooth ± have integral grad²=33.50574908 (analytic 33.51032164),
integral j²=.212177635 (analytic .212206591). Vortices have integral
j²=.119362229 (analytic .119366207), H_z=±.999983338. Conjugate-current
correlations are -1. Global phase has exactly zero gradient.

| N | Maximum smooth circulation (rad) | Gradient relative error | Smooth response contrast | Vortex response contrast |
| ---: | ---: | ---: | ---: | ---: |
| 500 | 5.59788e-4 | 1.44969e-3 | .964202360 | 1.000004000 |
| 2,000 | 1.39390e-4 | 3.63063e-4 | .964203076 | 1.000000250 |
| 10,000 | 2.79350e-5 | 7.26632e-5 | .964203122 | 1.000000010 |

Direct and reconstructed winding recover ±1 and total 0 within about 2e-15
at finest N. Integer error is already roundoff at coarse N and need not
decrease monotonically. Smooth fixed-probe |C|² responses are 1 and .035796878;
vortex responses are approximately 1 and 0. Blind responses coincide within
each family. Sampled vortex gradient squared norms grow
51.3504 → 60.0850 → 70.2050, consistent with the continuum divergence.

## Interpretation

**PASS: mathematically equivalent to ordinary scalar phase**, with a negative
topology result. Phase adds information absent from rho; equal rho/E/p/M can
coexist with opposite directional phase structure; overlaps can distinguish it.
Smooth nonvanishing scalar phase cannot supply genuine closed-loop winding.
Zeros or singular/undefined phase structure are required here.

Scalar phase suffices for interference and defect circulation, but fails the
defect-free global winding criterion. This does not identify which additional
degree of freedom could yield the eventual rotational state, or establish that
such a state must exist. No particle-spin identification follows.

## Status

Implemented and run, Parts 1–7. **28/28 experiment checks PASS; 178 repository
tests PASS.** Six figures in PNG/SVG, eight CSV tables, strict JSON and a report
are retained per run. The initial passing run is preserved; the final run adds
explicit total charges and more analytic checks. Experiment 06 is untouched.

```sh
python experiments/05_phase_winding/experiment.py
python -m pytest
```

Use `--samples 500 2000 10000` or `--output-dir PATH`. At least two strictly
increasing integer sample counts >=16 are required. Poor resolution can return
FAIL. Existing artifacts are never overwritten; default output uses a fresh
UTC run directory. Exit codes: 0 PASS, 1 unresolved checks, 2 invalid inputs.

## Notes

Independent loop refinement reaches a finite-difference floor at fixed h;
joint derivative refinement removes the spurious circulation. A principal
phase seam is only a display convention, never differentiated as a field.

Optional time evolution is omitted. Whether chi can be generated from
accumulated delta-tau remains open. All later algebraic and spin connections
remain speculative arrows in the [research map](../../notes/research_map.md).
