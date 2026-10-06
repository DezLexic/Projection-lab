# Experiment 08 — Stable Directional Modes

**The sphere is an effective directional state space. This experiment makes no
claim about literal particle interior structure.**

## Assumption

A nonnegative directional magnitude `rho(n_hat)` evolves locally on a unit
sphere. The existing Experiment 01 invariant remains unchanged, with c=1:
`A=integral rho dOmega`, `B=integral rho n_hat dOmega`, `M²=A²−|B|²`.
The causal order is directional pattern → convergence/stability → evaluate M.
No desired spectrum, particle constituents, or spin construction is supplied.

## Prediction

Pure diffusion erases angular structure while conserving A. Constants of every
nonnegative amplitude remain stationary, so mass stays continuous across A.
A single cubic reaction term may set an amplitude; that alone need not produce
nontrivial stable directional modes or multiple mass values at fixed parameters.

## Standard result to compare against

On the unit sphere `Delta Y_lm=−l(l+1)Y_lm`; diffusion amplitude decays as
`exp(−D l(l+1)t)`, and power decays at twice that rate. These rates are not mass
levels. For isotropic rho=c0, the original invariant gives `M=A=4πc0`.

For positive a,b the cubic equation's positive constant equilibrium is
`rho=sqrt(a/b)`. At a stationary positive maximum, the equation implies
`rho_max<=sqrt(a/b)`; at its minimum, `rho_min>=sqrt(a/b)`. The strong maximum
principle excludes a nonzero nonnegative equilibrium with a zero minimum.
Thus every nonzero nonnegative stationary solution is this constant.
The zero equilibrium has unstable uniform perturbation growth rate a.
Diffusion's uniform-amplitude perturbation is neutral; stability is understood
at fixed A for attraction, or as a stable continuous manifold across A.

## What result would falsify this version of the idea

If both simple rules converge only to constants, they fail to explain multiple
stable angular patterns or a discrete angular mass spectrum. Continuous scaled
stable copies falsify amplitude quantization for that rule. Discretization-
dependent patterns, failed positivity/conservation, or incorrect calibrated
decay rates instead require numerical debugging, not a physical interpretation.

## Why this experiment matters

This returns to the original directional-mass question after the separate
representation experiments. It tests whether dynamics selects patterns before
assigning their masses; it does not construct a mass operator to fit a spectrum.

## Method

Exactly two equations are tested, separately:

1. `rho_t = D Delta_S2 rho`, D>0: minimal local smoothing and a negative control.
2. `rho_t = D Delta_S2 rho + a rho − b rho³`, D,a,b>0: one standard local
   growth/saturation term, testing amplitude preference and angular persistence.

Diffusion conserves A; B and M evolve. Cubic reaction does not conserve A:
`dA/dt=aA−b integral rho³`. Both preserve nonnegativity and dissipate their
respective gradient-flow energy, precluding nonstationary recurring solutions.

The finite-volume grid is equal-area in z=cos(theta), phi, with N=512,2048,9800
(16×32,32×64,70×140), nearest practical replacements for 500,2000,10000. It
supplements the existing Fibonacci sampler because local conservative evolution
requires neighbor fluxes. It reuses equal-area weights, distribution constructors,
directional moments, the original invariant, and the established harmonic
conventions/utilities. No completed experiment's code or results are changed.

`Delta = d_z[(1−z²)d_z] + (1−z²)^−1 d_phi²`. Symmetric neighbor rates are
`(1−z_face²)/dz²` and `1/[(1−z_mid²)dphi²]`, with periodic azimuth and zero polar
face flux. The matrix L has nonnegative off-diagonal entries and zero row and
column sums. Angular/polar truncation is measured through independent zonal
and sectoral l=1..4 calibration and the rotated quadrupole control.

Backward Euler `(I−dt D L)rho_new=rho_old` has a nonnegative, constant-preserving
M-matrix inverse. For cubic reaction, exact local half flows surround that solve:

```text
F_h(r) = r / sqrt(exp(−2ah) + (b/a)r²[1−exp(−2ah)])
rho_new = F_(dt/2)((I−dt D L)^−1 F_(dt/2)(rho_old)).
```

This preserves positivity, including exact zero, without clipping. Overall time
accuracy remains first order because of backward Euler. There is no timestep
normalization. Main D=0.2, a=b=1, dt=0.05, horizon=80, diagnostics every 0.5.
Decay calibration uses dt=0.002 to t=1. Separate transient time refinement uses
dt=0.1,0.05,0.025,0.0125 and a dt=0.00625 reference at t=1 for both rules.

Eleven primary initial states are isotropic, dipole, q_z, q_xy, mixed l=2,
l=3, mixed low order, smooth random seeds 1/2/3, and a rotated q_z control.
Constructors and exact polynomial formulas are in `projection_lab.surface`.
Primary starts alone are normalized once to A=4π. Smooth random perturbations
are bounded sums of eight axis polynomials of degrees 1..4 with fixed seeds.

Scale factors 0.25,0.5,0.75,1,1.25,1.5,2 multiply an actually evolved representative
at every resolution. Vacuum and positive uniform starts 1e-8,1e-6,1e-4,0.01,0.1
are evolved separately, with no normalization. All 27 combinations of
D=0.16/0.2/0.24, a=0.8/1/1.2, b=0.8/1/1.2 are tested with all eleven starts at
N=512. These coefficients are declared in advance and not fitted to mass spacing.

## Measurements

Record A, all B components, |B|, M, raw P_l and centered P_l through l=6,
full-state L2, angular L2, positivity minimum, conservation drift, and derivatives.
Raw harmonic quadrature leakage remains visible; centered powers are explicitly
separate diagnostics. No small numerical power is identified as a stable mode.

Convergence requires five consecutive diagnostic intervals with all of:
weighted L2 change rate <1e-7; semidiscrete RHS L2 <1e-7; RHS L2 divided by state
L2 <1e-7 for any nonzero state; and absolute rates of every observable <1e-7.
No positive density floor masks slowly escaping near-vacuum states. The zero
cubic equilibrium is marked stationary but unstable using its linearization and
positive-perturbation runs. Stopping alone never qualifies as convergence.

Separate complete-link clusters use absolute distance 1e-5 for mass, raw power
vector, and weighted full-state L2. All ordered pair distances are saved.
Equal power is not proof of rotational equivalence: q_z versus q_x has a known
analytic 90-degree pullback with zero unnormalized alignment error. Quadrature
normalization error and raw power differences are measured. Final constants are
rotation invariant. No continuous mass data is binned into levels.

Acceptance limits are declared in `experiment.py`: A drift <1e-8, mass error
<1e-6, family distance <1e-5, finest decay relative error <2.5%, and improving
angular/time errors. Algebraic conservation leaves roundoff, which need not
decrease monotonically with resolution. Finite-grid decay rates are calibration
data and never interpreted as masses.

## Results

Run the experiment to generate the complete self-contained report and evidence:

```sh
python experiments/08_stable_directional_modes/experiment.py
```

On Windows, use `.venv\Scripts\python.exe`. Each run creates a fresh timestamped
directory under `results/08_stable_directional_modes/runs/` with strict JSON,
eleven CSV tables, compressed state arrays, a report, and eight PNG/SVG figures.
`--output-dir PATH` selects a new directory; existing paths are rejected.
The [results index](../../results/08_stable_directional_modes/README.md) links the
reviewed full-resolution run. No Experiment 09 is implemented.

## Interpretation

Pure diffusion selects isotropy at each conserved A; arbitrary constant scaling
survives, so no smallest positive stable mass exists. Cubic reaction selects one
positive constant at fixed a,b, with M=4πsqrt(a/b). Its coefficient-dependent
amplitude is not an angular spectrum. Since its vacuum is unstable, the result
is conservatively classified as a single attractor, not a qualifying toy gap.

Stable masses, once evaluated, can be used as the ordinary parameters in
`(Box+m_k²)phi_k=0` and `(i gamma^mu partial_mu−m_k)psi_k=0` with c=hbar=1.
Neither equation is modified or derived. There is no connection here to spin
emergence, Yang–Mills, an absolute physical mass scale, or a particle spectrum.

## Status

The generated report records measured PASS/FAIL gates. Scientifically, PASS-B
means a continuous stable amplitude family; PASS-C means only isotropy under
the tested constraints. PASS-A requires multiple robust discrete mass families
and is not inferred from eigenvalue spacing. PASS-D would require evidence for
stable angular structure with additional nonlinear rules; this experiment tests
only the one specified cubic addition and does not establish that outcome.

## Notes

The positive-equilibrium argument covers these equations, not all scalar
reaction-diffusion models. The parameter sweep is finite; continuity of the
constant-family formulas supplies the scale conclusion beyond sampled points.
The sphere visualizations display directional state space, not physical surfaces
of particles or literal directional arrows with established microscopic meaning.
