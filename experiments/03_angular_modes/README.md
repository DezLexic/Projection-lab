## Assumption:

**INTERPRETATION:** The complete nonnegative directional density can contain
information lost when it is reduced to Q=(A,B). The experiment measures that
loss without assigning a new physical observable to the retained information.

Use c=1, metric (+---), and A=integral rho dOmega, B=integral rho*n dOmega,
M^2=A^2-|B|^2. Solid-angle weights and density samples remain separate.

## Prediction:

Four rest-frame states and three states with a shared nonzero dipole can have
identical continuum E, p, and M, while their full-density distances remain finite.
The headline comparison is the isotropic sphere versus a strong quadrupole.

Define q_z=(3*n_z^2-1)/2 and q_xy=n_x^2-n_y^2. The exact tested densities are:

| State | Density | Group | Exact global minimum |
| --- | --- | --- | ---: |
| A | 1 | rest | 1 |
| B | 1+0.8*q_z | rest | 0.6 |
| C | 1+0.4*q_xy | rest | 0.6 |
| D | 1+0.8*q_z+0.4*q_xy | rest | 0.2 |
| E | 1+0.5*n_x | moving | 0.5 |
| F | 1+0.5*n_x+0.8*q_z | moving | 0.1 |
| G | 1+0.5*n_x+0.4*q_xy | moving | 167/320 |

All are nonnegative on the entire sphere. For example,
D=0.2+0.8*n_x^2+1.6*n_z^2, F=0.6+0.5*n_x+1.2*n_z^2,
and G>=0.8*(n_x+5/16)^2+167/320. The last bound is attained at n_z=0.

## Standard result to compare against:

**ESTABLISHED:** Spherical-harmonic orthogonality makes the monopole and dipole
insensitive to these l=2 perturbations. The continuum targets are:

| Group | A | B | M |
| --- | --- | --- | --- |
| A–D | 4*pi | (0,0,0) | 4*pi |
| E–G | 4*pi | (2*pi/3,0,0) | (2*pi/3)*sqrt(35) |

Use normalized complex harmonics with the Condon–Shortley convention,
a_lm=integral rho*conjugate(Y_lm) dOmega and P_l=sum_m abs(a_lm)^2.
For rho=1+d*n_x+alpha*q_z+beta*q_xy, the only nonzero analytic coefficients are:

- a_00=sqrt(4*pi).
- a_1,-1=d*sqrt(2*pi/3), a_1,1=-d*sqrt(2*pi/3).
- a_2,0=alpha*sqrt(4*pi/5).
- a_2,-2=a_2,2=beta*sqrt(8*pi/15).

Consequently P0=4*pi, P1=(4*pi/3)*d^2, and
P2=(4*pi/5)*alpha^2+(16*pi/15)*beta^2; all higher powers are zero analytically.
All m values through l=6 are nevertheless measured and retained.

For any compared pair with equal dipole, the independent distance benchmark is
D_ij^2=(4*pi/5)*(delta alpha)^2+(16*pi/15)*(delta beta)^2.
The exact continuum maximum difference is
max(abs(delta beta-delta alpha/2), abs(-delta beta-delta alpha/2), abs(delta alpha)).
Its sampled estimate is recorded separately.

References: [NIST DLMF orthogonality](https://dlmf.nist.gov/14.30#E8) and
[SciPy sph_harm_y conventions](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html).
Theta is colatitude from +z; phi is azimuth from +x toward +y.

## What result would falsify this version of the idea:

A construction fails if its supposed equal-moment states do not match the
analytic targets after numerical convergence, have negligible density distances,
or require hidden clipping or moment correction. A failed comparison is reported
as an unresolved numerical discrepancy, not automatically a physical falsification.

Acceptance targets fixed before the initial run:

| Diagnostic at finest N | Target |
| --- | --- |
| A, B-vector, abs(B), M errors / (4*pi) | <=1e-5 |
| M^2 error / (4*pi)^2 | <=1e-5 |
| Each pair's Euclidean Q difference / (4*pi) | <=1e-5 |
| Each pair's mass difference / (4*pi) | <=1e-5 |
| Coefficient absolute error / sqrt(4*pi) | <=5e-5 |
| Power absolute error / (4*pi) | <=1e-5 |
| Relative L2 error against analytic distance | <=1e-5 |
| Smallest pair L2 / sqrt(4*pi) | >=0.1 |
| Normalized L2 / normalized Q difference | >=1000 |

The largest normalized pair-Q residual and largest relative L2 error must each
improve at least tenfold from the coarsest to the finest grid. Sampled maxima
must not exceed their analytic upper bounds beyond 1e-12 roundoff; missing the
continuous maximum is an expected sampling limitation, not a failed L2 test.

## Why this experiment matters

It turns the statement "zero net result does not imply zero underlying structure"
into numerical comparisons. It identifies the information discarded by a
specific representation reduction. Experiment 02 boosts are not needed here.

## Method

1. Reuse Experiment 01's unmodified midpoint-z Fibonacci sphere and 4*pi/N weights
   at N=100,500,2000,10000. These deterministic grids are not antipodally paired.
2. Evaluate each polynomial directly. Do not clip, rescale, normalize, fit away
   monopole/dipole components, or overwrite calculated moments.
3. Independently sum A and B, compute signed M^2 and M, and compare with the
   continuum targets. Retain all component residuals.
4. Measure all six pairs within A–D and all three pairs within E–G. Cross-group
   comparisons do not test a shared four-momentum and are not included.
5. Integrate all normalized harmonic coefficients through l=6, including orders
   analytically known to vanish. Compare coefficients and powers independently.
6. Retain convergence data, provenance, full-precision tables, and figures.

The complex harmonic basis is only a decomposition of a real scalar density.
It introduces no complex phase degree of freedom into the physical state.

## Measurements

Each state records A, all B components, abs(B), signed M^2, M, sampled and analytic
positivity bounds, analytic references, coefficient values, powers, and errors.
Each pair records L2 distance, sampled maximum difference, normalized weighted
inner product, analytic distances, and differences in A, B, abs(B), M, and Q.

Q difference uses a Euclidean component norm as a numerical diagnostic, not a
Minkowski norm. L2 and Q errors are divided by their separate baseline scales
sqrt(4*pi) and 4*pi before comparison. Relative error at a zero reference is null.
An exactly zero pair-Q residual has an explicit flag rather than a JSON infinity.

Mass handling preserves signed M^2. Only roundoff within
64*float64_epsilon*max(A^2,abs(B)^2) can be treated as zero for the square root;
such a decision is recorded. A larger negative value fails the check.

## Expected plots / outputs

Run from the repository root after installing the project:

```powershell
.\.venv\Scripts\python.exe experiments\03_angular_modes\experiment.py
.\.venv\Scripts\python.exe -m pytest
```

SciPy 1.15+ provides the required sph_harm_y API. The existing local environment
already satisfies this requirement. CLI options are --samples, --l-max (default
6; supported 2–12), and --output-dir. Existing output files are never overwritten.

Each default run saves a new results/03_angular_modes/runs/<UTC run ID>/ directory:

- summary.json: full measurements, errors, conventions, fixed thresholds, source
  hashes, Git revision/dirty state, runtime versions, command, and outcome.
- states.csv, pairs.csv, angular_power.csv, coefficients.csv: complete numeric tables.
- report.md: compact finest-grid tables and interpretation.
- figures/: two Mollweide map panels, an integrated-quantity comparison,
  angular-mode power, and distance-versus-moment convergence.

All seven density maps use the same 0–2.5 color scale. Maps evaluate the exact
polynomials on a separate display grid; that grid does not replace the measured
Fibonacci integrals. PNG files are supplied for every figure, with SVG versions
for the three numerical comparisons.

## Results

The [final recorded run](../../results/03_angular_modes/runs/20260908T160634_655628Z/report.md)
passes all twelve checks. It contains 28 state records, 36 pair comparisons,
196 power measurements, and 1,372 complex coefficients.

The largest normalized pair-Q difference fell from 2.55006e-4 at N=100 to
7.43012e-7 at N=10,000: about 343 times smaller. The maximum relative L2 error
fell to 2.5e-8. Full-state distances remain approximately 0.732233, 1.268265,
or 1.464466 depending on the pair. The complete tables and figure links are in
the report; no raw residual has been replaced by an analytic zero.

## Interpretation

**Yes, the experiment constructs substantially different directional states that
are indistinguishable by E, p, and M within the declared integration tolerance.**
Their continuum moments match exactly by construction; their numerical moments
converge to those targets.

The mapping rho -> Q is many-to-one. Higher angular modes carry information
discarded by the total four-momentum. This is a known mathematical property of
the representation, not evidence for spin, hidden variables, observable modes,
a physical particle distribution, or incompleteness of relativity.

## Status

**Implemented and run: PASS.** Experiment 01 code and saved results are unchanged;
the shared analysis module gained angular-analysis functions. Experiment 02 and
Experiments 05–07 remain stubs. Experiment 04 now reuses these exact constructors
from `src/projection_lab/angular_states.py` for controlled interaction tests;
Experiment 03's measured definitions and existing run artifacts are preserved.

## Notes

- Finite sphere samples yield small nonzero moment residuals. Error reduction
  need not be monotonic for every arbitrary N because these grids are not nested.
- The largest measured l>=3 power at N=10,000 is about 5.81e-9. All these modes
  are analytically zero for the tested polynomials, so this is quadrature leakage.
- A sampled maximum is a lower bound on the continuous sphere maximum. For the
  isotropic/quadrupole pair it is 0.799760 rather than 0.8 at N=10,000.
- P_l itself discards m-resolved structure. The full coefficient table is retained
  so agreement of total power is not mistaken for equality of distributions.
- The initial successful run is also preserved. The final run includes the
  corrected legend layout and an explicit pair-mass agreement check.
