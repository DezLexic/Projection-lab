# Experiment 10 — Dirac Directional-Mass Equivalence

## Purpose

Verify that the directional invariant can represent the ordinary mass parameter
in standard free Dirac theory. This is a compatibility / reparameterization
experiment. It does not derive the equation or any of its spin structure.

## Original question

Can `m` be replaced by `sqrt(A^2-|B|^2)` without changing free Dirac predictions?
Can substantially different directional densities give identical spectra,
spinor evolution, currents, and spin expectations when their invariant agrees?

## Relation to Experiment 09

Experiment 09 established the corresponding free Klein-Gordon identity. This
experiment reuses its six directional-state constructors, seed, invariant
integration and rescaling functions from `projection_lab.kg`, unchanged.
Completed Experiment 09 results are preserved. Squaring the Dirac Hamiltonian
tests the same KG mass shell; this does not derive either theory from the other.

## Directional mass representation

**PROJECT INTERPRETATION:** the nonnegative sphere density is an effective
directional state, not an established literal particle interior. In natural units:

```text
A = integral rho(n) dOmega
B = integral rho(n) n dOmega
m_rho = sqrt(A^2 - |B|^2) >= 0
```

Only the fixed scalar `m_rho` enters the Dirac solver. B is not the Fourier
momentum k. Supplying B again would double-count momentum. Gamma, alpha, beta,
spin, and spinor components have no dependence on rho or its higher angular modes.

## Standard Dirac equation

**ESTABLISHED DIRAC PHYSICS:** with `c=hbar=1` and metric `eta=(+---)`:

```text
(i gamma^mu partial_mu - m) psi = 0
i partial_t psi = H psi
H = alpha . p + beta m
```

## Analytic equivalence

The directional equation is
`[i gamma^mu partial_mu - sqrt(A^2-|B|^2)] psi = 0`.
If `A^2-|B|^2=m^2` and `m>=0`, the nonnegative square root equals m.
Both equations and Hamiltonians are therefore algebraically identical.
The numerical experiment verifies this known identity and implementation;
it is not a search for a new identity.

## Gamma-matrix convention

The explicit complex 4x4 Dirac basis uses:

```text
sigma_x = [[0,1],[1,0]]
sigma_y = [[0,-i],[i,0]]
sigma_z = diag(1,-1)
gamma^0 = beta = diag(I2,-I2)
gamma^i = [[0,sigma_i],[-sigma_i,0]]
alpha_i = gamma^0 gamma^i = [[0,sigma_i],[sigma_i,0]]
Sigma_i = diag(sigma_i,sigma_i), physical S_i = Sigma_i/2
```

Calibration records maximum absolute entry residuals of
`{gamma^mu,gamma^nu}=2 eta^(mu nu) I`, `alpha_i^2=beta^2=I`,
`{alpha_i,beta}=0`, and `{alpha_i,alpha_j}=2 delta_ij I`, plus Hermiticity.
These are supplied standard matrices, not consequences of rho.

## Prediction

Matching invariant mass gives identical positive/negative spectra, eigenspaces,
full spinor evolution, density, current, energy and spin observables. Exact-target
controls remove sphere quadrature error. Changed mass produces the ordinary
changed-mass predictions. The aligned null limit reaches standard massless Dirac.

## Method

Run from the repository root after the existing editable installation:

```sh
python experiments/10_dirac_directional_mass/experiment.py
```

On Windows use `.venv\Scripts\python.exe`. Each run creates a fresh
`results/10_dirac_directional_mass/runs/<UTC run ID>/`. `--output-dir PATH`
must name a new directory; existing output is never overwritten. Exit status
is 0 for PASS, 1 for FAIL / DEBUG, and 2 for invalid command-line input.

Source, command, timestamp, library versions and Git state are recorded with
SHA-256 provenance. Output includes strict JSON, fourteen CSV tables, compressed
arrays, a self-contained report, and nine figures in PNG and SVG. Numerical
thresholds are declared in `TOLERANCES` before running. A failed report withholds
claims of measured success. Solver tests additionally use independent SciPy
matrix exponentials, exact traveling waves, and massless translation controls.

## Directional states

Families are `isotropic`, `dipole`, `qz`, `qxy`, `mixed`, and deterministic `random`
(seed 90210), with target m=1. All are positive. At N=500,2000,10000, each is
rescaled once and independently reintegrated. Tables retain A, all components
of B, mass, positivity, full L2 norm, harmonic coefficients and powers through
l=6. Pairwise full-state distances and higher-order power differences establish
that mass matching does not erase the original directional structure.

## Energy spectrum

Numerical Hermitian eigensolvers test `p=(k,0,0)` for 81 k values in [-4,4],
plus three off-axis momenta. Eigenvalues are `-E,-E,+E,+E`, where
`E=sqrt(p^2+m^2)`. Negative energy is not negative mass. The mass stays nonnegative.
The Frobenius residual of `H^2-(p^2+m_rho^2)I` is recorded, also using the
directly integrated invariant before square-root roundoff.

## Eigenspace/projector tests

`eigh` returns orthonormal eigenspinors sorted by eigenvalue. Its first and last
two columns supply negative and positive projectors `VV^dagger`. These projectors,
not raw eigenvectors, are compared. Additional checks use `(I +/- H/E)/2`,
idempotence and completeness. At `p=m=0` the signed subspaces are undefined;
that single massless point has four zero energies and identity time evolution.

## Wave-packet evolution

One spatial dimension plus time retains all four spinor components. The periodic
interval has length 120, N_x=512, and 61 observations over t=0..20. NumPy inverse
FFT uses `exp(+ikx)`, so `-i partial_x` acts as `+k`. The exact mode evolution is
`U=cos(Et)I-i t sinc(Et/pi)H`, including E=0 safely.

The envelope is `exp(-x^2/(4*3^2)+1.2ix)`. A common upper z-up seed is projected
onto positive and negative energy. Packets include pure positive, pure negative,
mixed (.64/.36 weights), generic localized four-component, and an extra initially
z-polarized spin control. Generic components have momentum offsets (0,-.3,.2,-.5).
Every directional run receives the same initial array constructed at ordinary m=1.

Errors include spatial L2 (`sqrt(dx sum |delta psi|^2)`), Linf (largest component
magnitude), and four individual component Linf errors at every observation.
At rest the upper/lower components acquire `exp(-imt)`/`exp(+imt)`; both phases
are tested. This is standard Dirac behavior and does not physically cause spin.

## Observables

Compute `rho_D=psi^dagger psi`, all three currents `j_i=psi^dagger alpha_i psi`,
the energy integral, and normalized `<Sigma_i>` for all three axes. Spin comparison
includes the extra initially polarized state; spin is not inferred from rho.
Norm and energy conservation are measured for standard, integrated, exact,
mismatched, and massless runs. Absolute energy drift is also scaled by
`max(1,sqrt(<H^2>))`, avoiding unstable division when signed energy cancels.

## Massless limit

Two point measures of weight 1/2 at +/-theta to z have A=1, |B|=cos(theta),
and `m^2=sin^2(theta)`. Angles .3,.1,.03,.01,.003,0 approach an exact aligned
null state. These are integrated momentum weights, without a second solid-angle
factor. An exact nonzero null state is singular, so it is not approximated by an
unresolved sphere delta peak. Test `E=+/-|k|`, every packet, observables, and
the massless zero-mode identity propagator.

## Numerical convergence

Unrescaled continuum-normalized states isolate sphere quadrature error at
N=500,2000,10000. Sampled mass matching and exact-target controls are separate.
For normalized identical initial data, the bound
`||delta psi(t)||_2 <= |t| |delta m|` follows from `delta H=beta delta_m`
and unitarity; it is checked with a roundoff allowance on all continuum controls.

Spatial grids 64,128,256,512 are compared to a 2048-point reference independently
of sphere integration. A doubled-domain calculation checks periodic-image effects.
Exact Fourier evolution removes timestep error, not spatial aliasing. Deliberate
1%,2%,5% mass increases rescale an actual directional density and compare spectra,
projectors, fields and observables against ordinary changed-mass runs.

## Results

See the [recorded evidence](../../results/10_dirac_directional_mass/README.md)
for measured residuals, all six A/B/masses, convergence, controls and figure links.

## Interpretation

**ESTABLISHED DIRAC PHYSICS:** the standard matrices, signed energies, spin
structure and exact free evolution are retained.

**PROJECT INTERPRETATION:** compressing rho to its scalar invariant is compatible
with that existing physics. Standard free Dirac is blind to discarded higher
angular information. Together with Experiment 09, the directional construction
is compatible with both standard free scalar and standard free spin-1/2
relativistic dynamics when used solely as a representation of invariant mass.

## Limitations

Fixed free mass, selected momenta/packets and finite times; no interactions,
space-dependent mass, quantum-field vacuum or stress-energy experiment. No
derivation of Dirac, spin, spin-1/2, Pauli matrices, 4pi behavior or antiparticles;
no proof of literal internal null momenta or observable hidden angular modes.

## Status

**PASS: 31/31 acceptance checks** in the retained run. The evidence index records
the measured outcome separately from implementation tests. Implementation stops
after Experiment 10. Experiment 09 is unchanged.

## Next question

Can rho be physically literal? Can a second moment Pi_ij satisfy stress-energy
consistency? These remain question marks. No later experiment is implemented.
