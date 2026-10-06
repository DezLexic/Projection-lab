# Mass-like / spin-like ring: a speculative visualization

This isolated Manim Community Edition toy asks whether a rotating local direction
matches the intuition of radial progression turning into circulation. It is not
a numbered research experiment and changes no existing experiment or result.

## Claim discipline

- **ESTABLISHED (mathematics under the definitions below):** orthonormal
  projections preserve a Euclidean magnitude, Euler's identity splits a complex
  exponential into attenuation and phase, and a zero vector integral need not
  imply a zero circulation integral.
- **INTERPRETATION:** call the radial coefficient “mass-like / decay-like” and
  the tangential coefficient “spin-like / circulation-like.” These are visual
  names; they are not measured physical mass or intrinsic spin.
- **SPECULATIVE:** identifying the two channels as physical manifestations of one
  underlying quantity. No dynamics, quantum-spin derivation, spinor double cover,
  or physical Wick rotation is supplied. The contrast between `exp(-S_E)` and
  `exp(i S)` is motivation only.

This toy's `m` is **not** the repository's invariant `sqrt(A²-|B|²)`. In particular,
`m²+s²=m₀²` is an imposed Euclidean identity, not a relativistic mass relation.
See [assumptions](../../notes/assumptions.md) and the
[research map](../../notes/research_map.md). The connection to
[Experiment 03](../../experiments/03_angular_modes/README.md) is only the idea
that reducing a directional state to a net vector discards information.

## Model and inputs

All quantities here are dimensionless, so the exponential has a dimensionless
argument. Defaults: `m₀=1`, model radius `R=1`, 32 equally spaced samples
`α_j=2πj/32`, and `θ∈[0,π/2]`. There is no randomness or seed. The displayed
ring radius and arrow length are independent graphical scales. Display time
controls θ; it is not a proposed physical equation of motion.

```text
r̂(α) = (cos α, sin α)        t̂(α) = (-sin α, cos α)
m(θ) = m₀ cos θ              s(θ) = m₀ sin θ
qθ(α) = m r̂(α) + s t̂(α)
|qθ(α)|² = m² + s² = m₀²

zθ = m + i s                 |zθ| = m₀
Wθ = exp(-m + i s)           |Wθ| = exp(-m), phase = s (mod 2π)
W₀ = exp(-m₀)               Wπ/₂ = exp(i m₀)
```

The main scene holds at radial, equal-component, and tangential states. Every
arrow is the same persistent Manim object throughout: its tail stays fixed,
its length stays constant, and it rotates counterclockwise from cyan to purple.
Meters show the coefficients, and the internal `m–s` point follows a quarter
circle with equal axis scales. The small **W-plane inset** inside the ring shows
the distinct complex weight and its modulus. Its dim curve is the full θ path;
the thin quarter arc is the unit-modulus reference.

“Decay-like” describes attenuation: for fixed θ, the illustrative function
`Wθ(u)=exp[u(-m+i s)]`, `u≥0`, has modulus `exp(-m u)`. At θ=0 this is real
monotonic decay; at θ=π/2 it is pure phase rotation. **As θ increases at u=1,
|Wθ| increases from exp(-1) to 1**, because attenuation is being removed.
Neither `Wθ` nor its modulus is the conserved magnitude. That invariant is
`|qθ|=|zθ|=m₀`. The internal point z and the exponential weight W are different.
The short `ExponentialEndpoints` scene visualizes the illustrative `u=0→1`
sweep at both fixed θ endpoints: a descending real graph and a rotating
constant-length complex vector. With `m₀=1`, W's final phase is **1 radian**,
while the internal θ has reached π/2; these are distinct angles.

The optional `CirculationDiagnostic` scene uses counterclockwise loop orientation:

```text
∫₀²π qθ(α) dα = 0             for every θ
dℓ = R t̂(α) dα
Γ(θ) = ∮ qθ · dℓ = 2π R m₀ sin θ
Γ(0) = 0                      Γ(π/2) = 2π R m₀
```

This is a geometric line integral, not a derived intrinsic angular momentum.

## Install and render

From the repository root, use a separate environment to leave research
dependencies untouched. Python 3.12+ is suitable; the local preview was made
with Python 3.13 and Manim CE 0.20.1. No external images or TeX are needed:
equations use Unicode Pango text with the system's generic Sans font.

```powershell
cd simulations/mass_spin_ring
python -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m manim -ql scenes.py MassSpinRing
.venv/Scripts/python.exe -m manim -ql scenes.py ExponentialEndpoints
.venv/Scripts/python.exe -m manim -ql scenes.py CirculationDiagnostic
.venv/Scripts/python.exe validate.py
```

On macOS/Linux replace `.venv/Scripts/python.exe` with `.venv/bin/python`.
Run commands **inside this directory**, so Manim picks up `manim.cfg` and the
local model import. The [official Manim installation guide](https://docs.manim.community/en/stable/installation.html)
covers platform prerequisites if wheels are unavailable.

Low-resolution previews go to `media/videos/scenes/480p15/`. Use `-qm` for
720p at 30 fps; add `-p` to open the video after rendering. Render all scenes
in one invocation by listing all three names. `MassSpinRing` is 17 seconds,
`ExponentialEndpoints` is 10 seconds, and `CirculationDiagnostic` is 13 seconds.
`media/` and `.venv/` are ignored by Git;
these local previews are not research outputs under `results/`.

## Validation

`validate.py` fixes tolerance at `1e-11` and checks 1,001 θ samples for three
magnitudes and three radii: the conserved magnitude, independent Cartesian
rotation, both endpoint fields, equal components, zero net vector, circulation,
and exponential endpoints/modulus. It also advances the **actual scene arrows**
through 181 angles to check length, fixed tails, directions, and object identity.
An independent polygon line integral at 32–512 vertices must converge
quadratically to the analytic tangential circulation. Failure exits nonzero.
These checks validate implementation, not the speculative interpretation.

Visual inspection must separately check the rendered radial/equal/tangential
frames, intermediate frames, legible equations, nonoverlapping labels, and
coordinated changes. See [validation record](VALIDATION.md) for the local run.
