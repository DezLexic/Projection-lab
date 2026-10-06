# Three directional components → three spatial rotation planes

A **speculative toy visualization**, in Manim Community Edition, extending the
[ring analogy](../mass_spin_ring/README.md) into three complementary planes.
It is not a derivation of physical spin, mass, or Wick rotation. It introduces
no three independent time dimensions, dynamics, or numbered research experiment.

## Equations and claim discipline

**ESTABLISHED (algebra under explicit definitions):** use the repository's
`(+---)` signature: `e_t²=+1`, `e_x²=e_y²=e_z²=−1`; distinct basis vectors
anticommute. The ordered basis and orientation are:

```text
K_x = e_t e_x       K_y = e_t e_y       K_z = e_t e_z
J_x = e_y e_z       J_y = e_z e_x       J_z = e_x e_y
I = e_t e_x e_y e_z                    I² = −1
I K_x = J_x         I K_y = J_y         I K_z = J_z
I J_a = −K_a        K_a² = +1           J_a² = −1
```

These signs depend on signature and orientation; in particular `zx` is ordered,
not `xz`. Orthogonal vector products equal their wedge products here.

```text
t = 1; (t_x, t_y, t_z) = (0.70, 0.50, sqrt(0.26))
t_x² + t_y² + t_z² = t²

T_progression = t_x K_x + t_y K_y + t_z K_z
T_rotation    = t_x J_x + t_y J_y + t_z J_z = I T_progression
T(theta) = cos(theta) T_progression + sin(theta) T_rotation
         = exp(I theta) T_progression,   0 <= theta <= pi/2
```

The three `t_a` are orientation coefficients of one imposed magnitude, not
independent time coordinates. They remain fixed; the displayed sector
coefficients are `p_a=t_a cos(theta)` and `r_a=t_a sin(theta)`. Thus
`sum(p_a²+r_a²)=t²` is a Euclidean **coefficient norm**, not a Lorentz invariant.
Indeed the Clifford square varies:
`T(theta)² = t² [cos(2 theta) + I sin(2 theta)]`.
The exponential acts by **left multiplication**, not a rotor sandwich or an
ordinary Lorentz change of reference frame. It interpolates bivectors; it is
not an analytic continuation of a physical time coordinate.

**INTERPRETATION:** cyan `K` glyphs are progression-like / boost-like (or
mass-like); purple `J` glyphs are rotation-like / spin-like. These are names
for sectors, not measured mass or particle spin. The precise visual map is:

| Directional component | Time-space plane | Complementary spatial plane |
| --- | --- | --- |
| `t_x` | `t ∧ x` | `y ∧ z` |
| `t_y` | `t ∧ y` | `z ∧ x` |
| `t_z` | `t ∧ z` | `x ∧ y` |

**SPECULATIVE:** identifying this interpolation with one underlying physical
progression, or relating it to mass/spin or a physical Wick rotation. No such
bridge has been established. This visualization neither changes nor extends
the claims in the [assumptions](../../notes/assumptions.md),
[research map](../../notes/research_map.md), or existing experiments/results.

The brief quaternion coda uses `i ↔ J_x`, `j ↔ J_y`, `k ↔ J_z`. With these
conventions `J_x J_y=J_z` cyclically, `J_a²=−1`, and `J_x J_y J_z=−1`.
Anticommutation also gives the optional algebraic toy identity
`(dt_x i + dt_y j + dt_z k)² = −(dt_x²+dt_y²+dt_z²) = −dt²` when that norm
constraint is imposed. `validate.py` checks this identity; it is not a
replacement for the physical spacetime metric.

## What to look for

One 28-second scene has four chapters and a short coda:

1. Spatial xyz axes beside three schematic time-space insets. Each inset's
   vertical `t` represents the **same** direction; it is not drawn as a fourth
   spatial axis.
2. Fixed normalized coefficients and numerical sector meters.
3. Smooth synchronized crossfade from cyan progression glyphs to translucent
   spatial disks, with oriented rim arrows. Holds at 0°, 45°, and 90° let you
   compare pure and mixed states. Each mapping row stays visible throughout.
4. All three complementary planes visible simultaneously, with the endpoint
   equations, unchanged coefficient norm, and quaternion analogy.

The disks are real 3D geometry viewed obliquely, with screen-facing labels.
Their equal display radius is arbitrary; coefficient magnitude controls
opacity and rim thickness. The arrows denote ordered plane orientation,
not an integrated physical orbit or angular velocity. Time-space tiles are
schematics, not quantitative hyperbolic boost trajectories. A crossfade
expresses the bivector-sector mixing; it does not embed a four-dimensional
plane deformation in three-dimensional space.

All model quantities are dimensionless; no randomness or seed is involved.
Animation time only controls theta. To explore another direction, edit
`COEFFICIENTS` and the matching displayed sample labels in `scenes.py`,
preserving the norm (the shipped glyph styling assumes nonnegative weights).

## Install, render, and validate

From the repository root, use an isolated environment as for the ring toy:

```powershell
cd simulations/three_component_time_rotation
python -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m manim -ql scenes.py ThreeComponentTimeRotation
.venv/Scripts/python.exe validate.py
# Higher-quality render: 1280 x 720, 30 fps
.venv/Scripts/python.exe -m manim -qm scenes.py ThreeComponentTimeRotation
```

On macOS/Linux use `.venv/bin/python`. Run inside this directory to load
`manim.cfg`. If the ring environment already exists, you can reuse
`../mass_spin_ring/.venv/Scripts/python.exe`; that was used for local validation.
`scenes.py` is self-contained and imports only NumPy and Manim. Labels use
Pango text, so no TeX or downloaded assets are required. Manim CE is pinned
to the same version as the ring toy; research dependencies stay unchanged.
See the [Manim 3D scene API](https://docs.manim.community/en/stable/reference/manim.scene.three_d_scene.ThreeDScene.html)
for the camera and fixed-label mechanisms.

Previews go to `media/videos/scenes/480p15/`; medium renders to `720p30/`.
Local media and environments are ignored by Git, not committed or stored as
research results. Add `-p` to open the movie after rendering.

Validation fixes tolerance at `1e-11`. An independent 16-blade Clifford product
checks signature, all three dual maps, quaternion signs/anticommutation, the
exponential interpolation, endpoints, and the varying Clifford square. It
sweeps 1,001 angles for four coefficient vectors (including signed, nonunit,
axis-aligned, and zero cases). Actual scene disks/rims/arrowheads are advanced
through 181 angles and checked for complementary-plane membership and alpha.
Numerical success tests implementation, not the speculative physical reading.
See [local validation](VALIDATION.md) for render and inspection evidence.
