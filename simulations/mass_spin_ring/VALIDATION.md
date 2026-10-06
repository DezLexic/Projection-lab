# Local validation — 2026-10-03

Scope: a dimensionless speculative visualization, not a physics result.
Windows, Python 3.13.12, Manim Community Edition 0.20.1, Cairo renderer,
NumPy 2.5.3. No external assets or TeX installation.

## Numerical and rendered-geometry checks

Command, from this directory:

```powershell
.venv/Scripts/python.exe validate.py
```

**PASS**, with tolerance fixed at `1e-11`. Swept 1,001 θ values, three m₀
values, and three R values; checked 32 actual scene arrows at 181 angles.

| Check | Maximum absolute error |
| --- | ---: |
| Normalized conserved magnitude | 3.33e-16 |
| Independent Cartesian rotation | 1.67e-15 |
| Integrated net vector norm | 3.14e-15 |
| Circulation quadrature | 7.11e-15 |
| Exponential modulus | 1.11e-16 |
| Rendered arrow length (target 0.36 display units) | 8.28e-15 |
| Rendered arrow tail displacement | 0 |
| Rendered normalized arrow direction | 2.30e-14 |

Radial/tangential endpoints, equal coefficients at π/4, exponential endpoints,
and persistent arrow identities passed. The independent polygon approximation
to circulation has errors `0.0402950, 0.0100883, 0.00252299, 0.000630805,
0.000157705` for 32, 64, 128, 256, 512 vertices, respectively: second-order
convergence. Increasing |Wθ| is intentional; attenuation decreases with θ.

## Render and visual inspection

```powershell
.venv/Scripts/python.exe -m manim -qm --disable_caching scenes.py MassSpinRing ExponentialEndpoints CirculationDiagnostic
```

An initial 480p preview was followed by 1280×720, 30-fps renders. The main
scene has 510 frames (17 seconds), exponential comparison 300 (10 seconds),
and circulation diagnostic 390 (13 seconds). Final render logs contain no
warnings or errors. Local MP4s and inspection PNGs live under ignored `media/`.

Decoded frames were visually inspected at radial, intermediate, equal-component,
and tangential states, and at the start/middle/end of both supporting scenes.
Corrections from preview review: generic Sans instead of an unavailable font,
“rotating” labels during transitions, and arrow length reduced to leave gaps
between adjacent tangential arrows. The labels and plots fit the frame; the
z-plane has equal scales; the W-plane uses a separate complex exponential path.

The main scene explicitly disclaims a quantum-spin derivation and physical Wick
rotation. All three scenes are labeled SPECULATIVE TOY. No existing experiment
source, claim, or result was changed. `git diff --check` passed; the virtual
environment and video outputs are ignored by Git. The repository's unrelated
physics suite was not run because this addition imports none of that code.
