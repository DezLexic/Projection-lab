# Local validation — 2026-10-03

Scope: a speculative dimensionless algebra/geometry toy, not a physics result.
Windows; Python 3.13.12; Manim Community Edition 0.20.1; NumPy 2.5.3; Cairo.
Used the existing isolated `../mass_spin_ring/.venv/Scripts/python.exe`.
No research environment, experiment source, or retained result was changed.

## Numerical and scene checks

`validate.py`: **PASS**, tolerance fixed at `1e-11`.
Four coefficient vectors × 1,001 theta samples, plus 181 angles applied to
the actual progression tiles and spatial disks/rims/arrowheads.

| Check | Maximum absolute error |
| --- | ---: |
| Default `tx²+ty²+tz²=1` | 0 |
| `I²=−1`, all `I K_a=J_a` and `I J_a=−K_a` | 0 |
| Quaternion cyclic products, anticommutators, `ijk=−1` | 0 |
| Six-coefficient norm over all input states | 8.88e-16 |
| Pseudoscalar exponential versus six-component interpolation | 0 |
| Varying Clifford square versus `t² exp(2 I theta)` | 8.88e-16 |
| Pure progression/rotation endpoint errors | ≤1.23e-16 |
| Optional quaternion-square toy identity | 2.23e-16 |
| Actual progression/rotation opacity versus sector weights | 0 |
| Actual disk/rim/arrowhead complementary-plane membership | 0 |
| Ordered plane normals | 0 |
| Circle parameterization radius | 2.23e-16 |

The pure endpoints, persistent plane-object identities, and fixed-frame
registration of changing numerical glyphs also pass. The camera check verifies
that old numerical glyphs are removed, rather than accumulating in its registry.
The signed/general coefficient cases test the algebra only; the shipped scene
uses the specified positive coefficient sample.

## Rendering and visual review

Commands from this directory (substitute the interpreter above for `python`):

```powershell
python -m manim -ql --disable_caching scenes.py ThreeComponentTimeRotation
python -m manim -qm --disable_caching scenes.py ThreeComponentTimeRotation
python validate.py
```

The scene is 28 seconds: setup 0–3s, weighted progression 3–6s, interpolation
6–11s, mixed hold 11–13s, interpolation 13–18s, pure rotation 18–20s,
summary 20–24s, quaternion coda 24–28s. Low preview: 854×480 at 15 fps;
final medium render: 1280×720 at 30 fps. Media are ignored local artifacts.

The first decoded preview exposed unsupported decorative z glyphs and numerical
glyph replacements losing fixed-camera registration. These were corrected with
plain x/y/z indices and explicit registration of each updated number family.
The medium preview exposed meter legends colliding with the third row; the
legends were moved above the mapping rows before the final renders.

Final decoded frames are reviewed at setup, pure progression, intermediate
angles, 45°, pure rotation, summary, and quaternion coda. The oblique camera
separates all three planes; endpoint labels identify yz, zx, xy via Jx/Jy/Jz.
The three rotation planes remain visible simultaneously, while cyan progression
glyphs vanish at 90°. Labels, meters, equations, and the speculative disclaimer
fit without collisions. Fixed coefficient values remain visible throughout.

`git diff --check` passes. Local media/render logs are ignored. No videos are
committed. The unrelated physics suite was not run: this isolated addition
imports none of the repository's research modules.
