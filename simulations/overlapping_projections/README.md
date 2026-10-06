# Multi-light shadow sandbox

An interactive PyVista viewer built from the verified point-light / opaque-sphere
geometry. It starts with one fixed sphere, one light at +x, its tangent rays,
and its analytical shadow. No new physical model or pendulum motion is added.

## Run

From the repository root:

```powershell
.venv/Scripts/python.exe -m pip install -r simulations/overlapping_projections/requirements.txt
.venv/Scripts/python.exe simulations/overlapping_projections/viewer.py
```

On other platforms use `.venv/bin/python`. Drag in the scene to rotate the
camera and scroll to zoom. Playback never rotates the camera automatically.

## Controls

- **Add Light / Remove** creates or removes the selected light and its geometry.
  The first six placements are +x, +y, +z, -x, -y, -z; later additions use an
  extensible low-discrepancy distribution. IDs are never reused.
- **Previous / Next**, or clicking a light in the scene, selects it. A white
  wireframe halo marks the selection and the panel shows its index and total.
- **Azimuth / Elevation / Distance** edit the selected source immediately.
  Azimuth covers 0–360 degrees, elevation -90–90 degrees, and distance 1.15–4.5
  sphere radii. The sphere remains fixed at the origin with radius 1.
- **Enabled** controls whether that light contributes to shadow counts.
  Disabled sources remain dimly visible and their motion pauses.
- **Show shadow / Show rays** control the selected source's guides. The global
  **Lights / Shadows / Rays** switches gate those displays without overwriting
  individual settings. Display visibility never changes overlap counts.
- **Show overlap** displays sampled regions blocked by at least the minimum
  number of enabled lights. The minimum snaps to integers from 2 through the
  total number of sources, and is fixed at 2 when there are fewer than three.
  A message explains when too few lights are enabled or no overlap is sampled.
- **Overlap only** enables the overlap display and hides tangent rays. With
  **Hide cones in overlap only** checked (the default), individual cones also
  disappear. Uncheck it to retain the cones as context. Turning Show overlap
  off exits Overlap only. The sphere and light markers remain for orientation.
- **Play / Pause** turns orbital animation on or off. Sources use slightly
  different azimuth speeds so intersections evolve; distance and elevation
  stay fixed. A source exactly at a pole stays there until its elevation is
  edited. Selection, sliders, and camera controls remain available during play.
- **Speed** scales playback from 0.1x to 3x. **Reset** pauses and restores each
  source's last manually set azimuth (or its original azimuth if never edited).
  It keeps the current lights, distance, elevation, visibility, and camera.

For a first overlap experiment, add a second light and set its azimuth to
about 30 degrees. Enable Overlap only, then press Play. Add a third light and
move its elevation away from the pole to compare thresholds 2 and 3.

## Geometry and visual language

`LightSource` owns the source ID, spherical coordinates, Cartesian position,
enabled/visible states, shadow/ray preferences, color, and orbit parameters.
`ShadowCaster` owns its marker, selection halo, tangent rays, and cone actors.
The original `is_shadowed`, `tangent_ring`, and `shadow_surface` geometry is
unchanged. Each shadow is the same analytical primitive as the one-light case.
Rotations reuse that mesh; changing distance rebuilds its shape.

The overlap field sums the existing finite-segment occlusion test for enabled
sources. It excludes samples inside the solid object and beyond the viewing
sphere of radius 5. The display cutoff is not a physical end to the shadows.
Individual shadow cones are amber. Sampled counts use three quiet color bands:
2 is teal, 3 is pale blue, and 4 or more is white. Integer thresholds still
work above 4. Separate translucent boundaries preserve enclosed higher-count
regions rather than showing only the outer surface of the whole intersection.

The field samples a 48-by-48-by-48 cell grid with spacing about 0.208 sphere
radii. These are internal implementation settings, not main-panel controls.
Boundaries are visibly voxelized and intersections thinner than a cell can be
missed. Counts are exact at sample centers; rendered boundaries approximate
them. Source masks are cached, so selection and visibility changes do not
repeat geometric calculations. Performance depends on light count and graphics
hardware. Animation is a short callback on the native event loop, with long
interruptions capped at a 0.25-second step to avoid abrupt jumps.

## Verification

```powershell
.venv/Scripts/python.exe simulations/overlapping_projections/run.py
.venv/Scripts/python.exe -m pytest tests/test_overlapping_projections.py tests/test_overlapping_projections_viewer.py -q
```

The smoke check does not import PyVista. Tests include original geometry,
independent casters, cached overlap counts, visibility semantics, threshold
changes, playback/reset, and actual VTK mouse events for buttons, sliders,
picking, camera rotation, and zoom. An opt-in Windows timer check briefly opens
a window and verifies native event delivery:

```powershell
$env:PROJECTION_LAB_NATIVE_TEST = '1'
.venv/Scripts/python.exe -m pytest tests/test_overlapping_projections_viewer.py -q
Remove-Item Env:PROJECTION_LAB_NATIVE_TEST
```

For an off-screen screenshot of the initial interactive panel:

```powershell
.venv/Scripts/python.exe simulations/overlapping_projections/viewer.py --screenshot simulations/overlapping_projections/media/sandbox_one_light.png
```

See [VALIDATION.md](VALIDATION.md) for observed results. Generated media stay
ignored by Git; older experiment media may still exist locally.
