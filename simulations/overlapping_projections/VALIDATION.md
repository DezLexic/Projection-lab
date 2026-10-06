# Multi-light sandbox validation

2026-10-05, Windows / Python 3.13 / NumPy 2.5.3 / PyVista 0.47.3 / VTK 9.6.2.

- Focused model/viewer suite, including opt-in native Windows timer test:
  **19 passed in 6.19 seconds**.
- Renderer-independent geometry and moving-overlap smoke checks: passed.
- Rendered and inspected the initial one-light panel, three-light overlap at
  thresholds 2 and 3, and a six-light animation frame at 1200x800.
- Original finite-segment, tangency-ring, and analytical shadow-surface
  functions remain unchanged. Sphere radius is 1; viewing cutoff radius is 5.
- Two independent casters verified before adding interaction. Changing or
  removing one does not alter the other's geometry.
- Cached field counts match direct finite-segment sums after position edits,
  disablement, removal, and clearing all sources. Solid-sphere samples and
  samples beyond the cutoff never contribute to displayed overlap.
- Display toggles do not change counts. Disabled sources do. Thresholds,
  overlap-only mode, optional cone context, and empty results are covered.
- Real VTK mouse events exercise Add, Play/Pause, slider dragging, marker
  picking, camera dragging, and wheel zoom. Animation updates leave the
  camera position unchanged; the user can still move it independently.
- Playback, speed, editing during playback, pause, and reset are checked.
  Enclosed higher-count regions retain their own translucent boundaries.

## Native playback check

A real Windows render window was opened briefly and its native event queue was
processed. This caught a timer created too early: Windows could return an ID
before window initialization without delivering ticks. The timer now starts on
the first Play click after interactor initialization. The regression test
verifies that actual native ticks change azimuth and that Pause stops changes.
Off-screen VTK uses a generic interactor without an OS timer, so manual timer
callback tests alone would not have established this.

## Performance and limits

An off-screen six-light run with overlap-only enabled averaged about 68 ms per
rendered update over 20 updates on this machine (roughly 15 updates/second).
This is a local observation, not a guaranteed frame rate. Analytical mesh
shapes are cached by source distance; source occlusion masks are cached until
position or enabled state changes. The event loop handles one animation step
at a time and remains available for controls.

Overlap uses 48 cubed cell-center samples with spacing about 0.208. The count
at each sample uses the original geometric test; visible voxel boundaries are
approximate. Very thin intersections can be missed. Counts 4 and higher share
one white color band, while the integer threshold can select any count up to
the total number of sources. Native transparency and performance depend on
graphics hardware. VTK emits NumPy 2.5 shape-assignment deprecation warnings;
there were no test failures.

Generated media in `media/` are ignored by Git:

- `sandbox_one_light.png`: initial panel and preserved one-light scene.
- `sandbox_three_lights.png`: three edited lights with cones and overlap.
- `sandbox_overlap.png`: overlap-only at threshold 2, including the 3-light core.
- `sandbox_overlap_three.png`: the same scene filtered to threshold 3.
- `sandbox_six_lights.png`: six lights after orbital updates.

Older one-light and superseded experiment media may remain locally. No
pendulum motion, speculative physical equations, or exact mesh intersections
are claimed in this iteration.
