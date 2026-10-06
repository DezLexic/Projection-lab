# Simulations

This directory holds isolated visualization toys and is also reserved for
simulation drivers that become useful across experiments.

- [Shadow sandbox](overlapping_projections/README.md): editable point lights,
  a fixed opaque sphere, tangent rays, analytical shadows, sampled overlap
  volumes, and orbital playback with independent camera controls.
- [Mass-like / spin-like ring](mass_spin_ring/README.md): a speculative Manim
  visualization of two projections of a fixed magnitude. It is not a numbered
  physics experiment; its local rendered media are ignored by Git.
- [Three-component time / rotation](three_component_time_rotation/README.md):
  a speculative 3D Manim visualization mapping three directional time-space
  coefficients to complementary spatial rotation planes via pseudoscalar mixing.
  It supplies no physical mass, spin, or Wick-rotation derivation.

Begin with small, explicit calculations inside the relevant `experiment.py`.
Move a driver here only when there is a concrete reuse need. Shared numerical
helpers belong in `src/projection_lab/`; experiment-specific questions,
parameters, and acceptance criteria stay with the experiment.

Future simulations must record their input parameters, sampling rule, seed if
randomness is used, units, convergence settings, and outputs under
`results/<experiment>/`. No dynamic progression field, fluid model, or
gravity simulation is part of the current scaffold.
