# Simulations

This directory is reserved for simulation drivers that become useful across
experiments. There are no simulations here yet.

Begin with small, explicit calculations inside the relevant `experiment.py`.
Move a driver here only when there is a concrete reuse need. Shared numerical
helpers belong in `src/projection_lab/`; experiment-specific questions,
parameters, and acceptance criteria stay with the experiment.

Future simulations must record their input parameters, sampling rule, seed if
randomness is used, units, convergence settings, and outputs under
`results/<experiment>/`. No dynamic progression field, fluid model, or
gravity simulation is part of the current scaffold.
