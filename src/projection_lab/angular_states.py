"""Exact Experiment 03 states and analytic harmonic references, shared by 03 and 04."""

import math
import numpy as np
from projection_lab.distributions import dipole_biased

AREA = 4.0 * math.pi
BASELINE_L2 = math.sqrt(AREA)
AXIS = np.array([1.0, 0.0, 0.0])

# Minimum values below hold over the entire unit sphere, not just sampled points.
DEFINITIONS = {
    "A": {"group": "rest", "dipole": 0.0, "alpha": 0.0, "beta": 0.0, "minimum": 1.0, "formula": "1"},
    "B": {"group": "rest", "dipole": 0.0, "alpha": 0.8, "beta": 0.0, "minimum": 0.6, "formula": "1 + 0.8*q_z"},
    "C": {"group": "rest", "dipole": 0.0, "alpha": 0.0, "beta": 0.4, "minimum": 0.6, "formula": "1 + 0.4*q_xy"},
    "D": {"group": "rest", "dipole": 0.0, "alpha": 0.8, "beta": 0.4, "minimum": 0.2, "formula": "1 + 0.8*q_z + 0.4*q_xy"},
    "E": {"group": "moving", "dipole": 0.5, "alpha": 0.0, "beta": 0.0, "minimum": 0.5, "formula": "1 + 0.5*n_x"},
    "F": {"group": "moving", "dipole": 0.5, "alpha": 0.8, "beta": 0.0, "minimum": 0.1, "formula": "1 + 0.5*n_x + 0.8*q_z"},
    "G": {"group": "moving", "dipole": 0.5, "alpha": 0.0, "beta": 0.4, "minimum": 167/320, "formula": "1 + 0.5*n_x + 0.4*q_xy"},
}


def construct_states(directions: np.ndarray) -> dict[str, np.ndarray]:
    """Evaluate the stated polynomials directly, with no moment correction."""
    directions = np.asarray(directions, dtype=float)
    # The existing dipole utility validates finite unit directions.
    baseline = dipole_biased(directions, AREA, AXIS, 0.0)
    q_z = 0.5 * (3.0 * directions[:, 2]**2 - 1.0)
    q_xy = directions[:, 0]**2 - directions[:, 1]**2
    states = {}
    for label, spec in DEFINITIONS.items():
        rho = baseline + spec["dipole"] * directions[:, 0] + spec["alpha"] * q_z + spec["beta"] * q_xy
        if not np.all(np.isfinite(rho)) or np.any(rho < 0):
            raise ValueError(f"State {label} is not nonnegative; no clipping is permitted.")
        states[label] = rho
    return states


def analytic_coefficients(spec: dict, l_max: int) -> dict[tuple[int, int], complex]:
    """Independent coefficients in normalized complex, Condon-Shortley harmonics."""
    values = {(ell, m): 0j for ell in range(l_max + 1) for m in range(-ell, ell + 1)}
    values[0, 0] = complex(BASELINE_L2)
    values[1, -1] = complex(spec["dipole"] * math.sqrt(2 * math.pi / 3))
    values[1, 1] = -values[1, -1]
    values[2, 0] = complex(spec["alpha"] * math.sqrt(4 * math.pi / 5))
    values[2, -2] = values[2, 2] = complex(spec["beta"] * math.sqrt(8 * math.pi / 15))
    return values

