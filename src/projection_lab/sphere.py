"""Deterministic sphere sampling and planned coordinate helpers.

Directions are unit Cartesian vectors, shape (N, 3). Solid-angle quadrature
weights have shape (N,), are nonnegative, and sum to 4*pi. They are geometric
weights, not directional momentum contributions. Angles are in radians.
"""

from __future__ import annotations

from numbers import Integral

import numpy as np
from numpy.typing import NDArray


def _sample_count(count: int) -> int:
    if isinstance(count, (bool, np.bool_)) or not isinstance(count, Integral):
        raise ValueError("count must be a positive integer.")
    if count <= 0:
        raise ValueError("count must be a positive integer.")
    return int(count)


def uniform_directions(count: int) -> NDArray[np.float64]:
    """Return (count, 3) unit directions from a midpoint Fibonacci sphere.

    Midpoint z levels and a golden-angle azimuth give approximately equal-area
    samples. The points are deliberately not paired, balanced, or randomized:
    finite-resolution first moments have quadrature error. This rule does not
    guarantee monotonic error reduction for every integrand and sample count.
    """
    count = _sample_count(count)
    indices = np.arange(count, dtype=np.float64)
    z = 1.0 - 2.0 * (indices + 0.5) / count
    phi = indices * (np.pi * (3.0 - np.sqrt(5.0)))
    radius = np.sqrt(1.0 - z * z)
    return np.column_stack((radius * np.cos(phi), radius * np.sin(phi), z))


def integration_weights(count: int) -> NDArray[np.float64]:
    """Return equal solid-angle weights 4*pi/count, with shape (count,).

    These weights are only for the approximately uniform sampling rule;
    nonuniform samplers will need their own matching quadrature weights.
    """
    count = _sample_count(count)
    return np.full(count, 4.0 * np.pi / count, dtype=np.float64)


def spherical_to_cartesian(
    theta: NDArray[np.float64], phi: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Plan: convert (N,) polar theta and azimuth phi arrays to (N, 3) unit vectors.

    TODO: use theta from +z in [0, pi], phi from +x toward +y in [0, 2*pi).
    """
    raise NotImplementedError("Coordinate conversion is not implemented.")


def cartesian_to_spherical(
    directions: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Plan: convert (N, 3) unit vectors to (theta, phi), each shape (N,).

    TODO: check unit lengths and document an azimuth convention at the poles.
    """
    raise NotImplementedError("Coordinate conversion is not implemented.")
