"""Planned sphere sampling and coordinate helpers; no numerical implementation.

Directions are unit Cartesian vectors, shape (N, 3). Solid-angle quadrature
weights have shape (N,), are nonnegative, and sum to 4*pi. They are geometric
weights, not directional momentum contributions. Angles are in radians.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


def uniform_directions(count: int) -> NDArray[np.float64]:
    """Plan: return (count, 3) approximately uniform directions on S^2.

    TODO: choose a deterministic sampling rule and reject nonpositive counts.
    Document its quadrature limitations before using it as a convergence test.
    """
    raise NotImplementedError("Sphere sampling is not implemented.")


def integration_weights(count: int) -> NDArray[np.float64]:
    """Plan: return (count,) equal-area weights for uniform_directions(count).

    TODO: normalize to 4*pi. These weights are only for that sampling rule;
    nonuniform samplers will need their own matching quadrature weights.
    """
    raise NotImplementedError("Sphere quadrature weights are not implemented.")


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
