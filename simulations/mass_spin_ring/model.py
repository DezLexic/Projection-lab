"""Dimensionless toy geometry, independent of Manim and the research package."""

import numpy as np

M0 = 1.0
RADIUS = 1.0
ARROW_COUNT = 32


def channels(theta, m0=M0):
    """Radial and counterclockwise tangential coefficients."""
    return m0 * np.cos(theta), m0 * np.sin(theta)


def basis(alpha):
    alpha = np.asarray(alpha)
    radial = np.stack((np.cos(alpha), np.sin(alpha)), axis=-1)
    tangent = np.stack((-np.sin(alpha), np.cos(alpha)), axis=-1)
    return radial, tangent


def directional_state(alpha, theta, m0=M0):
    radial, tangent = basis(alpha)
    m, s = channels(theta, m0)
    return m * radial + s * tangent


def weight(theta, m0=M0):
    m, s = channels(theta, m0)
    return np.exp(-m + 1j * s)


def circulation(theta, radius=RADIUS, m0=M0):
    return 2 * np.pi * radius * channels(theta, m0)[1]
