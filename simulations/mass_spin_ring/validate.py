"""Deterministic checks, including the same Manim arrows used by the scenes."""

import json

import numpy as np
from manim import ValueTracker

from model import ARROW_COUNT, basis, channels, circulation, directional_state, weight
from scenes import point, ring_field

TOLERANCE = 1e-11


def validate():
    theta_values = np.linspace(0, np.pi / 2, 1001)
    alpha = np.linspace(0, 2 * np.pi, ARROW_COUNT, endpoint=False)
    radial, tangent = basis(alpha)
    errors = {name: 0.0 for name in (
        "conserved_magnitude", "cartesian_rotation", "net_vector",
        "circulation_quadrature", "weight_modulus", "arrow_length", "arrow_tail",
        "arrow_direction",
    )}
    for m0 in (0.25, 1.0, 2.75):
        for theta in theta_values:
            m, s = channels(theta, m0)
            q = directional_state(alpha, theta, m0)
            # Independent Cartesian rotation reference, not the local-basis sum.
            expected = m0 * np.column_stack((np.cos(alpha + theta), np.sin(alpha + theta)))
            errors["conserved_magnitude"] = max(errors["conserved_magnitude"],
                abs((m * m + s * s) / m0**2 - 1),
                float(np.max(np.abs(np.linalg.norm(q, axis=1) / m0 - 1))))
            errors["cartesian_rotation"] = max(errors["cartesian_rotation"],
                float(np.max(np.abs(q - expected))))
            errors["net_vector"] = max(errors["net_vector"],
                float(np.linalg.norm(q.sum(axis=0) * 2 * np.pi / ARROW_COUNT)))
            for radius in (0.5, 1.0, 2.0):
                integral = np.sum(q * tangent) * radius * 2 * np.pi / ARROW_COUNT
                errors["circulation_quadrature"] = max(errors["circulation_quadrature"],
                    abs(integral - circulation(theta, radius, m0)))
            errors["weight_modulus"] = max(errors["weight_modulus"],
                abs(abs(weight(theta, m0)) - np.exp(-m)))
        np.testing.assert_allclose(directional_state(alpha, 0, m0), m0 * radial, atol=TOLERANCE)
        np.testing.assert_allclose(directional_state(alpha, np.pi / 2, m0), m0 * tangent, atol=TOLERANCE)
        np.testing.assert_allclose(weight(0, m0), np.exp(-m0), atol=TOLERANCE)
        np.testing.assert_allclose(weight(np.pi / 2, m0), np.exp(1j * m0), atol=TOLERANCE)

    m, s = channels(np.pi / 4)
    np.testing.assert_allclose([m, s], [1 / np.sqrt(2)] * 2, atol=TOLERANCE)
    if not np.all(np.diff(np.abs(weight(theta_values))) >= 0):
        raise AssertionError("|W| must increase as attenuation decreases")

    # Validate persistent rendered objects, not merely the formula they depict.
    tracker = ValueTracker(0)
    arrows = ring_field(tracker, point(-3.65, -0.2), radius=1.95)[1]
    identities = [id(arrow) for arrow in arrows]
    tails = np.array([arrow.get_start().copy() for arrow in arrows])
    for theta in np.linspace(0, np.pi / 2, 181):
        tracker.set_value(theta)
        arrows.update(0)
        vectors = np.array([arrow.get_end() - arrow.get_start() for arrow in arrows])
        errors["arrow_length"] = max(errors["arrow_length"],
            float(np.max(np.abs(np.linalg.norm(vectors, axis=1) - 0.36))))
        errors["arrow_tail"] = max(errors["arrow_tail"],
            float(np.max(np.abs(np.array([arrow.get_start() for arrow in arrows]) - tails))))
        expected = np.column_stack((np.cos(alpha + theta), np.sin(alpha + theta)))
        errors["arrow_direction"] = max(errors["arrow_direction"],
            float(np.max(np.abs(vectors[:, :2] / 0.36 - expected))))
    if identities != [id(arrow) for arrow in arrows]:
        raise AssertionError("Ring arrows were replaced")

    # Independent polygon approximation to the line integral converges to 2πR m0.
    polygon_errors = []
    for n in (32, 64, 128, 256, 512):
        angles = np.arange(n) * 2 * np.pi / n
        positions = np.column_stack((np.cos(angles), np.sin(angles)))
        displacements = np.roll(positions, -1, axis=0) - positions
        q = directional_state(angles, np.pi / 2)
        polygon_errors.append(abs(float(np.sum(q * displacements)) - 2 * np.pi))
    if not all(a / b > 3.9 for a, b in zip(polygon_errors, polygon_errors[1:])):
        raise AssertionError("Polygon circulation did not converge quadratically")
    for name, error in errors.items():
        if error > TOLERANCE:
            raise AssertionError(f"{name}: {error} > {TOLERANCE}")
    return {"status": "PASS", "tolerance": TOLERANCE, "theta_samples": 1001,
            "rendered_arrow_states": 181, "arrow_count": ARROW_COUNT,
            "max_errors": errors, "polygon_circulation_errors": polygon_errors,
            "scope": "Implementation checks for a dimensionless toy; no physical claim."}


if __name__ == "__main__":
    print(json.dumps(validate(), indent=2, allow_nan=False))
