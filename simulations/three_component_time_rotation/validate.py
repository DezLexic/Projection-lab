"""Independent Clifford products and checks of the actual scene geometry.

Run with the visualization environment. Fails nonzero on any violated identity.
No experiment modules or retained research outputs are used.
"""

import json
import numpy as np
from manim import ValueTracker, ThreeDCamera
from scenes import (
    COEFFICIENTS, TIME_MAGNITUDE, PLANE_AXES, plane_point,
    number, progression_tile, rotation_plane, sector_coefficients,
)

TOL = 1e-11
METRIC = (1, -1, -1, -1)  # bit order: t, x, y, z


def blade(mask):
    result = np.zeros(16)
    result[mask] = 1
    return result


def product(a, b):
    """Full Cl(1,3) product via swaps and diagonal metric, independently of scene."""
    out = np.zeros(16)
    for left in np.flatnonzero(a):
        for right in np.flatnonzero(b):
            sign = 1
            for i in range(4):
                if left & (1 << i):
                    swaps = (int(right) & ((1 << i) - 1)).bit_count()
                    sign *= (-1) ** swaps
                    if right & (1 << i):
                        sign *= METRIC[i]
            out[left ^ right] += sign * a[left] * b[right]
    return out


def check():
    errors = {}

    def close(name, actual, expected):
        error = float(np.max(np.abs(np.asarray(actual) - expected)))
        errors[name] = max(errors.get(name, 0), error)
        if not np.isfinite(error) or error > TOL:
            raise AssertionError(f"{name}: {error} > {TOL}")

    one, I = blade(0), blade(15)
    et, ex, ey, ez = [blade(1 << i) for i in range(4)]
    K = [product(et, v) for v in (ex, ey, ez)]
    J = [product(ey, ez), product(ez, ex), product(ex, ey)]
    close("I_squared", product(I, I), -one)
    for i in range(3):
        close("K_squared", product(K[i], K[i]), one)
        close("J_squared", product(J[i], J[i]), -one)
        close("I_K_to_J", product(I, K[i]), J[i])
        close("I_J_to_minus_K", product(I, J[i]), -K[i])
        close("quaternion_cyclic_product", product(J[i], J[(i + 1) % 3]), J[(i + 2) % 3])
        close("quaternion_anticommutator", product(J[i], J[(i + 1) % 3]) + product(J[(i + 1) % 3], J[i]), np.zeros(16))
    close("ijk", product(product(J[0], J[1]), J[2]), -one)
    close("fixed_input_norm", COEFFICIENTS @ COEFFICIENTS, TIME_MAGNITUDE ** 2)

    # Include signed coefficients, axis-aligned states, nonunit magnitudes, zero.
    examples = [COEFFICIENTS, np.array([-.3, .4, -1.2]),
                np.array([2., 0., 0.]), np.zeros(3)]
    for coefficients in examples:
        progression = sum(c * k for c, k in zip(coefficients, K))
        rotation = sum(c * j for c, j in zip(coefficients, J))
        close("quaternion_square_toy", product(rotation, rotation), -(coefficients @ coefficients) * one)
        for theta in np.linspace(0, np.pi / 2, 1001):
            p, r = sector_coefficients(theta, coefficients)
            state = sum(c * k for c, k in zip(p, K)) + sum(c * j for c, j in zip(r, J))
            exponential = np.cos(theta) * one + np.sin(theta) * I
            close("six_coefficient_norm", p @ p + r @ r, coefficients @ coefficients)
            close("pseudoscalar_interpolation", state, product(exponential, progression))
            # This square is NOT fixed. Prevent confusing coefficient norm with it.
            expected_square = (coefficients @ coefficients) * (np.cos(2 * theta) * one + np.sin(2 * theta) * I)
            close("bivector_square", product(state, state), expected_square)
        p, r = sector_coefficients(0, coefficients)
        close("progression_endpoint", p, coefficients)
        close("initial_rotation_zero", r, np.zeros(3))
        p, r = sector_coefficients(np.pi / 2, coefficients)
        close("final_progression_zero", p, np.zeros(3))
        close("rotation_endpoint", r, coefficients)

    theta = ValueTracker(0)
    center = np.array([.2, -.3, .1])
    planes = [rotation_plane(i, theta, center) for i in range(3)]
    tiles = [progression_tile(i, theta, 0) for i in range(3)]
    camera = ThreeDCamera()
    readout = number(lambda: theta.get_value(), 0, 0)
    readout.fixed_camera = camera
    camera.add_fixed_in_frame_mobjects(readout)
    ids = [id(p) for p in planes]
    for angle in np.linspace(0, np.pi / 2, 181):
        theta.set_value(angle)
        readout.update()
        assert all(glyph in camera.fixed_in_frame_mobjects for glyph in readout.get_family())
        # Only the current glyph family should be retained by this isolated camera.
        assert len(camera.fixed_in_frame_mobjects) == len(readout.get_family())
        for i, tile in enumerate(tiles):
            tile.update()
            weight = np.cos(angle) * COEFFICIENTS[i]
            close("actual_progression_tile_alpha", tile[0].get_fill_opacity(), .23 * weight)
            close("actual_progression_arrow_alpha", tile[2][0].get_stroke_opacity(), weight)
        for i, plane in enumerate(planes):
            plane.update()
            disk, rim, tips = plane
            weight = np.sin(angle) * COEFFICIENTS[i]
            close("actual_disk_alpha", disk.get_fill_opacity(), .20 * weight)
            close("actual_rim_alpha", rim.get_stroke_opacity(), weight)
            close("actual_tip_alpha", tips[0].get_fill_opacity(), weight)
            for part in (disk, rim, *tips):
                close("actual_complementary_plane", (part.get_all_points() - center)[:, i], 0)
            u, v = PLANE_AXES[i]
            close("oriented_plane_normal", np.cross(np.eye(3)[u], np.eye(3)[v]), np.eye(3)[i])
            for alpha in np.linspace(0, 2 * np.pi, 17):
                point = plane_point(i, alpha)
                close("plane_circle_radius", np.linalg.norm(point), 1.8)
                close("plane_coordinate", point[i], 0)
    assert ids == [id(p) for p in planes]
    report = {"status": "PASS", "tolerance": TOL, "theta_samples_per_state": 1001,
              "coefficient_states": len(examples), "actual_geometry_angles": 181,
              "coefficients": COEFFICIENTS.tolist(), "maximum_absolute_errors": errors}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    check()
