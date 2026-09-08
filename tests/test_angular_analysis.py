"""Independent analytic controls for angular decomposition and sphere distances."""

import math

import numpy as np
import pytest

from projection_lab.analysis import angular_power, distribution_distance, spherical_harmonic_coefficients
from projection_lab.sphere import integration_weights, uniform_directions


AREA = 4.0 * math.pi
# Fixed before measurement; applies to coefficients normalized by sqrt(4*pi).
COEFFICIENT_ATOL = 1e-5 * math.sqrt(AREA)


@pytest.fixture(scope="module")
def sphere():
    return uniform_directions(10000), integration_weights(10000)


@pytest.fixture(scope="module")
def exact_sphere():
    """Independent quadrature exact for these low-degree harmonic products.

    This is solely an API convention control; experiment measurements continue
    to use their unchanged, unsymmetrized Fibonacci sphere.
    """
    z_nodes, z_weights = np.polynomial.legendre.leggauss(12)
    phi_nodes = np.arange(24) * 2.0 * math.pi / 24
    z, phi = np.meshgrid(z_nodes, phi_nodes, indexing="ij")
    radius = np.sqrt(1.0 - z**2)
    directions = np.column_stack((
        (radius * np.cos(phi)).ravel(), (radius * np.sin(phi)).ravel(), z.ravel(),
    ))
    weights = np.repeat(z_weights, 24) * (2.0 * math.pi / 24)
    return directions, weights


def _assert_coefficients(actual, expected, *, atol=COEFFICIENT_ATOL):
    assert set(actual) == {(ell, m) for ell in range(7) for m in range(-ell, ell + 1)}
    for mode, coefficient in actual.items():
        assert coefficient == pytest.approx(expected.get(mode, 0j), abs=atol, rel=0)


def test_constant_density_has_only_monopole(sphere):
    directions, weights = sphere
    coefficients = spherical_harmonic_coefficients(directions, np.ones(len(directions)), weights)
    _assert_coefficients(coefficients, {(0, 0): math.sqrt(AREA)})
    powers = angular_power(coefficients)
    assert powers[0] == pytest.approx(AREA, abs=1e-12, rel=0)
    for ell in range(1, 7):
        assert 0 <= powers[ell] <= (2 * ell + 1) * COEFFICIENT_ATOL**2


@pytest.mark.parametrize("pattern", ["q_z", "q_xy", "dipole_x", "mixed"])
def test_independent_quadrupole_and_dipole_coefficients(exact_sphere, pattern):
    directions, weights = exact_sphere
    x, y, z = directions.T
    alpha, beta, bias = 0.4, 0.25, 0.2
    rho = np.ones(len(directions))
    expected = {(0, 0): math.sqrt(AREA)}
    if pattern in ("q_z", "mixed"):
        rho += alpha * 0.5 * (3.0 * z**2 - 1.0)
        expected[(2, 0)] = alpha * math.sqrt(AREA / 5.0)
    if pattern in ("q_xy", "mixed"):
        rho += beta * (x**2 - y**2)
        expected[(2, -2)] = beta * math.sqrt(8.0 * math.pi / 15.0)
        expected[(2, 2)] = beta * math.sqrt(8.0 * math.pi / 15.0)
    if pattern in ("dipole_x", "mixed"):
        rho += bias * x
        expected[(1, -1)] = bias * math.sqrt(2.0 * math.pi / 3.0)
        expected[(1, 1)] = -bias * math.sqrt(2.0 * math.pi / 3.0)
    assert np.min(rho) >= 0
    coefficients = spherical_harmonic_coefficients(directions, rho, weights)
    _assert_coefficients(coefficients, expected, atol=1e-12)
    powers = angular_power(coefficients)
    for ell in range(7):
        reference = sum(abs(value)**2 for (degree, _), value in expected.items() if degree == ell)
        assert powers[ell] == pytest.approx(reference, abs=1e-5 * AREA, rel=0)


def test_complex_harmonic_phase_resolves_y_dipole(exact_sphere):
    directions, weights = exact_sphere
    amplitude = 0.3
    coefficients = spherical_harmonic_coefficients(directions, 1.0 + amplitude * directions[:, 1], weights)
    expected = {
        (0, 0): math.sqrt(AREA),
        (1, -1): 1j * amplitude * math.sqrt(2.0 * math.pi / 3.0),
        (1, 1): 1j * amplitude * math.sqrt(2.0 * math.pi / 3.0),
    }
    _assert_coefficients(coefficients, expected, atol=1e-12)


def test_fibonacci_quadrupole_leakage_is_retained_and_converges():
    expected = {(0, 0): math.sqrt(AREA), (2, 0): 0.4 * math.sqrt(AREA / 5.0)}
    residuals = []
    for count in (100, 10000):
        directions, weights = uniform_directions(count), integration_weights(count)
        rho = 1.0 + 0.4 * 0.5 * (3.0 * directions[:, 2]**2 - 1.0)
        coefficients = spherical_harmonic_coefficients(directions, rho, weights)
        residuals.append(max(abs(value - expected.get(mode, 0j)) for mode, value in coefficients.items()))
        assert any(abs(value) > 0 for mode, value in coefficients.items() if mode not in expected)
    # Resolution should improve the entire spectrum substantially; no fitted
    # per-mode cancellation or exact-zero overwrite is used.
    assert residuals[-1] < residuals[0] / 10.0
    powers = angular_power(coefficients)
    assert powers[0] == pytest.approx(AREA, abs=1e-5 * AREA, rel=0)
    assert powers[2] == pytest.approx(0.4**2 * AREA / 5.0, abs=1e-5 * AREA, rel=0)
    assert sum(power for ell, power in powers.items() if ell not in (0, 2)) < 1e-5 * AREA


def test_l2_distance_and_correlation_match_independent_continuum_integrals(sphere):
    directions, weights = sphere
    x, y, z = directions.T
    alpha, beta = 0.4, 0.25
    left = 1.0 + alpha * 0.5 * (3.0 * z**2 - 1.0)
    right = 1.0 + beta * (x**2 - y**2)
    result = distribution_distance(left, right, weights)
    # Orthogonal real quadrupoles: int q_z^2 = 4*pi/5, int q_xy^2 = 16*pi/15.
    q_z_norm_squared = AREA / 5.0
    q_xy_norm_squared = 16.0 * math.pi / 15.0
    expected_distance = math.sqrt(alpha**2 * q_z_norm_squared + beta**2 * q_xy_norm_squared)
    expected_correlation = AREA / math.sqrt(
        (AREA + alpha**2 * q_z_norm_squared) * (AREA + beta**2 * q_xy_norm_squared)
    )
    assert result["l2_distance"] == pytest.approx(expected_distance, abs=1e-5, rel=0)
    assert result["normalized_inner_product"] == pytest.approx(expected_correlation, abs=1e-5, rel=0)
    # On the unit sphere this diagonal quadratic form has axis eigenvalues
    # (-alpha/2-beta, -alpha/2+beta, alpha); the largest absolute one is 0.45.
    continuum_maximum = max(abs(-alpha / 2 - beta), abs(-alpha / 2 + beta), abs(alpha))
    assert result["sampled_max_difference"] <= continuum_maximum
    assert result["sampled_max_difference"] == pytest.approx(continuum_maximum, abs=2e-4, rel=0)
    assert result == distribution_distance(right, left, weights)


def test_distances_preserve_amplitudes_and_report_zero_norm(sphere):
    directions, weights = sphere
    ones = np.ones(len(directions))
    result = distribution_distance(ones, 2.0 * ones, weights)
    assert result["l2_distance"] == pytest.approx(math.sqrt(AREA), abs=1e-12)
    assert result["sampled_max_difference"] == 1.0
    assert result["normalized_inner_product"] == pytest.approx(1.0, abs=1e-15)
    same = distribution_distance(ones, ones, weights)
    assert same["l2_distance"] == same["sampled_max_difference"] == 0.0
    zero = distribution_distance(np.zeros(len(directions)), ones, weights)
    assert zero["normalized_inner_product"] is None
    assert zero["l2_distance"] == pytest.approx(math.sqrt(AREA), abs=1e-12)


def test_harmonics_use_supplied_solid_angle_weights():
    # A six-axis grid with nonuniform weights: its z dipole is known by direct
    # endpoint values Y_10(+z)=-Y_10(-z)=sqrt(3/(4*pi)).
    directions = np.vstack((np.eye(3), -np.eye(3)))
    weights = np.array([1, 1, 2, 1, 1, 0], dtype=float) * AREA / 6.0
    coefficients = spherical_harmonic_coefficients(directions, np.ones(6), weights, l_max=1)
    assert coefficients[(0, 0)] == pytest.approx(math.sqrt(AREA), abs=1e-12)
    assert coefficients[(1, 0)] == pytest.approx(AREA / 3.0 * math.sqrt(3.0 / AREA), abs=1e-12)


def test_power_sums_modulus_squared_including_complex_phase():
    assert angular_power({(0, 0): 3.0 + 4.0j, (2, -2): 1.0j, (2, 2): -2.0}) == {0: 25.0, 2: 5.0}
    assert angular_power({}) == {}


@pytest.mark.parametrize("l_max", [-1, 1.5, True, np.nan, "2"])
def test_invalid_degree_limit_is_rejected(l_max):
    with pytest.raises(ValueError, match="l_max"):
        spherical_harmonic_coefficients(uniform_directions(6), np.ones(6), integration_weights(6), l_max)


@pytest.mark.parametrize("defect", ["negative_density", "nonfinite_density", "negative_weight", "nonfinite_weight", "wrong_weight_sum", "shape", "complex"])
def test_invalid_density_quadrature_is_rejected_by_both_apis(defect):
    directions, weights, rho = uniform_directions(6), integration_weights(6), np.ones(6)
    if defect == "negative_density":
        rho[0] = -1e-14
    elif defect == "nonfinite_density":
        rho[0] = np.inf
    elif defect == "negative_weight":
        weights[0] = -weights[0]
        weights[1] *= 3.0
    elif defect == "nonfinite_weight":
        weights[0] = np.nan
    elif defect == "wrong_weight_sum":
        weights *= 0.5
    elif defect == "shape":
        rho = rho[:-1]
    else:
        rho = rho.astype(complex) + 1e-12j
    with pytest.raises(ValueError):
        spherical_harmonic_coefficients(directions, rho, weights)
    with pytest.raises(ValueError):
        distribution_distance(np.ones(6), rho, weights)


@pytest.mark.parametrize("directions", [np.eye(3) * 2, np.zeros((3, 3)), np.ones((3, 2)), np.full((3, 3), np.nan), np.eye(3, dtype=complex)])
def test_invalid_directions_are_rejected(directions):
    with pytest.raises(ValueError):
        spherical_harmonic_coefficients(directions, np.ones(3), integration_weights(3))


@pytest.mark.parametrize("coefficients", [{(-1, 0): 1}, {(1, 2): 1}, {(True, 0): 1}, {(1, 0.5): 1}, {"00": 1}, {(0, 0): np.nan}, {(0, 0): np.inf * 1j}, {(0, 0): [1, 2]}])
def test_invalid_coefficients_are_rejected(coefficients):
    with pytest.raises(ValueError):
        angular_power(coefficients)
