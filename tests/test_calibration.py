"""Independent analytic and numerical checks for the c=1 calibration.

Finite sphere quadrature is tested against continuum moments. Discrete beams
are separate point measures, whose weights must never receive a 4*pi factor.
"""

import numpy as np
import pytest

from projection_lab.analysis import (
    compare_values,
    directional_moments,
    pairwise_invariant,
    sum_null_momenta,
)
from projection_lab.distributions import dipole_biased, isotropic, opposing_directions
from projection_lab.relativity import (
    four_vector,
    minkowski_norm_squared,
    opposing_beam_invariant,
)
from projection_lab.sphere import integration_weights, uniform_directions


SPHERE_AREA = 4.0 * np.pi
X_AXIS = np.array([1.0, 0.0, 0.0])


@pytest.mark.parametrize("count", [1, 100, 500, 2000, 10000])
def test_sphere_quadrature_has_unit_directions_and_full_solid_angle(count):
    directions = uniform_directions(count)
    weights = integration_weights(count)
    assert directions.shape == (count, 3)
    assert weights.shape == (count,)
    assert np.all(np.isfinite(directions))
    assert np.all(weights > 0.0)
    np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1.0, atol=1e-14)
    assert weights.sum() == pytest.approx(SPHERE_AREA, rel=1e-14)
    np.testing.assert_array_equal(uniform_directions(count), directions)


def test_isotropic_sphere_converges_to_positive_rest_mass():
    residuals = []
    for count in (100, 500, 2000, 10000):
        directions = uniform_directions(count)
        rho = isotropic(directions, SPHERE_AREA)
        np.testing.assert_allclose(rho, 1.0, rtol=1e-14)
        a, b = directional_moments(directions, rho, integration_weights(count))
        mass_squared = minkowski_norm_squared(four_vector(a, b))
        assert a == pytest.approx(SPHERE_AREA, rel=1e-13)
        assert mass_squared > 0.0
        assert np.sqrt(mass_squared) == pytest.approx(a, rel=1e-4)
        residuals.append(np.linalg.norm(b) / a)

    # A non-symmetrized finite quadrature may oscillate with N. Require overall
    # improvement and fine-grid accuracy, without demanding monotonic samples.
    assert residuals[-1] < 1e-5
    assert residuals[-1] < 0.05 * residuals[0]


def test_fully_aligned_null_contributions_remain_massless():
    directions = np.tile(X_AXIS, (4, 1))
    contributions = np.array([0.0, 0.1, 0.3, 0.6]) * SPHERE_AREA
    a, b = sum_null_momenta(directions, contributions)
    assert a == pytest.approx(SPHERE_AREA)
    np.testing.assert_allclose(b, [a, 0.0, 0.0], atol=1e-14)
    assert minkowski_norm_squared(four_vector(a, b)) == pytest.approx(0.0, abs=1e-12)
    assert pairwise_invariant(directions, contributions) == pytest.approx(0.0, abs=1e-14)


@pytest.mark.parametrize("p_minus", np.linspace(1.0, 0.0, 21))
def test_two_beam_sweep_matches_exact_invariant(p_minus):
    directions, contributions = opposing_directions(X_AXIS, 1.0, p_minus)
    a, b = sum_null_momenta(directions, contributions)
    assert a == pytest.approx(1.0 + p_minus, abs=1e-14)
    np.testing.assert_allclose(b, [1.0 - p_minus, 0.0, 0.0], atol=1e-14)
    expected = 4.0 * p_minus
    assert opposing_beam_invariant(1.0, p_minus) == pytest.approx(expected, abs=1e-14)
    assert minkowski_norm_squared(four_vector(a, b)) == pytest.approx(expected, abs=1e-14)
    assert pairwise_invariant(directions, contributions) == pytest.approx(expected, abs=1e-14)


@pytest.mark.parametrize("bias", [-0.95, -0.5, 0.0, 0.5, 0.95])
def test_smooth_dipole_matches_continuum_analytic_moments(bias):
    directions = uniform_directions(10000)
    rho = dipole_biased(directions, SPHERE_AREA, X_AXIS, bias)
    np.testing.assert_allclose(rho, 1.0 + bias * directions[:, 0], atol=1e-14)
    assert np.all(rho >= 0.0)
    a, b = directional_moments(directions, rho, integration_weights(len(directions)))
    assert a / SPHERE_AREA == pytest.approx(1.0, abs=1e-5)
    np.testing.assert_allclose(b / SPHERE_AREA, [bias / 3.0, 0.0, 0.0], atol=1e-5)
    mass = np.sqrt(minkowski_norm_squared(four_vector(a, b)))
    assert mass / SPHERE_AREA == pytest.approx(np.sqrt(1.0 - bias**2 / 9.0), abs=2e-5)


def test_density_quadrature_agrees_with_explicit_integrated_contributions():
    # The six octahedron directions integrate this constant density exactly.
    directions = np.concatenate((np.eye(3), -np.eye(3)))
    weights = np.full(6, SPHERE_AREA / 6.0)
    rho = np.full(6, 2.0)
    a, b = directional_moments(directions, rho, weights)
    point_a, point_b = sum_null_momenta(directions, rho * weights)
    assert a == pytest.approx(2.0 * SPHERE_AREA)
    assert point_a == pytest.approx(a)
    np.testing.assert_allclose(b, 0.0, atol=1e-14)
    np.testing.assert_allclose(point_b, b, atol=1e-14)


def test_two_perpendicular_beams_have_known_positive_invariant():
    directions = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    contributions = np.array([2.0, 3.0])
    a, b = sum_null_momenta(directions, contributions)
    # (5, 2, 3, 0) has norm 25 - 4 - 9 = 12.
    assert minkowski_norm_squared(four_vector(a, b)) == pytest.approx(12.0)
    assert pairwise_invariant(directions, contributions) == pytest.approx(12.0)


@pytest.mark.parametrize("block_size", [1, 4, 256])
def test_pairwise_mass_matches_direct_total_for_seeded_states(block_size):
    rng = np.random.default_rng(1487)
    directions = rng.normal(size=(11, 3))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    contributions = rng.uniform(0.0, 2.0, len(directions))
    a, b = sum_null_momenta(directions, contributions)
    expected = minkowski_norm_squared(four_vector(a, b))
    assert expected > 0.0
    assert pairwise_invariant(directions, contributions, block_size=block_size) == pytest.approx(
        expected, rel=1e-13
    )


def test_pairwise_mass_resolves_a_nearly_collinear_state():
    # This angle stays above the float64 cancellation floor of the explicit
    # 1 - dot(n_i, n_j) formula used in the calibration.
    angle = 1e-3
    directions = np.array([[1.0, 0.0, 0.0], [np.cos(angle), np.sin(angle), 0.0]])
    expected = 4.0 * np.sin(angle / 2.0) ** 2
    result = pairwise_invariant(directions, np.ones(2))
    assert result > 0.0
    assert result == pytest.approx(expected, rel=1e-9, abs=0.0)


def test_rotating_and_rescaling_a_state_preserves_physical_relationships():
    directions = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]])
    contributions = np.array([0.25, 2.0, 1.5])
    angle = 0.713
    rotation = np.array(
        [[np.cos(angle), -np.sin(angle), 0.0], [np.sin(angle), np.cos(angle), 0.0], [0.0, 0.0, 1.0]]
    )
    scale = 7.5
    a, b = sum_null_momenta(directions, contributions)
    rotated_a, rotated_b = sum_null_momenta(directions @ rotation.T, contributions * scale)
    assert rotated_a == pytest.approx(a * scale)
    np.testing.assert_allclose(rotated_b, (rotation @ b) * scale, atol=1e-13)
    original_mass_squared = minkowski_norm_squared(four_vector(a, b))
    rotated_mass_squared = minkowski_norm_squared(four_vector(rotated_a, rotated_b))
    assert rotated_mass_squared == pytest.approx(original_mass_squared * scale**2, rel=1e-13)


def test_zero_content_is_empty_and_zero_relative_error_is_undefined():
    a, b = sum_null_momenta(np.array([X_AXIS, -X_AXIS]), np.zeros(2))
    assert a == 0.0
    np.testing.assert_array_equal(b, np.zeros(3))
    assert minkowski_norm_squared(four_vector(a, b)) == 0.0
    comparison = compare_values(0.0, 0.0, atol=1e-12, rtol=1e-8)
    assert comparison["relative_error"] is None
    assert comparison["absolute_error"] == 0.0
    assert comparison["passed"]


def test_comparison_reports_errors_and_uses_explicit_tolerances():
    comparison = compare_values(2.02, 2.0, atol=0.0, rtol=0.011)
    assert comparison["actual"] == 2.02
    assert comparison["expected"] == 2.0
    assert comparison["absolute_error"] == pytest.approx(0.02)
    assert comparison["relative_error"] == pytest.approx(0.01)
    assert comparison["passed"]
    assert not compare_values(2.02, 2.0, atol=0.0, rtol=0.009)["passed"]
    zero_reference = compare_values(1e-9, 0.0, atol=1e-8, rtol=0.0)
    assert zero_reference["relative_error"] is None
    assert zero_reference["absolute_error"] == 1e-9
    assert zero_reference["passed"]
    assert not compare_values(1e-7, 0.0, atol=1e-8, rtol=1.0)["passed"]


def test_minkowski_norm_keeps_signed_spacelike_result():
    assert minkowski_norm_squared(np.array([1.0, 2.0, 0.0, 0.0])) == -3.0


@pytest.mark.parametrize("count", [0, -1, 2.5, True])
@pytest.mark.parametrize("sampler", [uniform_directions, integration_weights])
def test_sphere_sampling_rejects_invalid_counts(sampler, count):
    with pytest.raises((ValueError, TypeError)):
        sampler(count)


@pytest.mark.parametrize("bad_total", [-1.0, np.nan, np.inf])
def test_distributions_reject_negative_or_nonfinite_content(bad_total):
    directions = np.array([X_AXIS, -X_AXIS])
    with pytest.raises(ValueError):
        isotropic(directions, bad_total)
    with pytest.raises(ValueError):
        dipole_biased(directions, bad_total, X_AXIS, 0.5)
    with pytest.raises(ValueError):
        opposing_directions(X_AXIS, bad_total, 1.0)
    with pytest.raises(ValueError):
        opposing_beam_invariant(1.0, bad_total)


@pytest.mark.parametrize("bias", [-1.01, 1.01, np.nan, np.inf])
def test_dipole_rejects_invalid_bias(bias):
    with pytest.raises(ValueError):
        dipole_biased(np.array([X_AXIS, -X_AXIS]), SPHERE_AREA, X_AXIS, bias)


@pytest.mark.parametrize("axis", [np.zeros(3), [2.0, 0.0, 0.0], [1.0, 0.0], [np.nan, 0.0, 0.0]])
def test_directional_distributions_require_a_finite_unit_axis(axis):
    with pytest.raises(ValueError):
        opposing_directions(np.asarray(axis), 1.0, 1.0)
    with pytest.raises(ValueError):
        dipole_biased(np.array([X_AXIS]), SPHERE_AREA, np.asarray(axis), 0.5)


@pytest.mark.parametrize(
    "directions, contributions",
    [
        ([[2.0, 0.0, 0.0]], [1.0]),
        ([[np.nan, 0.0, 0.0]], [1.0]),
        ([[1.0, 0.0]], [1.0]),
        ([[1.0, 0.0, 0.0]], [-1.0]),
        ([[1.0, 0.0, 0.0]], [np.inf]),
        ([[1.0, 0.0, 0.0]], [1.0, 2.0]),
        ([[1.0, 0.0, 0.0]], [[1.0]]),
    ],
)
def test_discrete_sums_reject_invalid_directional_states(directions, contributions):
    with pytest.raises(ValueError):
        sum_null_momenta(np.asarray(directions), np.asarray(contributions))
    with pytest.raises(ValueError):
        pairwise_invariant(np.asarray(directions), np.asarray(contributions))


@pytest.mark.parametrize(
    "rho, weights",
    [([-1.0, 1.0], [2.0 * np.pi, 2.0 * np.pi]), ([1.0, 1.0], [-1.0, SPHERE_AREA + 1.0]),
     ([np.nan, 1.0], [2.0 * np.pi, 2.0 * np.pi]), ([1.0, 1.0], [np.inf, 1.0]),
     ([1.0], [2.0 * np.pi, 2.0 * np.pi]), ([1.0, 1.0], [SPHERE_AREA])],
)
def test_density_moments_reject_invalid_values_or_mismatched_shapes(rho, weights):
    with pytest.raises(ValueError):
        directional_moments(np.array([X_AXIS, -X_AXIS]), np.asarray(rho), np.asarray(weights))


@pytest.mark.parametrize("q", [[1.0, 0.0, 0.0], [np.nan, 0.0, 0.0, 0.0], [[1.0, 0.0, 0.0, 0.0]]])
def test_minkowski_norm_rejects_nonfinite_or_malformed_four_vectors(q):
    with pytest.raises(ValueError):
        minkowski_norm_squared(np.asarray(q))


@pytest.mark.parametrize(
    "actual, expected, atol, rtol",
    [(np.nan, 1.0, 0.0, 0.0), (1.0, np.inf, 0.0, 0.0), (1.0, 1.0, -1.0, 0.0),
     (1.0, 1.0, 0.0, -1.0), (1.0, 1.0, np.inf, 0.0)],
)
def test_comparison_rejects_nonfinite_values_and_invalid_tolerances(actual, expected, atol, rtol):
    with pytest.raises(ValueError):
        compare_values(actual, expected, atol=atol, rtol=rtol)
