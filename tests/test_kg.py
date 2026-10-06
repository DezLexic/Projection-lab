"""Independent controls for signs, frequencies, initial velocity, and invariants."""
import numpy as np
import pytest
from scipy.special import roots_legendre

from projection_lab.kg import (LABELS, compare, directional_states, dispersion,
    evolve, invariant, match_mass, plane_wave_residual)
from projection_lab.sphere import integration_weights, uniform_directions


def test_continuum_normalization_against_independent_product_quadrature():
    # Gauss-Legendre x uniform azimuth integrates these degree <=6 polynomials
    # independently of the production Fibonacci grid and amplitude fitting.
    z, wz = roots_legendre(12)
    azimuth = np.arange(32)*2*np.pi/32
    zz, pp = np.meshgrid(z, azimuth, indexing='ij')
    directions = np.column_stack((np.sqrt(1-zz.ravel()**2)*np.cos(pp.ravel()),
        np.sqrt(1-zz.ravel()**2)*np.sin(pp.ravel()), zz.ravel()))
    weights = np.repeat(wz*2*np.pi/32, 32)
    states, refs = directional_states(directions, 2.3)
    for label in LABELS:
        a, b, m2 = invariant(directions, states[label], weights)
        assert a == pytest.approx(refs[label]['A'], abs=2e-14)
        np.testing.assert_allclose(b, refs[label]['B'], atol=2e-14, rtol=0)
        assert m2 == pytest.approx(2.3**2, abs=3e-14)
        assert states[label].min() > 0


def test_mass_rescaling_changes_amplitude_only_and_preserves_shape():
    n, w = uniform_directions(500), integration_weights(500)
    states, _ = directional_states(n)
    for rho in states.values():
        fitted = match_mass(n, rho, w, 1.7)
        assert np.std(fitted/rho) < 1e-15
        assert invariant(n, fitted, w)[2] == pytest.approx(1.7**2, abs=3e-14)


@pytest.mark.parametrize('mass', [0., .7, 2.])
def test_traveling_plane_wave_solution_velocity_energy_and_sign(mass):
    length, size = 2*np.pi, 128
    x = np.arange(size)*length/size
    times = np.linspace(0, 3, 23)
    k, omega = 3., np.sqrt(9+mass**2)
    f = np.exp(1j*k*x)
    run = evolve(f, -1j*omega*f, length, times, mass**2)
    exact = np.exp(1j*(k*x[None, :]-omega*times[:, None]))
    np.testing.assert_allclose(run['phi'], exact, atol=8e-15, rtol=0)
    # Differentiation amplifies roundoff in the sampled exp(i*k*x) by the
    # largest resolved frequency (~64), including tiny high-frequency modes.
    np.testing.assert_allclose(run['pi'], -1j*omega*exact, atol=2e-13, rtol=0)
    np.testing.assert_allclose(run['energy'], length*omega**2, atol=2e-13, rtol=0)


def test_massless_zero_mode_has_linear_motion_and_correct_energy():
    t = np.array([0., .5, 3.])
    run = evolve(np.full(64, 2.), np.full(64, -.3), 10., t, 0.)
    np.testing.assert_allclose(run['phi'], np.broadcast_to((2-.3*t)[:, None], (3, 64)), atol=1e-15)
    np.testing.assert_allclose(run['pi'], -.3, atol=1e-15)
    np.testing.assert_allclose(run['energy'], .45, atol=1e-15)


def test_second_difference_residual_converges_but_detects_wrong_mass():
    coarse = plane_wave_residual(1.2, 1., 1., .08)
    fine = plane_wave_residual(1.2, 1., 1., .04)
    assert np.max(abs(fine))/np.max(abs(coarse)) == pytest.approx(.25, rel=.003)
    wrong = plane_wave_residual(1.2, 1., 1.05**2, .002)
    assert np.max(abs(wrong)) == pytest.approx(1.05**2-1, abs=2e-6)


def test_solver_composes_exactly_and_mass_is_observable():
    x = np.arange(64)*2*np.pi/64
    f, v = np.cos(x)+.3*np.sin(2*x), .2*np.sin(3*x)
    first = evolve(f, v, 2*np.pi, [.7], 1.)
    second = evolve(first['phi'][0], first['pi'][0], 2*np.pi, [.9], 1.)
    direct = evolve(f, v, 2*np.pi, [1.6], 1.)
    np.testing.assert_allclose(second['phi'], direct['phi'], atol=3e-15)
    np.testing.assert_allclose(second['pi'], direct['pi'], atol=2e-14)
    wrong = evolve(f, v, 2*np.pi, [1.6], 1.1**2)
    assert compare(wrong, direct, 2*np.pi)['L2'][0] > .1


@pytest.mark.parametrize('m2', [-1., float('nan'), float('inf'), np.ones(3)])
def test_solver_rejects_invalid_or_nonscalar_mass(m2):
    with pytest.raises(ValueError):
        evolve(np.ones(16), np.zeros(16), 10., [0., 1.], m2)


def test_dispersion_even_and_null_limit():
    k = np.array([-2., -.1, 0., .1, 2.])
    np.testing.assert_array_equal(dispersion(k, 0), abs(k))
    np.testing.assert_allclose(dispersion(k, 4)**2, k*k+4)
