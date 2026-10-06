"""Independent Dirac solver checks, beyond equal-input equivalence."""
import numpy as np
import pytest
from scipy.linalg import expm

from projection_lab.dirac import (ALPHA, BETA, GAMMA, I4, SIGMA, calibration,
    energy_projectors, evolve, hamiltonian, initial_packets, propagator)


def test_explicit_convention_and_clifford_algebra():
    assert max(calibration().values()) == 0
    np.testing.assert_array_equal(GAMMA[0], np.diag([1, 1, -1, -1]))
    for i in range(3):
        np.testing.assert_array_equal(GAMMA[0]@GAMMA[i+1], ALPHA[i])
        np.testing.assert_array_equal(SIGMA[i]@SIGMA[i], I4)


@pytest.mark.parametrize('mass', [0., .7, 2.])
@pytest.mark.parametrize('momentum', [[0., 0., 0.], [.3, -.7, 1.1], [-2., 0., 0.]])
def test_spectrum_kg_bridge_and_independent_exponential(mass, momentum):
    h = hamiltonian(momentum, mass)
    energy = np.sqrt(np.dot(momentum, momentum)+mass**2)
    np.testing.assert_allclose(h@h, energy**2*I4, atol=3e-15)
    np.testing.assert_allclose(np.linalg.eigvalsh(h), energy*np.array([-1, -1, 1, 1]), atol=3e-15)
    for time in (-2., 0., .2, 13.):
        u = propagator(momentum, mass, time)
        np.testing.assert_allclose(u, expm(-1j*h*time), atol=2e-14)
        np.testing.assert_allclose(u.conj().T@u, I4, atol=3e-15)
    if energy:
        _, plus, minus = energy_projectors(momentum, mass)
        np.testing.assert_allclose(h@plus, energy*plus, atol=3e-15)
        np.testing.assert_allclose(h@minus, -energy*minus, atol=3e-15)
        np.testing.assert_allclose(plus@minus, 0, atol=3e-15)
    else:
        with pytest.raises(ValueError, match='undefined'):
            energy_projectors(momentum, mass)


def test_projector_ignores_arbitrary_degenerate_basis_rotation():
    h = hamiltonian([.3, .8, -.2], .9)
    _, v = np.linalg.eigh(h)
    unitary = np.array([[1, 1j], [1j, 1]])/np.sqrt(2)
    for basis in (v[:, :2], v[:, 2:]):
        rotated = basis@unitary
        assert np.max(abs(rotated-basis)) > .1
        np.testing.assert_allclose(rotated@rotated.conj().T, basis@basis.conj().T, atol=5e-16)


def test_plane_wave_sign_and_all_spinor_components():
    # Eigensolver + explicit phase independently checks FFT sign, amplitudes and energy.
    size, length, mass, mode = 64, 2*np.pi, .8, 3
    x = np.arange(size)*length/size
    h = hamiltonian([mode, 0., 0.], mass)
    values, vectors = np.linalg.eigh(h)
    times = np.array([0., .37, 2.])
    for j in range(4):
        initial = np.exp(1j*mode*x[:, None])*vectors[:, j]/np.sqrt(length)
        run = evolve(initial, length, times, mass)
        expected = np.exp(-1j*values[j]*times[:, None, None])*initial
        np.testing.assert_allclose(run['psi'], expected, atol=3e-15)
        np.testing.assert_allclose(run['norm'], 1, atol=2e-15)
        np.testing.assert_allclose(run['energy'], values[j], atol=5e-15)


def test_massless_packet_translates_right_and_left():
    size, length = 128, 2*np.pi
    x = np.arange(size)*length/size
    times = np.array([0., .23, 1.2])
    profile = lambda x: 1+.3*np.cos(2*x)+.2j*np.sin(3*x)
    for sign in (-1, 1):
        spinor = np.array([1, 0, 0, sign])/np.sqrt(2)
        initial = profile(x)[:, None]*spinor
        run = evolve(initial, length, times, 0.)
        expected = profile(x[None]-sign*times[:, None])[..., None]*spinor
        np.testing.assert_allclose(run['psi'], expected, atol=2e-15)
        np.testing.assert_allclose(run['current'][..., 0], sign*run['density'], atol=2e-15)


def test_composition_rest_phase_and_conservation():
    _, packets = initial_packets(128, 120.)
    initial = packets['generic']
    first = evolve(initial, 120., [.7], 1.)
    second = evolve(first['psi'][0], 120., [1.1], 1.)
    direct = evolve(initial, 120., [0., 1.8, 7.], 1.)
    np.testing.assert_allclose(second['psi'][0], direct['psi'][1], atol=1e-15)
    np.testing.assert_allclose(direct['norm'], 1, atol=3e-15)
    np.testing.assert_allclose(direct['energy'], direct['energy'][0], atol=3e-15)
    expected = np.diag(np.exp(-1j*2.3*np.diag(BETA)))
    np.testing.assert_allclose(propagator([0., 0., 0.], 1., 2.3), expected, atol=2e-16)
    constant = np.tile([1, 2j, .3, -.7j], (32, 1))
    np.testing.assert_allclose(evolve(constant, 10., [0., 50.], 0.)['psi'], np.tile(constant, (2, 1, 1)), atol=5e-16)


@pytest.mark.parametrize('mass', [-1., np.nan, np.inf, [1.], 1j])
def test_reject_invalid_mass(mass):
    with pytest.raises(ValueError, match='mass'):
        hamiltonian([0., 0., 0.], mass)


def test_reject_invalid_evolution_data():
    for psi, length, times in [(np.ones((4, 3)), 1., [0.]), (np.ones((4, 4)), 0., [0.]),
                               (np.ones((4, 4)), 1., []), (np.full((4, 4), np.nan), 1., [0.])]:
        with pytest.raises(ValueError):
            evolve(psi, length, times, 1.)
