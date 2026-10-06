"""Independent scalar-phase identities, topology, branch and coordinate checks."""

import numpy as np
import pytest

from projection_lab.analysis import integrate_scalar
from projection_lab.phase import (AREA, K, LABELS, state, field_gradient,
    phase_diagnostics, overlap, circle, loops, wrapped_winding)
from projection_lab.sphere import integration_weights, uniform_directions


def test_geodesic_derivative_of_cartesian_linear_field():
    n = uniform_directions(500)
    axis = np.array([.2+1j, -.5+.3j, .7-.1j])
    field = lambda p: p @ axis
    exact = axis - (n@axis)[:, None]*n
    h = .013
    # Geodesic central difference for a linear Cartesian restriction is sinc(h).
    np.testing.assert_allclose(field_gradient(field, n, h), exact*np.sin(h)/h, atol=1e-13)


def test_norms_four_momentum_density_and_current_identities():
    n, w = uniform_directions(10000), integration_weights(10000)
    for left, right in [('constant', 'global'), ('smooth_plus', 'smooth_minus'),
                        ('mixed_plus', 'mixed_minus'), ('vortex_right', 'vortex_left')]:
        np.testing.assert_allclose(np.abs(state(left, n)), np.abs(state(right, n)), atol=1e-16)
    for label in LABELS:
        assert integrate_scalar(np.abs(state(label, n))**2, w) == pytest.approx(1, abs=1e-8)
    grad, current = phase_diagnostics(lambda p: state('vortex_right', p), n, .001)
    exact_current = 3/(8*np.pi)*np.column_stack((-n[:, 1], n[:, 0], np.zeros(len(n))))
    np.testing.assert_allclose(current, exact_current*np.sin(.001)/.001, atol=1e-13)
    assert integrate_scalar(np.sum(current**2, axis=1), w) == pytest.approx(3/(8*np.pi), abs=1e-7)
    assert integrate_scalar(np.abs(state('vortex_right', n))**2*np.sum(grad**2, axis=1), w) == pytest.approx(1.5, abs=1e-6)


def test_sinc_overlap_and_global_reference_distinction():
    n, w = uniform_directions(10000), integration_weights(10000)
    probe = state('smooth_plus', n)
    assert overlap(probe, state('smooth_minus', n), w) == pytest.approx(np.sin(2*K)/(2*K), abs=1e-8)
    ca = overlap(probe, state('constant', n), w)
    cb = overlap(probe, state('global', n), w)
    assert cb == pytest.approx(ca*np.exp(1j*np.pi/3), abs=1e-14)
    assert abs(ca)**2 == pytest.approx(abs(cb)**2, abs=1e-14)
    assert abs(ca.real-cb.real) > .2  # A fixed external reference reads relative phase.
    assert abs(overlap(state('vortex_right', n), state('vortex_left', n), w)) < 1e-7


def test_local_orientation_total_charge_and_branch_handling():
    paths = loops(101)
    for label, sign in [('vortex_right', 1), ('vortex_left', -1)]:
        for path, expected in [('north_small', sign), ('south_small', -sign), ('both_complement', 0)]:
            values = state(label, paths[path])
            d = wrapped_winding(values)
            assert d['winding'] == pytest.approx(expected, abs=1e-14)
            assert wrapped_winding(values[::-1])['winding'] == pytest.approx(-expected, abs=1e-14)
            assert wrapped_winding(values*np.exp(2.2j))['winding'] == pytest.approx(expected, abs=1e-14)
        assert wrapped_winding(state(label, paths['north_small']))['principal_branch_crossings'] >= 1
    for label in LABELS[:6]:
        for path in paths.values():
            assert abs(wrapped_winding(state(label, path))['winding']) < 1e-14


def test_rotated_vortex_has_coordinate_independent_charges():
    # Proper rotation moves the physical defects away from coordinate poles.
    angle = .71
    rotation = np.array([[np.cos(angle), 0, np.sin(angle)], [0, 1, 0], [-np.sin(angle), 0, np.cos(angle)]])
    for center, charge in [(np.array([0, 0, 1]), 1), (np.array([0, 0, -1]), -1)]:
        path = circle(rotation@center, .3, 93)
        values = state('vortex_right', path@rotation)
        assert wrapped_winding(values)['winding'] == pytest.approx(charge, abs=1e-14)


def test_defects_are_zeros_and_phase_gradient_is_undefined():
    cores = np.array([[0., 0., 1.], [0., 0., -1.]])
    psi = state('vortex_right', cores)
    assert np.all(psi == 0)
    grad, current = phase_diagnostics(lambda p: state('vortex_right', p), cores, .01)
    assert np.all(np.isnan(grad))
    assert np.all(current == 0)
    with pytest.raises(ValueError, match='zero'):
        wrapped_winding([1, 1j, 0, -1j])


def test_wrapped_winding_reports_sampling_ambiguity():
    # At >=pi phase change an edge is ambiguous; the diagnostic exposes it.
    d = wrapped_winding([1+0j, -1+0j, 1j])
    assert d['max_edge_phase'] == pytest.approx(np.pi)
    # A wholly missed turn can still alias: refinement, not integrality alone,
    # is necessary. This test documents the limit of discrete phase samples.
    t = np.arange(5)*2*np.pi/5
    assert wrapped_winding(np.exp(5j*t))['winding'] == pytest.approx(0, abs=1e-14)
    t = np.arange(101)*2*np.pi/101
    assert wrapped_winding(np.exp(5j*t))['winding'] == pytest.approx(5, abs=1e-14)
