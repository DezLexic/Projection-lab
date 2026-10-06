"""Independent double sums and exact quadrature benchmarks for mode selection."""

import numpy as np
import pytest
from scipy.special import eval_legendre

from projection_lab.analysis import spherical_harmonic_coefficients
from projection_lab.interactions import interaction_moments, moment_response, harmonic_response
from projection_lab.sphere import uniform_directions, integration_weights


def test_tensor_and_harmonics_equal_explicit_double_sum_on_distinct_grids():
    n, m = uniform_directions(47), uniform_directions(61)
    w, v = integration_weights(47), integration_weights(61)
    rho = 1+.3*n[:, 0]+.4*eval_legendre(3, n[:, 2])
    sigma = 1+.2*m[:, 1]+.5*eval_legendre(2, m[:, 0])
    mu = n@m.T
    for c in ([1, .25, 0], [1, .25, .5], [0, 0, .5]):
        direct = np.sum((rho*w)[:, None]*(sigma*v)[None, :]*(c[0]+c[1]*mu+c[2]*(3*mu*mu-1)/2))
        tensor = moment_response(interaction_moments(n, rho, w), interaction_moments(m, sigma, v), *c)
        harmonic = harmonic_response(spherical_harmonic_coefficients(n, rho, w, 2), spherical_harmonic_coefficients(m, sigma, v, 2), c)
        assert tensor == pytest.approx(direct, abs=2e-12)
        assert harmonic == pytest.approx(direct, abs=2e-12)


def test_exact_product_quadrature_selects_only_kernel_modes_and_is_rotation_invariant():
    z, wz = np.polynomial.legendre.leggauss(12)
    phi = np.arange(25)*2*np.pi/25
    zz, pp = np.meshgrid(z, phi, indexing='ij')
    n = np.column_stack((np.sqrt(1-zz.ravel()**2)*np.cos(pp.ravel()),
                         np.sqrt(1-zz.ravel()**2)*np.sin(pp.ravel()), zz.ravel()))
    w = np.repeat(wz, len(phi))*2*np.pi/len(phi)
    axis = np.array([1., 2., 3.])/np.sqrt(14)
    for ell in range(1, 6):
        rho = 1+.4*eval_legendre(ell, n[:, 2])
        sigma = 1+.6*eval_legendre(ell, n@axis)
        actual = moment_response(interaction_moments(n, rho, w), interaction_moments(n, sigma, w), 1, .25, .5)
        c = {1: .25, 2: .5}.get(ell, 0)
        expected = (4*np.pi)**2*(1+c*.4*.6*eval_legendre(ell, axis[2])/(2*ell+1)**2)
        assert actual == pytest.approx(expected, abs=3e-12)
        rotation = np.array([[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]])
        rotated = moment_response(interaction_moments(n@rotation, rho, w), interaction_moments(n@rotation, sigma, w), 1, .25, .5)
        assert rotated == pytest.approx(actual, abs=3e-12)
