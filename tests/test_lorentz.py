"""Independent sign, action, finite decomposition and analytic Lorentz checks."""
import numpy as np
import pytest
from scipy.linalg import expm
from projection_lab.lorentz import (ETA, K, J, BASIS, DESIGN, IDENTITY, boost,
    analytic_boost, loop, ordered_product, project_generator, log_generator,
    boost_rotation_decomposition, frobenius)


def test_exact_generators_and_rotation_sign():
    expected = np.zeros((3,4,4))
    for i in range(3):
        expected[i,0,i+1] = expected[i,i+1,0] = 1
    np.testing.assert_array_equal(K,expected)
    expected[:] = 0
    for i,j,k in [(0,2,3),(1,3,1),(2,1,2)]:
        expected[i,j,k] = 1
        expected[i,k,j] = -1
    np.testing.assert_array_equal(J,expected)
    np.testing.assert_allclose(expm(np.pi/2*J[2])@np.array([0,1,0,0]),[0,0,-1,0],atol=1e-15)
    np.testing.assert_array_equal(DESIGN.T@DESIGN,2*np.eye(6))


@pytest.mark.parametrize('a',[-1.,-.02,0.,.02,1.])
def test_arbitrary_boost_benchmark_and_time_action(a):
    n = np.array([2.,-3.,4.])/np.sqrt(29)
    b = boost(n,a)
    np.testing.assert_allclose(b,analytic_boost(n,a),atol=2e-15)
    np.testing.assert_allclose(b@np.array([1.,0.,0.,0.]),np.r_[np.cosh(a),np.sinh(a)*n],atol=2e-15)
    np.testing.assert_allclose(b.T@ETA@b,ETA,atol=3e-15)


@pytest.mark.parametrize('n',[[0,0,0],[2,0,0],[np.nan,0,1],[1,0]])
def test_nonunit_or_invalid_direction_rejected(n):
    with pytest.raises(ValueError):
        boost(n,.2)


def test_order_action_and_inverse_word():
    x,y = np.eye(3)[:2]
    a,b = .2,.4
    h = loop(x,y,a,b)
    inverse_word = loop(y,x,b,a)
    np.testing.assert_allclose(h@inverse_word,IDENTITY,atol=2e-15)
    steps = [(x,a),(y,b)]
    vector = np.array([1.,0.,0.,0.])
    np.testing.assert_allclose(ordered_product(steps)@vector,boost(x,a)@(boost(y,b)@vector))
    assert frobenius(h-IDENTITY) > .1


def test_bch_signed_coefficients_and_linear_off_algebra():
    x,y = np.eye(3)[:2]
    e = .02
    h = loop(x,y,e,e)
    c,audit = log_generator(h)
    assert c['Kx']/e**3 == pytest.approx(-.5,abs=6e-5)
    assert c['Ky']/e**3 == pytest.approx(.5,abs=6e-5)
    assert (c['Jz']-e**2)/e**4 == pytest.approx(1/3,abs=5e-5)
    assert max(audit.values()) < 1e-12
    _,off_algebra = project_generator(h-IDENTITY)
    assert off_algebra > 1e-8  # H-I is not itself an algebra element.


def test_finite_loop_boost_is_preserved():
    h = loop(*np.eye(3)[:2],.7,.7)
    result = boost_rotation_decomposition(h)
    r = np.array(result['rotation_matrix'])
    assert result['boost_rapidity'] > .2
    assert result['rotation_angle_z_right_handed'] < 0
    assert frobenius(h-r) > .2
    np.testing.assert_allclose(r[:,0],[1,0,0,0],atol=2e-15)
    np.testing.assert_allclose(r[1:,1:].T@r[1:,1:],np.eye(3),atol=2e-15)
    assert result['reconstruction_residual'] < 2e-15


def test_projection_recovers_mixed_generator():
    coefficients = np.array([.1,-.2,.3,-.4,.5,-.6])
    actual,residual = project_generator(np.einsum('i,ijk->jk',coefficients,BASIS))
    np.testing.assert_allclose(list(actual.values()),coefficients,atol=1e-15)
    assert residual < 1e-15
