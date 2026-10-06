"""Independent analytic benchmarks for the deliberately introduced spin lift."""
import numpy as np
import pytest
from scipy.linalg import expm
from projection_lab import lorentz, spin


def test_hermitian_coordinates_and_minkowski_determinant():
    x = np.array([2.,3.,4.,5.])
    expected = np.array([[7,3-4j],[3+4j,-3]])
    np.testing.assert_array_equal(spin.vector_to_hermitian(x),expected)
    np.testing.assert_array_equal(spin.hermitian_to_vector(expected),x)
    assert np.linalg.det(expected) == pytest.approx(-46)


@pytest.mark.parametrize('n', [*np.eye(3), np.array([1,2,-3])/np.sqrt(14)])
@pytest.mark.parametrize('a', [-1.,0.,.001,.7])
def test_independent_closed_form_boost(n,a):
    s = spin.boost(n,a)
    expected = np.cosh(a/2)*np.eye(2)+np.sinh(a/2)*np.einsum('i,ijk->jk',n,spin.PAULI)
    np.testing.assert_allclose(s,expected,atol=1e-14)
    np.testing.assert_allclose(spin.to_lorentz(s),lorentz.analytic_boost(n,a),atol=1e-14)


@pytest.mark.parametrize('theta', [.2,-1.,np.pi,2*np.pi,3*np.pi,4*np.pi])
def test_arbitrary_axis_rodrigues_and_state_return(theta):
    n = np.array([1.,-2.,3.])/np.sqrt(14)
    x,y,z = n
    cross = np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    expected = np.eye(4)
    expected[1:,1:] += np.sin(theta)*cross+(1-np.cos(theta))*(cross@cross)
    s = spin.rotation(n,theta)
    np.testing.assert_allclose(spin.to_lorentz(s),expected,atol=1e-14)
    np.testing.assert_allclose(s.conj().T@s,np.eye(2),atol=1e-14)
    np.testing.assert_allclose(spin.to_lorentz(-s),expected,atol=1e-14)


def test_cover_composition_and_nonunitary_bilinear_sign():
    a = spin.boost(np.eye(3)[0],.7)
    b = spin.rotation(np.eye(3)[2],.9)
    np.testing.assert_allclose(spin.to_lorentz(a@b),spin.to_lorentz(a)@spin.to_lorentz(b),atol=1e-14)
    assert np.linalg.norm(a.conj().T@a-np.eye(2)) > .1
    psi = a@np.array([1,1j])/np.sqrt(2)
    np.testing.assert_array_equal(spin.vector_observable(psi),spin.vector_observable(-psi))
    np.testing.assert_allclose(spin.vector_observable(psi),spin.vector_observable(3j*psi),atol=1e-14)


def test_generator_commutator_covers_experiment06_sign():
    x,y = spin.PAULI[:2]/2
    comm = x@y-y@x
    np.testing.assert_array_equal(comm,1j*spin.PAULI[2]/2)
    np.testing.assert_allclose(spin.to_lorentz(expm(.2*comm)),expm(.2*lorentz.J[2]),atol=1e-14)


def test_incremental_2pi_path_does_not_reset_sign():
    s = spin.IDENTITY.copy()
    step = spin.rotation(np.eye(3)[2],2*np.pi/64)
    for _ in range(64):
        s = s@step
    np.testing.assert_allclose(s,-np.eye(2),atol=1e-14)
    np.testing.assert_allclose(spin.to_lorentz(s),np.eye(4),atol=1e-13)
    assert np.linalg.norm(s-np.eye(2)) > 2.8


@pytest.mark.parametrize('action', [
    lambda: spin.vector_to_hermitian([1,2,3]),
    lambda: spin.vector_to_hermitian([1j,0,0,0]),
    lambda: spin.hermitian_to_vector([[1,1],[0,1]]),
    lambda: spin.hermitian_to_vector([[np.nan,0],[0,1]]),
    lambda: spin.to_lorentz(2*np.eye(2)),
    lambda: spin.to_lorentz(np.eye(4)),
    lambda: spin.boost([1,1,0],.1),
    lambda: spin.rotation([1,0,0],np.inf),
    lambda: spin.vector_observable([0,0]),
])
def test_invalid_inputs_are_rejected(action):
    with pytest.raises(ValueError):
        action()
