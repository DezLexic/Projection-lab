"""Standard SL(2,C) double cover, deliberately introduced, not emergent spin.

X=t I+x.sigma, (+---), active columns, X' = S X S†.
Boosts exp(+a n.sigma/2) cover projection_lab.lorentz.boost.
Rotations exp(-i theta n.sigma/2) are right-handed, opposite that module's J.
"""
import numpy as np
from scipy.linalg import expm
from projection_lab.lorentz import direction

IDENTITY = np.eye(2, dtype=complex)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                  [[1, 0], [0, -1]]], dtype=complex)
SIGMA = np.concatenate((IDENTITY[None], PAULI))


def vector_to_hermitian(x):
    x = np.asarray(x)
    if x.shape != (4,) or not np.all(np.isfinite(x)) or np.any(np.imag(x) != 0):
        raise ValueError('Expected a finite real four-vector (t,x,y,z).')
    return np.einsum('i,ijk->jk', x.real, SIGMA)


def hermitian_to_vector(x):
    x = np.asarray(x, dtype=complex)
    if x.shape != (2, 2) or not np.all(np.isfinite(x)):
        raise ValueError('Expected a finite Hermitian 2x2 matrix.')
    if not np.allclose(x, x.conj().T, atol=1e-12, rtol=1e-12):
        raise ValueError('Matrix must be Hermitian.')
    return np.array([np.trace(s @ x).real / 2 for s in SIGMA])


def _sl2(s):
    s = np.asarray(s, dtype=complex)
    if s.shape != (2, 2) or not np.all(np.isfinite(s)):
        raise ValueError('Expected a finite SL(2,C) 2x2 matrix.')
    if not np.isclose(np.linalg.det(s), 1, atol=1e-10, rtol=0):
        raise ValueError('SL(2,C) requires determinant one.')
    return s


def to_lorentz(s):
    """Map transformed Minkowski basis matrices to columns of Lambda(S)."""
    s = _sl2(s)
    return np.column_stack([hermitian_to_vector(s @ x @ s.conj().T) for x in SIGMA])


def transform_vector(s, x):
    s = _sl2(s)
    return hermitian_to_vector(s @ vector_to_hermitian(x) @ s.conj().T)


def _generator(n, parameter):
    n = direction(n)
    if not np.isscalar(parameter) or not np.isreal(parameter) or not np.isfinite(parameter):
        raise ValueError('Parameter must be a finite real scalar.')
    return float(np.real(parameter)) * np.einsum('i,ijk->jk', n, PAULI) / 2


def boost(n, rapidity):
    return expm(_generator(n, rapidity))


def rotation(n, theta):
    """Half angle is fixed by the standard spin representation's generators."""
    return expm(-1j * _generator(n, theta))


def ordered_product(steps, transform=boost):
    """Multiply the printed word; rightmost factor acts first on columns."""
    s = IDENTITY.copy()
    for n, a in steps:
        s = s @ transform(n, a)
    return s


def vector_observable(psi):
    """Normalized bilinear orientation, not a particle-spin identification.

    Boosts need not preserve psi's Euclidean norm; normalize this diagnostic.
    """
    psi = np.asarray(psi, dtype=complex)
    if psi.shape != (2,) or not np.all(np.isfinite(psi)) or np.linalg.norm(psi) == 0:
        raise ValueError('Expected a finite nonzero two-component state.')
    psi = psi / np.linalg.norm(psi)
    return np.array([np.vdot(psi, s @ psi).real for s in PAULI])
