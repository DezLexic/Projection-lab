"""Real vector Lorentz algebra, (+---), c=1; no spin representation.

Active column action; words multiply as printed (rightmost acts first).
Equivalently frames update chronologically by F <- F U. J=[K,K] has the
opposite sign to the conventional right-handed spatial rotation generator.
"""
import numpy as np
from scipy.linalg import expm, logm

ETA = np.diag([1., -1., -1., -1.])
IDENTITY = np.eye(4)
K = np.zeros((3, 4, 4))
for _i in range(3):
    K[_i, 0, _i+1] = K[_i, _i+1, 0] = 1.


def commutator(a, b):
    return a @ b - b @ a


J = np.array([commutator(K[1], K[2]), commutator(K[2], K[0]), commutator(K[0], K[1])])
NAMES = ('Kx', 'Ky', 'Kz', 'Jx', 'Jy', 'Jz')
BASIS = np.concatenate((K, J))
DESIGN = BASIS.reshape(6, 16).T


def frobenius(m):
    return float(np.linalg.norm(m, ord='fro'))


def direction(n):
    n = np.asarray(n, dtype=float)
    if n.shape != (3,) or not np.all(np.isfinite(n)) or not np.isclose(np.linalg.norm(n), 1, atol=1e-12, rtol=0):
        raise ValueError('Direction must be a finite unit spatial vector.')
    return n


def boost(n, a):
    n = direction(n)
    if not np.isscalar(a) or not np.isfinite(a):
        raise ValueError('Parameter must be finite.')
    return expm(float(a)*np.einsum('i,ijk->jk', n, K))


def analytic_boost(n, a):
    """Independent hyperbolic-function reference; no exponential algorithm."""
    n = direction(n)
    if not np.isscalar(a) or not np.isfinite(a):
        raise ValueError('Parameter must be finite.')
    c, s = np.cosh(a), np.sinh(a)
    m = np.eye(4)
    m[0, 0] = c
    m[0, 1:] = m[1:, 0] = s*n
    m[1:, 1:] += (c-1)*np.outer(n, n)
    return m


def ordered_product(steps, transform=boost):
    m = np.eye(4)
    for n, a in steps:
        m = m @ transform(n, a)
    return m


def loop(n1, n2, a, b, transform=boost):
    return ordered_product([(n1,a),(n2,b),(n1,-a),(n2,-b)], transform)


def metric_residual(m):
    return frobenius(m.T @ ETA @ m - ETA)


def project_generator(m, rcond=1e-12):
    """Minimize ||m-sum c_i G_i||_F. Basis Gram=2I. Retain residual."""
    c, _, _, _ = np.linalg.lstsq(DESIGN, np.asarray(m).reshape(16), rcond=rcond)
    return dict(zip(NAMES, map(float,c))), frobenius(m-(DESIGN@c).reshape(4,4))


def log_generator(m):
    """Principal logarithm; audit imaginary, off-algebra and expm residuals."""
    raw = logm(m)
    real = raw.real
    c, residual = project_generator(real)
    return c, {'imaginary_residual':frobenius(raw.imag), 'projection_residual':residual,
               'log_metric_residual':frobenius(real.T@ETA+ETA@real),
               'reconstruction_residual':frobenius(expm(real)-m)}


def boost_rotation_decomposition(m):
    """H=B R in lab coordinates; B is rotation-free and maps e0 to H e0.

    R fixes e0. The z angle is right-handed (opposite the Jz convention).
    """
    u, gamma = m[1:,0], m[0,0]
    b = np.eye(4)
    b[0,0] = gamma
    b[0,1:] = b[1:,0] = u
    b[1:,1:] += np.outer(u,u)/(gamma+1)
    r = np.linalg.solve(b,m)
    return {'boost_rapidity':float(np.arcsinh(np.linalg.norm(u))),
            'boost_spatial_column':u.tolist(), 'rotation_matrix':r.tolist(),
            'rotation_angle_z_right_handed':float(np.arctan2(r[2,1],r[1,1])),
            'rotation_fix_time_residual':float(np.linalg.norm(r[:,0]-IDENTITY[:,0])),
            'rotation_orthogonality_residual':frobenius(r[1:,1:].T@r[1:,1:]-np.eye(3)),
            'reconstruction_residual':frobenius(b@r-m)}
