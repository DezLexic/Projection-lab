"""Finite Legendre kernels evaluated from uncorrected angular moments.

The tensor contraction is exactly the discrete double sum, in O(N) storage.
It does not project measured densities onto their analytic continuum values.
"""

import numpy as np

from projection_lab.analysis import directional_moments


def interaction_moments(directions, rho, weights):
    """Return (A, B, T), T = integral rho*(n n^T - I/3) dOmega."""
    a, b = directional_moments(directions, rho, weights)
    n = np.asarray(directions, dtype=float)
    t = np.einsum('n,ni,nj->ij', np.asarray(rho)*weights, n, n) - a*np.eye(3)/3
    return a, b, t


def moment_response(left, right, c0=1.0, c1=0.25, lambda2=0.0):
    """Double integral with K(mu)=c0+c1*mu+lambda2*P2(mu).

    P2 contraction = (3/2) T_left:T_right for unit sphere directions.
    Coefficients are kernel Legendre coefficients, not eigenvalues.
    """
    if not np.all(np.isfinite([c0, c1, lambda2])):
        raise ValueError('Kernel coefficients must be finite.')
    a, b, t = left
    ap, bp, tp = right
    return float(c0*a*ap + c1*np.dot(b, bp) + 1.5*lambda2*np.sum(t*tp))


def harmonic_response(left, right, coefficients):
    """Independent addition-theorem contraction of measured complex a_lm.

    R = sum_l 4*pi*c_l/(2*l+1) sum_m conj(a_lm)*b_lm.
    For real densities its imaginary part vanishes (up to roundoff).
    """
    return sum(4*np.pi*c/(2*ell+1)*sum(
        np.conjugate(left[ell, m])*right[ell, m] for m in range(-ell, ell+1)
    ) for ell, c in enumerate(coefficients))
