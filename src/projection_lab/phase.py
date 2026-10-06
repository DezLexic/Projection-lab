"""Complex scalar fields on S²; no evolution or probability-current assumption.

rho = |psi|² remains the directional density of the earlier experiments.
Derivatives use Cartesian geodesic differences, never differences of atan2.
"""

from __future__ import annotations

import numpy as np

from projection_lab.analysis import integrate_scalar
from projection_lab.distributions import isotropic, _directions

AREA = 4 * np.pi
K = 2.0
VORTEX_SCALE = np.sqrt(3 / (8 * np.pi))
LABELS = ('constant', 'global', 'smooth_plus', 'smooth_minus',
          'mixed_plus', 'mixed_minus', 'vortex_right', 'vortex_left')


def state(label, directions):
    """Continuum-normalized fields; no per-grid or per-state renormalization.

    Vortex right = sqrt(3/(8*pi)) (x+i*y). Its zeros are exactly ±z.
    Positive local boundary orientation follows the outward sphere normal:
    right has charge +1 at +z and -1 at -z; left is its conjugate.
    """
    n = _directions(directions)
    if label not in LABELS:
        raise ValueError(f'Unknown phase state: {label}')
    if label.startswith('vortex_'):
        sign = 1 if label == 'vortex_right' else -1
        return VORTEX_SCALE * (n[:, 0] + sign * 1j * n[:, 1])
    phase = np.zeros(len(n))
    if label == 'global':
        phase += np.pi / 3
    elif label.startswith(('smooth_', 'mixed_')):
        phase = K * n[:, 2]
        if label.startswith('mixed_'):
            phase += .7 * n[:, 0] * n[:, 1]
        if label.endswith('minus'):
            phase = -phase
    return np.sqrt(isotropic(n, total=1.0)) * np.exp(1j * phase)


def tangent_basis(directions):
    n = _directions(directions)
    axes = np.eye(3)[np.argmin(np.abs(n), axis=1)]
    u = np.cross(axes, n)
    u /= np.linalg.norm(u, axis=1)[:, None]
    return u, np.cross(n, u)


def field_gradient(field, directions, step):
    """Centered geodesic finite differences of the COMPLEX field, O(step²)."""
    n = _directions(directions)
    if not np.isfinite(step) or not 0 < step < .5:
        raise ValueError('Derivative step must be finite and in (0, .5).')
    gradient = np.zeros(n.shape, dtype=complex)
    for tangent in tangent_basis(n):
        plus = np.cos(step) * n + np.sin(step) * tangent
        minus = np.cos(step) * n - np.sin(step) * tangent
        derivative = (field(plus) - field(minus)) / (2 * step)
        gradient += derivative[:, None] * tangent
    return gradient


def phase_diagnostics(field, directions, step):
    """j=Im(conj(psi) grad psi)=rho grad chi; gradient undefined at zeros.

    Return NaN only in the in-memory gradient at exact cores. Callers must mask
    cores explicitly, or record undefined integrals as JSON null.
    """
    psi = field(directions)
    rho = np.abs(psi)**2
    current = np.imag(np.conj(psi)[:, None] * field_gradient(field, directions, step))
    gradient = np.full(current.shape, np.nan)
    np.divide(current, rho[:, None], out=gradient, where=rho[:, None] > 0)
    return gradient, current


def analytic_gradient(label, n):
    """Independent analytic surface derivatives away from the vortex cores."""
    n = _directions(n)
    if label in ('constant', 'global'):
        return np.zeros_like(n)
    if label.startswith('vortex_'):
        sign = 1 if label == 'vortex_right' else -1
        r2 = n[:, 0]**2 + n[:, 1]**2
        if np.any(r2 == 0):
            raise ValueError('Phase gradient is undefined at a defect core.')
        return sign * np.column_stack((-n[:, 1], n[:, 0], np.zeros(len(n)))) / r2[:, None]
    ambient = np.tile([0., 0., K], (len(n), 1))
    if label.startswith('mixed_'):
        ambient += .7 * np.column_stack((n[:, 1], n[:, 0], np.zeros(len(n))))
    gradient = ambient - np.sum(ambient * n, axis=1)[:, None] * n
    return gradient if label.endswith('plus') else -gradient


def overlap(probe, psi, weights):
    values = np.conj(probe) * psi
    return complex(integrate_scalar(values.real, weights), integrate_scalar(values.imag, weights))


def wrapped_winding(values):
    """Closed polygon in C, last edge included; vertices must avoid zero.

    Integer output alone cannot establish adequate sampling. Report largest
    edge phase and check refinement; paths hidden between vertices can alias.
    """
    values = np.asarray(values, dtype=complex)
    if values.ndim != 1 or len(values) < 3 or not np.all(np.isfinite(values)):
        raise ValueError('Need at least three finite complex loop samples.')
    if np.any(np.abs(values) <= 1e-14):
        raise ValueError('Loop intersects or numerically approaches a phase zero.')
    unit = values / np.abs(values)
    edges = np.angle(np.conj(unit) * np.roll(unit, -1))
    raw_jumps = np.abs(np.roll(np.angle(values), -1) - np.angle(values))
    circulation = float(np.sum(edges))
    return {'winding': circulation / (2 * np.pi), 'wrapped_circulation': circulation,
            'max_edge_phase': float(np.max(np.abs(edges))),
            'principal_branch_crossings': int(np.count_nonzero(raw_jumps > np.pi)),
            'minimum_loop_amplitude': float(np.min(np.abs(values)))}


def circle(center, radius, count, *, wobble=False):
    """Positively oriented small circle (or wobbly cap boundary), no endpoint duplicate."""
    center = np.asarray(center, dtype=float)
    center = center / np.linalg.norm(center)
    u, v = tangent_basis(center[None, :])
    t = 2 * np.pi * np.arange(count) / count
    r = np.full(count, radius) + (.09 * np.sin(3*t + .2) if wobble else 0)
    return (np.cos(r)[:, None] * center + np.sin(r)[:, None] *
            (np.cos(t)[:, None] * u[0] + np.sin(t)[:, None] * v[0]))


def loops(count):
    return {
        'north_small': circle([0, 0, 1], .35, count),
        'north_wide': circle([0, 0, 1], .65, count),
        'south_small': circle([0, 0, -1], .35, count),
        'south_wide': circle([0, 0, -1], .65, count),
        # The oriented interior is the COMPLEMENT of a defect-free +x cap.
        'both_complement': circle([1, 0, 0], .45, count)[::-1],
        'great_tilted': circle([.4, .3, 1], np.pi/2, count),
        'arbitrary_cap': circle([.7, .2, .5], .4, count, wobble=True),
    }


def gradient_circulation(field, points, step):
    """Geodesic-edge midpoint quadrature of grad chi dot dl (independent of wrapping)."""
    following = np.roll(points, -1, axis=0)
    midpoint = points + following
    midpoint /= np.linalg.norm(midpoint, axis=1)[:, None]
    chord = following - points
    lengths = np.linalg.norm(chord, axis=1)
    arcs = 2 * np.arcsin(lengths/2)
    gradient, _ = phase_diagnostics(field, midpoint, step)
    return float(np.sum(np.sum(gradient * chord / lengths[:, None], axis=1) * arcs))
