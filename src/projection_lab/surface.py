"""Positive local scalar dynamics on an effective sphere of directions.

Equal-area finite volumes in z=cos(theta), phi. This grid supplements the
Fibonacci integration sampler because diffusion needs local conservative fluxes.
No spin or physical particle interior is represented here.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
from scipy.special import sph_harm_y

from projection_lab.analysis import directional_moments
from projection_lab.angular_states import construct_states
from projection_lab.relativity import four_vector, minkowski_norm_squared
from projection_lab.sphere import integration_weights

AREA = 4 * np.pi


@dataclass
class SurfaceGrid:
    nz: int
    nphi: int
    directions: np.ndarray
    weights: np.ndarray
    laplacian: object
    harmonics: np.ndarray
    orders: np.ndarray

    @property
    def size(self):
        return self.nz * self.nphi


def sphere_grid(nz, nphi=None):
    """Symmetric nearest-neighbor flux matrix; L1=0 and w^T L=0.

    Delta = d_z[(1-z^2)d_z] + (1-z^2)^(-1)d_phi^2.
    Zero polar face flux, periodic azimuth, midpoint metric in azimuth.
    Off-diagonal entries are nonnegative. Polar truncation error is retained.
    """
    nphi = 2 * nz if nphi is None else nphi
    if any(isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 4
           for n in (nz, nphi)):
        raise ValueError('Grid dimensions must be integers >= 4.')
    z = -1 + (np.arange(nz) + .5) * 2 / nz
    phi = np.arange(nphi) * 2 * np.pi / nphi
    zz, pp = np.meshgrid(z, phi, indexing='ij')
    zz, pp = zz.ravel(), pp.ravel()
    directions = np.column_stack((np.sqrt(1-zz**2)*np.cos(pp),
                                  np.sqrt(1-zz**2)*np.sin(pp), zz))
    rows, cols, data = [], [], []

    def edge(i, j, rate):
        rows.extend((i, j, i, j))
        cols.extend((j, i, i, j))
        data.extend((rate, rate, -rate, -rate))

    for iz in range(nz):
        for ip in range(nphi):
            i = iz*nphi + ip
            edge(i, iz*nphi + (ip+1) % nphi,
                 1 / ((1-z[iz]**2) * (2*np.pi/nphi)**2))
            if iz+1 < nz:
                face = -1 + (iz+1)*2/nz
                edge(i, i+nphi, (1-face**2)/(2/nz)**2)
    laplacian = coo_matrix((data, (rows, cols)), shape=(len(zz), len(zz))).tocsc()
    theta = np.arccos(zz)
    indices = [(ell, m) for ell in range(7) for m in range(-ell, ell+1)]
    harmonics = np.array([sph_harm_y(ell, m, theta, pp) for ell, m in indices])
    return SurfaceGrid(nz, nphi, directions, integration_weights(len(zz)),
                       laplacian, harmonics, np.array([i[0] for i in indices]))


def initial_states(grid):
    """Nine requested states plus a rotated q_z control; normalize only at t=0.

    Random polynomials have fixed seeds and continuum-bounded perturbations.
    Each primary state has A=4*pi, using the actual quadrature.
    """
    n = grid.directions
    old = construct_states(n)
    states = dict(isotropic=old['A'], dipole=old['E'], q_z=old['B'],
                  q_xy=old['C'], mixed_l2=old['D'],
                  l3=1+.5*(5*n[:, 2]**3-3*n[:, 2])/2,
                  mixed_low=old['F'])
    for seed in (1, 2, 3):
        rng = np.random.default_rng(seed)
        axes = rng.normal(size=(8, 3))
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        coefficients = rng.normal(size=8)
        field = sum(c*(n@axis)**(1+i % 4)
                    for i, (c, axis) in enumerate(zip(coefficients, axes)))
        states[f'random_{seed}'] = 1 + .65*field/np.sum(abs(coefficients))
    states['q_z_rotated'] = 1+.8*(3*n[:, 0]**2-1)/2
    return {key: value * AREA / np.dot(grid.weights, value)
            for key, value in states.items()}


def l2(grid, rho):
    rho = np.asarray(rho)
    if rho.ndim == 1:
        rho = rho[:, None]
    return np.sqrt(np.sum(grid.weights[:, None] * rho**2, axis=0))


def observables(grid, rho):
    """Batched diagnostic using the established harmonic integration convention.

    Raw powers include quadrature leakage. Centered powers separately measure
    angular structure without relabeling constant-grid leakage as a mode.
    """
    rho = np.asarray(rho)
    if rho.ndim == 1:
        rho = rho[:, None]
    a = grid.weights @ rho
    b = (grid.directions * grid.weights[:, None]).T @ rho
    mass2 = a*a - np.sum(b*b, axis=0)
    if np.any(mass2 < 0):
        raise ArithmeticError('Negative invariant; no clipping is used.')
    centered = rho-a[None, :]/AREA
    coeff = (grid.harmonics.conj()*grid.weights) @ rho
    center_coeff = (grid.harmonics.conj()*grid.weights) @ centered
    powers = np.array([np.sum(abs(coeff[grid.orders == ell])**2, axis=0)
                       for ell in range(grid.orders.max()+1)])
    cp = np.array([np.sum(abs(center_coeff[grid.orders == ell])**2, axis=0)
                  for ell in range(grid.orders.max()+1)])
    return np.vstack((a, b, np.sqrt(mass2), np.linalg.norm(b, axis=0),
                      l2(grid, rho), l2(grid, centered), powers, cp))


OBS_NAMES = ['A', 'Bx', 'By', 'Bz', 'M', 'B_norm', 'L2', 'anisotropy_L2'] + [
    f'P{ell}' for ell in range(7)] + [f'centered_P{ell}' for ell in range(7)]


def final_record(grid, rho):
    values = observables(grid, rho)[:, 0]
    record = dict(zip(OBS_NAMES, map(float, values)))
    # Independently exercise the original Experiment 01 invariant utilities.
    a, b = directional_moments(grid.directions, rho, grid.weights)
    mass = np.sqrt(minkowski_norm_squared(four_vector(a, b)))
    record['invariant_reuse_error'] = float(abs(mass-record['M']))
    return record


def reaction_flow(rho, duration, a, b):
    """Exact nonnegative flow of rho'=a*rho-b*rho^3 (a,b>0)."""
    if not np.isfinite([duration, a, b]).all() or duration < 0 or a <= 0 or b <= 0:
        raise ValueError('Require finite duration>=0 and a,b>0.')
    # Equivalent to rho*exp(a*t)/sqrt(1+b/a*rho^2*(exp(2*a*t)-1)),
    # but without exponentially large intermediate values. Zero stays zero.
    return rho / np.sqrt(np.exp(-2*a*duration) + (b/a)*rho*rho*(-np.expm1(-2*a*duration)))


def evolve(grid, states, *, rule='diffusion', D=.2, a=1., b=1., dt=.05,
           tmax=80., sample_interval=.5, tolerance=1e-7, window=5):
    """Implicit diffusion and exact local reaction, without clipping/rescaling.

    Backward Euler is an M-matrix inverse (positive, constant preserving).
    Symmetric reaction splitting is used, but diffusion makes overall time
    accuracy first order. A sustained diagnostic window AND the semidiscrete
    RHS residual must pass. Tiny positive states must pass a relative test too.
    """
    if rule not in ('diffusion', 'cubic'):
        raise ValueError('Unknown surface rule.')
    if not np.isfinite([D, a, b, dt, tmax, sample_interval, tolerance]).all() or min(
            D, a, b, dt, tmax, sample_interval, tolerance) <= 0:
        raise ValueError('Parameters must be finite and positive.')
    if not isinstance(window, int) or window < 2:
        raise ValueError('A sustained window needs >=2 observations.')
    labels = list(states)
    rho = np.column_stack(list(states.values())).astype(float)
    if rho.shape[0] != grid.size or not np.isfinite(rho).all() or np.any(rho < 0):
        raise ValueError('States must be finite nonnegative grid densities.')
    solve = splu(eye(grid.size, format='csc')-dt*D*grid.laplacian).solve
    stride = max(1, round(sample_interval/dt))
    previous_rho, previous_obs = rho.copy(), observables(grid, rho)
    history = [(0., previous_obs.copy())]
    sustained = np.zeros(len(labels), dtype=int)
    first_convergence = np.full(len(labels), np.nan)
    min_seen = rho.min(axis=0)
    max_A_drift = np.zeros(len(labels))
    initial_A = previous_obs[0].copy()
    derivative = np.full_like(previous_obs, np.inf)
    residual = np.full(len(labels), np.inf)
    relative = residual.copy()
    step_change = residual.copy()
    last_time = 0.
    for step in range(1, int(np.ceil(tmax/dt))+1):
        if rule == 'cubic':
            rho = reaction_flow(rho, dt/2, a, b)
        rho = solve(rho)
        if rule == 'cubic':
            rho = reaction_flow(rho, dt/2, a, b)
        if not np.isfinite(rho).all() or np.any(rho < 0):
            raise ArithmeticError('Positivity/finite-value failure; no clipping allowed.')
        min_seen = np.minimum(min_seen, rho.min(axis=0))
        if step % stride and step != int(np.ceil(tmax/dt)):
            continue
        time = step*dt
        obs = observables(grid, rho)
        derivative = (obs-previous_obs)/(time-last_time)
        step_change = l2(grid, rho-previous_rho)/(time-last_time)
        rhs = D*(grid.laplacian@rho)
        if rule == 'cubic':
            rhs += a*rho-b*rho**3
        residual = l2(grid, rhs)
        norms = l2(grid, rho)
        relative = np.divide(residual, norms, out=np.zeros_like(norms), where=norms > 0)
        passed = ((step_change < tolerance) & (residual < tolerance) &
                  (relative < tolerance) & (np.max(abs(derivative), axis=0) < tolerance))
        sustained = np.where(passed, sustained+1, 0)
        first_convergence = np.where((sustained >= window) & np.isnan(first_convergence),
                                     time, first_convergence)
        max_A_drift = np.maximum(max_A_drift, abs(obs[0]-initial_A))
        history.append((time, obs.copy()))
        previous_obs, previous_rho, last_time = obs, rho.copy(), time
        if np.all(sustained >= window):
            break
    records = []
    for j, label in enumerate(labels):
        converged = bool(sustained[j] >= window)
        vacuum = bool(np.all(rho[:, j] == 0))
        records.append(dict(initial=label, rule=rule, N=grid.size, D=D, a=a, b=b, dt=dt,
            time=last_time, converged=converged,
            stable=converged and not (rule == 'cubic' and vacuum),
            vacuum=vacuum, convergence_time=None if np.isnan(first_convergence[j]) else float(first_convergence[j]),
            rhs_L2=float(residual[j]), relative_rhs=float(relative[j]),
            step_rate_L2=float(step_change[j]), min_rho_seen=float(min_seen[j]),
            max_A_drift=float(max_A_drift[j]),
            **{f'd_{key}_dt': float(derivative[i, j]) for i, key in enumerate(OBS_NAMES)},
            **final_record(grid, rho[:, j])))
    return dict(labels=labels, rho=rho, records=records, history=history)
