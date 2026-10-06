"""Independent physical/numerical controls for the local surface solver."""
import numpy as np
import pytest

from projection_lab.surface import (AREA, sphere_grid, initial_states, evolve,
                                    reaction_flow, final_record)


def test_local_flux_generator_and_spherical_eigenmode():
    grid = sphere_grid(16)
    L = grid.laplacian
    np.testing.assert_allclose((L-L.T).data, 0, atol=1e-12)
    np.testing.assert_allclose(L@np.ones(grid.size), 0, atol=1e-12)
    np.testing.assert_allclose(grid.weights@L, 0, atol=1e-12)
    offdiag = L.tocoo()
    assert np.all(offdiag.data[offdiag.row != offdiag.col] > 0)
    # z is an exact degree-one eigenvector for this independent flux formula.
    z = grid.directions[:, 2]
    np.testing.assert_allclose(L@z, -2*z, atol=1e-12)


def test_diffusion_against_analytic_transient_and_invariant():
    grid = sphere_grid(12)
    initial = 1+.5*grid.directions[:, 2]
    dt, time = .002, 1.
    run = evolve(grid, {'dipole_z': initial}, dt=dt, tmax=time)
    expected = 1+.5*np.exp(-.4*time)*grid.directions[:, 2]
    np.testing.assert_allclose(run['rho'][:, 0], expected, atol=6e-5)
    row = run['records'][0]
    assert not row['converged'] and not row['stable']
    assert abs(row['A']-AREA) < 1e-10
    assert row['M'] > final_record(grid, initial)['M']


def test_positivity_for_zero_support_and_large_step():
    grid = sphere_grid(8)
    pulse = np.zeros(grid.size)
    pulse[3] = 10.
    for rule in ('diffusion','cubic'):
        run = evolve(grid, {'pulse':pulse, 'vacuum':np.zeros(grid.size)}, rule=rule, dt=1., tmax=3.)
        assert np.all(run['rho'] >= 0)
        assert np.all(run['rho'][:,0] > 0)
        np.testing.assert_array_equal(run['rho'][:,1], 0.)
    with pytest.raises(ValueError):
        evolve(grid, {'negative': -np.ones(grid.size)})


def test_cubic_exact_local_flow_and_unstable_vacuum():
    density = np.array([0., .01, 1., 2.])
    a, b, t = .8, 1.2, .3
    reference = density*np.exp(a*t)/np.sqrt(1+(b/a)*density**2*(np.exp(2*a*t)-1))
    np.testing.assert_allclose(reaction_flow(density,t,a,b), reference, atol=1e-14)
    grid = sphere_grid(8)
    run = evolve(grid, {'vacuum':np.zeros(grid.size), 'tiny':np.full(grid.size,1e-8)}, rule='cubic')
    vacuum, tiny = run['records']
    assert vacuum['converged'] and not vacuum['stable']
    assert tiny['stable'] and tiny['convergence_time'] > 15
    assert abs(tiny['M']-AREA) < 1e-6


def test_scaling_distinguishes_rules_and_no_angular_attractor():
    grid = sphere_grid(8)
    states = initial_states(grid)
    assert len(states)==11 and all(np.min(x)>0 for x in states.values())
    for state in states.values():
        assert abs(grid.weights@state-AREA)<1e-12
    for rule in ('diffusion','cubic'):
        run = evolve(grid, {'small':.25*states['mixed_low'], 'large':2*states['random_1']}, rule=rule)
        expected = [AREA*.25, AREA*2] if rule=='diffusion' else [AREA,AREA]
        np.testing.assert_allclose([x['M'] for x in run['records']], expected, atol=1e-6)
        assert all(x['stable'] and x['anisotropy_L2']<1e-5 for x in run['records'])
