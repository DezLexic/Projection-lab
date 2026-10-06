"""Experiment 08: local directional surface dynamics and the original mass."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import eye
from scipy.sparse.linalg import splu
from scipy.special import sph_harm_y
from scipy.spatial.distance import pdist

from projection_lab.analysis import angular_power, spherical_harmonic_coefficients
from projection_lab.surface import (AREA, OBS_NAMES, sphere_grid, initial_states,
                                    evolve, final_record, l2)

ROOT = Path(__file__).resolve().parents[2]
SCALES = [.25, .5, .75, 1., 1.25, 1.5, 2.]
TOLERANCES = dict(stationarity=1e-7, family=1e-5, conservation=1e-8,
                  mass=1e-6, finest_decay_relative=.025, reuse=1e-10)


def clusters(features, tolerance):
    if len(features) == 1:
        return [1]
    return fcluster(linkage(pdist(np.asarray(features)), method='complete'),
                    tolerance, criterion='distance').tolist()


def compare_finals(grid, run):
    """Three independent complete-link partitions; do not assume equal P => rotation."""
    stable = [i for i, r in enumerate(run['records']) if r['stable']]
    records = [run['records'][i] for i in stable]
    mass_ids = clusters([[r['M']] for r in records], TOLERANCES['family'])
    power_ids = clusters([[r[f'P{ell}'] for ell in range(7)] for r in records], TOLERANCES['family'])
    shape_ids = clusters((run['rho'][:, stable]*np.sqrt(grid.weights[:, None])).T,
                         TOLERANCES['family'])
    for i, m, p, s in zip(stable, mass_ids, power_ids, shape_ids):
        run['records'][i].update(mass_cluster=m, power_cluster=p, state_cluster=s,
            shape_family='isotropic' if run['records'][i]['anisotropy_L2'] < TOLERANCES['family'] else 'unresolved_angular')
    pairs = []
    for i in stable:
        for j in stable:
            pairs.append(dict(rule=run['records'][i]['rule'], N=grid.size,
                left=run['labels'][i], right=run['labels'][j],
                L2=float(l2(grid, (run['rho'][:, i]-run['rho'][:, j])[:, None])[0]),
                mass_distance=abs(run['records'][i]['M']-run['records'][j]['M']),
                power_distance=float(np.linalg.norm([run['records'][i][f'P{k}']-
                    run['records'][j][f'P{k}'] for k in range(7)]))))
    return pairs


def decay_calibration(grid, dt=.002, duration=1.):
    z = grid.directions[:, 2]
    theta = np.arccos(z)
    phi = np.arctan2(grid.directions[:, 1], grid.directions[:, 0])
    indices = [(ell, m) for ell in range(1, 5) for m in (0, ell)]
    modes = np.column_stack([sph_harm_y(ell, m, theta, phi).real for ell, m in indices])
    modes -= (grid.weights@modes)[None, :]/AREA
    modes /= np.max(abs(modes), axis=0)
    rho = 1+.4*modes
    denom = np.sum(grid.weights[:, None]*modes*modes, axis=0)
    solve = splu(eye(grid.size, format='csc')-.2*dt*grid.laplacian).solve
    times, amps = [0.], [np.full(len(indices), .4)]
    minimum = float(rho.min())
    for step in range(1, round(duration/dt)+1):
        rho = solve(rho)
        minimum = min(minimum, float(rho.min()))
        if step % max(1, round(.02/dt)) == 0:
            times.append(step*dt)
            amps.append(np.sum(grid.weights[:, None]*modes*(rho-1), axis=0)/denom)
    times, amps = np.array(times), np.array(amps)
    measured = -np.polyfit(times, np.log(amps), 1)[0]
    rows = []
    for j, (ell, m) in enumerate(indices):
        expected = .2*ell*(ell+1)
        rate_discrete = -.2*np.dot(grid.weights*modes[:, j], grid.laplacian@modes[:, j])/denom[j]
        rows.append(dict(N=grid.size, dt=dt, ell=ell, m=m,
            measured_rate=float(measured[j]), expected_rate=expected,
            relative_error=float(abs(measured[j]/expected-1)),
            initial_rayleigh_rate=float(rate_discrete), min_rho=minimum))
    traces = [dict(N=grid.size, dt=dt, ell=ell, m=m, time=float(t), amplitude=float(amps[k, j]))
              for k, t in enumerate(times) for j, (ell, m) in enumerate(indices)]
    return rows, traces


def rotation_control(grid):
    # q_x is q_z after a 90-degree rotation. Analytic pullback aligns exactly;
    # different sampled normalizers add a small, reported quadrature error.
    n = grid.directions
    qz, qx = 1+.8*(3*n[:, 2]**2-1)/2, 1+.8*(3*n[:, 0]**2-1)/2
    pz = angular_power(spherical_harmonic_coefficients(n, qz, grid.weights, 6))
    px = angular_power(spherical_harmonic_coefficients(n, qx, grid.weights, 6))
    return dict(N=grid.size, unaligned_L2=float(l2(grid, (qz-qx)[:, None])[0]),
        analytic_aligned_L2=0., raw_power_distance=float(np.linalg.norm([pz[k]-px[k] for k in pz])),
        normalized_aligned_L2=float(l2(grid, (qz*AREA/(grid.weights@qz)-qz*AREA/(grid.weights@qx))[:, None])[0]),
        interpretation='Known analytic rotation; equal power alone is not a sufficient equivalence test.')


def evaluate_checks(r):
    main, scale, vacuum, params = (r[k] for k in ('final_states', 'scaling', 'vacuum_scan', 'parameters'))
    allrows = main+scale+vacuum+params
    diffusion = [x for x in allrows if x['rule'] == 'diffusion']
    positive = [x for x in allrows if x['rule'] == 'cubic' and not x['vacuum']]
    finest = max(x['N'] for x in main)
    decay = [x for x in r['decay_rates'] if x['N'] == finest]
    return {k: bool(v) for k, v in dict(
        all_runs_converged=all(x['converged'] for x in allrows),
        positivity=all(x['min_rho_seen'] >= 0 for x in allrows),
        original_invariant_reused=max(x['invariant_reuse_error'] for x in allrows) < TOLERANCES['reuse'],
        diffusion_conserves_A=max(x['max_A_drift'] for x in diffusion) < TOLERANCES['conservation'],
        isotropic_finals=max(x['anisotropy_L2'] for x in allrows) < TOLERANCES['family'],
        sustained_stationarity=all(x['rhs_L2'] < TOLERANCES['stationarity'] and x['relative_rhs'] < TOLERANCES['stationarity']
            and max(abs(x[f'd_{key}_dt']) for key in OBS_NAMES) < TOLERANCES['stationarity'] for x in allrows),
        continuum_baseline=max(abs(x['M']-AREA*x['amplitude']) for x in r['baseline']) < TOLERANCES['mass'],
        continuous_diffusion_scaling=max(abs(x['M']-AREA*x['scale']) for x in scale if x['rule']=='diffusion') < TOLERANCES['mass'],
        cubic_amplitude_selection=max(abs(x['M']-AREA*np.sqrt(x['a']/x['b'])) for x in positive) < TOLERANCES['mass'],
        vacuum_stability=all(x['stable'] == (x['rule']=='diffusion') for x in vacuum if x['vacuum']),
        decay_calibrated=max(x['relative_error'] for x in decay) < TOLERANCES['finest_decay_relative'],
        decay_refines=max(x['relative_error'] for x in decay) < max(x['relative_error'] for x in r['decay_rates'] if x['N']==min(y['N'] for y in main)),
        temporal_refines=all(rows[-1]['reference_L2'] < rows[0]['reference_L2'] for rows in
                            [[x for x in r['time_refinement'] if x['rule']==rule] for rule in ('diffusion','cubic')]),
        rotations_refine=r['rotations'][-1]['raw_power_distance'] < r['rotations'][0]['raw_power_distance'],
        harmonic_reuse=r['harmonic_reuse_error'] < 1e-10,
    ).items()}


def run_experiment(nz_values=(16, 32, 70), progress=print):
    r = dict(experiment='08_stable_directional_modes', tolerances=TOLERANCES,
        conventions=dict(c=1, radius=1, solid_angle=AREA, primary_initial_A=AREA,
            positivity='M-matrix backward Euler diffusion + exact nonnegative cubic flow; no clipping',
            normalization='Only primary initial conditions are normalized, never timesteps.',
            stable='Five consecutive 0.5-time diagnostic intervals pass absolute field-change, RHS, relative RHS and every observable derivative <1e-7; cubic vacuum additionally excluded analytically as unstable.',
            harmonic_power='Raw P_l through l=6, plus separately named mean-subtracted powers.',
            clustering='Complete-link absolute 1e-5 thresholds on mass, raw power vector, and weighted full-state L2 separately; constant shapes are rotation invariant.',
            equations={'diffusion':'rho_t = D Delta_S2 rho', 'cubic':'rho_t = D Delta_S2 rho + a rho - b rho^3'},
            main_parameters=dict(D=.2, a=1., b=1., dt=.05, tmax=80., diagnostic_interval=.5)),
        final_states=[], scaling=[], vacuum_scan=[], parameters=[], decay_rates=[],
        decay_traces=[], pairs=[], rotations=[], time_refinement=[], trajectories=[], baseline=[],
        harmonic_reuse_error=0., arrays={})

    def save_run(grid, run, collection, tag, traces=False, metadata=None):
        r['arrays'][tag] = run['rho']
        for row in run['records']:
            if metadata:
                row.update(metadata)
            r[collection].append(row)
        if traces:
            for t, obs in run['history']:
                for j, label in enumerate(run['labels']):
                    r['trajectories'].append(dict(run=tag, N=grid.size, initial=label, time=t,
                        **dict(zip(OBS_NAMES, map(float, obs[:, j])))))

    for nz in nz_values:
        grid = sphere_grid(nz)
        progress(f'Running N={grid.size}: primary dynamics, scaling, vacuum and decay controls', flush=True)
        states = initial_states(grid)
        r['arrays'][f'directions_{grid.size}'] = grid.directions
        r['arrays'][f'initial_{grid.size}'] = np.column_stack(list(states.values()))
        r['rotations'].append(rotation_control(grid))
        for rule in ('diffusion', 'cubic'):
            run = evolve(grid, states, rule=rule)
            r['pairs'].extend(compare_finals(grid, run))
            save_run(grid, run, 'final_states', f'{rule}_{grid.size}', traces=True)
            # Scale an actually evolved representative, rather than its analytic target.
            representative = run['rho'][:, 0]
            scaled = {str(s): s*representative for s in SCALES}
            scale_run = evolve(grid, scaled, rule=rule)
            for row, s in zip(scale_run['records'], SCALES):
                row['scale'] = s
            save_run(grid, scale_run, 'scaling', f'scaling_{rule}_{grid.size}')
            amplitudes = [0., 1e-8, 1e-6, 1e-4, .01, .1]
            vac = evolve(grid, {str(s): np.full(grid.size, s) for s in amplitudes}, rule=rule)
            for row, s in zip(vac['records'], amplitudes):
                row['initial_amplitude'] = s
            save_run(grid, vac, 'vacuum_scan', f'vacuum_{rule}_{grid.size}', traces=True)
        rates, traces = decay_calibration(grid)
        r['decay_rates'].extend(rates)
        r['decay_traces'].extend(traces)
        for amplitude in np.linspace(0, 2, 101):
            r['baseline'].append(dict(N=grid.size, amplitude=float(amplitude),
                **final_record(grid, np.full(grid.size, amplitude))))
        measured = final_record(grid, states['mixed_low'])
        independent = angular_power(spherical_harmonic_coefficients(grid.directions, states['mixed_low'], grid.weights, 6))
        r['harmonic_reuse_error'] = max(r['harmonic_reuse_error'], max(abs(measured[f'P{k}']-v) for k, v in independent.items()))

    grid = sphere_grid(nz_values[0])
    progress('Running full 3x3x3 parameter grid with all 11 initial patterns', flush=True)
    for D in (.16, .2, .24):
        for a in (.8, 1., 1.2):
            for b in (.8, 1., 1.2):
                run = evolve(grid, initial_states(grid), rule='cubic', D=D, a=a, b=b)
                save_run(grid, run, 'parameters', f'parameter_{D}_{a}_{b}')
    progress('Checking timestep refinement on both equations at t=1', flush=True)
    grid = sphere_grid(nz_values[1])
    states = {'mixed_low': initial_states(grid)['mixed_low']}
    for rule in ('diffusion', 'cubic'):
        ref = evolve(grid, states, rule=rule, dt=.00625, tmax=1.)['rho']
        for dt in (.1, .05, .025, .0125):
            run = evolve(grid, states, rule=rule, dt=dt, tmax=1.)
            r['time_refinement'].append(dict(rule=rule, N=grid.size, dt=dt,
                reference_dt=.00625, reference_L2=float(l2(grid, run['rho']-ref)[0]),
                A=run['records'][0]['A'], M=run['records'][0]['M']))
    r['checks'] = evaluate_checks(r)
    r['passed'] = all(r['checks'].values())
    r['classification'] = ['PASS-B', 'PASS-C'] if r['passed'] else ['FAIL / DEBUG']
    r['mass_gap'] = dict(established=False, diffusion='Continuous stable constants include masses arbitrarily close to zero.',
        cubic='One positive constant attractor at each fixed a,b. Vacuum is unstable. The positive mass is 4*pi*sqrt(a/b), a freely chosen parameter scale.',
        minimum_stable_positive_mass_diffusion=None, stable_vacuum_cubic=False)
    return r


def write_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, keys)
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args(argv)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    output = args.output_dir or ROOT/'results/08_stable_directional_modes/runs'/stamp
    if output.exists():
        parser.error('Output directory already exists; recorded artifacts are never overwritten.')
    output.mkdir(parents=True)
    r = run_experiment()
    arrays = r.pop('arrays')
    np.savez_compressed(output/'states.npz', **arrays)
    tables = ['final_states', 'scaling', 'vacuum_scan', 'parameters', 'decay_rates',
              'decay_traces', 'pairs', 'rotations', 'time_refinement', 'trajectories', 'baseline']
    for table in tables:
        write_csv(output/f'{table}.csv', r[table])
    source_paths = [Path(__file__), Path(__file__).with_name('reporting.py'),
        Path(__file__).with_name('README.md'), ROOT/'src/projection_lab/surface.py',
        ROOT/'src/projection_lab/analysis.py', ROOT/'src/projection_lab/angular_states.py',
        ROOT/'src/projection_lab/relativity.py', ROOT/'src/projection_lab/sphere.py',
        ROOT/'tests/test_surface.py', ROOT/'tests/test_experiment08_runner.py']
    r['provenance'] = dict(utc_run_id=stamp, python=platform.python_version(), numpy=np.__version__,
        scipy=scipy.__version__, seeds=[1, 2, 3], source_sha256={str(p.relative_to(ROOT)).replace('\\','/'): hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths})
    spec = importlib.util.spec_from_file_location('report08', Path(__file__).with_name('reporting.py'))
    reporting = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reporting)
    figures = reporting.plot_results(output, r, arrays)
    (output/'report.md').write_text(reporting.report(r), encoding='utf-8')
    r['outputs'] = dict(complete=True, figures=figures, tables=[f'{t}.csv' for t in tables],
                        states='states.npz', report='report.md')
    # Long time-series remain in CSV, with row counts in strict JSON.
    r['trajectory_rows'] = len(r.pop('trajectories'))
    r['decay_trace_rows'] = len(r.pop('decay_traces'))
    (output/'summary.json').write_text(json.dumps(r, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(dict(output=str(output), passed=r['passed'], checks=r['checks']), indent=2))
    return 0 if r['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
