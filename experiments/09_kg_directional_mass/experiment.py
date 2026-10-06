"""Experiment 09: an equivalence calibration, not a derivation of KG."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import scipy

from projection_lab.analysis import (angular_power, distribution_distance,
    spherical_harmonic_coefficients, sum_null_momenta)
from projection_lab.kg import (LABELS, RANDOM_SEED, compare, directional_states,
    dispersion, evolve, invariant, match_mass, packet, plane_wave_residual, random_parameters)
from projection_lab.lorentz import analytic_boost
from projection_lab.relativity import four_vector, minkowski_norm_squared
from projection_lab.sphere import integration_weights, uniform_directions

ROOT = Path(__file__).resolve().parents[2]
TOLERANCES = dict(matched_mass=3e-14, matched_field=2e-12, matched_dispersion=3e-14,
    energy_relative_drift=3e-14, exact_control=1e-14, finest_raw_mass=1e-5,
    finest_raw_field=3e-4, refinement_ratio=.15, plane_residual=.001,
    plane_difference=1e-10, spatial_error=1e-11, domain_error=1e-11,
    pair_relative_distance=.1, massless=1e-13, boost=1e-13)


def maximum_errors(run, standard, length):
    return {name: float(np.max(value)) for name, value in compare(run, standard, length).items()}


def run_experiment():
    mass, length, grid_size = 1., 120., 512
    times = np.linspace(0, 20, 161)
    k_values = np.linspace(-4, 4, 161)
    x, phi0, pi0 = packet(grid_size, length)
    standard = evolve(phi0, pi0, length, times, mass**2)
    tables = {key: [] for key in ('states', 'powers', 'coefficients', 'evolution', 'dispersion',
        'pairs', 'plane_waves', 'spatial', 'time_sampling', 'mismatch', 'massless', 'boost')}
    arrays = dict(x=x, times=times, phi_standard=standard['phi'], pi_standard=standard['pi'],
                  energy_standard=standard['energy'], k=k_values)
    raw_convergence = {label: [] for label in LABELS}
    for count in (500, 2000, 10000):
        directions, weights = uniform_directions(count), integration_weights(count)
        raw, analytic = directional_states(directions, mass)
        matched = {label: match_mass(directions, raw[label], weights, mass) for label in LABELS}
        matched_runs, records = {}, {}
        for kind, densities in (('fixed_continuum', raw), ('matched', matched)):
            for label, rho in densities.items():
                a, b, m2 = invariant(directions, rho, weights)
                # Each run receives the reintegrated invariant, not a cached target.
                run = evolve(phi0, pi0, length, times, m2)
                errors = compare(run, standard, length)
                row = dict(N=count, kind=kind, label=label, A=a, Bx=float(b[0]), By=float(b[1]),
                    Bz=float(b[2]), m_squared=m2, m_rho=float(np.sqrt(m2)),
                    mass_error=float(abs(np.sqrt(m2)-mass)), min_rho=float(rho.min()),
                    full_L2=float(np.sqrt(weights@(rho*rho))),
                    energy_initial=float(run['energy'][0]),
                    energy_relative_drift=float(np.max(abs(run['energy']/run['energy'][0]-1))),
                    max_L2=float(max(errors['L2'])), max_Linf=float(max(errors['Linf'])),
                    max_phase_space_L2=float(max(errors['phase_space_L2'])),
                    max_energy_difference=float(max(errors['energy_difference'])))
                tables['states'].append(row)
                for i, time in enumerate(times):
                    tables['evolution'].append(dict(N=count, kind=kind, label=label, time=float(time),
                        energy=float(run['energy'][i]), **{key: float(val[i]) for key, val in errors.items()}))
                if kind == 'fixed_continuum':
                    raw_convergence[label].append(row)
                    continue
                matched_runs[label], records[label] = run, row
                coeff = spherical_harmonic_coefficients(directions, rho, weights, 6)
                powers = angular_power(coeff)
                tables['powers'].extend(dict(N=count, label=label, ell=l, power=p) for l, p in powers.items())
                tables['coefficients'].extend(dict(N=count, label=label, ell=l, m=m,
                    real=c.real, imag=c.imag) for (l, m), c in coeff.items())
                for k, ws, wd in zip(k_values, dispersion(k_values, mass**2), dispersion(k_values, m2)):
                    tables['dispersion'].append(dict(N=count, label=label, k=float(k),
                        omega_standard=float(ws), omega_directional=float(wd), error=float(abs(wd-ws))))
                control = evolve(phi0, pi0, length, times, mass**2)
                row['exact_control_Linf'] = maximum_errors(control, standard, length)['Linf']
                q = four_vector(a, b)
                transformed = analytic_boost(np.array([1., 2., 3.])/np.sqrt(14), .7)@q
                tables['boost'].append(dict(N=count, label=label, rapidity=.7,
                    invariant_before=m2, invariant_after=minkowski_norm_squared(transformed),
                    error=abs(minkowski_norm_squared(transformed)-m2)))
                if count == 10000:
                    arrays[f'rho_{label}'] = rho
                    arrays[f'phi_{label}'] = run['phi']
                    arrays[f'pi_{label}'] = run['pi']
                    for k in (0., .5, 1.2, 3.):
                        for h in (.08, .04, .02):
                            rs = plane_wave_residual(k, mass**2, mass**2, h)
                            rd = plane_wave_residual(k, m2, m2, h)
                            tables['plane_waves'].append(dict(label=label, k=k, h=h,
                                residual_standard=float(np.max(abs(rs))),
                                residual_directional=float(np.max(abs(rd))),
                                residual_difference=float(np.max(abs(rd-rs)))))
        for i, left in enumerate(LABELS):
            for right in LABELS[i+1:]:
                distance = distribution_distance(matched[left], matched[right], weights)
                powers_left = [r['power'] for r in tables['powers'] if r['N'] == count and r['label'] == left and r['ell'] >= 2]
                powers_right = [r['power'] for r in tables['powers'] if r['N'] == count and r['label'] == right and r['ell'] >= 2]
                tables['pairs'].append(dict(N=count, left=left, right=right,
                    rho_L2=distance['l2_distance'], relative_rho_L2=distance['l2_distance']/records[left]['full_L2'],
                    higher_power_L2=float(np.linalg.norm(np.array(powers_left)-powers_right)),
                    mass_difference=abs(records[left]['m_rho']-records[right]['m_rho']),
                    field_L2=maximum_errors(matched_runs[left], matched_runs[right], length)['L2']))
        if count == 10000:
            arrays.update(directions=directions, weights=weights)

    # Independent spatial refinement at common physical times; no sphere involved.
    _, reference_phi, reference_pi = packet(2048, length)
    reference = evolve(reference_phi, reference_pi, length, times, mass**2)
    for size in (64, 128, 256, 512):
        _, f, v = packet(size, length)
        result = evolve(f, v, length, times, mass**2)
        stride = 2048//size
        restricted = dict(phi=reference['phi'][:, ::stride], pi=reference['pi'][:, ::stride], energy=reference['energy'])
        tables['spatial'].append(dict(grid_size=size, **maximum_errors(result, restricted, length)))
    for nt in (41, 81, 161):
        ts = np.linspace(0, 20, nt)
        result = evolve(phi0, pi0, length, ts, mass**2)
        stride = 160//(nt-1)
        tables['time_sampling'].append(dict(observations=nt,
            common_time_Linf=float(np.max(abs(result['phi']-standard['phi'][::stride])))))
    _, wide_phi, wide_pi = packet(1024, 240.)
    wide = evolve(wide_phi, wide_pi, 240., times, mass**2)
    domain_error = float(np.max(abs(wide['phi'][:, 256:768]-standard['phi'])))

    # Actually rescale a directional state and reintegrate for each mismatch.
    for fraction in (0., .001, .005, .01, .02, .05):
        rho = arrays['rho_isotropic']*(1+fraction)
        _, _, m2 = invariant(arrays['directions'], rho, arrays['weights'])
        result = evolve(phi0, pi0, length, times, m2)
        ordinary = evolve(phi0, pi0, length, times, (mass*(1+fraction))**2)
        tables['mismatch'].append(dict(fraction=fraction, m_rho=float(np.sqrt(m2)),
            dispersion_error=float(np.max(abs(dispersion(k_values, m2)-dispersion(k_values, mass**2)))),
            ordinary_same_mass_Linf=maximum_errors(result, ordinary, length)['Linf'],
            **maximum_errors(result, standard, length)))
        arrays[f'mismatch_phi_{fraction}'] = result['phi']

    # Analytic point measures avoid unresolved delta peaks on a sphere grid.
    massless_standard = evolve(phi0, pi0, length, times, 0.)
    for angle in (.3, .1, .03, .01, .003, 0.):
        directions = np.array([[np.sin(angle), 0, np.cos(angle)], [-np.sin(angle), 0, np.cos(angle)]])
        a, b = sum_null_momenta(directions, np.array([.5, .5]))
        m2 = minkowski_norm_squared(four_vector(a, b))
        run = evolve(phi0, pi0, length, times, m2)
        tables['massless'].append(dict(angle=angle, A=a, B_magnitude=float(np.linalg.norm(b)),
            m_squared=m2, analytic_m_squared=float(np.sin(angle)**2),
            invariant_error=float(abs(m2-np.sin(angle)**2)),
            dispersion_error=float(np.max(abs(dispersion(k_values, m2)-abs(k_values)))),
            **maximum_errors(run, massless_standard, length)))
    # An exact massless, nonzero-velocity zero mode exercises sin(omega*t)/omega.
    zero_mode = evolve(np.ones(32), np.full(32, .2), length, times, 0.)
    zero_mode_error = float(np.max(abs(zero_mode['phi']-(1+.2*times[:, None]))))
    tables['plane_waves'].append(dict(label='mismatch_equation', k=1.2, h=.002,
        residual_standard=float(np.max(abs(plane_wave_residual(1.2, 1., 1., .002)))),
        residual_directional=float(np.max(abs(plane_wave_residual(1.2, 1., 1.05**2, .002)))),
        residual_difference=float(np.max(abs(plane_wave_residual(1.2, 1., 1.05**2, .002)-plane_wave_residual(1.2, 1., 1., .002))))))

    matched_rows = [r for r in tables['states'] if r['kind'] == 'matched']
    raw_rows = [r for r in tables['states'] if r['kind'] == 'fixed_continuum']
    finest_raw = [r for r in raw_rows if r['N'] == 10000]
    waves = [r for r in tables['plane_waves'] if r['label'] != 'mismatch_equation']
    t = TOLERANCES
    checks = dict(
        positive_densities=all(r['min_rho'] > 0 for r in tables['states']),
        matched_mass=max(r['mass_error'] for r in matched_rows) < t['matched_mass'],
        matched_dispersion=max(r['error'] for r in tables['dispersion']) < t['matched_dispersion'],
        matched_fields=max(r['max_L2'] for r in matched_rows) < t['matched_field'],
        matched_energy=max(r['max_energy_difference'] for r in matched_rows) < t['matched_field'],
        energy_conservation=max(r['energy_relative_drift'] for r in tables['states']) < t['energy_relative_drift'],
        exact_invariant=max(r['exact_control_Linf'] for r in matched_rows) < t['exact_control'],
        distinct_states=min(r['relative_rho_L2'] for r in tables['pairs']) > t['pair_relative_distance'],
        distinct_higher_modes=max(r['higher_power_L2'] for r in tables['pairs']) > .005,
        finest_sphere_mass=max(r['mass_error'] for r in finest_raw) < t['finest_raw_mass'],
        finest_sphere_field=max(r['max_L2'] for r in finest_raw) < t['finest_raw_field'],
        sphere_refinement=all(rows[-1]['mass_error'] < max(3e-14, t['refinement_ratio']*rows[0]['mass_error'])
            and rows[-1]['max_L2'] < max(2e-12, t['refinement_ratio']*rows[0]['max_L2']) for rows in raw_convergence.values()),
        plane_residual=max(r['residual_directional'] for r in waves if r['h'] == .02) < t['plane_residual'],
        plane_equivalence=max(r['residual_difference'] for r in waves) < t['plane_difference'],
        plane_refinement=all(next(r['residual_standard'] for r in waves if r['label'] == label and r['k'] == k and r['h'] == .02)
            < .08*next(r['residual_standard'] for r in waves if r['label'] == label and r['k'] == k and r['h'] == .08)
            for label in LABELS for k in (0., .5, 1.2, 3.)),
        plane_detects_wrong_mass=tables['plane_waves'][-1]['residual_directional'] > .1,
        spatial_refinement=tables['spatial'][-1]['L2'] < t['spatial_error'] and tables['spatial'][1]['L2'] < tables['spatial'][0]['L2']/10,
        time_observation_invariance=max(r['common_time_Linf'] for r in tables['time_sampling']) < t['exact_control'],
        domain_check=domain_error < t['domain_error'],
        mismatch_sensitive=all(tables['mismatch'][i+1]['L2'] > tables['mismatch'][i]['L2'] for i in range(5)),
        mismatch_matches_ordinary=max(r['ordinary_same_mass_Linf'] for r in tables['mismatch']) < t['matched_field'],
        massless_limit=all(tables['massless'][i+1]['L2'] < tables['massless'][i]['L2'] for i in range(5))
            and tables['massless'][-1]['Linf'] < t['massless'] and tables['massless'][-1]['dispersion_error'] == 0,
        massless_invariant=max(r['invariant_error'] for r in tables['massless']) < t['massless'],
        massless_zero_mode=zero_mode_error < t['massless'],
        boost_invariant=max(r['error'] for r in tables['boost']) < t['boost'])
    axes, coefficients, orders = random_parameters()
    return dict(experiment='09_kg_directional_mass', passed=all(checks.values()), checks=checks,
        tolerances=t, parameters=dict(m_target=mass, c=1, hbar=1, metric='+---', length=length,
            grid_size=grid_size, sphere_N=[500, 2000, 10000], observations=len(times), duration=20.,
            sigma=3., x0=0., k0=1.2, initial_velocity=0., l_max=6, random_seed=RANDOM_SEED,
            random_axes=axes.tolist(), random_coefficients=coefficients.tolist(), random_orders=orders.tolist()),
        analytic_references=analytic, standard_energy=float(standard['energy'][0]),
        standard_energy_relative_drift=float(np.max(abs(standard['energy']/standard['energy'][0]-1))),
        domain_Linf=domain_error, zero_mode_Linf=zero_mode_error, **tables), arrays


def write_results(output, result, arrays):
    output.mkdir(parents=True, exist_ok=False)
    def git(*args):
        proc = subprocess.run(['git', *args], cwd=ROOT, capture_output=True, text=True)
        return proc.stdout.strip() if proc.returncode == 0 else None
    sources = [Path(__file__), Path(__file__).with_name('reporting.py'),
               *[ROOT/'src/projection_lab'/f'{name}.py' for name in ('kg', 'analysis', 'angular_states', 'distributions', 'sphere', 'relativity', 'lorentz')]]
    result['provenance'] = dict(utc=datetime.now(timezone.utc).isoformat(), command=sys.argv,
        git_revision=git('rev-parse', 'HEAD'), git_status=git('status', '--short'),
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        source_sha256={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    for key, value in result.items():
        if isinstance(value, list) and value and isinstance(value[0], dict):
            columns = list(dict.fromkeys(column for row in value for column in row))
            with (output/f'{key}.csv').open('w', newline='', encoding='utf-8') as handle:
                writer = csv.DictWriter(handle, fieldnames=columns)
                writer.writeheader()
                writer.writerows(value)
    np.savez_compressed(output/'arrays.npz', **arrays)
    spec = importlib.util.spec_from_file_location('kg09_reporting', Path(__file__).with_name('reporting.py'))
    reporting = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reporting)
    result['figures'] = reporting.figures(output, result, arrays)
    (output/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    (output/'report.md').write_text(reporting.report(result), encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    output = args.output_dir or ROOT/'results/09_kg_directional_mass/runs'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    if output.exists():
        parser.error(f'Output already exists: {output}')
    result, arrays = run_experiment()
    write_results(output, result, arrays)
    print(json.dumps(dict(passed=result['passed'], checks=result['checks'], output=str(output)), indent=2))
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
