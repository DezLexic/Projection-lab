"""Experiment 04: controlled operational sensitivity to angular modes.

No evolution law is posited. Parts 1–3 compare identical kernels and probes
across the unchanged Experiment 03 states. c=1; metric (+---).
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.special import sph_harm_y

from projection_lab.analysis import angular_power, spherical_harmonic_coefficients
from projection_lab.angular_states import AREA, DEFINITIONS, construct_states
from projection_lab.interactions import interaction_moments, moment_response, harmonic_response
from projection_lab.sphere import uniform_directions, integration_weights

ROOT = Path(__file__).resolve().parents[2]
# Reuse 03's complete numerical precondition audit and table conventions.
spec = importlib.util.spec_from_file_location('projection_lab_experiment03', ROOT/'experiments/03_angular_modes/experiment.py')
baseline = importlib.util.module_from_spec(spec)
spec.loader.exec_module(baseline)

C0, C1, LAMBDA2, EPSILON = 1.0, 0.25, 0.5, 0.6
RESPONSE_SCALE = AREA**2
# Declared before measuring. Errors are scaled by (4*pi)^2.
TOLERANCES = {'response_error': 1e-5, 'harmonic_agreement': 1e-12,
              'minimum_improvement': 10.0, 'finite_signal': 0.005,
              'relative_signal_error': 1e-3, 'probe_mode_error': 5e-5}


def probe_density(directions, axis, dipole=0.0):
    axis = np.asarray(axis, dtype=float)
    if axis.shape != (3,) or not np.all(np.isfinite(axis)) or not np.isclose(np.linalg.norm(axis), 1, atol=1e-12, rtol=0):
        raise ValueError('Probe axis must be a finite unit 3-vector.')
    if not np.isfinite(dipole) or abs(dipole) > 0.3:
        raise ValueError('Probe dipole must be finite and have magnitude <= 0.3.')
    return 1 + dipole*directions[:, 0] + EPSILON*(3*(directions@axis)**2-1)/2


def analytic_response(label, axis, dipole=0.0):
    s = DEFINITIONS[label]
    low = RESPONSE_SCALE*(C0+C1*s['dipole']*dipole/9)
    shape = s['alpha']*(3*axis[2]**2-1)/2 + s['beta']*(axis[0]**2-axis[1]**2)
    return low, low + RESPONSE_SCALE*LAMBDA2*EPSILON*shape/25


def coefficients_from_record(record):
    return {(c['l'], c['m']): complex(c['real'], c['imag']) for c in record['coefficients']}


def measure_probe(name, n, w, axis, dipole, lmax):
    rho = probe_density(n, axis, dipole)
    moments = interaction_moments(n, rho, w)
    a, b, t = moments
    coeffs = spherical_harmonic_coefficients(n, rho, w, lmax)
    theta, phi = np.arctan2(np.hypot(*axis[:2]), axis[2]), np.arctan2(axis[1], axis[0])
    expected = {key: 0j for key in coeffs}
    expected[0, 0] = complex(np.sqrt(AREA))
    expected[1, -1] = complex(dipole*np.sqrt(2*np.pi/3))
    expected[1, 1] = -expected[1, -1]
    for m in range(-2, 3):
        expected[2, m] = complex(EPSILON*AREA/5*np.conjugate(sph_harm_y(2, m, theta, phi)))
    record = {'probe': name, 'sample_count': len(n), 'axis': list(map(float, axis)), 'dipole_x': dipole,
              'A': a, 'B': b.tolist(), 'M2': float(a*a-b@b), 'M': float(np.sqrt(a*a-b@b)),
              'l2_norm': float(np.sqrt(np.dot(w, rho*rho))), 'tensor': t.tolist(),
              'sampled_minimum': float(rho.min()), 'proven_minimum_bound': 1-EPSILON/2-abs(dipole),
              'analytic_A': AREA, 'analytic_B': [AREA*dipole/3, 0, 0],
              'analytic_M': float(AREA*np.sqrt(1-dipole*dipole/9)),
              'coefficients': [{'l': ell, 'm': m, 'real': v.real, 'imag': v.imag,
                                'analytic_real': expected[ell, m].real, 'analytic_imag': expected[ell, m].imag,
                                'normalized_error': abs(v-expected[ell, m])/np.sqrt(AREA)}
                               for (ell, m), v in coeffs.items()],
              'power': {str(k): v for k, v in angular_power(coeffs).items()}}
    return record, moments, coeffs


def run_experiment(sample_counts, angle_count=73):
    if isinstance(angle_count, bool) or not isinstance(angle_count, int) or angle_count < 5:
        raise ValueError('angle_count must be an integer >= 5.')
    precondition = baseline.run_experiment(sample_counts, l_max=4)
    counts = precondition['sample_counts']
    result = {'experiment': '04_hidden_structure_dynamics', 'sample_counts': counts, 'l_max': 4,
              'definitions': DEFINITIONS, 'states': precondition['states'], 'pairs': precondition['pairs'],
              'precondition': {k: precondition[k] for k in ('checks', 'passed', 'convergence', 'tolerances')},
              'kernels': {'low': [C0, C1, 0.0], 'quad': [C0, C1, LAMBDA2]},
              'epsilon': EPSILON, 'tolerances': TOLERANCES, 'angle_count': angle_count,
              'probes': [], 'responses': [], 'sweep': [], 'convergence': []}
    for count in counts:
        n, w = uniform_directions(count), integration_weights(count)
        densities = construct_states(n)
        states = {s['label']: s for s in result['states'] if s['sample_count'] == count}
        moments = {label: interaction_moments(n, rho, w) for label, rho in densities.items()}
        coeffs = {label: coefficients_from_record(s) for label, s in states.items()}
        for label, state in states.items():
            state['l2_norm'] = float(np.sqrt(np.dot(w, densities[label]**2)))
            state['tensor'] = moments[label][2].tolist()
        probes = [('z', np.array([0., 0., 1.]), 0., None, None),
                  ('x', np.array([1., 0., 0.]), 0., None, None),
                  ('z_dipole_x', np.array([0., 0., 1.]), .3, None, None)]
        if count == counts[-1]:
            for plane in ('xz', 'yz'):
                for index, theta in enumerate(np.linspace(0, np.pi, angle_count)):
                    axis = np.array([np.sin(theta), 0., np.cos(theta)]) if plane == 'xz' else np.array([0., np.sin(theta), np.cos(theta)])
                    probes.append((f'{plane}_{index:03d}', axis, 0., plane, float(theta)))
        for name, axis, dipole, plane, theta in probes:
            record, pm, pc = measure_probe(name, n, w, axis, dipole, result['l_max'])
            result['probes'].append(record)
            for label in states:
                low = moment_response(moments[label], pm, C0, C1, 0)
                quad = moment_response(moments[label], pm, C0, C1, LAMBDA2)
                exact_low, exact_quad = analytic_response(label, axis, dipole)
                hlow = harmonic_response(coeffs[label], pc, [C0, C1])
                hquad = harmonic_response(coeffs[label], pc, [C0, C1, LAMBDA2])
                response = {'sample_count': count, 'label': label, 'group': DEFINITIONS[label]['group'],
                            'probe': name, 'R_low': low, 'R_quad': quad,
                            'analytic_low': exact_low, 'analytic_quad': exact_quad,
                            'low_error': abs(low-exact_low), 'quad_error': abs(quad-exact_quad),
                            'harmonic_low_real': float(hlow.real), 'harmonic_quad_real': float(hquad.real),
                            'harmonic_max_error': float(max(abs(hlow-low), abs(hquad-quad)))}
                if plane is None:
                    result['responses'].append(response)
                else:
                    result['sweep'].append({**response, 'plane': plane, 'angle_radians': theta,
                                            'angle_degrees': float(np.degrees(theta))})
        pairs = [p for p in result['pairs'] if p['sample_count'] == count]
        rows = [r for r in result['responses'] if r['sample_count'] == count]
        gaps = {kind: max(abs(next(r for r in rows if r['probe'] == probe and r['label'] == p['left'])[kind]
                              - next(r for r in rows if r['probe'] == probe and r['label'] == p['right'])[kind])
                         for probe in ('z', 'x', 'z_dipole_x') for p in pairs)
                for kind in ('R_low', 'R_quad')}
        result['convergence'].append({'sample_count': count,
            **{f'max_delta_{key}': max(p['differences'][key] for p in pairs)
               for key in ('A', 'B_vector', 'B_magnitude', 'M', 'four_momentum')},
            'minimum_l2_distance': min(p['l2_distance'] for p in pairs),
            'max_delta_R_low': gaps['R_low'], 'max_delta_R_quad': gaps['R_quad'],
            'max_response_error': max(max(r['low_error'], r['quad_error']) for r in rows),
            'AB_z_signal': next(r['R_quad'] for r in rows if r['label'] == 'B' and r['probe'] == 'z')
                           - next(r['R_quad'] for r in rows if r['label'] == 'A' and r['probe'] == 'z')})
    fine, coarse = result['convergence'][-1], result['convergence'][0]
    finest = [r for r in result['responses']+result['sweep'] if r['sample_count'] == counts[-1]]
    predicted_signal = RESPONSE_SCALE*LAMBDA2*EPSILON*.8/25
    tol = TOLERANCES
    checks = {'experiment03_precondition': precondition['passed'],
              'low_control_blind': fine['max_delta_R_low']/RESPONSE_SCALE <= tol['response_error'],
              'all_responses_match_analytic': max(max(r['low_error'], r['quad_error']) for r in finest)/RESPONSE_SCALE <= tol['response_error'],
              'tensor_and_harmonics_agree': max(r['harmonic_max_error'] for r in result['responses']+result['sweep'])/RESPONSE_SCALE <= tol['harmonic_agreement'],
              'probe_modes_match': max(c['normalized_error'] for p in result['probes'] if p['sample_count'] == counts[-1] for c in p['coefficients']) <= tol['probe_mode_error'],
              'probes_nonnegative': all(p['sampled_minimum'] >= p['proven_minimum_bound']-1e-12 for p in result['probes']),
              'finite_quad_signal': abs(fine['AB_z_signal'])/RESPONSE_SCALE >= tol['finite_signal'],
              'quad_signal_matches_prediction': abs(fine['AB_z_signal']-predicted_signal)/predicted_signal <= tol['relative_signal_error'],
              'quad_signal_stable_under_refinement': abs(fine['AB_z_signal']-coarse['AB_z_signal'])/predicted_signal <= tol['relative_signal_error']}
    for key in ('A', 'B_vector', 'B_magnitude', 'M', 'four_momentum', 'R_low'):
        checks[f'{key}_residual_shrinks'] = fine[f'max_delta_{key}'] <= coarse[f'max_delta_{key}']/tol['minimum_improvement']
    result.update(checks={k: bool(v) for k, v in checks.items()})
    result['passed'] = all(result['checks'].values())
    result['outcome'] = 'controlled angular-mode sensitivity verified' if result['passed'] else 'unresolved numerical discrepancy'
    return result


def write_csv(output, name, rows):
    with (output/name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_tables(result, output):
    files = baseline.write_tables(result, output)
    # Extend the existing target-state table with the requested full-density norm.
    with (output/'states.csv').open(encoding='utf-8', newline='') as stream:
        rows = list(csv.DictReader(stream))
    for row, s in zip(rows, result['states'], strict=True):
        row['l2_norm'] = s['l2_norm']
    write_csv(output, 'states.csv', rows)
    tables = {'responses.csv': result['responses'], 'orientation_sweep.csv': result['sweep'],
              'convergence.csv': result['convergence'],
              'probes.csv': [{k: v for k, v in p.items() if k not in ('coefficients', 'power', 'tensor', 'axis', 'B', 'analytic_B')} |
                             {f'B{axis}': p['B'][i] for i, axis in enumerate('xyz')} |
                             {f'axis_{axis}': p['axis'][i] for i, axis in enumerate('xyz')} for p in result['probes']],
              'probe_coefficients.csv': [{'probe': p['probe'], 'N': p['sample_count'], **c} for p in result['probes'] for c in p['coefficients']],
              'probe_power.csv': [{'probe': p['probe'], 'N': p['sample_count'], 'l': ell, 'power': power}
                                  for p in result['probes'] for ell, power in p['power'].items()]}
    for name, rows in tables.items():
        write_csv(output, name, rows)
    return files + list(tables)


def write_report(result, output):
    n = result['sample_counts'][-1]
    lines = ['# Experiment 04: hidden angular structure and controlled interactions', '',
             f"**{'PASS' if result['passed'] else 'FAIL / UNRESOLVED'}**, finest N={n:,}. Parts 1–3 only; no time evolution.", '',
             'c=1; E=A, p=B. K_low(mu)=1+0.25*mu; K_quad(mu)=1+0.25*mu+0.5*P2(mu).',
             'P2(mu)=(3*mu^2-1)/2. Primary probe: sigma_a=1+0.6*P2(n dot a).',
             'Fixed axes: z, x. Supplementary probe: 1+0.3*n_x+0.6*P2(n_z), testing a nonzero dipole coupling.',
             'Sweeps: a=(sin(theta),0,cos(theta)) and a=(0,sin(theta),cos(theta)), theta=0..180 degrees.', '',
             '## Measured target moments', '', '| State | A | Bx | By | Bz | M | L2 norm |',
             '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for s in result['states']:
        if s['sample_count'] == n:
            lines.append(f"| {s['label']} | {s['A']:.9f} | {s['B'][0]:.9e} | {s['B'][1]:.9e} | {s['B'][2]:.9e} | {s['M']:.9f} | {s['l2_norm']:.9f} |")
    lines += ['', '## Measured fixed-probe responses', '', '| Probe | State | R_low | R_quad | Analytic R_quad |', '| --- | --- | ---: | ---: | ---: |']
    for r in result['responses']:
        if r['sample_count'] == n:
            lines.append(f"| {r['probe']} | {r['label']} | {r['R_low']:.9f} | {r['R_quad']:.9f} | {r['analytic_quad']:.9f} |")
    lines += ['', '## Convergence (raw absolute differences)', '',
              '| N | max delta A | max norm(delta B) | max delta abs(B) | max delta M | max delta R_low | max delta R_quad | AB z signal |',
              '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for r in result['convergence']:
        lines.append('| '+str(r['sample_count'])+' | '+' | '.join(f"{r[k]:.8g}" for k in ('max_delta_A','max_delta_B_vector','max_delta_B_magnitude','max_delta_M','max_delta_R_low','max_delta_R_quad','AB_z_signal'))+' |')
    lines += ['', '## Checks', ''] + [f"- {key}: {'PASS' if value else 'FAIL'}" for key, value in result['checks'].items()]
    lines += ['', '## Analytic explanation', '',
              'The addition theorem gives eigenvalue 4*pi*c_l/(2*l+1) for Y_lm. A missing Legendre term has zero eigenvalue.',
              'For rho=1+d*n_x+alpha*q_z+beta*q_xy and sigma=1+h*n_x+epsilon*P2(n dot a):', '',
              '```text', 'R_low = (4*pi)^2 * (1 + 0.25*d*h/9)',
              'R_quad - R_low = (4*pi)^2 * 0.5*0.6/25 * [alpha*P2(a_z) + beta*(a_x^2-a_y^2)]', '```', '',
              'This follows from spherical-harmonic orthogonality and the [NIST addition theorem](https://dlmf.nist.gov/14.30#E9).',
              'Measured tensor and harmonic contractions use the same uncorrected quadrature and agree independently.', '',
              '## Six research answers', '',
              '1. The groups have exactly equal continuum E,p,M; measured residuals approach those targets.',
              '2. An l<=1 kernel cannot distinguish members of either matched group in the continuum.',
              '3. An l=2 kernel can distinguish them when the probe overlaps their differing quadrupole components.',
              '4. The signal converges to a finite value; AB with the z probe tends to (4*pi)^2*0.0096.',
              '5. Harmonic eigenvalues predict both zero responses to absent modes and finite quadrupole contrasts.',
              '6. The minimum addition is a nonzero l=2 kernel coefficient AND probe l=2 overlap with the state difference.', '',
              '## Limitations and expected degeneracies', '',
              'A z probe cannot separate A/C, B/D, or E/G. The x probe and orientation sweeps expose q_xy.',
              'The primary even probe has no continuum dipole, so rest/moving counterparts share responses; the supplementary dipole probe tests c1 explicitly.',
              'The isotropic sweep is flat analytically but retains small finite-grid orientation ripple; no sample or moment corrections are applied.',
              'This verifies operational distinguishability in a mathematical interaction model. It does not demonstrate time trajectories, a fundamental interaction, spin, hidden variables, or particle substructure.',
              'Part 4 is omitted: a conservative evolution needs an additional justified generator beyond this response functional.', '',
              '## Figures', '']
    lines += [f'- [{Path(path).name}]({path})' for path in result['outputs']['figures'] if path.endswith('.png')]
    lines += ['', '## Machine-readable evidence', '', '[Complete summary and provenance](summary.json)', '']
    lines += [f'- [{path}]({path})' for path in result['outputs']['tables']]
    lines += ['', 'Full target/probe harmonics, angular powers, norms, response errors, and pair residuals are retained in JSON and linked CSV tables.', '',
              'Each response references the target and probe records by (sample_count,label) and (sample_count,probe); these store their moments and modes once.', '']
    (output/'report.md').write_text('\n'.join(lines), encoding='utf-8')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=int, nargs='+', default=[500, 2000, 10000])
    parser.add_argument('--angle-count', type=int, default=73)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args(argv)
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    output = args.output_dir or ROOT/'results/04_hidden_structure_dynamics/runs'/run_id
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error('Output destination must be absent or empty; previous artifacts cannot be overwritten.')
    try:
        result = run_experiment(args.samples, args.angle_count)
    except ValueError as exc:
        parser.error(str(exc))
    provenance = baseline.provenance()
    for p in Path(__file__).parent.glob('*.py'):
        provenance['source_sha256'][p.relative_to(ROOT).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    result.update(run_id=run_id, timestamp_utc=datetime.now(timezone.utc).isoformat(), provenance=provenance,
                  conventions={'c': 1, 'metric': '+---', 'sampling': 'midpoint-z Fibonacci, 4*pi/N weights',
                               'random_seed': None, 'clipping': False, 'moment_correction': False,
                               'harmonics': 'orthonormal complex with Condon–Shortley; a_lm=integral rho*conj(Y_lm)',
                               'response_units': 'squared integrated density units, dimensionless kernel',
                               'normalization': 'Q errors / (4*pi), response errors / (4*pi)^2',
                               'sweep': 'finest grid only; both xz and yz meridians, inclusive 0..pi'},
                  outputs={'tables': [], 'figures': [], 'report': 'report.md', 'complete': False})
    output.mkdir(parents=True, exist_ok=True)
    def save():
        (output/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    save()
    result['outputs']['tables'] = write_tables(result, output)
    plot_spec = importlib.util.spec_from_file_location('projection_lab_experiment04_plotting', Path(__file__).with_name('plotting.py'))
    plotting = importlib.util.module_from_spec(plot_spec)
    plot_spec.loader.exec_module(plotting)
    result['outputs']['figures'] = plotting.make_figures(result, output)
    write_report(result, output)
    result['outputs']['complete'] = True
    save()
    print(f"Experiment 04: {'PASS' if result['passed'] else 'FAIL / UNRESOLVED'}")
    print(f'Saved report: {output / "report.md"}')
    for key, value in result['checks'].items():
        if not value:
            print(f'  Failed: {key}')
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
