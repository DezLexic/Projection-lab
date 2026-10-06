"""Experiment 07 — Spinor Lift and the Double Cover."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from projection_lab import lorentz, spin

ROOT = Path(__file__).resolve().parents[2]
AXES = np.eye(3)
SEED = 707
TOLERANCE = 1e-10  # Absolute errors, fixed before measurements.
SIGNAL = 1e-6
TITLE = 'Experiment 07 — Spinor Lift and the Double Cover'
TABLES = ('covering', 'vector_controls', 'boost_conventions', 'rotation_sweep',
          'rotation_controls', 'spinor_sweep', 'spinor_controls', 'interference',
          'holonomy', 'histories', 'history_pairs', 'path_controls', 'path_refinement')


def norm(a):
    return float(np.linalg.norm(a))


def complex_record(a):
    return {'real': a.real.tolist(), 'imag': a.imag.tolist()}


def rotation_row(theta):
    s = spin.rotation(AXES[2], theta)
    v = spin.to_lorentz(s)
    return {'theta': float(theta), 'theta_over_pi': float(theta / np.pi),
            'spin_plus': norm(s-spin.IDENTITY), 'spin_minus': norm(s+spin.IDENTITY),
            'vector': norm(v-lorentz.IDENTITY),
            'reference_error': norm(v-expm(-theta*lorentz.J[2])),
            'lift': complex_record(s), 'lorentz': v.tolist()}


def evaluate_checks(r):
    t = r['tolerance']
    m = r['max_residuals']
    c = r['rotation_controls']
    checks = {key: value < t for key, value in m.items()}
    checks.update(
        proper_orthochronous=all(x['time_component'] >= 1-t for x in r['covering']),
        wrong_boost_sign_rejected=min(x['opposite_sign_error'] for x in r['boost_conventions'] if x['rapidity'] != 0) > SIGNAL,
        spin_0_2pi_4pi=max(c[0]['spin_plus'], c[2]['spin_minus'], c[4]['spin_plus']) < t,
        vector_0_2pi_4pi=max(c[i]['vector'] for i in (0, 2, 4)) < t,
        spin_not_returned_2pi=c[2]['spin_plus'] > 2,
        pi_3pi_nonidentity=min(c[i]['vector'] for i in (1, 3)) > 2,
        central_sign_separation=abs(r['central_sign_distance']-2*np.sqrt(2)) < t,
        central_vector_invisibility=max(x['central_sign_error'] for x in r['vector_controls']) < t,
        interference_controls=max(abs(r['interference'][i]['plus']-expected) for i, expected in ((0,1), (400,0), (800,1))) < t,
        history_cover_fibers=all(x['spin_mod_sign'] < t if x['vector'] < t else x['spin_mod_sign'] > SIGNAL for x in r['history_pairs']),
        histories_order_sensitive=r['vector_distances'][0][1] > SIGNAL,
        histories_cancel=all(x['vector_identity'] < t and x['spin_identity'] < t for x in r['histories'][2:]),
        path_endpoints=all(x['vector_identity'] < t and x['expected_spin_error'] < t for x in r['path_controls']),
    )
    return {k: bool(v) for k, v in checks.items()}


def run_experiment():
    rng = np.random.default_rng(SEED)
    r = {'experiment': '07_spinor_emergence', 'title': TITLE, 'seed': SEED,
         'tolerance': TOLERANCE, 'signal_threshold': SIGNAL}
    vectors = np.vstack((np.zeros(4), np.eye(4), [1,1,0,0], [-1,0,0,0], rng.normal(size=(128,4))))
    r['vector_controls'] = []
    for x in vectors:
        h = spin.vector_to_hermitian(x)
        r['vector_controls'].append({'vector': x.tolist(),
            'roundtrip_error': norm(spin.hermitian_to_vector(h)-x),
            'determinant_error': float(abs(np.linalg.det(h)-x@lorentz.ETA@x)),
            'central_sign_error': norm(spin.transform_vector(spin.IDENTITY,x)-spin.transform_vector(-spin.IDENTITY,x))})
    r['central_sign_distance'] = norm(spin.IDENTITY-(-spin.IDENTITY))
    samples = [('identity', spin.IDENTITY)]
    r['boost_conventions'] = []
    for i, axis in enumerate(AXES):
        for a in (-1., -.3, 0., .01, .3, 1.):
            s = spin.boost(axis,a)
            ref = lorentz.boost(axis,a)
            r['boost_conventions'].append({'axis': 'xyz'[i], 'rapidity': a,
                'matched_error': norm(spin.to_lorentz(s)-ref),
                'opposite_sign_error': norm(spin.to_lorentz(spin.boost(axis,-a))-ref)})
            samples.append((f'boost_{i}_{a}', s))
        for theta in (.2, -1., np.pi, 2*np.pi, 4*np.pi):
            samples.append((f'rotation_{i}_{theta}', spin.rotation(axis,theta)))
    for i in range(96):
        # General traceless complex generators, independent of the constructors.
        z = rng.normal(size=(2,2)) + 1j*rng.normal(size=(2,2))
        z -= np.trace(z)*spin.IDENTITY/2
        samples.append((f'random_{i}', expm(.3*z)))
    r['covering'] = []
    for i, (label,s) in enumerate(samples):
        v = spin.to_lorentz(s)
        other = samples[(i+1) % len(samples)][1]
        x = vectors[i % len(vectors)]
        r['covering'].append({'label': label, 'lift': complex_record(s),
            'determinant_error': float(abs(np.linalg.det(s)-1)),
            'metric_error': lorentz.metric_residual(v),
            'lorentz_determinant_error': float(abs(np.linalg.det(v)-1)),
            'time_component': float(v[0,0]), 'sign_error': norm(v-spin.to_lorentz(-s)),
            'action_error': norm(v@x-spin.transform_vector(s,x)),
            'homomorphism_error': norm(spin.to_lorentz(s@other)-v@spin.to_lorentz(other))})
    angles = np.linspace(0,4*np.pi,801)
    r['rotation_sweep'] = [rotation_row(theta) for theta in angles]
    r['rotation_controls'] = [rotation_row(i*np.pi) for i in range(5)]
    states = {'axis_eigenstate': np.array([1,0],complex),
              'generic': np.array([np.sqrt(.3), np.sqrt(.7)*np.exp(.6j)])}
    r['spinor_sweep'], r['spinor_controls'], r['interference'] = [], [], []
    for label, psi in states.items():
        initial_n = spin.vector_observable(psi)
        for theta in angles:
            p = spin.rotation(AXES[2],theta)@psi
            r['spinor_sweep'].append({'state': label, 'theta_over_pi': float(theta/np.pi),
                'spinor_distance': norm(p-psi), 'vector_distance': norm(spin.vector_observable(p)-initial_n),
                'sign_error': norm(spin.vector_observable(p)-spin.vector_observable(-p)),
                'norm_error': float(abs(np.vdot(p,p)-1))})
        for i in (2,4):
            p = spin.rotation(AXES[2],i*np.pi)@psi
            r['spinor_controls'].append({'state': label, 'theta_over_pi': i,
                'expected_sign_error': norm(p-(-1 if i==2 else 1)*psi),
                'vector_return_error': norm(spin.vector_observable(p)-initial_n)})
    psi = states['axis_eigenstate']
    for theta in angles:
        rotated = spin.rotation(AXES[2],theta)@psi
        plus, minus = norm(psi+rotated)**2/4, norm(psi-rotated)**2/4
        r['interference'].append({'theta_over_pi': float(theta/np.pi), 'plus': plus, 'minus': minus,
            'analytic_plus': float(np.cos(theta/4)**2), 'analytic_minus': float(np.sin(theta/4)**2),
            'analytic_error': float(max(abs(plus-np.cos(theta/4)**2), abs(minus-np.sin(theta/4)**2))),
            'complement_error': abs(plus+minus-1)})
    # Exact Experiment 06 utility and printed-word convention; finite boosts retained.
    r['holonomy'] = []
    pairs = [(a,b) for a in (.001,.01,.05,.1,.3,.6,1.) for b in (.001,.01,.1,.3,.6,1.)]
    pairs += [(0.,.3),(.3,0.),(-.3,.4),(.3,-.4)]
    for a,b in pairs:
        steps = [(AXES[0],a),(AXES[1],b),(AXES[0],-a),(AXES[1],-b)]
        s = spin.ordered_product(steps)
        v = lorentz.loop(AXES[0],AXES[1],a,b)
        partial_s, partial_v = spin.IDENTITY.copy(), lorentz.IDENTITY.copy()
        prefix_error = 0.
        for n,parameter in steps:
            ds, dv = spin.boost(n,parameter/8), lorentz.boost(n,parameter/8)
            for _ in range(8):
                partial_s, partial_v = partial_s@ds, partial_v@dv
                prefix_error = max(prefix_error,norm(spin.to_lorentz(partial_s)-partial_v))
        r['holonomy'].append({'a': a, 'b': b, 'lift': complex_record(s), 'lorentz': v.tolist(),
            'mismatch': norm(spin.to_lorentz(s)-v), 'prefix_mismatch': prefix_error,
            'subdivision_error': norm(partial_s-s), 'metric_error': lorentz.metric_residual(spin.to_lorentz(s)),
            'vector_identity': norm(v-lorentz.IDENTITY), 'spin_identity': norm(s-spin.IDENTITY)})
    # Reuse exact Experiment 06 histories and its kappa*delta_tau=.3 parameter.
    exp06 = load_module('spin_experiment06',ROOT/'experiments/06_clifford_holonomy/experiment.py')
    previous, _ = exp06.history_measurements()
    lifted, vector = [], []
    r['histories'] = []
    for row in previous:
        steps = [(AXES[i],sign*row['parameter']) for i,sign in row['steps_axis_sign']]
        s = spin.ordered_product(steps)
        v = np.array(row['matrix'])
        lifted.append(s)
        vector.append(v)
        r['histories'].append({'sequence': row['sequence'], 'parameter': row['parameter'],
            'steps_axis_sign': row['steps_axis_sign'], 'lift': complex_record(s), 'lorentz': v.tolist(),
            'cover_error': norm(spin.to_lorentz(s)-v), 'sign_error': norm(spin.to_lorentz(s)-spin.to_lorentz(-s)),
            'spin_identity': norm(s-spin.IDENTITY), 'vector_identity': norm(v-lorentz.IDENTITY)})
    r['vector_distances'] = [[norm(a-b) for b in vector] for a in vector]
    r['spin_distances'] = [[norm(a-b) for b in lifted] for a in lifted]
    r['history_pairs'] = [{'first': f'S{i+1}', 'second': f'S{j+1}',
        'vector': r['vector_distances'][i][j], 'spin': r['spin_distances'][i][j],
        'spin_mod_sign': min(norm(a-b),norm(a+b))} for i,a in enumerate(lifted) for j,b in enumerate(lifted)]
    r['path_controls'], r['path_refinement'] = [], []
    for label, turns in (('A: no rotation',0),('B: 2pi path',1),('C: 4pi path',2)):
        for count in (32,128,512):
            theta = turns*2*np.pi
            s, v = spin.IDENTITY.copy(), lorentz.IDENTITY.copy()
            ds, dv = spin.rotation(AXES[2],theta/count), expm(-theta/count*lorentz.J[2])
            prefix_error = 0.
            for _ in range(count):
                s, v = s@ds, v@dv
                prefix_error = max(prefix_error,norm(spin.to_lorentz(s)-v))
            row = {'path': label, 'steps': count, 'theta_over_pi': 2*turns,
                'vector_identity': norm(v-lorentz.IDENTITY), 'spin_plus': norm(s-spin.IDENTITY),
                'spin_minus': norm(s+spin.IDENTITY), 'expected_spin_error': norm(s-(-1)**turns*spin.IDENTITY),
                'closed_form_error': norm(s-spin.rotation(AXES[2],theta)), 'prefix_error': prefix_error,
                'lift': complex_record(s), 'lorentz': v.tolist()}
            r['path_refinement'].append(row)
            if count == 512:
                r['path_controls'].append(row)
    def maximum(table,key):
        return float(max(row[key] for row in r[table]))
    m = {name: maximum(table,key) for name,table,key in (
        ('determinant','covering','determinant_error'), ('metric','covering','metric_error'),
        ('lorentz_determinant','covering','lorentz_determinant_error'), ('cover_sign','covering','sign_error'),
        ('vector_roundtrip','vector_controls','roundtrip_error'), ('minkowski_determinant','vector_controls','determinant_error'),
        ('vector_action','covering','action_error'), ('homomorphism','covering','homomorphism_error'),
        ('boost_match','boost_conventions','matched_error'), ('rotation_reference','rotation_sweep','reference_error'),
        ('bilinear_sign','spinor_sweep','sign_error'), ('spinor_norm','spinor_sweep','norm_error'),
        ('interference_analytic','interference','analytic_error'), ('interference_complement','interference','complement_error'),
        ('holonomy_match','holonomy','mismatch'), ('holonomy_prefix_match','holonomy','prefix_mismatch'))}
    # Audit every retained lifted matrix, including incremental path endpoints.
    for key in ('rotation_sweep','holonomy','histories','path_refinement'):
        for row in r[key]:
            s = np.array(row['lift']['real'])+1j*np.array(row['lift']['imag'])
            v = spin.to_lorentz(s)
            m['determinant'] = max(m['determinant'],float(abs(np.linalg.det(s)-1)))
            m['metric'] = max(m['metric'],lorentz.metric_residual(v))
            m['lorentz_determinant'] = max(m['lorentz_determinant'],float(abs(np.linalg.det(v)-1)))
            m['cover_sign'] = max(m['cover_sign'],norm(v-spin.to_lorentz(-s)))
    m['holonomy_match'] = max(m['holonomy_match'],maximum('histories','cover_error'))
    for i in (2,4):
        m[f'spinor_{i}pi'] = max(x['expected_sign_error'] for x in r['spinor_controls'] if x['theta_over_pi']==i)
    m['bilinear_return'] = max(x['vector_return_error'] for x in r['spinor_controls'])
    m['path_refinement'] = max(maximum('path_refinement',key) for key in ('expected_spin_error','closed_form_error','prefix_error','vector_identity'))
    m['holonomy_subdivision'] = maximum('holonomy','subdivision_error')
    r['max_residuals'] = m
    r['optional_repeated_holonomy'] = {'implemented': False,
        'reason': 'Deferred: finite boost-loop contamination is retained; exact covering and pure-rotation paths suffice. No accumulated-loop 2pi claim is made.'}
    r['checks'] = evaluate_checks(r)
    r['passed'] = all(r['checks'].values())
    r['outcome'] = 'standard spin-group double cover reproduced' if r['passed'] else 'FAIL / unresolved numerical checks'
    return r


def load_module(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_tables(r,output):
    names = []
    for key in TABLES:
        rows = [{k: json.dumps(v,allow_nan=False) if isinstance(v,(dict,list)) else v for k,v in row.items()} for row in r[key]]
        with (output/f'{key}.csv').open('w',encoding='utf-8',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        names.append(f'{key}.csv')
    for key in ('vector_distances','spin_distances'):
        with (output/f'{key}.csv').open('w',encoding='utf-8',newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['sequence','S1','S2','S3','S4'])
            writer.writerows([[f'S{i+1}',*row] for i,row in enumerate(r[key])])
        names.append(f'{key}.csv')
    return names


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path)
    args = parser.parse_args(argv)
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    output = args.output_dir or ROOT/'results/07_spinor_emergence/runs'/run_id
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error('Output destination must be absent or empty; previous artifacts cannot be overwritten.')
    r = run_experiment()
    provenance = load_module('spin_provenance',ROOT/'experiments/03_angular_modes/experiment.py').provenance()
    for path in [*Path(__file__).parent.glob('*.py'), ROOT/'experiments/06_clifford_holonomy/experiment.py']:
        provenance['source_sha256'][path.relative_to(ROOT).as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    r.update(run_id=run_id,timestamp_utc=datetime.now(timezone.utc).isoformat(),provenance=provenance,
        conventions={'metric': lorentz.ETA.tolist(), 'coordinates': ['t','x','y','z'], 'c': 1,
            'dtype': 'complex128 / float64', 'hermitian': 'X=t I+x sigma_x+y sigma_y+z sigma_z',
            'action': 'X -> S X S†; active columns; rightmost factor acts first',
            'boost': 'S(n,a)=exp(+a n.sigma/2), covers exp(a K(n)) from Experiment 06',
            'rotation': 'S(n,theta)=exp(-i theta n.sigma/2), covers exp(-theta J(n)); right-handed',
            'norm': 'Frobenius matrices / Euclidean states in fixed basis, not invariant distances; SL(2,C) is unbounded',
            'half_angle': 'Deliberately introduced standard spin representation, not derived from delta_tau',
            'path': 'Unwrapped continuous exponentials and incremental products; no sign resets or endpoint inversion',
            'spin_representation': True, 'physical_spin_derived': False,
            'toy_mapping': 'PROJECT-SPECIFIC INTERPRETATION: a=kappa*delta_tau; no physical state-selection principle supplied'},
        outputs={'tables': [], 'figures': [], 'report': 'report.md', 'complete': False})
    output.mkdir(parents=True,exist_ok=True)
    def save():
        (output/'summary.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    save()
    r['outputs']['tables'] = write_tables(r,output)
    r['outputs']['figures'] = load_module('spin_plotting',Path(__file__).with_name('plotting.py')).make_figures(r,output)
    load_module('spin_reporting',Path(__file__).with_name('reporting.py')).write_report(r,output)
    r['outputs']['complete'] = True
    save()
    print(f"Experiment 07: {'PASS' if r['passed'] else 'FAIL'} ({sum(r['checks'].values())}/{len(r['checks'])} checks)")
    print(f"Saved report: {output/'report.md'}")
    for name,passed in r['checks'].items():
        if not passed:
            print(f'Failed: {name}')
    return 0 if r['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
