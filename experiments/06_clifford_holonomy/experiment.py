"""Experiment 06: Lorentz orientation and scalar U(1) history controls."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, logm
from projection_lab.lorentz import (ETA, IDENTITY, K, J, BASIS, NAMES,
    commutator, frobenius, boost, analytic_boost, loop, ordered_product,
    metric_residual, project_generator, log_generator, boost_rotation_decomposition)

ROOT = Path(__file__).resolve().parents[2]
AXES = np.eye(3)
SEED = 606
EPSILONS = [.2,.1,.05,.02,.01]
# Predeclared absolute thresholds, except slopes and named relative errors.
TOLERANCES = {'numerical':1e-10, 'signal':1e-6, 'slope_error':.08,
              'normalized_generator_error':.015, 'leading_relative':.001,
              'direction_axis':1e-6}


def scalar_control(a,b):
    x,y = np.exp(1j*a),np.exp(1j*b)
    h = x*y*np.exp(-1j*a)*np.exp(-1j*b)
    return {'a':float(a),'b':float(b),'order_difference':float(abs(x*y-y*x)),
            'loop_residual':float(abs(h-1)),'loop_real':float(h.real),'loop_imag':float(h.imag)}


def algebra_measurements():
    rows = [{'check':f'{n} metric algebra','residual':frobenius(g.T@ETA+ETA@g)} for n,g in zip(NAMES,BASIS)]
    for i in range(3):
        for j in range(3):
            cross = np.cross(AXES[i],AXES[j])
            for label,left,right,expected in (
                ('KK',K[i],K[j],np.einsum('i,ijk->jk',cross,J)),
                ('JJ',J[i],J[j],-np.einsum('i,ijk->jk',cross,J)),
                ('JK',J[i],K[j],-np.einsum('i,ijk->jk',cross,K))):
                rows.append({'check':f'{label}_{i}{j}','residual':frobenius(commutator(left,right)-expected)})
    return rows


def loop_measurement(e):
    h = loop(AXES[0],AXES[1],e,e)
    c,audit = log_generator(h)
    linear,residual = project_generator(h-IDENTITY)
    return {'epsilon':float(e),'holonomy_norm':frobenius(h-IDENTITY),
        'scalar_loop_residual':scalar_control(e,e)['loop_residual'],
        'normalized_generator_error':frobenius((h-IDENTITY)/e**2-J[2]),
        'leading_exponential_error':frobenius(h-expm(e**2*J[2])),
        'metric_residual':metric_residual(h),'matrix':h.tolist(),**c,**audit,
        'linear_coefficients':linear,'linear_projection_residual':residual,
        'boost_coefficient_norm':float(np.linalg.norm([c[k] for k in NAMES[:3]])),
        'finite_decomposition':boost_rotation_decomposition(h),
        'analytic_product_residual':frobenius(h-loop(AXES[0],AXES[1],e,e,analytic_boost))}


def direction_measurements():
    rng = np.random.default_rng(SEED)
    pairs = [('parallel',AXES[0],AXES[0]),('antiparallel',AXES[0],-AXES[0]),
             ('perpendicular',AXES[0],AXES[1])]
    for i in range(64):
        n = rng.normal(size=(2,3))
        n /= np.linalg.norm(n,axis=1)[:,None]
        pairs.append((f'random_{i:02d}',*n))
    rows = []
    for label,n1,n2 in pairs:
        cross = np.cross(n1,n2)
        comm = commutator(np.einsum('i,ijk->jk',n1,K),np.einsum('i,ijk->jk',n2,K))
        c,residual = project_generator(comm)
        measured = np.array([c[k] for k in NAMES[3:]])
        magnitude = float(np.linalg.norm(cross))
        h = loop(n1,n2,.01,.01)
        lc,audit = log_generator(h)
        vector = np.array([lc[k] for k in NAMES[3:]])/.01**2
        axis_error = None if magnitude < 1e-12 else float(np.linalg.norm(vector/np.linalg.norm(vector)-cross/magnitude))
        rows.append({'label':label,'n1':n1.tolist(),'n2':n2.tolist(),
            'expected_vector':cross.tolist(),'measured_vector':measured.tolist(),
            'cross_magnitude':magnitude,'measured_magnitude':float(np.linalg.norm(measured)),
            'commutator_residual':frobenius(comm-np.einsum('i,ijk->jk',cross,J)),
            'coefficient_error':float(np.linalg.norm(measured-cross)),
            'projection_residual':residual,'loop_normalized_rotation':vector.tolist(),
            'loop_normalized_vector_error':float(np.linalg.norm(vector-cross)),
            'loop_axis_error':axis_error,'loop_norm':frobenius(h-IDENTITY),
            'metric_residual':metric_residual(h),'log_audit_max':max(audit.values())})
    return rows


def history_measurements():
    kappa,d = 1.5,.2
    words = {'S1':[(0,1),(1,1),(0,-1),(1,-1)], 'S2':[(1,1),(0,1),(1,-1),(0,-1)],
             'S3':[(0,1),(0,-1),(1,1),(1,-1)], 'S4':[(0,1),(1,1),(1,-1),(0,-1)]}
    rows,matrices = [],[]
    for name,word in words.items():
        steps = [(AXES[i],sign*kappa*d) for i,sign in word]
        r = ordered_product(steps)
        matrices.append(r)
        rows.append({'sequence':name,'steps_axis_sign':[list(s) for s in word],'kappa':kappa,'delta_tau_size':d,
            'delta_tau_totals':np.sum([AXES[i]*sign*d for i,sign in word],axis=0).tolist(),
            'step_magnitudes':[d]*4,'parameter':kappa*d,'matrix':r.tolist(),
            'identity_distance':frobenius(r-IDENTITY),'metric_residual':metric_residual(r),
            'analytic_product_residual':frobenius(r-ordered_product(steps,analytic_boost)),
            'scalar_phase_residual':float(abs(np.prod([np.exp(1j*a) for _,a in steps])-1))})
    return rows,[[frobenius(a-b) for b in matrices] for a in matrices]


def evaluate_checks(r):
    t = TOLERANCES
    tol = t['numerical']
    small,finite,directions = r['small_loops'],r['loop_sweep'],r['directions']
    fine = small[-1]
    checks = {
        'algebra':max(x['residual'] for x in r['algebra']) < tol,
        'metric_preservation':r['max_metric_residual'] < tol,
        'finite_benchmark_inverse_and_component':all(max(x['analytic_residual'],x['inverse_residual'],x['determinant_residual']) < tol and x['time_component'] >= 1-tol for x in r['finite_calibration']),
        'scalar_commutes_and_loop_identity':all(max(x['order_difference'],x['loop_residual']) < tol for x in r['scalar']),
        'orientation_order_signal':min(x['order_difference'] for x in r['order_sweep']) > t['signal'],
        'zero_parameter_control':all(max(x['order_difference'],x['loop_norm']) < tol for x in r['zero_controls']),
        'nonidentity_zero_sum_loop':fine['holonomy_norm'] > t['signal'],
        'small_loop_quadratic':abs(r['scaling']['holonomy_slope']-2) < t['slope_error'],
        'normalized_generator_converges':all(a['normalized_generator_error'] > b['normalized_generator_error'] for a,b in zip(small,small[1:])) and fine['normalized_generator_error'] < t['normalized_generator_error'],
        'Jz_leading_coefficient':abs(fine['Jz']/fine['epsilon']**2-1) < t['leading_relative'],
        'boost_components_cubic':abs(r['scaling']['boost_slope']-3) < t['slope_error'],
        'Jz_correction_quartic':abs(r['scaling']['Jz_correction_slope']-4) < t['slope_error'],
        'other_components_zero':all(max(abs(x[k]) for k in ('Kz','Jx','Jy')) < tol for x in finite+small),
        'log_and_finite_decomposition_valid':all(max(x['imaginary_residual'],x['projection_residual'],x['log_metric_residual'],x['reconstruction_residual'],x['finite_decomposition']['rotation_fix_time_residual'],x['finite_decomposition']['rotation_orthogonality_residual'],x['finite_decomposition']['reconstruction_residual']) < tol for x in finite+small),
        'independent_loop_benchmark':all(x['analytic_product_residual'] < tol for x in finite+small+r['histories']),
        'finite_loop_boost_retained':finite[-1]['finite_decomposition']['boost_rapidity'] > t['signal'],
        'arbitrary_cross_product':all(max(x['commutator_residual'],x['coefficient_error'],x['projection_residual'],x['log_audit_max']) < tol for x in directions),
        'parallel_control':all(max(x['loop_norm'],x['measured_magnitude']) < tol for x in directions[:2]),
        'perpendicular_maximum':abs(directions[2]['measured_magnitude']-1) < tol and all(x['measured_magnitude'] <= 1+tol for x in directions),
        'finite_direction_axes':all(x['loop_axis_error'] is None or x['loop_axis_error'] < t['direction_axis'] for x in directions),
        'histories_same_totals_and_multiset':all(x['delta_tau_totals'] == [0.,0.,0.] and x['step_magnitudes'] == r['histories'][0]['step_magnitudes'] and sorted(x['steps_axis_sign']) == sorted(r['histories'][0]['steps_axis_sign']) for x in r['histories']),
        'histories_distinguished':r['history_distances'][0][1] > t['signal'],
        'cancelling_histories_identity':all(x['identity_distance'] < tol for x in r['histories'][2:]),
        'history_scalar_identity':all(x['scalar_phase_residual'] < tol for x in r['histories']),
        'vector_2pi_and_4pi_return':all(x['identity_distance'] < tol for x in r['rotation_controls'] if x['theta_over_pi'] in (0,2,4)),
        'vector_pi_nonidentity':r['rotation_controls'][1]['identity_distance'] > 2.,
        'tolerance_and_reference_stability':all(x['controls_pass'] and x['signals_nonzero'] and x['projection_stable'] for x in r['tolerance_sensitivity'])}
    return {k:bool(v) for k,v in checks.items()}


def run_experiment():
    strengths = np.geomspace(.01,1.,31)
    calibration = []
    for name,g in zip(NAMES,BASIS):
        for a in (-1.,-.2,0.,.01,.2,1.):
            u = expm(a*g)
            reference = analytic_boost(AXES[NAMES.index(name)],a) if name.startswith('K') else IDENTITY+np.sin(a)*g+(1-np.cos(a))*(g@g)
            calibration.append({'generator':name,'parameter':a,'metric_residual':metric_residual(u),
                'analytic_residual':frobenius(u-reference),'inverse_residual':frobenius(u@expm(-a*g)-IDENTITY),
                'determinant_residual':float(abs(np.linalg.det(u)-1)),'time_component':float(u[0,0])})
    scalar,order = [],[]
    for a in strengths:
        for b in strengths:
            x,y = boost(AXES[0],a),boost(AXES[1],b)
            scalar.append(scalar_control(a,b))
            order.append({'a':float(a),'b':float(b),'order_difference':frobenius(x@y-y@x),
                          'metric_residual':max(metric_residual(x@y),metric_residual(y@x))})
    scalar.extend(scalar_control(a,b) for a,b in [(0,0),(0,1),(1,0),(-.2,.3),(1,-1),(np.pi,2*np.pi)])
    small = [loop_measurement(e) for e in EPSILONS]
    finite = [loop_measurement(e) for e in strengths]
    def slope(values):
        return float(np.polyfit(np.log(EPSILONS[-3:]),np.log(values[-3:]),1)[0])
    histories,distances = history_measurements()
    rotation = [{'theta':float(theta),'theta_over_pi':float(theta/np.pi),
                 'identity_distance':frobenius(expm(theta*J[2])-IDENTITY),
                 'metric_residual':metric_residual(expm(theta*J[2]))} for theta in np.linspace(0,4*np.pi,401)]
    controls = [{'theta_over_pi':i,'identity_distance':frobenius(expm(i*np.pi*J[2])-IDENTITY)} for i in (0,1,2,4)]
    zeros = []
    for a,b in [(0.,0.),(0.,1.),(1.,0.)]:
        x,y = boost(AXES[0],a),boost(AXES[1],b)
        zeros.append({'a':a,'b':b,'order_difference':frobenius(x@y-y@x),'loop_norm':frobenius(loop(AXES[0],AXES[1],a,b)-IDENTITY)})
    r = {'experiment':'06_clifford_holonomy','seed':SEED,'tolerances':TOLERANCES,
        'generators':{n:g.tolist() for n,g in zip(NAMES,BASIS)},'algebra':algebra_measurements(),
        'finite_calibration':calibration,'scalar':scalar,'order_sweep':order,'small_loops':small,
        'loop_sweep':finite,'directions':direction_measurements(),'histories':histories,
        'history_distances':distances,'rotation_sweep':rotation,'rotation_controls':controls,'zero_controls':zeros,
        'scaling':{'fit_epsilons':EPSILONS[-3:],'holonomy_slope':slope([x['holonomy_norm'] for x in small]),
            'boost_slope':slope([x['boost_coefficient_norm'] for x in small]),
            'Jz_correction_slope':slope([abs(x['Jz']-x['epsilon']**2) for x in small])}}
    r['max_metric_residual'] = max(x['metric_residual'] for key in ('finite_calibration','order_sweep','small_loops','loop_sweep','directions','histories','rotation_sweep') for x in r[key])
    # Changing thresholds does not change expm precision. Also vary LS rcond and
    # recompute with independent closed-form boosts to test numerical stability.
    stability = []
    for tolerance in (1e-12,1e-10,1e-8):
        c,_ = project_generator(logm(np.array(histories[0]['matrix'])).real,rcond=tolerance)
        refc,_ = project_generator(logm(loop(AXES[0],AXES[1],.3,.3,analytic_boost)).real,rcond=tolerance)
        error = max(abs(c[k]-refc[k]) for k in NAMES)
        stability.append({'tolerance':tolerance,'coefficient_reference_difference':error,
            'controls_pass':bool(max(r['max_metric_residual'],max(x['loop_residual'] for x in scalar),max(x['analytic_product_residual'] for x in finite)) < tolerance),
            'signals_nonzero':bool(min(distances[0][1],small[-1]['holonomy_norm']) > tolerance),
            'projection_stable':bool(error < tolerance)})
    r['tolerance_sensitivity'] = stability
    r['checks'] = evaluate_checks(r)
    r['passed'] = all(r['checks'].values())
    r['outcome'] = 'known Lorentz/Clifford structure reproduced' if r['passed'] else 'FAIL / unresolved numerical checks'
    return r


def load_module(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_tables(r,output):
    names = []
    for key in ('algebra','finite_calibration','scalar','order_sweep','small_loops','loop_sweep','directions','histories','rotation_controls','rotation_sweep','zero_controls','tolerance_sensitivity'):
        rows = [{k:json.dumps(v,allow_nan=False) if isinstance(v,(dict,list,tuple)) else v for k,v in row.items()} for row in r[key]]
        name = f'{key}.csv'
        with (output/name).open('w',encoding='utf-8',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        names.append(name)
    with (output/'history_distances.csv').open('w',encoding='utf-8',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['sequence','S1','S2','S3','S4'])
        writer.writerows([[f'S{i+1}',*row] for i,row in enumerate(r['history_distances'])])
    return names+['history_distances.csv']


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path)
    args = parser.parse_args(argv)
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    output = args.output_dir or ROOT/'results/06_clifford_holonomy/runs'/run_id
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error('Output destination must be absent or empty; previous artifacts cannot be overwritten.')
    r = run_experiment()
    provenance = load_module('holonomy_provenance',ROOT/'experiments/03_angular_modes/experiment.py').provenance()
    for p in [*Path(__file__).parent.glob('*.py'),ROOT/'src/projection_lab/lorentz.py']:
        provenance['source_sha256'][p.relative_to(ROOT).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    r.update(run_id=run_id,timestamp_utc=datetime.now(timezone.utc).isoformat(),provenance=provenance,
        conventions={'metric':ETA.tolist(),'c':1,'coordinates':['t','x','y','z'],'dtype':'float64',
            'parameters':'dimensionless rapidity-like transformation parameters',
            'action':'active columns; rightmost factor acts first',
            'sequence':'word multiplied as printed, or chronological frame updates F <- F U',
            'norm':'Frobenius in fixed laboratory basis; not a Lorentz-invariant distance',
            'rotation_sign':'Jz rotates +x toward -y; J(v) uses this convention',
            'projection':'least squares vec(log(H)) on six basis columns; Gram=2I; rcond=1e-12',
            'linear_diagnostic':'(H-I)/epsilon^2 separately measured, not assumed in algebra',
            'finite_decomposition':'H=B R; B rotation-free, maps e0 to H e0; R fixes e0',
            'closure':'zero signed parameters in group word; no spacetime trajectory closure asserted',
            'toy_mapping':'PROJECT INTERPRETATION / TOY MAPPING: a=kappa*delta_tau; kappa=1.5,d=.2; not established physics',
            'spin_representation':False},outputs={'tables':[],'figures':[],'report':'report.md','complete':False})
    output.mkdir(parents=True,exist_ok=True)
    def save():
        (output/'summary.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    save()
    r['outputs']['tables'] = write_tables(r,output)
    r['outputs']['figures'] = load_module('holonomy_plotting',Path(__file__).with_name('plotting.py')).make_figures(r,output)
    load_module('holonomy_reporting',Path(__file__).with_name('reporting.py')).write_report(r,output)
    r['outputs']['complete'] = True
    save()
    print(f"Experiment 06: {'PASS' if r['passed'] else 'FAIL'}")
    print(f"Saved report: {output/'report.md'}")
    for name,passed in r['checks'].items():
        if not passed:
            print(f'Failed: {name}')
    return 0 if r['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
