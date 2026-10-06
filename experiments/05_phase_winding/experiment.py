"""Experiment 05: scalar phase information, interference and constrained winding on S²."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
from itertools import combinations
import json
from numbers import Integral
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from projection_lab.analysis import (angular_power, directional_moments,
    distribution_distance, integrate_scalar, spherical_harmonic_coefficients)
from projection_lab.phase import (AREA, K, LABELS, VORTEX_SCALE, state,
    analytic_gradient, phase_diagnostics, overlap, loops, wrapped_winding,
    gradient_circulation)
from projection_lab.relativity import four_vector, minkowski_norm_squared
from projection_lab.sphere import uniform_directions, integration_weights

ROOT = Path(__file__).resolve().parents[2]
GROUPS = {'uniform': LABELS[:6], 'defect': LABELS[6:]}
PROBES = ('smooth_plus', 'vortex_right')
# Set before running. Absolute tolerances unless explicitly named relative.
TOLERANCES = {'matched': 2e-12, 'moments': 1e-5, 'analytic_relative': 5e-4,
              'loop_circulation': 2e-3, 'winding': 1e-10, 'max_edge_phase': np.pi/2,
              'overlap': 1e-5, 'finite_signal': .5, 'signal_stability': .01,
              'refinement_factor': 3., 'undefined_overlap_phase_below': 1e-6}
EXPECTED_WINDING = {'north_small': 1, 'north_wide': 1, 'south_small': -1,
                    'south_wide': -1, 'both_complement': 0,
                    'great_tilted': 1, 'arbitrary_cap': 0}


def measure_state(label, n, w, step):
    psi = state(label, n)
    rho = np.abs(psi)**2  # Evaluate each field; do not copy moments between states.
    amplitude = np.abs(psi)
    a, b = directional_moments(n, rho, w)
    m2 = minkowski_norm_squared(four_vector(a, b))
    grad, current = phase_diagnostics(lambda p: state(label, p), n, step)
    exact = analytic_gradient(label, n)
    grad2 = integrate_scalar(np.sum(grad**2, axis=1), w)
    current2 = integrate_scalar(np.sum(current**2, axis=1), w)
    coefficients = spherical_harmonic_coefficients(n, rho, w, l_max=6)
    amp_coefficients = spherical_harmonic_coefficients(n, amplitude, w, l_max=6)
    vortex = label.startswith('vortex_')
    return {'sample_count': len(n), 'label': label, 'group': 'defect' if vortex else 'uniform',
        'A': a, 'B': b.tolist(), 'M2': m2, 'M': float(np.sqrt(m2)),
        'norm_residual': abs(a-1), 'moment_residual': float(np.linalg.norm(b)),
        'amplitude_l2': float(np.sqrt(integrate_scalar(amplitude**2, w))),
        'rho_l2': float(np.sqrt(integrate_scalar(rho**2, w))),
        'rho_power': {str(l): p for l, p in angular_power(coefficients).items()},
        'amplitude_power': {str(l): p for l, p in angular_power(amp_coefficients).items()},
        'rho_coefficients': [{'l': l, 'm': m, 'real': c.real, 'imag': c.imag}
                             for (l, m), c in coefficients.items()],
        'gradient_norm_squared_sampled': grad2, 'gradient_norm_sampled': float(np.sqrt(grad2)),
        'gradient_norm_squared_continuum': None if vortex else (
            0. if label in ('constant', 'global') else 8*np.pi*K*K/3 +
            (8*np.pi*.7**2/5 if label.startswith('mixed_') else 0.)),
        'gradient_continuum_note': 'logarithmically divergent at both zeros' if vortex else 'finite',
        'weighted_gradient_norm_squared': integrate_scalar(rho*np.sum(grad**2, axis=1), w),
        'current_norm_squared': current2, 'current_norm': float(np.sqrt(current2)),
        'current_vector': np.sum(w[:, None]*current, axis=0).tolist(),
        'current_tensor_nj': np.einsum('i,ij,ik->jk', w, n, current).tolist(),
        'orientation_vector': np.sum(w[:, None]*np.cross(n, current), axis=0).tolist(),
        'gradient_relative_error': float(np.sqrt(integrate_scalar(np.sum((grad-exact)**2, axis=1), w) /
                                      max(integrate_scalar(np.sum(exact**2, axis=1), w), 1.))),
        'tangency_residual': float(np.max(np.abs(np.sum(n*grad, axis=1)))),
        'minimum_sampled_rho': float(np.min(rho)),
        'nearest_core_angle': float(np.min(np.arctan2(np.hypot(n[:, 0], n[:, 1]), np.abs(n[:, 2])))) if vortex else None,
        'core_cap_sample_count_each': [int(np.count_nonzero(n[:, 2] > np.cos(.35))),
                                       int(np.count_nonzero(n[:, 2] < -np.cos(.35)))] if vortex else None}


def pair_measurements(n, w, step):
    rows = []
    for group, labels in GROUPS.items():
        for left, right in combinations(labels, 2):
            lpsi, rpsi = state(left, n), state(right, n)
            lrho, rrho = np.abs(lpsi)**2, np.abs(rpsi)**2
            la, lb = directional_moments(n, lrho, w)
            ra, rb = directional_moments(n, rrho, w)
            lm = np.sqrt(minkowski_norm_squared(four_vector(la, lb)))
            rm = np.sqrt(minkowski_norm_squared(four_vector(ra, rb)))
            _, lj = phase_diagnostics(lambda p: state(left, p), n, step)
            _, rj = phase_diagnostics(lambda p: state(right, p), n, step)
            denominator = np.sqrt(np.sum(w*np.sum(lj**2, axis=1))*np.sum(w*np.sum(rj**2, axis=1)))
            rows.append({'sample_count': len(n), 'group': group, 'left': left, 'right': right,
                'delta_A': abs(la-ra), 'delta_B': float(np.linalg.norm(lb-rb)), 'delta_M': float(abs(lm-rm)),
                'rho_l2_distance': distribution_distance(lrho, rrho, w)['l2_distance'],
                'amplitude_l2_distance': distribution_distance(np.abs(lpsi), np.abs(rpsi), w)['l2_distance'],
                'current_correlation': float(np.sum(w*np.sum(lj*rj, axis=1))/denominator) if denominator > 1e-20 else None,
                'current_sum_norm': float(np.sqrt(np.sum(w*np.sum((lj+rj)**2, axis=1)))),
                'projective_distance_squared': float(np.sum(w*np.abs(lpsi)**2)+np.sum(w*np.abs(rpsi)**2)-2*abs(overlap(lpsi, rpsi, w)))})
    return rows


def interaction_measurements(n, w):
    rows = []
    # Nonconstant, positive phase-blind directional detector.
    detector = 1 + .3*n[:, 0] + .2*(3*n[:, 2]**2-1)/2
    for label in LABELS:
        psi = state(label, n)
        blind = integrate_scalar(detector*np.abs(psi)**2, w)
        for probe_label in PROBES:
            probe = state(probe_label, n)
            c = overlap(probe, psi, w)
            expected = None
            if probe_label == 'smooth_plus':
                expected = {'constant': complex(np.sinc(K/np.pi)),
                    'global': np.sinc(K/np.pi)*np.exp(1j*np.pi/3),
                    'smooth_plus': 1+0j, 'smooth_minus': complex(np.sinc(2*K/np.pi)),
                    'vortex_right': 0j, 'vortex_left': 0j}.get(label)
            elif label not in ('mixed_plus', 'mixed_minus'):
                expected = 1+0j if label == 'vortex_right' else 0j
            rows.append({'sample_count': len(n), 'label': label, 'probe': probe_label,
                'amplitude_response': blind, 'overlap_real': c.real, 'overlap_imag': c.imag,
                'overlap_magnitude': abs(c), 'overlap_magnitude_squared': abs(c)**2,
                'relative_overlap_phase': float(np.angle(c)) if abs(c) >= TOLERANCES['undefined_overlap_phase_below'] else None,
                'reference_interference': integrate_scalar(np.abs(psi+probe)**2/2, w),
                'analytic_overlap_real': expected.real if expected is not None else None,
                'analytic_overlap_imag': expected.imag if expected is not None else None,
                'analytic_overlap_error': abs(c-expected) if expected is not None else None})
    return rows


def loop_measurements(n, step, count):
    """Direct continuum evaluations AND interpolation from the N-point sphere.

    Interpolate complex samples, not phase angles. Positive inverse-distance
    weights over eight neighbors; their convex average is allowed to attenuate
    amplitude. This interpolation is solely a sampling diagnostic.
    """
    tree = cKDTree(n)
    rows = []
    for loop_name, points in loops(count).items():
        distance, indices = tree.query(points, k=min(8, len(n)))
        iw = 1 / np.maximum(distance, 1e-14)**2
        iw /= np.sum(iw, axis=1)[:, None]
        for label in LABELS:
            field = lambda p: state(label, p)
            values = field(points)
            direct = wrapped_winding(values)
            reconstructed = np.sum(iw*field(n)[indices], axis=1)
            interpolated = wrapped_winding(reconstructed)
            rotated = wrapped_winding(values*np.exp(1j*2.17))
            reverse = wrapped_winding(values[::-1])
            expected = EXPECTED_WINDING[loop_name] * (1 if label == 'vortex_right' else -1) if label.startswith('vortex_') else 0
            rows.append({'sample_count': len(n), 'loop_samples': count, 'label': label, 'loop': loop_name,
                **direct, 'expected_winding': expected,
                'gradient_circulation': gradient_circulation(field, points, step),
                'sphere_interpolated_winding': interpolated['winding'],
                'interpolated_max_edge_phase': interpolated['max_edge_phase'],
                'interpolated_minimum_amplitude': interpolated['minimum_loop_amplitude'],
                'branch_rotation_residual': abs(rotated['winding']-direct['winding']),
                'loop_reversal_residual': abs(reverse['winding']+direct['winding'])})
    return rows


def run_experiment(sample_counts=(500, 2000, 10000)):
    if (len(sample_counts) < 2 or any(isinstance(n, (bool, np.bool_)) or not isinstance(n, Integral) or n < 16 for n in sample_counts)
            or any(b <= a for a, b in zip(sample_counts, sample_counts[1:]))):
        raise ValueError('Use at least two strictly increasing integer sample counts >=16.')
    counts = [int(n) for n in sample_counts]
    result = {'experiment': '05_phase_winding', 'sample_counts': counts,
              'tolerances': TOLERANCES, 'states': [], 'pairs': [], 'responses': [], 'loops': [], 'convergence': []}
    for count in counts:
        n, w = uniform_directions(count), integration_weights(count)
        step, loop_count = 1/np.sqrt(count), max(32, int(4*np.sqrt(count)))
        states = [measure_state(label, n, w, step) for label in LABELS]
        pairs = pair_measurements(n, w, step)
        responses = interaction_measurements(n, w)
        loop_rows = loop_measurements(n, step, loop_count)
        for record in states:
            by_loop = {r['loop']: r for r in loop_rows if r['label'] == record['label']}
            record['north_winding'] = by_loop['north_small']['winding']
            record['south_winding'] = by_loop['south_small']['winding']
            record['total_defect_charge'] = record['north_winding'] + record['south_winding']
            record['both_domain_winding'] = by_loop['both_complement']['winding']
        result['states'] += states
        result['pairs'] += pairs
        result['responses'] += responses
        result['loops'] += loop_rows
        rows = {s['label']: s for s in states}
        response = {(s['label'], s['probe']): s for s in responses}
        result['convergence'].append({'sample_count': count, 'derivative_step': step, 'loop_samples': loop_count,
            'max_pair_moment_difference': max(max(p['delta_A'], p['delta_B'], p['delta_M']) for p in pairs),
            'max_amplitude_distance': max(p['amplitude_l2_distance'] for p in pairs),
            'max_norm_residual': max(s['norm_residual'] for s in states),
            'max_momentum_residual': max(s['moment_residual'] for s in states),
            'max_gradient_relative_error': max(s['gradient_relative_error'] for s in states),
            'max_smooth_circulation': max(abs(r['gradient_circulation']) for r in loop_rows if not r['label'].startswith('vortex_')),
            'max_winding_error': max(abs(r['winding']-r['expected_winding']) for r in loop_rows),
            'max_interpolated_winding_error': max(abs(r['sphere_interpolated_winding']-r['expected_winding']) for r in loop_rows),
            'smooth_gradient_squared': rows['smooth_plus']['gradient_norm_squared_sampled'],
            'smooth_current_squared': rows['smooth_plus']['current_norm_squared'],
            'vortex_gradient_squared_sampled': rows['vortex_right']['gradient_norm_squared_sampled'],
            'vortex_current_squared': rows['vortex_right']['current_norm_squared'],
            'right_orientation_z': rows['vortex_right']['orientation_vector'][2],
            'left_orientation_z': rows['vortex_left']['orientation_vector'][2],
            'smooth_signal': response['smooth_plus', 'smooth_plus']['overlap_magnitude_squared']-response['smooth_minus', 'smooth_plus']['overlap_magnitude_squared'],
            'vortex_signal': response['vortex_right', 'vortex_right']['overlap_magnitude_squared']-response['vortex_left', 'vortex_right']['overlap_magnitude_squared']})
    # Independent loop refinement at the finest sphere/derivative resolution.
    result['loop_refinement'] = [r for m in (32, 128, 512) for r in loop_measurements(n, step, m)]
    fine, coarse, tol = result['convergence'][-1], result['convergence'][0], TOLERANCES
    finest = {s['label']: s for s in result['states'] if s['sample_count'] == counts[-1]}
    all_loops = result['loops'] + result['loop_refinement']
    final_loops = [r for r in result['loops'] if r['sample_count'] == counts[-1]]
    checks = {
        'matched_amplitude_and_four_momentum': max(max(p[k] for k in ('delta_A', 'delta_B', 'delta_M', 'rho_l2_distance', 'amplitude_l2_distance')) for p in result['pairs']) < tol['matched'],
        'amplitude_multipoles_match': all(max(abs(a-b) for a, b in zip(finest[left][key].values(), finest[right][key].values())) < tol['matched'] for labels in GROUPS.values() for left, right in combinations(labels, 2) for key in ('rho_power', 'amplitude_power')),
        'continuum_norm_and_balanced_momentum': max(fine['max_norm_residual'], fine['max_momentum_residual']) < tol['moments'],
        'global_phase_has_no_gradient': max(finest[l]['gradient_norm_sampled'] for l in ('constant', 'global')) < tol['matched'],
        'global_phase_projectively_equivalent': abs(next(p['projective_distance_squared'] for p in result['pairs'] if p['sample_count'] == counts[-1] and p['left'] == 'constant' and p['right'] == 'global')) < tol['matched'],
        'numeric_gradients_match_analytic': fine['max_gradient_relative_error'] < tol['analytic_relative'],
        'gradient_integrals_match': all(abs(s['gradient_norm_squared_sampled']-s['gradient_norm_squared_continuum']) / max(s['gradient_norm_squared_continuum'], 1) < tol['analytic_relative'] for s in finest.values() if s['gradient_norm_squared_continuum'] is not None),
        'current_integrals_match': abs(fine['vortex_current_squared']/(3/(8*np.pi))-1) < tol['analytic_relative'] and abs(fine['smooth_current_squared']/(K*K/(6*np.pi))-1) < tol['analytic_relative'],
        'opposite_currents': all(abs(p['current_correlation']+1) < tol['matched'] and p['current_sum_norm'] < tol['matched'] for p in result['pairs'] if (p['left'], p['right']) in [('smooth_plus', 'smooth_minus'), ('mixed_plus', 'mixed_minus'), ('vortex_right', 'vortex_left')]),
        'oriented_current_moment': abs(fine['right_orientation_z']-1) < tol['analytic_relative'] and abs(fine['left_orientation_z']+1) < tol['analytic_relative'],
        'smooth_vector_moment': np.linalg.norm(np.array(finest['smooth_plus']['current_vector'])-[0, 0, 2*K/3]) < tol['analytic_relative'],
        'vortex_weighted_gradient_finite': abs(finest['vortex_right']['weighted_gradient_norm_squared']-1.5) < tol['analytic_relative'],
        'analytic_density_powers': all(abs(s['rho_power'][str(l)]-({0: 1/AREA, 2: 1/(20*np.pi)} if s['group'] == 'defect' else {0: 1/AREA}).get(l, 0)) < tol['overlap'] for s in finest.values() for l in range(7)),
        'smooth_circulation_zero': fine['max_smooth_circulation'] < tol['loop_circulation'],
        'winding_integer_and_globally_compensated': all(abs(r['winding']-r['expected_winding']) < tol['winding'] for r in all_loops),
        'sphere_reconstructed_winding_agrees': all(abs(r['sphere_interpolated_winding']-r['expected_winding']) < tol['winding'] for r in all_loops),
        'gradient_line_integrals_agree': all(abs(r['gradient_circulation']-2*np.pi*r['expected_winding']) < tol['loop_circulation'] for r in final_loops),
        'branch_and_orientation_checks': all(max(r['branch_rotation_residual'], r['loop_reversal_residual']) < tol['winding'] for r in all_loops),
        'loop_sampling_resolved': all(max(r['max_edge_phase'], r['interpolated_max_edge_phase']) < tol['max_edge_phase'] for r in all_loops),
        'zeros_at_both_cores': all(np.all(state(l, np.array([[0., 0., 1.], [0., 0., -1.]])) == 0) for l in GROUPS['defect']),
        'blind_response_equal': all(abs(next(r['amplitude_response'] for r in result['responses'] if r['sample_count'] == p['sample_count'] and r['label'] == p['left'])-next(r['amplitude_response'] for r in result['responses'] if r['sample_count'] == p['sample_count'] and r['label'] == p['right'])) < tol['matched'] for p in result['pairs']),
        'analytic_overlaps_match': max(r['analytic_overlap_error'] for r in result['responses'] if r['sample_count'] == counts[-1] and r['analytic_overlap_error'] is not None) < tol['overlap'],
        'global_phase_overlap_magnitude_invariant': all(abs(next(r['overlap_magnitude_squared'] for r in result['responses'] if r['sample_count'] == ncount and r['label'] == 'constant' and r['probe'] == probe)-next(r['overlap_magnitude_squared'] for r in result['responses'] if r['sample_count'] == ncount and r['label'] == 'global' and r['probe'] == probe)) < tol['matched'] for ncount in counts for probe in PROBES),
        'phase_sensitive_signals_finite': min(fine['smooth_signal'], fine['vortex_signal']) > tol['finite_signal'],
        'phase_sensitive_signals_stable': max(abs(fine[k]-coarse[k]) for k in ('smooth_signal', 'vortex_signal')) < tol['signal_stability'],
        'gradients_improve': fine['max_gradient_relative_error'] < coarse['max_gradient_relative_error']/tol['refinement_factor'],
        'smooth_circulation_improves': fine['max_smooth_circulation'] < max(1e-12, coarse['max_smooth_circulation']/tol['refinement_factor']),
        'norm_and_momentum_improve': all(fine[k] < coarse[k]/tol['refinement_factor'] for k in ('max_norm_residual', 'max_momentum_residual')),
    }
    result['checks'] = {k: bool(v) for k, v in checks.items()}
    result['passed'] = all(result['checks'].values())
    result['outcome'] = 'mathematically equivalent to ordinary scalar phase; defect-free winding excluded' if result['passed'] else 'unresolved numerical checks'
    return result


def write_tables(result, output):
    tables = {f'{key}.csv': result[key] for key in ('pairs', 'responses', 'loops', 'loop_refinement', 'convergence')}
    tables['states.csv'] = [{k: v for k, v in r.items() if not isinstance(v, (list, dict))} |
                            {f'B{axis}': r['B'][i] for i, axis in enumerate('xyz')} for r in result['states']]
    tables['angular_power.csv'] = [{'sample_count': r['sample_count'], 'label': r['label'], 'representation': key, 'l': l, 'power': p}
        for r in result['states'] for key in ('rho_power', 'amplitude_power') for l, p in r[key].items()]
    tables['rho_coefficients.csv'] = [{'sample_count': r['sample_count'], 'label': r['label'], **c} for r in result['states'] for c in r['rho_coefficients']]
    for name, rows in tables.items():
        with (output/name).open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return list(tables)


def write_report(result, output):
    n = result['sample_counts'][-1]
    lines = ['# Experiment 05 — phase winding', '', f"**{'PASS' if result['passed'] else 'FAIL / UNRESOLVED'}**, N={n:,}. Parts 1–7; no time evolution.", '',
        '## Definitions', '',
        '`psi=sqrt(rho) exp(i chi)`, so the existing directional density is `rho=|psi|²`. c=1, E=A, p=B.',
        'All states have continuum norm squared 1; no grid-dependent normalization, clipping, or momentum correction.',
        '`constant=1/sqrt(4pi)`, `global=constant*exp(i*pi/3)`;',
        '`smooth_±=constant*exp(±2i*z)`, `mixed_±=constant*exp(±i*(2z+0.7xy))`;',
        '`vortex_right=sqrt(3/(8pi))*(x+i*y)`, `vortex_left=conj(vortex_right)`.',
        'The two vortex states share rho=3(1-z²)/(8pi); all six non-vortex states share rho=1/(4pi). Amplitudes are matched within families.', '',
        '## Four-momentum and phase diagnostics', '',
        '| State | E | px | py | pz | M | integral grad² (sampled) | integral j² | H_z |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for s in result['states']:
        if s['sample_count'] == n:
            values = [s['A'], *s['B'], s['M'], s['gradient_norm_squared_sampled'], s['current_norm_squared'], s['orientation_vector'][2]]
            lines.append('| '+s['label']+' | '+' | '.join(f'{v:.10g}' for v in values)+' |')
    lines += ['', 'H=integral n cross j; its z component measures orientation relative to the declared axis, not intrinsic parity chirality.',
        'The vortex unweighted gradient norm diverges logarithmically in the continuum; its sampled value is resolution-dependent, not a converged finite norm.', '',
        '## Independent analytic checks', '',
        'For chi=kz: grad chi=k(e_z-z*n), integral grad²=8pi*k²/3, integral j²=k²/(6pi), integral j=(0,0,2k/3).',
        'For chi=kz+bxy: integral grad²=8pi*k²/3+8pi*b²/5; the cross term integrates to zero.',
        'For the right vortex: grad chi=(-y,x,0)/(x²+y²), j=3(-y,x,0)/(8pi), integral j²=3/(8pi), H=(0,0,1).',
        'Integral rho*grad²=3/2 for a vortex. rho=(1-P2(z))/(4pi), so its only continuum density powers are P0=1/(4pi), P2=1/(20pi).',
        'A smooth nonzero scalar field on S² has a global phase lift, hence integral dchi=0 on every closed loop.',
        'See [Hatcher, covering-space lifting criterion, Proposition 1.33](https://pi.math.cornell.edu/~hatcher/AT/ATch1.pdf) and [MIT Stokes theorem](https://math.mit.edu/~djk/18_022/chapter10/section02.html).', '',
        '## Closed loops at finest resolution', '',
        '| State | Loop | Gradient circulation | Wrapped W | Sphere-interpolated W | Expected W |',
        '| --- | --- | ---: | ---: | ---: | ---: |']
    for r in result['loops']:
        if r['sample_count'] == n and r['label'] in ('mixed_plus', 'vortex_right', 'vortex_left'):
            lines.append(f"| {r['label']} | {r['loop']} | {r['gradient_circulation']:.9g} | {r['winding']:.9g} | {r['sphere_interpolated_winding']:.9g} | {r['expected_winding']} |")
    lines += ['', 'North/south cap boundaries use the outward surface orientation. Opposite local signs are essential.',
        'The both-defect domain is the complement of a small defect-free +x cap; its reversed boundary has W=0. A sphere has no preferred interior for a loop.',
        'The tilted great-circle hemisphere contains one core and has W=±1 for vortices. That does not contradict the total charge zero.',
        'Direct loop samples evaluate the field anew. Eight-neighbor inverse-distance complex interpolation separately measures winding from the N-point sphere.',
        'Loop counts track 4*sqrt(N); independent 32/128/512 refinement is saved separately. Wrapped winding is integer already when resolved, so integer error need not decrease monotonically.', '',
        '## Fixed-probe interactions', '',
        'Blind detector: integral [1+0.3x+0.2P2(z)]rho. Fixed probes are smooth_plus and vortex_right, each held unchanged across every state.',
        'C=integral conj(probe)*psi. |C|² is global-phase invariant; the phase of C and integral |psi+probe|²/2 refer to that fixed reference.',
        'No sampled norm correction is applied. Overlap phase is null below magnitude 1e-6, where its limiting value is unreliable.',
        'Uniform-family blind response tends to 1; vortex-family response tends to .96. Only within-family equality is claimed.',
        'Analytically, the smooth probe gives C=1 for smooth_plus, sinc(4) for smooth_minus, sinc(2) for constant; sinc here means sin(x)/x.',
        'The vortex probe gives C=1 for vortex_right and C=0 for vortex_left by azimuthal orthogonality.', '',
        '| Probe | State | Blind | Re C | Im C | abs(C)² | Reference interference |',
        '| --- | --- | ---: | ---: | ---: | ---: | ---: |']
    for r in result['responses']:
        if r['sample_count'] == n:
            lines.append('| '+r['probe']+' | '+r['label']+' | '+' | '.join(f'{r[k]:.10g}' for k in ('amplitude_response', 'overlap_real', 'overlap_imag', 'overlap_magnitude_squared', 'reference_interference'))+' |')
    lines += ['', '## Convergence', '', '| N | max momentum residual | gradient relative error | smooth circulation | smooth signal | vortex signal |', '| ---: | ---: | ---: | ---: | ---: | ---: |']
    for r in result['convergence']:
        lines.append('| '+str(r['sample_count'])+' | '+' | '.join(f'{r[k]:.9g}' for k in ('max_momentum_residual', 'max_gradient_relative_error', 'max_smooth_circulation', 'smooth_signal', 'vortex_signal'))+' |')
    lines += ['', '## Checks', ''] + [f"- {k}: {'PASS' if v else 'FAIL'}" for k, v in result['checks'].items()]
    lines += ['', '## Answers and limitations', '',
        'A. Yes: phase adds information absent from rho.',
        'B. Yes: conjugate pairs have the same rho,E,p,M with opposite gradient/current; vortex charges reverse.',
        'C. No: a globally smooth, nonvanishing scalar field on S² cannot have nonzero closed-loop winding.',
        'D. Zeros or singular/undefined phase structure are required; here the smooth complex field vanishes at both poles, with total signed charge zero.',
        'E. Yes: the fixed overlaps distinguish pairs that the amplitude-only detector cannot. These are transparent mathematical measurements, not simulated dynamics.',
        'F. Scalar phase supplies interference and defect circulation, but fails the desired defect-free global winding criterion. It does not establish what additional degree of freedom, if any, yields the eventual rotational state.',
        'Global phase is quotiented for intrinsic diagnostics; a reference can measure relative phase. Phase gradients, winding, and reference phase are distinct.',
        'The proposed motivation chi~Omega*tau (or delta chi~Omega*delta tau) is untested. Generating chi from accumulated local progression remains open.',
        'No particle-spin identification or later-experiment algebra is implemented. Experiment 06 is untouched.', '',
        '## Evidence', '', '[Full measurements, conventions and provenance](summary.json)', '']
    lines += [f'- [{p}]({p})' for p in result['outputs']['tables'] + result['outputs']['figures'] if not p.endswith('.svg')]
    (output/'report.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=int, nargs='+', default=[500, 2000, 10000])
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args(argv)
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    output = args.output_dir or ROOT/'results/05_phase_winding/runs'/run_id
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error('Output destination must be absent or empty; previous artifacts cannot be overwritten.')
    try:
        result = run_experiment(args.samples)
    except ValueError as exc:
        parser.error(str(exc))
    baseline = load_module('phase_provenance_baseline', ROOT/'experiments/03_angular_modes/experiment.py')
    provenance = baseline.provenance()
    for p in Path(__file__).parent.glob('*.py'):
        provenance['source_sha256'][p.relative_to(ROOT).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    result.update(run_id=run_id, timestamp_utc=datetime.now(timezone.utc).isoformat(), provenance=provenance,
        conventions={'c': 1, 'metric': '+---', 'density': 'rho=abs(psi)^2', 'amplitude': 'sqrt(rho)',
            'normalization': 'analytic continuum norm squared=1, no sampled renormalization',
            'sampling': 'existing midpoint-z Fibonacci; equal 4pi/N solid-angle weights',
            'derivative': 'complex-field centered geodesic differences; step=1/sqrt(N)',
            'gradient': 'Im(conj(psi)*grad psi)/rho, undefined at zeros',
            'current': 'j=rho*grad chi; mathematical diagnostic only',
            'orientation': 'H=integral n cross j; H_z refers to fixed z axis, not intrinsic parity chirality',
            'loop_orientation': 'outward sphere normal; both_complement reverses the +x cap boundary',
            'sphere_loop_interpolation': '8 nearest neighbors; inverse squared chord distance; complex values',
            'topology': 'scalar map S2->C; isolated zeros at +z and -z; opposite local charges; total zero',
            'random_seed': None, 'time_evolution': None, 'K': K, 'mixed_coefficient': .7,
            'global_phase': float(np.pi/3), 'vortex_scale': float(VORTEX_SCALE)},
        outputs={'tables': [], 'figures': [], 'report': 'report.md', 'complete': False})
    output.mkdir(parents=True, exist_ok=True)
    def save():
        (output/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    save()
    result['outputs']['tables'] = write_tables(result, output)
    plotting = load_module('phase_plotting', Path(__file__).with_name('plotting.py'))
    result['outputs']['figures'] = plotting.make_figures(result, output)
    write_report(result, output)
    result['outputs']['complete'] = True
    save()
    print(f"Experiment 05: {'PASS' if result['passed'] else 'FAIL / UNRESOLVED'}")
    print(f'Saved report: {output / "report.md"}')
    for key, value in result['checks'].items():
        if not value:
            print(f'  Failed: {key}')
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
