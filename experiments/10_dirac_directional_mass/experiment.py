"""Experiment 10: Dirac directional-mass equivalence, not a Dirac derivation."""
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

from projection_lab.analysis import angular_power, distribution_distance, spherical_harmonic_coefficients, sum_null_momenta
from projection_lab.dirac import (BETA, I4, PACKETS, calibration, compare, energy_projectors,
    evolve, hamiltonian, initial_packets, propagator, wave_numbers)
from projection_lab.kg import LABELS, RANDOM_SEED, directional_states, invariant, match_mass, random_parameters
from projection_lab.sphere import integration_weights, uniform_directions

ROOT = Path(__file__).resolve().parents[2]
# Declared before measurement. Matrix norms below are Frobenius unless specified.
TOLERANCES = dict(algebra=2e-14, mass=3e-14, spectrum=3e-14, projector=3e-14,
    h_squared=5e-14, field=2e-12, observables=2e-12, exact=1e-14,
    conservation=3e-14, distinct_relative=.1, distinct_power=.005,
    finest_raw_mass=1e-5, finest_raw_field=3e-4, refinement_ratio=.15,
    spatial=2e-12, mismatch_signal=1e-5, massless=2e-13)


def maxima(errors):
    return {key: float(np.max(value)) for key, value in errors.items()}


def spectral_comparison(momentum, mass, target):
    h, standard = hamiltonian(momentum, mass), hamiltonian(momentum, target)
    values, plus, minus = energy_projectors(momentum, mass)
    sv, sp, sm = energy_projectors(momentum, target)
    e2 = float(np.dot(momentum, momentum)+mass**2)
    expected = np.sqrt(e2)*np.array([-1, -1, 1, 1])
    norm = lambda v: float(np.linalg.norm(v))
    return dict(H_difference=norm(h-standard), spectrum_error=float(np.max(abs(values-sv))),
        own_spectrum_error=float(np.max(abs(values-expected))),
        E_minus_1=float(values[0]), E_minus_2=float(values[1]),
        E_plus_1=float(values[2]), E_plus_2=float(values[3]),
        plus_projector=norm(plus-sp), minus_projector=norm(minus-sm),
        analytic_projector=norm(plus-(I4+h/np.sqrt(e2))/2),
        projector_completeness=norm(plus+minus-I4),
        projector_idempotence=max(norm(plus@plus-plus), norm(minus@minus-minus)),
        h_squared=norm(h@h-e2*I4),
        standard_h_squared=norm(standard@standard-(np.dot(momentum, momentum)+target**2)*I4))


def run_experiment():
    mass, length, size = 1., 120., 512
    times, k = np.linspace(0, 20, 61), np.linspace(-4, 4, 81)
    x, packets = initial_packets(size, length, mass)
    standard = {name: evolve(psi, length, times, mass) for name, psi in packets.items()}
    tables = {key: [] for key in ('states', 'powers', 'coefficients', 'spectra', 'packets', 'evolution',
        'pairs', 'exact_controls', 'rest', 'mismatch', 'massless', 'spatial', 'conservation', 'initial_states')}
    arrays = dict(x=x, times=times, k=k)
    for name in PACKETS:
        arrays[f'initial_{name}'] = packets[name]
        for key in ('psi', 'density', 'current', 'spin'):
            arrays[f'{key}_standard_{name}'] = standard[name][key]
    _, pp, pm = energy_projectors(wave_numbers(size, length), mass)
    for name, psi in packets.items():
        modes = np.fft.fft(psi, axis=0, norm='ortho')
        weight = lambda p: float(length/size*np.sum(abs(np.einsum('nij,nj->ni', p, modes))**2))
        tables['initial_states'].append(dict(packet=name, positive_weight=weight(pp), negative_weight=weight(pm),
            norm=float(standard[name]['norm'][0]), spin_x=float(standard[name]['spin'][0, 0]),
            spin_y=float(standard[name]['spin'][0, 1]), spin_z=float(standard[name]['spin'][0, 2])))

    def conservation(run, **metadata):
        tables['conservation'].append(dict(**metadata, norm_initial=float(run['norm'][0]),
            energy_initial=float(run['energy'][0]), energy_scale=run['energy_scale'],
            norm_drift=float(np.max(abs(run['norm']-run['norm'][0]))),
            energy_drift=float(np.max(abs(run['energy']-run['energy'][0]))),
            scaled_energy_drift=float(np.max(abs(run['energy']-run['energy'][0]))/max(1., run['energy_scale']))))

    for name in PACKETS:
        conservation(standard[name], kind='standard', packet=name, N=0, label='standard')
    momenta = [(float(v), 0., 0.) for v in k] + [(0.2, -.7, 1.1), (-1., 2., .3), (0., .4, -.9)]
    for count in (500, 2000, 10000):
        directions, weights = uniform_directions(count), integration_weights(count)
        raw, analytic = directional_states(directions, mass)
        matched = {label: match_mass(directions, raw[label], weights, mass) for label in LABELS}
        matched_runs, records, powers = {}, {}, {}
        for kind, states in (('fixed_continuum', raw), ('matched', matched)):
            for label, rho in states.items():
                a, b, m2 = invariant(directions, rho, weights)
                mr = float(np.sqrt(m2))
                row = dict(N=count, kind=kind, label=label, A=a, Bx=float(b[0]), By=float(b[1]), Bz=float(b[2]),
                    m_squared=m2, m_rho=mr, mass_error=abs(mr-mass), min_rho=float(rho.min()),
                    full_L2=float(np.sqrt(weights@(rho*rho))))
                packet_rows = []
                for name, psi in packets.items():
                    run = evolve(psi, length, times, mr)
                    error = compare(run, standard[name], length)
                    stats = dict(N=count, kind=kind, label=label, packet=name, **maxima(error))
                    tables['packets'].append(stats)
                    packet_rows.append(stats)
                    conservation(run, N=count, kind=kind, label=label, packet=name)
                    tables['evolution'].extend(dict(N=count, kind=kind, label=label, packet=name, time=float(t),
                        **{key: float(values[i]) for key, values in error.items()}) for i, t in enumerate(times))
                    if kind == 'matched':
                        matched_runs[label, name] = run
                        # An independently invoked evolution with the exact target after construction.
                        exact = evolve(psi, length, times, mass)
                        tables['exact_controls'].append(dict(N=count, label=label, packet=name,
                            **maxima(compare(exact, standard[name], length)),
                            H_difference=float(np.max(abs(hamiltonian(momenta, mass)-hamiltonian(momenta, mass))))))
                        conservation(exact, N=count, kind='exact', label=label, packet=name)
                        if count == 10000 and name == 'spin_polarized':
                            arrays[f'spin_polarized_{label}'] = run['spin']
                        if count == 10000 and name == 'generic':
                            for key in ('psi', 'density', 'current', 'spin'):
                                arrays[f'{key}_{label}'] = run[key]
                row.update({f'max_{key}': max(r[key] for r in packet_rows)
                            for key in ('L2', 'Linf', 'density_Linf', 'current_Linf', 'spin_Linf')})
                tables['states'].append(row)
                if kind != 'matched':
                    continue
                records[label] = row
                coeff = spherical_harmonic_coefficients(directions, rho, weights, 6)
                powers[label] = angular_power(coeff)
                tables['powers'].extend(dict(N=count, label=label, ell=l, power=p) for l, p in powers[label].items())
                tables['coefficients'].extend(dict(N=count, label=label, ell=l, m=m, real=c.real, imag=c.imag)
                                             for (l, m), c in coeff.items())
                for p in momenta:
                    tests = spectral_comparison(p, mr, mass)
                    # Check the invariant directly too, before square-root roundoff.
                    h = hamiltonian(p, mr)
                    tests['invariant_h_squared'] = float(np.linalg.norm(h@h-(np.dot(p, p)+m2)*I4))
                    tables['spectra'].append(dict(N=count, label=label, px=p[0], py=p[1], pz=p[2], **tests))
                for time in (0., .3, 3., 20.):
                    u = propagator([0., 0., 0.], mr, time)
                    us = propagator([0., 0., 0.], mass, time)
                    reference = np.diag(np.exp(-1j*mass*time*np.array([1, 1, -1, -1])))
                    tables['rest'].append(dict(N=count, label=label, time=time,
                        plus_phase_error=float(np.max(abs(u[:, :2]-reference[:, :2]))),
                        minus_phase_error=float(np.max(abs(u[:, 2:]-reference[:, 2:]))),
                        standard_phase_error=float(np.max(abs(us-reference)))))
                if count == 10000:
                    arrays[f'rho_{label}'] = rho
        for i, left in enumerate(LABELS):
            for right in LABELS[i+1:]:
                d = distribution_distance(matched[left], matched[right], weights)['l2_distance']
                pair_errors = [maxima(compare(matched_runs[left, name], matched_runs[right, name], length)) for name in PACKETS]
                tables['pairs'].append(dict(N=count, left=left, right=right, rho_L2=d,
                    relative_rho_L2=d/records[left]['full_L2'],
                    higher_power_L2=float(np.linalg.norm([powers[left][l]-powers[right][l] for l in range(2, 7)])),
                    mass_difference=abs(records[left]['m_rho']-records[right]['m_rho']),
                    H_difference=float(np.linalg.norm(hamiltonian([1.2, 0, 0], records[left]['m_rho'])-
                                                       hamiltonian([1.2, 0, 0], records[right]['m_rho']))),
                    spectrum_difference=spectral_comparison([1.2, 0., 0.], records[left]['m_rho'], records[right]['m_rho'])['spectrum_error'],
                    density_Linf=max(r['density_Linf'] for r in pair_errors),
                    current_Linf=max(r['current_Linf'] for r in pair_errors),
                    spin_Linf=max(r['spin_Linf'] for r in pair_errors),
                    field_L2=max(r['L2'] for r in pair_errors)))
        if count == 10000:
            arrays.update(directions=directions, weights=weights)

    # Independent spatial refinement against the same continuum packet definition.
    # A broad domain control guards periodic wrap-around of this localized packet.
    _, fine_packets = initial_packets(2048, length, mass)
    fine = {name: evolve(psi, length, times, mass) for name, psi in fine_packets.items()}
    for n in (64, 128, 256, 512):
        _, local = initial_packets(n, length, mass)
        for name, psi in local.items():
            run = evolve(psi, length, times, mass)
            d = run['psi']-fine[name]['psi'][:, ::2048//n]
            tables['spatial'].append(dict(grid_size=n, packet=name,
                L2=float(np.max(np.sqrt(length/n*np.sum(abs(d)**2, axis=(1, 2))))), Linf=float(np.max(abs(d)))))
    _, wide_packets = initial_packets(1024, 240., mass)
    domain_error = max(float(np.max(abs(evolve(wide_packets[name], 240., times, mass)['psi'][:, 256:768]-standard[name]['psi'])))
                       for name in PACKETS)

    for fraction in (0., .01, .02, .05):
        rho = arrays['rho_mixed']*(1+fraction)
        a, b, m2 = invariant(arrays['directions'], rho, arrays['weights'])
        mr = float(np.sqrt(m2))
        spectra = [spectral_comparison(p, mr, mass) for p in momenta]
        ordinary_spectra = [spectral_comparison(p, mr, mass*(1+fraction)) for p in momenta]
        for name, psi in packets.items():
            run = evolve(psi, length, times, mr)
            ordinary = evolve(psi, length, times, mass*(1+fraction))
            equal = maxima(compare(run, ordinary, length))
            row = dict(fraction=fraction, packet=name, A=a, Bx=float(b[0]), By=float(b[1]), Bz=float(b[2]), m_rho=mr,
                **maxima(compare(run, standard[name], length)),
                **{f'ordinary_{key}': value for key, value in equal.items()},
                ordinary_spectrum=max(r['spectrum_error'] for r in ordinary_spectra),
                ordinary_plus_projector=max(r['plus_projector'] for r in ordinary_spectra),
                ordinary_minus_projector=max(r['minus_projector'] for r in ordinary_spectra),
                spectrum=max(r['spectrum_error'] for r in spectra),
                plus_projector=max(r['plus_projector'] for r in spectra),
                minus_projector=max(r['minus_projector'] for r in spectra))
            tables['mismatch'].append(row)
            conservation(run, kind='mismatch', N=10000, label=str(fraction), packet=name)

    # Point measures have integrated weights: no extra dOmega, no unresolved delta density.
    massless_standard = {name: evolve(psi, length, times, 0.) for name, psi in packets.items()}
    for angle in (.3, .1, .03, .01, .003, 0.):
        beams = np.array([[np.sin(angle), 0, np.cos(angle)], [-np.sin(angle), 0, np.cos(angle)]])
        a, b = sum_null_momenta(beams, np.array([.5, .5]))
        m2 = float(a*a-b@b)
        if m2 < 0:
            raise ValueError('Negative beam invariant: debug before square root.')
        mr = float(np.sqrt(m2))
        values = np.linalg.eigvalsh(hamiltonian(np.column_stack((k, np.zeros((len(k), 2)))), mr))
        expected = abs(k[:, None])*np.array([-1, -1, 1, 1])
        for name, psi in packets.items():
            run = evolve(psi, length, times, mr)
            tables['massless'].append(dict(angle=angle, packet=name, A=a, B_magnitude=float(np.linalg.norm(b)), m_rho=mr,
                invariant_error=abs(m2-np.sin(angle)**2), spectrum=float(np.max(abs(values-expected))),
                **maxima(compare(run, massless_standard[name], length))))
            conservation(run, kind='massless', N=0, label=str(angle), packet=name)
            if angle == 0 and name == 'generic':
                arrays.update(massless_values=values, massless_standard=massless_standard[name]['psi'], massless_directional=run['psi'])
    zero_error = float(np.max(abs(propagator([0., 0., 0.], 0., 20.)-I4)))
    zero_packet = np.tile(np.array([1., .2j, .3, -.4j]), (32, 1))
    zero_error = max(zero_error, float(np.max(abs(evolve(zero_packet, length, times, 0.)['psi']-zero_packet))))

    t = TOLERANCES
    algebra = calibration()
    matched_rows = [r for r in tables['states'] if r['kind'] == 'matched']
    matched_packets = [r for r in tables['packets'] if r['kind'] == 'matched']
    raw_rows = [r for r in tables['states'] if r['kind'] == 'fixed_continuum']
    finest = [r for r in raw_rows if r['N'] == 10000]
    refine = [[r for r in raw_rows if r['label'] == label] for label in LABELS]
    mismatches = [r for r in tables['mismatch'] if r['fraction'] > 0]
    peak = lambda rows, key: max(r[key] for r in rows)
    checks = dict(
        gamma_calibration=max(algebra.values()) < t['algebra'],
        nonnegative_states=all(r['min_rho'] > 0 for r in tables['states']),
        distinct_states=min(r['relative_rho_L2'] for r in tables['pairs']) > t['distinct_relative'],
        distinct_higher_modes=peak(tables['pairs'], 'higher_power_L2') > t['distinct_power'],
        matched_mass=peak(matched_rows, 'mass_error') < t['mass'],
        matched_hamiltonians=peak(tables['spectra'], 'H_difference') < t['mass'],
        signed_spectrum=peak(tables['spectra'], 'spectrum_error') < t['spectrum'],
        spectrum_and_degeneracy=peak(tables['spectra'], 'own_spectrum_error') < t['spectrum'],
        positive_projectors=peak(tables['spectra'], 'plus_projector') < t['projector'],
        negative_projectors=peak(tables['spectra'], 'minus_projector') < t['projector'],
        projector_calibration=max(peak(tables['spectra'], key) for key in ('analytic_projector', 'projector_completeness', 'projector_idempotence')) < t['projector'],
        kg_bridge=max(peak(tables['spectra'], key) for key in ('h_squared', 'standard_h_squared', 'invariant_h_squared')) < t['h_squared'],
        packet_preparation=tables['initial_states'][0]['negative_weight'] < 1e-28
            and tables['initial_states'][1]['positive_weight'] < 1e-28
            and abs(tables['initial_states'][2]['positive_weight']-.64) < t['algebra']
            and abs(tables['initial_states'][-1]['spin_z']-1) < t['algebra'],
        spinor_evolution=max(peak(matched_packets, key) for key in ('L2', 'Linf', *[f'component_{i}_Linf' for i in range(4)])) < t['field'],
        observables=max(peak(matched_packets, key) for key in ('density_Linf', 'current_Linf', 'spin_Linf', 'energy_difference')) < t['observables'],
        exact_invariant=max(peak(tables['exact_controls'], key) for key in ('L2', 'Linf', 'density_Linf', 'current_Linf', 'spin_Linf', 'energy_difference', 'H_difference')) < t['exact'],
        rest_phase=max(peak(tables['rest'], key) for key in ('plus_phase_error', 'minus_phase_error', 'standard_phase_error')) < t['field'],
        mismatch_sensitive=all(r[key] > t['mismatch_signal'] for r in mismatches for key in
            ('spectrum', 'plus_projector', 'minus_projector', 'L2', 'density_Linf', 'current_Linf')),
        mismatch_growth=all(all(rows[i+1]['L2'] > rows[i]['L2'] for i in range(3))
                            for rows in [[r for r in tables['mismatch'] if r['packet'] == name] for name in PACKETS]),
        mismatch_matches_ordinary=max(peak(tables['mismatch'], 'ordinary_'+key) for key in
            ('L2', 'Linf', 'density_Linf', 'current_Linf', 'spin_Linf', 'energy_difference',
             'spectrum', 'plus_projector', 'minus_projector')) < t['field'],
        massless_limit=max(r[key] for r in tables['massless'] if r['angle'] == 0 for key in
            ('L2', 'Linf', 'spectrum', 'density_Linf', 'current_Linf', 'spin_Linf')) < t['massless'],
        aligned_approach=all(all(rows[i+1]['L2'] < rows[i]['L2'] for i in range(5))
                            for rows in [[r for r in tables['massless'] if r['packet'] == name] for name in PACKETS]),
        massless_invariant=peak(tables['massless'], 'invariant_error') < t['massless'],
        zero_mode=zero_error < t['massless'],
        norm_conservation=peak(tables['conservation'], 'norm_drift') < t['conservation'],
        energy_conservation=peak(tables['conservation'], 'scaled_energy_drift') < t['conservation'],
        sphere_refinement=all(rows[-1]['mass_error'] < max(t['mass'], t['refinement_ratio']*rows[0]['mass_error'])
            and rows[-1]['max_L2'] < max(t['field'], t['refinement_ratio']*rows[0]['max_L2']) for rows in refine),
        finest_sphere=peak(finest, 'mass_error') < t['finest_raw_mass'] and peak(finest, 'max_L2') < t['finest_raw_field'],
        sphere_error_tracks_mass=all(r['max_L2'] <= times[-1]*r['mass_error']+t['field'] for r in raw_rows),
        spatial_refinement=max(r['L2'] for r in tables['spatial'] if r['grid_size'] == 512) < t['spatial']
            and max(r['L2'] for r in tables['spatial'] if r['grid_size'] == 128) < .1*max(r['L2'] for r in tables['spatial'] if r['grid_size'] == 64),
        domain_check=domain_error < t['spatial'])
    checks = {key: bool(value) for key, value in checks.items()}
    axes, coefficients, orders = random_parameters()
    return dict(experiment='10_dirac_directional_mass', passed=all(checks.values()), checks=checks,
        tolerances=t, calibration=algebra, parameters=dict(m_target=mass, c=1, hbar=1, metric='+---', basis='Dirac',
            length=length, grid_size=size, sphere_N=[500, 2000, 10000], observations=len(times), duration=20,
            packet_sigma=3., packet_k0=1.2, random_seed=RANDOM_SEED, l_max=6,
            random_axes=axes.tolist(), random_coefficients=coefficients.tolist(), random_orders=orders.tolist()),
        analytic_references=analytic, domain_Linf=domain_error, zero_mode_Linf=zero_error, **tables), arrays


def load_reporting():
    spec = importlib.util.spec_from_file_location('dirac10_reporting', Path(__file__).with_name('reporting.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_results(output, result, arrays):
    output.mkdir(parents=True, exist_ok=False)
    def git(*args):
        proc = subprocess.run(['git', *args], cwd=ROOT, capture_output=True, text=True)
        return proc.stdout.strip() if proc.returncode == 0 else None
    sources = [Path(__file__), Path(__file__).with_name('reporting.py'),
        *[ROOT/'src/projection_lab'/f'{name}.py' for name in ('dirac', 'kg', 'analysis', 'angular_states', 'distributions', 'sphere', 'relativity')]]
    result['provenance'] = dict(utc=datetime.now(timezone.utc).isoformat(), command=sys.argv,
        git_revision=git('rev-parse', 'HEAD'), git_status=git('status', '--short'), python=platform.python_version(),
        numpy=np.__version__, scipy=scipy.__version__,
        source_sha256={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    for key, value in result.items():
        if isinstance(value, list) and value and isinstance(value[0], dict):
            columns = list(dict.fromkeys(column for row in value for column in row))
            with (output/f'{key}.csv').open('w', newline='', encoding='utf-8') as handle:
                writer = csv.DictWriter(handle, fieldnames=columns)
                writer.writeheader()
                writer.writerows(value)
    np.savez_compressed(output/'arrays.npz', **arrays)
    reporting = load_reporting()
    result['figures'] = reporting.figures(output, result, arrays)
    (output/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    (output/'report.md').write_text(reporting.report(result), encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    output = args.output_dir or ROOT/'results/10_dirac_directional_mass/runs'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    if output.exists():
        parser.error(f'Output already exists: {output}')
    result, arrays = run_experiment()
    write_results(output, result, arrays)
    print(json.dumps(dict(passed=result['passed'], checks=result['checks'], output=str(output)), indent=2))
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
