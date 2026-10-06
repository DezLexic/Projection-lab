"""Experiment 10 measurements, retained evidence, and failure-safe reporting."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/10_dirac_directional_mass/experiment.py'
    spec = importlib.util.spec_from_file_location('dirac10_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment()


def test_all_controls_are_measured_and_pass(result):
    r, a = result
    assert r['passed'], r['checks']
    assert len(r['checks']) == 31
    assert len(r['states']) == 36
    assert len(r['packets']) == 36*5
    assert len(r['evolution']) == 36*5*61
    assert len(r['spectra']) == 3*6*84
    assert len(r['pairs']) == 45
    assert len(r['exact_controls']) == 3*6*5
    assert len(r['massless']) == 6*5
    assert len(r['mismatch']) == 4*5
    assert a['psi_standard_generic'].shape == (61, 512, 4)
    assert max(s['L2'] for s in r['exact_controls']) == 0
    for name in ('positive', 'negative', 'mixed', 'generic', 'spin_polarized'):
        mismatch = [s for s in r['mismatch'] if s['packet'] == name]
        assert mismatch[-1]['L2'] > .6
        assert mismatch[-1]['ordinary_L2'] < 2e-13
        null = next(s for s in r['massless'] if s['packet'] == name and s['angle'] == 0)
        assert null['L2'] == 0
        assert null['spectrum'] < 2e-14


def test_retained_data_reproduces_moments_and_spinor_errors(result, experiment):
    r, a = result
    for label in experiment.LABELS:
        aa, b, m2 = experiment.invariant(a['directions'], a[f'rho_{label}'], a['weights'])
        state = next(s for s in r['states'] if s['N'] == 10000 and s['kind'] == 'matched' and s['label'] == label)
        assert m2 == state['m_squared'] and aa == state['A']
        np.testing.assert_array_equal(b, [state['Bx'], state['By'], state['Bz']])
        row = next(s for s in r['packets'] if s['N'] == 10000 and s['kind'] == 'matched'
                   and s['label'] == label and s['packet'] == 'generic')
        assert np.max(abs(a[f'psi_{label}']-a['psi_standard_generic'])) == row['Linf']
        assert np.max(abs(a[f'current_{label}']-a['current_standard_generic'])) == row['current_Linf']
    np.testing.assert_array_equal(a['massless_directional'], a['massless_standard'])


def test_fixed_continuum_refinement_is_not_hidden_by_matching(result):
    r, _ = result
    for label in ('isotropic', 'dipole', 'qz', 'qxy', 'mixed', 'random'):
        raw = [s for s in r['states'] if s['label'] == label and s['kind'] == 'fixed_continuum']
        assert 0 < raw[-1]['mass_error'] < .15*raw[0]['mass_error']
        assert raw[-1]['max_L2'] < .15*raw[0]['max_L2']
    assert max(s['L2'] for s in r['spatial'] if s['grid_size'] == 64) > .1
    assert max(s['L2'] for s in r['spatial'] if s['grid_size'] == 512) < 2e-12


def test_strict_evidence_and_no_overwrite(tmp_path, result, experiment):
    r, a = result
    out = tmp_path/'run'
    experiment.write_results(out, r.copy(), a)
    data = json.loads((out/'summary.json').read_text(encoding='utf-8'),
        parse_constant=lambda value: pytest.fail(f'Nonfinite JSON: {value}'))
    assert data['passed']
    assert len(data['figures']) == 18
    assert len(list(out.glob('*.csv'))) == 14
    assert all((out/p).stat().st_size > 1000 for p in data['figures'])
    assert data['provenance']['source_sha256']['src/projection_lab/dirac.py']
    text = (out/'report.md').read_text(encoding='utf-8')
    assert '**PASS**' in text
    assert 'A. **Yes.**' in text and 'J. **A compatible representation' in text
    original = (out/'summary.json').read_bytes()
    with pytest.raises(FileExistsError):
        experiment.write_results(out, r, a)
    assert (out/'summary.json').read_bytes() == original


def test_failed_report_withholds_numerical_success(result, experiment):
    r = dict(result[0], passed=False, figures=[])
    report = experiment.load_reporting().report(r)
    assert '**FAIL / DEBUG**' in report
    assert 'A. **Yes.**' not in report
    assert 'Numerical verification is unresolved' in report
