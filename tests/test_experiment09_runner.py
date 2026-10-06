"""Full Experiment 09 coverage and evidence-output checks."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/09_kg_directional_mass/experiment.py'
    spec = importlib.util.spec_from_file_location('kg09_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment()


def test_all_requested_controls_are_measured_and_pass(result):
    r, arrays = result
    assert r['passed'], r['checks']
    assert len(r['checks']) == 25
    assert len(r['states']) == 36
    assert len(r['pairs']) == 45
    assert len(r['evolution']) == 36*161
    assert len(r['powers']) == 3*6*7
    assert len(r['coefficients']) == 3*6*49
    assert len(r['dispersion']) == 3*6*161
    assert len(r['plane_waves']) == 6*4*3+1
    assert arrays['phi_standard'].shape == (161, 512)
    for label in ('isotropic', 'dipole', 'qz', 'qxy', 'mixed', 'random'):
        raw = [s for s in r['states'] if s['label'] == label and s['kind'] == 'fixed_continuum']
        assert raw[-1]['mass_error'] < raw[0]['mass_error']*.15
        assert raw[-1]['max_L2'] < raw[0]['max_L2']*.15
        assert all(s['mass_error'] > 0 for s in raw)
    assert r['massless'][-1]['L2'] == 0
    assert r['mismatch'][-1]['L2'] > .1
    assert r['spatial'][0]['L2'] > .1
    assert r['spatial'][-1]['L2'] < 1e-12


def test_retained_arrays_reproduce_moments_and_fields(result, experiment):
    r, arrays = result
    for label in experiment.LABELS:
        _, _, m2 = experiment.invariant(arrays['directions'], arrays[f'rho_{label}'], arrays['weights'])
        row = next(s for s in r['states'] if s['N'] == 10000 and s['kind'] == 'matched' and s['label'] == label)
        assert m2 == row['m_squared']
        assert np.max(abs(arrays[f'phi_{label}']-arrays['phi_standard'])) == row['max_Linf']


def test_strict_evidence_and_no_overwrite(tmp_path, result, experiment):
    r, arrays = result
    out = tmp_path/'new_run'
    experiment.write_results(out, r.copy(), arrays)
    data = json.loads((out/'summary.json').read_text(encoding='utf-8'),
        parse_constant=lambda value: pytest.fail(f'Nonfinite JSON: {value}'))
    assert data['passed']
    assert len(data['figures']) == 14
    assert len(list(out.glob('*.csv'))) == 12
    assert all((out/p).stat().st_size > 1000 for p in data['figures'])
    assert data['provenance']['source_sha256']['src/projection_lab/kg.py']
    report = (out/'report.md').read_text(encoding='utf-8')
    assert '**PASS**' in report
    assert 'A. **Yes.**' in report and 'G. **A compatible representation' in report
    before = (out/'summary.json').read_bytes()
    with pytest.raises(FileExistsError):
        experiment.write_results(out, r, arrays)
    assert (out/'summary.json').read_bytes() == before


def test_failed_report_does_not_claim_numerical_success(result, experiment):
    path = Path(experiment.__file__).with_name('reporting.py')
    spec = importlib.util.spec_from_file_location('kg09_report_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    r = dict(result[0], passed=False, figures=[])
    text = module.report(r)
    assert '**FAIL / DEBUG**' in text
    assert 'A. **Yes.**' not in text
