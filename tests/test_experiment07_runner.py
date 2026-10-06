"""Experiment 07 acceptance, negative controls, and artifact integrity."""
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/07_spinor_emergence/experiment.py'
    spec = importlib.util.spec_from_file_location('experiment07_test',path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment()


def test_acceptance_and_control_values(result):
    assert result['passed'], result['checks']
    assert len(result['covering']) == 130
    assert len(result['holonomy']) == 46
    c = result['rotation_controls']
    np.testing.assert_allclose([x['spin_plus'] for x in c],[0,2,2*np.sqrt(2),2,0],atol=1e-13)
    np.testing.assert_allclose([x['vector'] for x in c],[0,2*np.sqrt(2),0,2*np.sqrt(2),0],atol=1e-13)
    assert result['max_residuals']['cover_sign'] == 0
    assert result['max_residuals']['interference_analytic'] < 1e-14
    for key in ('spin_distances','vector_distances'):
        d = np.array(result[key])
        np.testing.assert_array_equal(d,d.T)
        np.testing.assert_array_equal(np.diag(d),np.zeros(4))
        assert d[0,1] > .1 and d[2,3] < 1e-13


@pytest.mark.parametrize('key',['metric','determinant','cover_sign','boost_match',
    'bilinear_sign','interference_analytic','holonomy_match','path_refinement'])
def test_residual_failures_cannot_pass(experiment,result,key):
    bad = deepcopy(result)
    bad['max_residuals'][key] = .01
    assert not experiment.evaluate_checks(bad)[key]


def test_vector_only_and_manual_sign_reset_fail(experiment,result):
    bad = deepcopy(result)
    bad['rotation_controls'][2]['spin_plus'] = 0
    bad['rotation_controls'][2]['spin_minus'] = 2*np.sqrt(2)
    checks = experiment.evaluate_checks(bad)
    assert not checks['spin_not_returned_2pi'] and not checks['spin_0_2pi_4pi']
    bad = deepcopy(result)
    bad['interference'][400]['plus'] = 1
    assert not experiment.evaluate_checks(bad)['interference_controls']


def test_output_integrity_and_provenance(experiment,result,tmp_path):
    assert json.loads(json.dumps(result,allow_nan=False)) == result
    output = tmp_path/'run'
    assert experiment.main(['--output-dir',str(output)]) == 0
    saved = json.loads((output/'summary.json').read_text(encoding='utf-8'))
    assert saved['outputs']['complete'] and saved['passed']
    assert saved['conventions']['spin_representation']
    assert not saved['conventions']['physical_spin_derived']
    assert len(saved['outputs']['figures']) == 12
    assert len(saved['outputs']['tables']) == 15
    for name in saved['outputs']['figures']+saved['outputs']['tables']+['report.md']:
        assert (output/name).stat().st_size > 0
    for path in ['src/projection_lab/spin.py','src/projection_lab/lorentz.py',
                 'experiments/06_clifford_holonomy/experiment.py','experiments/07_spinor_emergence/experiment.py']:
        assert saved['provenance']['source_sha256'][path] == hashlib.sha256((experiment.ROOT/path).read_bytes()).hexdigest()
    report = (output/'report.md').read_text(encoding='utf-8')
    assert 'PROJECT-SPECIFIC INTERPRETATION' in report and 'I. A further physical principle' in report


def test_previous_artifacts_not_overwritten(experiment,tmp_path):
    prior = tmp_path/'prior.txt'
    prior.write_text('preserve')
    with pytest.raises(SystemExit) as exc:
        experiment.main(['--output-dir',str(tmp_path)])
    assert exc.value.code == 2 and prior.read_text() == 'preserve'
