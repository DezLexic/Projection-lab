"""Experiment 06 acceptance, negative controls and retained artifact integrity."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/06_clifford_holonomy/experiment.py'
    spec = importlib.util.spec_from_file_location('experiment06_test',path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment()


def test_acceptance_and_asymptotics(result):
    assert result['passed'],result['checks']
    assert result['outcome'] == 'known Lorentz/Clifford structure reproduced'
    assert len(result['order_sweep']) == 961
    assert len(result['directions']) == 67
    assert result['small_loops'][-1]['holonomy_norm']/.01**2 == pytest.approx(np.sqrt(2),rel=1e-4)
    assert result['rotation_controls'][1]['identity_distance'] == pytest.approx(2*np.sqrt(2),abs=1e-12)
    assert all(x['loop_axis_error'] is None for x in result['directions'][:2])


def test_identical_multiset_and_inverse_histories(result):
    histories = result['histories']
    np.testing.assert_allclose(np.array(histories[0]['matrix'])@np.array(histories[1]['matrix']),np.eye(4),atol=2e-15)
    d = np.array(result['history_distances'])
    np.testing.assert_array_equal(d,d.T)
    np.testing.assert_array_equal(np.diag(d),np.zeros(4))
    assert d[0,1] > .2 and d[2,3] < 1e-12


@pytest.mark.parametrize('corruption,check',[
    ('scalar','scalar_commutes_and_loop_identity'),
    ('spinor','vector_2pi_and_4pi_return'),
    ('signal','histories_distinguished'),
    ('metric','metric_preservation'),
    ('direction','arbitrary_cross_product')])
def test_failures_are_not_reported_as_pass(experiment,result,corruption,check):
    bad = deepcopy(result)
    if corruption == 'scalar':
        bad['scalar'][0]['loop_residual'] = .1
    elif corruption == 'spinor':
        bad['rotation_controls'][2]['identity_distance'] = 4.
    elif corruption == 'signal':
        bad['history_distances'][0][1] = 0.
    elif corruption == 'metric':
        bad['max_metric_residual'] = .01
    else:
        bad['directions'][3]['commutator_residual'] = .1
    assert not experiment.evaluate_checks(bad)[check]


def test_strict_json_artifacts_and_provenance(experiment,result,tmp_path):
    assert json.loads(json.dumps(result,allow_nan=False)) == result
    output = tmp_path/'run'
    assert experiment.main(['--output-dir',str(output)]) == 0
    saved = json.loads((output/'summary.json').read_text(encoding='utf-8'))
    assert saved['passed'] and saved['outputs']['complete']
    assert len(saved['outputs']['figures']) == 12
    assert len(saved['outputs']['tables']) == 13
    for name in saved['outputs']['tables']+saved['outputs']['figures']+['report.md']:
        assert (output/name).stat().st_size > 0
    assert 'src/projection_lab/lorentz.py' in saved['provenance']['source_sha256']
    assert saved['conventions']['spin_representation'] is False
    report = (output/'report.md').read_text(encoding='utf-8')
    assert 'PROJECT INTERPRETATION / TOY MAPPING' in report and 'G. ' in report


def test_previous_artifacts_preserved(experiment,tmp_path):
    prior = tmp_path/'prior.txt'
    prior.write_text('preserve')
    with pytest.raises(SystemExit) as exc:
        experiment.main(['--output-dir',str(tmp_path)])
    assert exc.value.code == 2 and prior.read_text() == 'preserve'
