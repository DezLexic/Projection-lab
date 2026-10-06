"""Experiment 05 convergence, analytic benchmarks and evidence integrity."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/05_phase_winding/experiment.py'
    spec = importlib.util.spec_from_file_location('experiment05_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment()


def test_all_checks_and_refinement(result):
    assert result['passed'], result['checks']
    assert len(result['states']) == 24
    assert len(result['loops']) == 168
    assert len(result['loop_refinement']) == 168
    coarse, fine = result['convergence'][0], result['convergence'][-1]
    assert fine['max_smooth_circulation'] < coarse['max_smooth_circulation']/10
    assert fine['smooth_signal'] == pytest.approx(1-(np.sin(4)/4)**2, abs=1e-8)
    assert fine['vortex_signal'] == pytest.approx(1, abs=2e-8)


def test_divergent_norm_is_not_reported_as_converged(result):
    vortex = [s for s in result['states'] if s['label'] == 'vortex_right']
    assert all(s['gradient_norm_squared_continuum'] is None for s in vortex)
    assert vortex[-1]['gradient_norm_squared_sampled'] > vortex[0]['gradient_norm_squared_sampled']+15
    assert vortex[-1]['nearest_core_angle'] < vortex[0]['nearest_core_angle']/4
    assert all(s['core_cap_sample_count_each'][0] >= 10 for s in vortex)
    assert all(abs(s['total_defect_charge']) < 1e-14 for s in vortex)


def test_poor_resolution_is_unresolved(experiment):
    assert not experiment.run_experiment([32, 64])['passed']


def test_strict_json_tables_and_full_artifact_run(experiment, result, tmp_path):
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    files = experiment.write_tables(result, tmp_path)
    assert len(files) == 8
    assert all((tmp_path/name).stat().st_size > 0 for name in files)
    # Exercise the actual writer/plotting/provenance path once, with real numerics.
    output = tmp_path/'run'
    assert experiment.main(['--output-dir', str(output)]) == 0
    saved = json.loads((output/'summary.json').read_text(encoding='utf-8'))
    assert saved['outputs']['complete'] and saved['passed']
    assert len(saved['outputs']['figures']) == 12
    for name in saved['outputs']['tables']+saved['outputs']['figures']+['report.md']:
        assert (output/name).stat().st_size > 0
    assert 'src/projection_lab/phase.py' in saved['provenance']['source_sha256']


def test_no_overwrite_or_invalid_samples(experiment, tmp_path):
    evidence = tmp_path/'previous.txt'
    evidence.write_text('preserve')
    with pytest.raises(SystemExit) as exc:
        experiment.main(['--output-dir', str(tmp_path)])
    assert exc.value.code == 2 and evidence.read_text() == 'preserve'
    for counts in ([500], [500, 500], [500, 32], [0, 500], [True, 500], [32.5, 500]):
        with pytest.raises(ValueError):
            experiment.run_experiment(counts)
    with pytest.raises(SystemExit) as exc:
        experiment.main(['--samples', '500', '--output-dir', str(tmp_path/'invalid')])
    assert exc.value.code == 2 and not (tmp_path/'invalid').exists()
