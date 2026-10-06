"""Experiment 04 convergence, expected degeneracies, and output integrity."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from projection_lab.angular_states import construct_states


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/04_hidden_structure_dynamics/experiment.py'
    spec = importlib.util.spec_from_file_location('experiment04_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    return experiment.run_experiment([500, 2000, 10000], angle_count=5)


def test_shared_constructor_and_full_precondition(experiment, result):
    assert experiment.construct_states is construct_states
    assert experiment.baseline.construct_states is construct_states
    assert result['precondition']['passed']
    assert result['passed'], result['checks']
    assert len(result['states']) == 21
    assert len(result['pairs']) == 27
    assert len(result['responses']) == 63
    assert len(result['sweep']) == 70


def test_predicted_degeneracies_and_nonzero_dipole_control(result):
    rows = {(r['label'], r['probe']): r for r in result['responses'] if r['sample_count'] == 10000}
    for left, right in [('A', 'C'), ('B', 'D'), ('E', 'G')]:
        assert abs(rows[left, 'z']['R_quad']-rows[right, 'z']['R_quad']) < 2e-5
        assert abs(rows[left, 'x']['R_quad']-rows[right, 'x']['R_quad']) > .7
    # Low response detects an actual dipole difference across groups when the probe has a dipole.
    assert rows['E', 'z_dipole_x']['R_low']-rows['A', 'z_dipole_x']['R_low'] == pytest.approx((4*np.pi)**2/240, abs=2e-4)
    for row in result['sweep']:
        assert row['R_quad'] == pytest.approx(row['analytic_quad'], abs=2e-4)


def test_poor_resolution_cannot_pass(experiment):
    result = experiment.run_experiment([2, 3], angle_count=5)
    assert not result['passed']
    assert not result['checks']['experiment03_precondition']


def test_tables_and_strict_json(experiment, result, tmp_path):
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    files = experiment.write_tables(result, tmp_path)
    assert len(files) == 10
    assert all((tmp_path/name).stat().st_size > 0 for name in files)


def test_no_overwrite_and_invalid_cli(experiment, tmp_path):
    evidence = tmp_path/'previous.txt'
    evidence.write_text('preserve')
    with pytest.raises(SystemExit) as e:
        experiment.main(['--output-dir', str(tmp_path)])
    assert e.value.code == 2
    assert evidence.read_text() == 'preserve'
    for args in [['--samples', '500'], ['--angle-count', '4']]:
        with pytest.raises(SystemExit) as e:
            experiment.main([*args, '--output-dir', str(tmp_path/'invalid')])
        assert e.value.code == 2
        assert not (tmp_path/'invalid').exists()
