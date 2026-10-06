"""Experiment 08 acceptance must reject numerical and classification failures."""
from copy import deepcopy
import importlib.util
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope='module')
def experiment():
    path = Path(__file__).resolve().parents[1]/'experiments/08_stable_directional_modes/experiment.py'
    spec = importlib.util.spec_from_file_location('experiment08_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='module')
def result(experiment):
    # Full requested resolutions: exercise polar discretization, not only tiny grids.
    return experiment.run_experiment(progress=lambda *args, **kwargs: None)


def test_acceptance_and_scientific_classification(result):
    assert result['passed'], result['checks']
    assert result['classification']==['PASS-B','PASS-C']
    assert not result['mass_gap']['established']
    assert len(result['final_states'])==66
    assert len(result['parameters'])==297
    assert all(x['shape_family']=='isotropic' for x in result['final_states'])
    assert all(x['mass_cluster']==x['power_cluster']==x['state_cluster']==1 for x in result['final_states'])
    assert len(result['pairs'])==726


@pytest.mark.parametrize(('collection','field','value','check'), [
    ('final_states','converged',False,'all_runs_converged'),
    ('final_states','min_rho_seen',-.1,'positivity'),
    ('final_states','max_A_drift',.1,'diffusion_conserves_A'),
    ('final_states','rhs_L2',.1,'sustained_stationarity'),
    ('final_states','anisotropy_L2',.1,'isotropic_finals'),
    ('final_states','invariant_reuse_error',.1,'original_invariant_reused'),
    ('scaling','M',-1.,'continuous_diffusion_scaling'),
    ('parameters','M',0.,'cubic_amplitude_selection'),
])
def test_bad_evidence_cannot_pass(experiment,result,collection,field,value,check):
    bad = deepcopy({k:v for k,v in result.items() if k!='arrays'})
    bad[collection][0][field]=value
    assert not experiment.evaluate_checks(bad)[check]


def test_existing_output_is_never_overwritten(experiment,tmp_path):
    marker = tmp_path/'keep.txt'
    marker.write_text('keep')
    with pytest.raises(SystemExit) as error:
        experiment.main(['--output-dir',str(tmp_path)])
    assert error.value.code==2
    assert marker.read_text()=='keep'


def test_artifacts_match_measured_arrays_and_source(experiment,result,tmp_path,monkeypatch):
    # Reuse the computed experiment; test output assembly without repeating dynamics.
    monkeypatch.setattr(experiment, 'run_experiment', lambda: deepcopy(result))
    output = tmp_path/'run'
    assert experiment.main(['--output-dir',str(output)])==0
    saved = json.loads((output/'summary.json').read_text(encoding='utf-8'))
    assert saved['outputs']['complete'] and saved['passed']
    assert len(saved['outputs']['figures'])==16
    assert len(saved['outputs']['tables'])==11
    for name in saved['outputs']['figures']+saved['outputs']['tables']+['report.md','states.npz']:
        assert (output/name).stat().st_size>0
    for name, expected in saved['provenance']['source_sha256'].items():
        assert hashlib.sha256((experiment.ROOT/name).read_bytes()).hexdigest()==expected
    with np.load(output/'states.npz') as arrays:
        for rule in ('diffusion','cubic'):
            final = arrays[f'{rule}_9800']
            rows = [x for x in saved['final_states'] if x['rule']==rule and x['N']==9800]
            np.testing.assert_allclose(final.mean(axis=0)*4*np.pi, [x['A'] for x in rows], atol=1e-10)
    report = (output/'report.md').read_text(encoding='utf-8')
    assert 'PASS-B, PASS-C' in report and 'zero equilibrium is unstable' in report
