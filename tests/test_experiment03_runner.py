"""Independent integration checks for the angular-information experiment."""

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def experiment():
    path = Path(__file__).resolve().parents[1] / "experiments/03_angular_modes/experiment.py"
    spec = importlib.util.spec_from_file_location("experiment03_under_test", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def result(experiment):
    return experiment.run_experiment([100, 500, 2000, 10000])


def test_densities_are_unmodified_polynomials_and_globally_positive(experiment):
    directions = np.vstack([np.eye(3), -np.eye(3), np.array([[1, 2, 3], [-2, 1, -3]])/np.sqrt(14)])
    x, y, z = directions.T
    qz, qxy = (3*z*z-1)/2, x*x-y*y
    expected = {"A": np.ones(len(x)), "B": 1+.8*qz, "C": 1+.4*qxy, "D": 1+.8*qz+.4*qxy,
                "E": 1+.5*x, "F": 1+.5*x+.8*qz, "G": 1+.5*x+.4*qxy}
    actual = experiment.construct_states(directions)
    for label in expected:
        # The independent expression orders several float64 operations
        # differently; allow their roundoff, not a density correction.
        np.testing.assert_allclose(actual[label], expected[label], rtol=0, atol=8*np.finfo(float).eps)
        assert np.min(actual[label]) >= experiment.DEFINITIONS[label]["minimum"]-1e-14
    # The continuum minimum of G is attained away from coordinate axes.
    g_direction = np.array([[-5/16, np.sqrt(1-25/256), 0]])
    assert experiment.construct_states(g_direction)["G"][0] == pytest.approx(167/320, abs=1e-14)


def test_default_experiment_has_all_states_pairs_and_passes(result):
    assert result["passed"], result["checks"]
    assert all(result["checks"].values())
    assert len(result["states"]) == 28
    assert len(result["pairs"]) == 36
    for n in (100, 500, 2000, 10000):
        assert {s["label"] for s in result["states"] if s["sample_count"] == n} == set("ABCDEFG")
        assert {p["pair"] for p in result["pairs"] if p["sample_count"] == n} == {"AB", "AC", "AD", "BC", "BD", "CD", "EF", "EG", "FG"}


def test_finest_moments_and_modes_match_independent_analytic_targets(result):
    area = 4*np.pi
    for state in (s for s in result["states"] if s["sample_count"] == 10000):
        moving = state["label"] in "EFG"
        assert abs(state["A"]-area)/area < 1e-5
        expected_b = np.array([2*np.pi/3 if moving else 0, 0, 0])
        assert np.linalg.norm(np.array(state["B"])-expected_b)/area < 1e-5
        expected_m = (2*np.pi/3)*np.sqrt(35) if moving else area
        assert abs(state["M"]-expected_m)/area < 1e-5
        powers = state["power"]
        assert abs(powers["0"]-area)/area < 1e-5
        assert abs(powers["1"]-(np.pi/3 if moving else 0))/area < 1e-5
        p2 = {"A": 0, "B": 64*np.pi/125, "C": 64*np.pi/375, "D": 256*np.pi/375,
              "E": 0, "F": 64*np.pi/125, "G": 64*np.pi/375}[state["label"]]
        assert abs(powers["2"]-p2)/area < 1e-5
        assert len(state["coefficients"]) == 49
        for ell in range(3, 7):
            assert 0 <= powers[str(ell)]/area < 1e-5


def test_all_pair_distances_stay_finite_and_sampled_max_is_honest(result):
    u = .8*np.sqrt(4*np.pi/5)
    v = .4*np.sqrt(16*np.pi/15)
    w = np.hypot(u, v)
    distances = {"AB": u, "AC": v, "AD": w, "BC": w, "BD": v, "CD": u, "EF": u, "EG": v, "FG": w}
    maxima = {"AB": .8, "AC": .4, "AD": .8, "BC": .8, "BD": .4, "CD": .8, "EF": .8, "EG": .4, "FG": .8}
    for pair in (p for p in result["pairs"] if p["sample_count"] == 10000):
        assert pair["l2_distance"] == pytest.approx(distances[pair["pair"]], rel=1e-5)
        assert 0.3 < pair["sampled_max_difference"] <= maxima[pair["pair"]]+1e-12
        assert pair["normalized_four_momentum_difference"] < 1e-5
        assert pair["l2_distance"] > .7
        assert 0 < pair["normalized_inner_product"] <= 1+1e-14
        assert pair["exact_zero_four_momentum_difference"] or pair["separation_ratio"] > 1000
    # A sphere maximum and a finite sampled maximum are distinct quantities.
    pair_ab = next(p for p in result["pairs"] if p["pair"] == "AB" and p["sample_count"] == 10000)
    assert pair_ab["sampled_max_difference"] < pair_ab["analytic_max_difference"]


def test_convergence_is_measured_without_erasing_finite_residuals(result):
    coarse, fine = result["convergence"][0], result["convergence"][-1]
    assert 0 < fine["max_normalized_four_momentum_difference"] < coarse["max_normalized_four_momentum_difference"]/10
    assert fine["max_l2_relative_error"] < coarse["max_l2_relative_error"]/10
    assert fine["minimum_normalized_l2_distance"] == pytest.approx(coarse["minimum_normalized_l2_distance"], rel=1e-3)
    for state in result["states"]:
        assert state["B_magnitude"] > 0  # finite, unsymmetrized grid residual is retained
    assert any(s["power"]["5"] > 0 for s in result["states"])


def test_poor_resolution_reports_failure_instead_of_matching_by_construction(experiment):
    coarse = experiment.run_experiment([2, 3])
    assert not coarse["passed"]
    assert not coarse["checks"]["finest_moments_match_analytic"]
    assert not coarse["checks"]["coefficients_match_analytic"]


@pytest.mark.parametrize("samples,lmax", [([1, 100], 6), ([100], 6), ([True, 100], 6), ([2.5, 100], 6),
                                         ([100, 500], 1), ([100, 500], 13), ([100, 500], True)])
def test_invalid_run_configuration_is_rejected(experiment, samples, lmax):
    with pytest.raises(ValueError):
        experiment.run_experiment(samples, lmax)


@pytest.mark.parametrize("arguments", [["--samples", "100"], ["--samples", "1", "100"],
                                      ["--l-max", "1"], ["--l-max", "13"]])
def test_cli_validation_happens_before_outputs(experiment, tmp_path, arguments):
    output = tmp_path/"invalid"
    with pytest.raises(SystemExit) as error:
        experiment.main([*arguments, "--output-dir", str(output)])
    assert error.value.code == 2
    assert not output.exists()


def test_existing_run_is_never_overwritten(experiment, tmp_path):
    previous = tmp_path/"summary.json"
    previous.write_text("original evidence", encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        experiment.main(["--output-dir", str(tmp_path)])
    assert error.value.code == 2
    assert previous.read_text(encoding="utf-8") == "original evidence"


def test_strict_json_and_csv_export_all_measurements(experiment, result, tmp_path):
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    files = experiment.write_tables(result, tmp_path)
    expected_counts = {"states.csv": 28, "pairs.csv": 36, "angular_power.csv": 196, "coefficients.csv": 1372}
    for filename in files:
        with (tmp_path/filename).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == expected_counts[filename]
    for state in (s for s in result["states"] if s["group"] == "rest"):
        assert state["errors"]["B"]["relative_error"] is None
        assert state["errors"]["B"]["absolute_error"] > 0
