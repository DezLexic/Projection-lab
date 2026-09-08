"""Check the calibration's recorded evidence, failure labels, and output safety."""

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture(scope="module")
def experiment():
    path = Path(__file__).resolve().parents[1] / "experiments/01_null_sphere_mass/experiment.py"
    spec = importlib.util.spec_from_file_location("experiment01_under_test", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def calibration(experiment):
    return experiment.run_calibration(
        [100, 500, 2000, 10000], np.array([-0.95, 0.0, 0.95]), np.array([1.0, 0.5, 0.0])
    )


def measurement_rows(result):
    cases = result["cases"]
    return cases["isotropic"] + [cases["aligned"]] + cases["opposing"] + cases["dipole"]


def test_default_resolution_calibration_records_all_four_cases_and_passes(calibration):
    assert calibration["passed"]
    assert calibration["outcome"] == "reproduces established physics"
    assert all(calibration["checks"].values())
    cases = calibration["cases"]
    assert [row["sample_count"] for row in cases["isotropic"]] == [100, 500, 2000, 10000]
    assert len(cases["dipole"]) == 12
    assert len(cases["opposing"]) == 3
    assert cases["aligned"]["sample_count"] == 1
    assert cases["aligned"]["representation"] == "integrated_point_weights"
    assert [row["parameters"]["p_minus"] for row in cases["opposing"]] == [1.0, 0.5, 0.0]
    assert cases["opposing"][0]["M"] == pytest.approx(2.0)
    assert cases["opposing"][-1]["M"] == pytest.approx(0.0)
    assert len(calibration["pairwise_checks"]) > 0
    assert all(check["passed"] for check in calibration["pairwise_checks"])

    for row in measurement_rows(calibration):
        assert len(row["B"]) == 3
        assert row["valid_invariant"]
        assert row["A"] > 0.0
        assert row["B_magnitude"] == pytest.approx(np.linalg.norm(row["B"]))
        assert row["M"] ** 2 == pytest.approx(max(0.0, row["M2"]), abs=1e-12)
        assert set(row["errors"]) == {"A", "B", "B_magnitude", "M2", "M"}
        for name, error in row["errors"].items():
            assert error["absolute_error"] >= 0.0
            assert error["normalized_error"] >= 0.0
            expected = row["analytic"]["B_magnitude" if name == "B" else name]
            if expected == 0.0:
                assert error["relative_error"] is None
            else:
                assert error["relative_error"] == pytest.approx(error["absolute_error"] / abs(expected))


def test_coarse_sampling_reports_unresolved_instead_of_forcing_agreement(experiment):
    result = experiment.run_calibration(
        [2, 3], np.array([-0.95, 0.0, 0.95]), np.array([1.0, 0.5, 0.0])
    )
    assert not result["passed"]
    assert result["outcome"] == "unresolved calibration discrepancy"
    assert not result["checks"]["finest_sphere_matches_analytic"]
    assert not result["checks"]["isotropic_convergence"]
    assert not result["convergence"]["passed"]
    assert result["checks"]["aligned_matches_analytic"]
    assert result["checks"]["opposing_sweep_matches_analytic"]
    assert result["checks"]["pairwise_matches_direct"]


def test_measure_preserves_materially_negative_invariant_as_invalid(experiment):
    row = experiment.measure(
        "invalid_state", 1.0, np.array([2.0, 0.0, 0.0]),
        experiment.analytic_state(1.0, [0.0, 0.0, 0.0], 1.0),
        parameters={}, sample_count=1, representation="integrated_point_weights",
    )
    assert row["M2"] == -3.0
    assert row["M"] is None
    assert not row["valid_invariant"]
    assert not row["within_target"]
    assert not row["mass_square_root_clamped"]
    assert row["errors"]["M"]["absolute_error"] is None
    assert not row["errors"]["M"]["passed"]
    # Invalid evidence must remain exportable without a NaN-valued square root.
    json.dumps(row, allow_nan=False)


def test_measure_records_tiny_negative_roundoff_before_clamping_square_root(experiment):
    row = experiment.measure(
        "roundoff_state", 1.0, np.array([np.nextafter(1.0, 2.0), 0.0, 0.0]),
        experiment.analytic_state(1.0, [1.0, 0.0, 0.0], 0.0),
        parameters={}, sample_count=1, representation="integrated_point_weights",
    )
    assert -row["mass_squared_roundoff_tolerance"] <= row["M2"] < 0.0
    assert row["M"] == 0.0
    assert row["valid_invariant"]
    assert row["mass_square_root_clamped"]
    assert row["within_target"]
    assert row["errors"]["M2"]["absolute_error"] > 0.0
    assert row["errors"]["M2"]["relative_error"] is None


@pytest.mark.parametrize(
    "arguments",
    [
        ["--samples", "1", "100"],
        ["--samples", "100"],
        ["--samples", "100", "100"],
        ["--samples", "100", "nan"],
        ["--anisotropy-points", "2"],
        ["--anisotropy-points", "4"],
        ["--anisotropy-max", "0"],
        ["--anisotropy-max", "1"],
        ["--anisotropy-max", "-1"],
        ["--anisotropy-max", "nan"],
        ["--anisotropy-max", "inf"],
        ["--beam-points", "1"],
    ],
)
def test_cli_rejects_invalid_parameters_before_creating_artifacts(experiment, tmp_path, arguments):
    output = tmp_path / "invalid-run"
    with pytest.raises(SystemExit) as raised:
        experiment.main([*arguments, "--output-dir", str(output)])
    assert raised.value.code == 2
    assert not output.exists()


@pytest.mark.parametrize("artifact", ["summary.json", "measurements.csv", "figures/existing.png"])
def test_cli_preserves_preexisting_run_artifacts(experiment, tmp_path, artifact):
    output = tmp_path / "previous-run"
    protected = output / artifact
    protected.parent.mkdir(parents=True)
    original = b"Existing result must survive a rerun.\n"
    protected.write_bytes(original)
    with pytest.raises(SystemExit) as raised:
        experiment.main(["--output-dir", str(output)])
    assert raised.value.code == 2
    assert protected.read_bytes() == original
    assert [path for path in output.rglob("*") if path.is_file()] == [protected]


def test_csv_exports_requested_quantities_and_blank_undefined_relative_errors(experiment, calibration, tmp_path):
    output = tmp_path / "measurements.csv"
    experiment.write_measurements(calibration, output)
    with output.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        required = {"case", "sample_count", "a", "p_plus", "p_minus", "A", "Bx", "By", "Bz", "B_magnitude", "M2", "M"}
        assert required <= set(reader.fieldnames)
        records = list(reader)
    source_rows = measurement_rows(calibration)
    assert len(records) == len(source_rows) == 20
    for record, source in zip(records, source_rows):
        assert record["case"] == source["case"]
        for quantity in ("A", "B_magnitude", "M2", "M"):
            assert float(record[quantity]) == pytest.approx(source[quantity])
        np.testing.assert_allclose([float(record[key]) for key in ("Bx", "By", "Bz")], source["B"])
        for quantity in ("A", "B", "B_magnitude", "M2", "M"):
            error = source["errors"][quantity]
            assert float(record[f"{quantity}_absolute_error"]) == pytest.approx(error["absolute_error"])
            relative = record[f"{quantity}_relative_error"]
            if error["relative_error"] is None:
                assert relative == ""
            else:
                assert float(relative) == pytest.approx(error["relative_error"])


def test_calibration_is_strict_json_with_null_errors_for_zero_references(calibration):
    def reject_nonfinite(token):
        pytest.fail(f"Nonfinite JSON literal: {token}")

    encoded = json.dumps(calibration, allow_nan=False)
    decoded = json.loads(encoded, parse_constant=reject_nonfinite)
    assert decoded == calibration
    assert decoded["cases"]["aligned"]["errors"]["M"]["relative_error"] is None
    assert decoded["cases"]["aligned"]["errors"]["M2"]["relative_error"] is None
    assert all(row["errors"]["B"]["relative_error"] is None for row in decoded["cases"]["isotropic"])
