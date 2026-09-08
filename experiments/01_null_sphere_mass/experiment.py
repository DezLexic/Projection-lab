"""Experiment 01: calibrate directional null momenta against SR with c=1.

Four cases: isotropic sphere, aligned point beam, opposing beams, and rho=1+a*n_x.
Saves measured quantities, analytic errors, provenance, and five scientific plots.
Default runs use timestamped directories; later experiments remain out of scope.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from projection_lab.analysis import compare_values, directional_moments, pairwise_invariant, sum_null_momenta
from projection_lab.distributions import dipole_biased, isotropic, opposing_directions
from projection_lab.relativity import four_vector, minkowski_norm_squared
from projection_lab.sphere import integration_weights, uniform_directions

ROOT = Path(__file__).resolve().parents[2]
AREA = 4.0 * math.pi
AXIS = np.array([1.0, 0.0, 0.0])
# Targets declared before calibration, not fitted to the measured residuals.
SPHERE_TOLERANCE = 1e-5  # error / analytic A, or A^2 for M^2; finest grid only
EXACT_ATOL = 1e-12
EXACT_RTOL = 1e-12
MINIMUM_IMPROVEMENT = 10.0


def analytic_state(a: float, b: list[float], m2: float) -> dict:
    """Record the independent, explicit analytic formulas for each case."""
    return {"A": a, "B": b, "B_magnitude": math.hypot(*b), "M2": m2, "M": math.sqrt(m2)}


def measure(case: str, a: float, b: np.ndarray, reference: dict, *,
            parameters: dict, sample_count: int, representation: str) -> dict:
    """Preserve signed M^2 and compare every quantity with its analytic target."""
    b_norm = float(np.linalg.norm(b))
    m2 = minkowski_norm_squared(four_vector(a, b))
    roundoff = float(64 * np.finfo(float).eps * max(a * a, b_norm * b_norm))
    valid = m2 >= -roundoff
    row = {
        "case": case, "parameters": parameters, "sample_count": sample_count,
        "representation": representation, "A": a, "B": b.tolist(),
        "B_magnitude": b_norm, "M2": m2, "M": math.sqrt(max(0.0, m2)) if valid else None,
        "analytic": reference, "valid_invariant": valid,
        "mass_squared_roundoff_tolerance": roundoff,
        "mass_square_root_clamped": bool(valid and m2 < 0),
    }
    sphere = representation == "density_per_solid_angle"
    errors = {}
    for key in ("A", "B_magnitude", "M2", "M"):
        scale = reference["A"] ** (2 if key == "M2" else 1)
        if row[key] is None:
            errors[key] = {"absolute_error": None, "relative_error": None,
                           "normalized_error": None, "passed": False}
            continue
        errors[key] = compare_values(
            row[key], reference[key],
            atol=SPHERE_TOLERANCE * scale if sphere else EXACT_ATOL,
            rtol=0.0 if sphere else EXACT_RTOL,
        )
        errors[key]["normalized_error"] = errors[key]["absolute_error"] / scale
    vector_error = float(np.linalg.norm(b - np.asarray(reference["B"])))
    vector_atol = SPHERE_TOLERANCE * reference["A"] if sphere else EXACT_ATOL
    errors["B"] = {
        "absolute_error": vector_error,
        "relative_error": vector_error / reference["B_magnitude"] if reference["B_magnitude"] else None,
        "normalized_error": vector_error / reference["A"],
        "component_absolute_errors": np.abs(b - np.asarray(reference["B"])).tolist(),
        "passed": bool(vector_error <= vector_atol + (0.0 if sphere else EXACT_RTOL) * reference["B_magnitude"]),
    }
    row["errors"] = errors
    row["within_target"] = bool(valid and all(item["passed"] for item in errors.values()))
    return row


def check_pairwise(label: str, directions: np.ndarray, contributions: np.ndarray) -> dict:
    """Independently accumulate the pairwise formula on a bounded comparison grid."""
    a, b = sum_null_momenta(directions, contributions)
    direct = minkowski_norm_squared(four_vector(a, b))
    pairwise = pairwise_invariant(directions, contributions)
    return {"case": label, "sample_count": len(directions), "direct_M2": direct, "pairwise_M2": pairwise,
            **compare_values(pairwise, direct, atol=EXACT_ATOL, rtol=EXACT_RTOL)}


def run_calibration(sample_counts: list[int], anisotropy: np.ndarray, beam_weights: np.ndarray) -> dict:
    """Compute the four cases without plotting or writing to the filesystem."""
    isotropic_rows, dipole_rows = [], []
    for count in sample_counts:
        directions, weights = uniform_directions(count), integration_weights(count)
        a, b = directional_moments(directions, isotropic(directions, AREA), weights)
        isotropic_rows.append(measure(
            "isotropic", a, b, analytic_state(AREA, [0.0, 0.0, 0.0], AREA**2),
            parameters={"rho": 1.0}, sample_count=count, representation="density_per_solid_angle",
        ))
        for bias in anisotropy:
            bias = float(bias)
            a, b = directional_moments(directions, dipole_biased(directions, AREA, AXIS, bias), weights)
            dipole_rows.append(measure(
                "dipole", a, b, analytic_state(AREA, [AREA * bias / 3.0, 0.0, 0.0], AREA**2 * (1 - bias**2 / 9.0)),
                parameters={"a": bias}, sample_count=count, representation="density_per_solid_angle",
            ))
    # Exact delta-direction limit. These are integrated weights, with no dOmega factor.
    aligned_directions = AXIS.reshape(1, 3)
    a, b = sum_null_momenta(aligned_directions, np.array([AREA]))
    aligned = measure(
        "aligned", a, b, analytic_state(AREA, [AREA, 0.0, 0.0], 0.0),
        parameters={"direction": AXIS.tolist(), "integrated_weight": AREA},
        sample_count=1, representation="integrated_point_weights",
    )
    opposing_rows = []
    for p_minus in beam_weights:
        p_minus = float(p_minus)
        directions, momenta = opposing_directions(AXIS, 1.0, p_minus)
        a, b = sum_null_momenta(directions, momenta)
        opposing_rows.append(measure(
            "opposing", a, b, analytic_state(1 + p_minus, [1 - p_minus, 0.0, 0.0], 4 * p_minus),
            parameters={"p_plus": 1.0, "p_minus": p_minus},
            sample_count=2, representation="integrated_point_weights",
        ))
    # O(N^2) validation is separately bounded. Main resolution sweeps use O(N) sums.
    pairwise_count = min(sample_counts[0], 256)
    directions, weights = uniform_directions(pairwise_count), integration_weights(pairwise_count)
    pairwise_checks = [check_pairwise("aligned", aligned_directions, np.array([AREA]))]
    for bias in (0.0, float(anisotropy[-1])):
        pairwise_checks.append(check_pairwise(
            f"sphere_a={bias:g}", directions, dipole_biased(directions, AREA, AXIS, bias) * weights))
    for p_minus in (1.0, 0.5, 0.0):
        directions, momenta = opposing_directions(AXIS, 1.0, p_minus)
        pairwise_checks.append(check_pairwise(f"opposing_p_minus={p_minus:g}", directions, momenta))
    residuals = [row["B_magnitude"] / AREA for row in isotropic_rows]
    convergence_passed = bool(residuals[-1] <= SPHERE_TOLERANCE and
                              residuals[-1] <= residuals[0] / MINIMUM_IMPROVEMENT)
    finest_rows = [isotropic_rows[-1]] + [r for r in dipole_rows if r["sample_count"] == sample_counts[-1]]
    checks = {
        "finest_sphere_matches_analytic": all(r["within_target"] for r in finest_rows),
        "aligned_matches_analytic": aligned["within_target"],
        "opposing_sweep_matches_analytic": all(r["within_target"] for r in opposing_rows),
        "pairwise_matches_direct": all(r["passed"] for r in pairwise_checks),
        "isotropic_convergence": convergence_passed,
    }
    return {
        "cases": {"isotropic": isotropic_rows, "aligned": aligned, "opposing": opposing_rows, "dipole": dipole_rows},
        "pairwise_checks": pairwise_checks,
        "convergence": {
            "sample_counts": sample_counts, "isotropic_B_over_analytic_A": residuals,
            "coarse_to_fine_improvement": residuals[0] / residuals[-1] if residuals[-1] else None,
            "passed": convergence_passed,
            "note": "Identical continuum states on non-nested grids; strict stepwise monotonicity is not required.",
        },
        "checks": checks, "passed": all(checks.values()),
        "outcome": "reproduces established physics" if all(checks.values()) else "unresolved calibration discrepancy",
    }


def source_provenance() -> dict:
    """Identify the exact source even when this checkout contains uncommitted edits."""
    def git(*arguments: str) -> str | None:
        try:
            return subprocess.check_output(
                ["git", "-c", f"core.excludesFile={ROOT / '.gitignore'}", *arguments],
                cwd=ROOT, stderr=subprocess.DEVNULL, text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    sources = [*sorted(Path(__file__).parent.glob("*.py")), ROOT / "pyproject.toml",
               *sorted((ROOT / "src/projection_lab").glob("*.py"))]
    status = git("status", "--porcelain", "--untracked-files=normal")
    return {
        "git_revision": git("rev-parse", "HEAD"), "git_dirty": bool(status) if status is not None else None,
        "git_status_at_run_start": status,
        "source_sha256": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
        "python": platform.python_version(), "platform": platform.platform(),
        "dependencies": {name: version(name) for name in ("numpy", "scipy", "matplotlib", "sympy")},
        "command": [sys.executable, *sys.argv], "working_directory": str(Path.cwd()),
    }


def write_measurements(result: dict, path: Path) -> None:
    """Flat CSV companion; blank relative errors denote exact-zero references."""
    cases = result["cases"]
    rows = cases["isotropic"] + [cases["aligned"]] + cases["opposing"] + cases["dipole"]
    fields = ["case", "sample_count", "a", "p_plus", "p_minus", "A", "Bx", "By", "Bz", "B_magnitude", "M2", "M"]
    fields += [f"{name}_{suffix}" for name in ("A", "B", "B_magnitude", "M2", "M")
               for suffix in ("absolute_error", "relative_error")]
    fields += ["within_target"]
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            record = {key: row[key] for key in ("case", "sample_count", "A", "B_magnitude", "M2", "M", "within_target")}
            record.update({key: row["parameters"].get(key) for key in ("a", "p_plus", "p_minus")})
            record.update(dict(zip(("Bx", "By", "Bz"), row["B"])))
            for name in ("A", "B", "B_magnitude", "M2", "M"):
                for suffix in ("absolute_error", "relative_error"):
                    record[f"{name}_{suffix}"] = row["errors"][name][suffix]
            writer.writerow(record)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, nargs="+", default=[100, 500, 2000, 10000])
    parser.add_argument("--anisotropy-max", type=float, default=.95)
    parser.add_argument("--anisotropy-points", type=int, default=41, help="Odd number, including a=0")
    parser.add_argument("--beam-points", type=int, default=51)
    parser.add_argument("--output-dir", type=Path, help="Otherwise results/01_null_sphere_mass/runs/<UTC run ID>")
    args = parser.parse_args(argv)
    counts = sorted(set(args.samples))
    if len(counts) < 2 or counts[0] < 2:
        parser.error("--samples needs at least two distinct counts, each >= 2")
    if not 0 < args.anisotropy_max < 1:
        parser.error("--anisotropy-max must be strictly between 0 and 1")
    if args.anisotropy_points < 3 or args.anisotropy_points % 2 == 0:
        parser.error("--anisotropy-points must be odd and >= 3")
    if args.beam_points < 2:
        parser.error("--beam-points must be >= 2")
    now = datetime.now(timezone.utc)
    run_id = now.strftime("%Y%m%dT%H%M%S_%fZ")
    output = (args.output_dir or ROOT / "results/01_null_sphere_mass/runs" / run_id).resolve()
    if (output / "summary.json").exists() or (output / "measurements.csv").exists() or any((output / "figures").glob("*.png")):
        parser.error(f"output already contains run artifacts; choose a new --output-dir: {output}")
    anisotropy = np.linspace(-args.anisotropy_max, args.anisotropy_max, args.anisotropy_points)
    anisotropy[len(anisotropy) // 2] = 0.0
    beams = np.linspace(1, 0, args.beam_points)
    provenance = source_provenance()
    result = run_calibration(counts, anisotropy, beams)
    result.update({
        "schema_version": 1, "experiment": "01_null_sphere_mass", "run_id": run_id,
        "created_utc": now.isoformat(), "provenance": provenance,
        "conventions": {"c": 1, "metric": "+---", "four_momentum": "Q=(A,B)=(E,p)",
                        "sphere_density": "rho=1+a*n_x; integrated contribution=rho_i*w_i",
                        "point_beams": "already integrated momentum magnitudes",
                        "units": "arbitrary consistent momentum/energy/mass units, c=1"},
        "sampling": {"method": "midpoint-z Fibonacci sphere, unsymmetrized", "weights": "4*pi/N",
                     "random_seed": None, "deterministic": True, "sample_counts": counts},
        "parameters": {"anisotropy_values": anisotropy.tolist(), "p_plus": 1.0, "p_minus_values": beams.tolist()},
        "tolerances": {"sphere_normalized_absolute": SPHERE_TOLERANCE, "exact_atol": EXACT_ATOL,
                       "exact_rtol": EXACT_RTOL, "minimum_isotropic_improvement": MINIMUM_IMPROVEMENT,
                       "mass_squared_roundoff": "64*float64_epsilon*max(A^2,|B|^2)"},
        "error_convention": "Relative error is null for an exact-zero analytic reference. B uses vector-norm error. Normalized errors use analytic A, or A^2 for M2.",
        "interpretation": "Calibration of established null four-momentum addition; no temporal mechanism is tested.",
        "benchmark_reference": "https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf",
        "outputs": {"summary": "summary.json", "measurements": "measurements.csv", "figures": []},
    })
    output.mkdir(parents=True, exist_ok=True)
    summary_path = output / "summary.json"
    # Persist measured evidence even if a later plotting operation fails.
    summary_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_measurements(result, output / "measurements.csv")
    from plotting import make_figures
    result["outputs"]["figures"] = make_figures(result, output)
    summary_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Calibration: {'PASS' if result['passed'] else 'UNRESOLVED'} ({result['outcome']})")
    for row in result["cases"]["isotropic"]:
        print(f"  Isotropic N={row['sample_count']:>6,}  A={row['A']:.10f}  |B|={row['B_magnitude']:.6g}  M={row['M']:.10f}")
    print(f"Aligned state: M={result['cases']['aligned']['M']:.6g}")
    print(f"Saved: {summary_path}")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
