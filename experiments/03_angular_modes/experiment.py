"""Experiment 03: measure information lost by rho(n) -> total four-momentum.

Seven fixed, globally nonnegative polynomial densities are integrated without
clipping, renormalization, or overwriting their moments. c=1, metric (+---).
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
from itertools import combinations
import json
import math
from numbers import Integral
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from projection_lab.analysis import (
    angular_power, directional_moments, distribution_distance,
    spherical_harmonic_coefficients,
)
from projection_lab.distributions import dipole_biased
from projection_lab.relativity import four_vector, minkowski_norm_squared
from projection_lab.sphere import integration_weights, uniform_directions

ROOT = Path(__file__).resolve().parents[2]
AREA = 4.0 * math.pi
BASELINE_L2 = math.sqrt(AREA)
AXIS = np.array([1.0, 0.0, 0.0])
# Fixed before the first run; never inferred from the measured residuals.
TOLERANCES = {
    "normalized_moments": 1e-5, "normalized_four_momentum_difference": 1e-5,
    "normalized_coefficient_error": 5e-5, "normalized_power_error": 1e-5,
    "relative_l2_error": 1e-5, "minimum_normalized_l2": 0.1,
    "minimum_separation_ratio": 1000.0, "minimum_convergence_improvement": 10.0,
    "sampled_max_roundoff": 1e-12,
}
# Minimum values below hold over the entire unit sphere, not just sampled points.
DEFINITIONS = {
    "A": {"group": "rest", "dipole": 0.0, "alpha": 0.0, "beta": 0.0, "minimum": 1.0, "formula": "1"},
    "B": {"group": "rest", "dipole": 0.0, "alpha": 0.8, "beta": 0.0, "minimum": 0.6, "formula": "1 + 0.8*q_z"},
    "C": {"group": "rest", "dipole": 0.0, "alpha": 0.0, "beta": 0.4, "minimum": 0.6, "formula": "1 + 0.4*q_xy"},
    "D": {"group": "rest", "dipole": 0.0, "alpha": 0.8, "beta": 0.4, "minimum": 0.2, "formula": "1 + 0.8*q_z + 0.4*q_xy"},
    "E": {"group": "moving", "dipole": 0.5, "alpha": 0.0, "beta": 0.0, "minimum": 0.5, "formula": "1 + 0.5*n_x"},
    "F": {"group": "moving", "dipole": 0.5, "alpha": 0.8, "beta": 0.0, "minimum": 0.1, "formula": "1 + 0.5*n_x + 0.8*q_z"},
    "G": {"group": "moving", "dipole": 0.5, "alpha": 0.0, "beta": 0.4, "minimum": 167/320, "formula": "1 + 0.5*n_x + 0.4*q_xy"},
}


def construct_states(directions: np.ndarray) -> dict[str, np.ndarray]:
    """Evaluate the stated polynomials directly, with no moment correction."""
    directions = np.asarray(directions, dtype=float)
    # The existing dipole utility validates finite unit directions.
    baseline = dipole_biased(directions, AREA, AXIS, 0.0)
    q_z = 0.5 * (3.0 * directions[:, 2]**2 - 1.0)
    q_xy = directions[:, 0]**2 - directions[:, 1]**2
    states = {}
    for label, spec in DEFINITIONS.items():
        rho = baseline + spec["dipole"] * directions[:, 0] + spec["alpha"] * q_z + spec["beta"] * q_xy
        if not np.all(np.isfinite(rho)) or np.any(rho < 0):
            raise ValueError(f"State {label} is not nonnegative; no clipping is permitted.")
        states[label] = rho
    return states


def analytic_coefficients(spec: dict, l_max: int) -> dict[tuple[int, int], complex]:
    """Independent coefficients in normalized complex, Condon-Shortley harmonics."""
    values = {(ell, m): 0j for ell in range(l_max + 1) for m in range(-ell, ell + 1)}
    values[0, 0] = complex(BASELINE_L2)
    values[1, -1] = complex(spec["dipole"] * math.sqrt(2 * math.pi / 3))
    values[1, 1] = -values[1, -1]
    values[2, 0] = complex(spec["alpha"] * math.sqrt(4 * math.pi / 5))
    values[2, -2] = values[2, 2] = complex(spec["beta"] * math.sqrt(8 * math.pi / 15))
    return values


def measure_state(label: str, rho: np.ndarray, directions: np.ndarray, weights: np.ndarray, l_max: int) -> dict:
    spec = DEFINITIONS[label]
    a, b = directional_moments(directions, rho, weights)
    b_magnitude = float(np.linalg.norm(b))
    m2 = minkowski_norm_squared(four_vector(a, b))
    allowance = float(64 * np.finfo(float).eps * max(a*a, b_magnitude*b_magnitude))
    mass = math.sqrt(max(0.0, m2)) if m2 >= -allowance else None
    reference_b = np.array([AREA * spec["dipole"] / 3, 0.0, 0.0])
    reference_m2 = AREA**2 * (1 - spec["dipole"]**2 / 9)
    reference = {"A": AREA, "B": reference_b.tolist(), "B_magnitude": float(np.linalg.norm(reference_b)),
                 "M2": reference_m2, "M": math.sqrt(reference_m2)}
    record = {"label": label, "group": spec["group"], "sample_count": len(directions),
              "A": a, "B": b.tolist(), "B_magnitude": b_magnitude, "M2": m2, "M": mass,
              "sampled_minimum": float(np.min(rho)), "analytic_global_minimum": spec["minimum"],
              "valid_invariant": mass is not None, "mass_squared_roundoff_tolerance": allowance,
              "mass_square_root_clamped": bool(m2 < 0 and mass is not None), "analytic": reference}
    errors = {}
    for key in ("A", "B", "B_magnitude", "M2", "M"):
        error = float(np.linalg.norm(b-reference_b)) if key == "B" else (
            abs(record[key]-reference[key]) if record[key] is not None else None)
        scale = AREA**2 if key == "M2" else AREA
        denominator = reference["B_magnitude"] if key == "B" else reference[key]
        errors[key] = {"absolute_error": error, "normalized_error": error / scale if error is not None else None,
                       "relative_error": error / abs(denominator) if error is not None and denominator else None}
    coeffs = spherical_harmonic_coefficients(directions, rho, weights, l_max=l_max)
    expected = analytic_coefficients(spec, l_max)
    powers, expected_powers = angular_power(coeffs), angular_power(expected)
    record.update({
        "errors": errors,
        "coefficients": [{"l": ell, "m": m, "real": value.real, "imag": value.imag,
                          "analytic_real": expected[ell, m].real, "analytic_imag": expected[ell, m].imag,
                          "absolute_error": abs(value-expected[ell, m]),
                          "normalized_error": abs(value-expected[ell, m])/BASELINE_L2}
                         for (ell, m), value in coeffs.items()],
        "power": {str(ell): value for ell, value in powers.items()},
        "analytic_power": {str(ell): value for ell, value in expected_powers.items()},
        "normalized_power_errors": {str(ell): abs(powers[ell]-expected_powers[ell])/AREA for ell in powers},
    })
    record["within_moment_target"] = bool(all(e["normalized_error"] is not None and
        e["normalized_error"] <= TOLERANCES["normalized_moments"] for e in errors.values()))
    return record


def measure_pair(left: str, right: str, densities: dict, records: dict, weights: np.ndarray) -> dict:
    lhs, rhs = records[left], records[right]
    delta_alpha = DEFINITIONS[left]["alpha"] - DEFINITIONS[right]["alpha"]
    delta_beta = DEFINITIONS[left]["beta"] - DEFINITIONS[right]["beta"]
    # All compared pairs share the same dipole; the quadrupoles are orthogonal.
    reference_l2 = math.sqrt(delta_alpha**2 * 4*math.pi/5 + delta_beta**2 * 16*math.pi/15)
    reference_max = max(abs(delta_beta-delta_alpha/2), abs(-delta_beta-delta_alpha/2), abs(delta_alpha))
    distance = distribution_distance(densities[left], densities[right], weights)
    delta_a = abs(lhs["A"] - rhs["A"])
    delta_b = float(np.linalg.norm(np.asarray(lhs["B"]) - np.asarray(rhs["B"])))
    q_difference = math.hypot(delta_a, delta_b)
    normalized_q = q_difference / AREA
    normalized_l2 = distance["l2_distance"] / BASELINE_L2
    errors = {"A": delta_a, "B_vector": delta_b,
              "B_magnitude": abs(lhs["B_magnitude"] - rhs["B_magnitude"]),
              "M": abs(lhs["M"]-rhs["M"]) if lhs["M"] is not None and rhs["M"] is not None else None,
              "four_momentum": q_difference}
    return {"left": left, "right": right, "pair": left+right, "group": lhs["group"],
            "sample_count": len(weights), **distance,
            "analytic_l2_distance": reference_l2, "l2_absolute_error": abs(distance["l2_distance"]-reference_l2),
            "l2_relative_error": abs(distance["l2_distance"]-reference_l2)/reference_l2,
            "analytic_max_difference": reference_max, "sampled_max_gap": reference_max-distance["sampled_max_difference"],
            "differences": errors, "normalized_four_momentum_difference": normalized_q,
            "normalized_l2_distance": normalized_l2,
            "separation_ratio": normalized_l2/normalized_q if normalized_q else None,
            "exact_zero_four_momentum_difference": bool(normalized_q == 0)}


def run_experiment(sample_counts: list[int], l_max: int = 6) -> dict:
    if any(isinstance(n, (bool, np.bool_)) or not isinstance(n, Integral) or n < 2 for n in sample_counts):
        raise ValueError("Sample counts must be integers >= 2.")
    counts = sorted(set(int(n) for n in sample_counts))
    if len(counts) < 2:
        raise ValueError("At least two distinct sphere resolutions are required.")
    if isinstance(l_max, (bool, np.bool_)) or not isinstance(l_max, Integral) or not 2 <= l_max <= 12:
        raise ValueError("l_max must be an integer from 2 to 12.")
    states, pairs = [], []
    for count in counts:
        directions, weights = uniform_directions(count), integration_weights(count)
        densities = construct_states(directions)
        records = {label: measure_state(label, rho, directions, weights, l_max) for label, rho in densities.items()}
        states.extend(records.values())
        for group in ("rest", "moving"):
            labels = [label for label, spec in DEFINITIONS.items() if spec["group"] == group]
            pairs.extend(measure_pair(left, right, densities, records, weights) for left, right in combinations(labels, 2))
    convergence = []
    for count in counts:
        current_pairs = [p for p in pairs if p["sample_count"] == count]
        convergence.append({"sample_count": count,
            "max_normalized_four_momentum_difference": max(p["normalized_four_momentum_difference"] for p in current_pairs),
            "max_l2_relative_error": max(p["l2_relative_error"] for p in current_pairs),
            "minimum_normalized_l2_distance": min(p["normalized_l2_distance"] for p in current_pairs)})
    finest_states = [s for s in states if s["sample_count"] == counts[-1]]
    finest_pairs = [p for p in pairs if p["sample_count"] == counts[-1]]
    checks = {
        "positive_without_clipping": all(s["sampled_minimum"] >= s["analytic_global_minimum"]-1e-12 for s in states),
        "finest_moments_match_analytic": all(s["within_moment_target"] for s in finest_states),
        "finest_pair_four_momenta_match": all(p["normalized_four_momentum_difference"] <= TOLERANCES["normalized_four_momentum_difference"] for p in finest_pairs),
        "finest_pair_masses_match": all(p["differences"]["M"] is not None and
            p["differences"]["M"]/AREA <= TOLERANCES["normalized_moments"] for p in finest_pairs),
        "nontrivial_distances": all(p["normalized_l2_distance"] >= TOLERANCES["minimum_normalized_l2"] for p in finest_pairs),
        "l2_matches_analytic": all(p["l2_relative_error"] <= TOLERANCES["relative_l2_error"] for p in finest_pairs),
        "sampled_max_respects_analytic_bound": all(p["sampled_max_gap"] >= -TOLERANCES["sampled_max_roundoff"] for p in pairs),
        "coefficients_match_analytic": all(c["normalized_error"] <= TOLERANCES["normalized_coefficient_error"] for s in finest_states for c in s["coefficients"]),
        "powers_match_analytic": all(e <= TOLERANCES["normalized_power_error"] for s in finest_states for e in s["normalized_power_errors"].values()),
        "separation_exceeds_numerical_residual": all(p["exact_zero_four_momentum_difference"] or p["separation_ratio"] >= TOLERANCES["minimum_separation_ratio"] for p in finest_pairs),
        "moment_differences_converge": convergence[-1]["max_normalized_four_momentum_difference"] <= convergence[0]["max_normalized_four_momentum_difference"] / TOLERANCES["minimum_convergence_improvement"],
        "l2_error_converges": convergence[-1]["max_l2_relative_error"] <= convergence[0]["max_l2_relative_error"] / TOLERANCES["minimum_convergence_improvement"],
    }
    return {"states": states, "pairs": pairs, "convergence": convergence, "checks": checks,
            "passed": all(checks.values()),
            "outcome": "reproduces established many-to-one moment mapping" if all(checks.values()) else "unresolved numerical discrepancy",
            "sample_counts": counts, "l_max": int(l_max), "definitions": DEFINITIONS, "tolerances": TOLERANCES}



def provenance() -> dict:
    def git(*args: str) -> str | None:
        try:
            return subprocess.check_output(
                ["git", "-c", f"core.excludesFile={ROOT / '.gitignore'}", *args],
                cwd=ROOT, text=True, stderr=subprocess.DEVNULL).strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    sources = [*sorted(Path(__file__).parent.glob("*.py")), ROOT / "pyproject.toml",
               *sorted((ROOT / "src/projection_lab").glob("*.py"))]
    status = git("status", "--porcelain", "--untracked-files=normal")
    return {"git_revision": git("rev-parse", "HEAD"), "git_dirty": bool(status) if status is not None else None,
            "git_status": status, "command": [sys.executable, *sys.argv], "working_directory": str(Path.cwd()),
            "python": platform.python_version(),
            "dependencies": {name: version(name) for name in ("numpy", "scipy", "matplotlib")},
            "source_sha256": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}}


def write_tables(result: dict, output: Path) -> list[str]:
    """Export tabular raw evidence without rounding the stored numbers."""
    def save(name: str, rows: list[dict]) -> None:
        with (output / name).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    state_rows = []
    for s in result["states"]:
        state_rows.append({"label": s["label"], "group": s["group"], "N": s["sample_count"],
                           "A": s["A"], "Bx": s["B"][0], "By": s["B"][1], "Bz": s["B"][2],
                           "B_magnitude": s["B_magnitude"], "M2": s["M2"], "M": s["M"],
                           "sampled_minimum": s["sampled_minimum"], "analytic_global_minimum": s["analytic_global_minimum"],
                           **{f"{k}_normalized_error": v["normalized_error"] for k, v in s["errors"].items()}})
    save("states.csv", state_rows)
    save("pairs.csv", [{k: v for k, v in p.items() if k != "differences"} |
                      {f"difference_{k}": v for k, v in p["differences"].items()} for p in result["pairs"]])
    save("angular_power.csv", [{"label": s["label"], "group": s["group"], "N": s["sample_count"], "l": ell,
                               "power": s["power"][str(ell)], "analytic_power": s["analytic_power"][str(ell)],
                               "normalized_error": s["normalized_power_errors"][str(ell)]}
                              for s in result["states"] for ell in range(result["l_max"]+1)])
    save("coefficients.csv", [{"label": s["label"], "N": s["sample_count"], **c}
                             for s in result["states"] for c in s["coefficients"]])
    return ["states.csv", "pairs.csv", "angular_power.csv", "coefficients.csv"]


def write_report(result: dict, output: Path) -> None:
    finest = result["sample_counts"][-1]
    states = [s for s in result["states"] if s["sample_count"] == finest]
    pairs = [p for p in result["pairs"] if p["sample_count"] == finest]
    lines = ["# Experiment 03: angular information loss", "",
             f"Outcome: **{'PASS' if result['passed'] else 'UNRESOLVED'}** at finest N={finest:,}.", "",
             "The moment map is analytically many-to-one. This run tests its numerical realization.",
             "Comparisons are within the rest group A–D and the moving group E–G; the groups have different momentum.",
             "Densities are evaluated directly, without clipping, rescaling, or moment corrections.", "",
             "## Distributions", "", "q_z=(3*n_z^2-1)/2; q_xy=n_x^2-n_y^2; c=1.", "",
             "| State | Density | Proven global minimum |", "| --- | --- | --- |"]
    for label, spec in DEFINITIONS.items():
        lines.append(f"| {label} | {spec['formula']} | {spec['minimum']:.6g} |")
    lines += ["", "## Integrated quantities", "",
              "| State | A=E | Bx | By | Bz | M |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for s in states:
        mass = f"{s['M']:.9f}" if s["M"] is not None else "undefined"
        lines.append(f"| {s['label']} | {s['A']:.9f} | {s['B'][0]:.9e} | {s['B'][1]:.9e} | {s['B'][2]:.9e} | {mass} |")
    lines += ["", "## All matched-group pair distances", "",
              "The Q difference is the Euclidean norm of component differences, a numerical diagnostic.",
              "Sampled maxima are lower bounds on the maximum over the whole sphere.", "",
              "| Pair | L2 distance | Analytic L2 | Sampled max | Analytic max | Normalized inner product | Q difference |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for p in pairs:
        lines.append(f"| {p['pair']} | {p['l2_distance']:.9f} | {p['analytic_l2_distance']:.9f} | "
                     f"{p['sampled_max_difference']:.6f} | {p['analytic_max_difference']:.6f} | "
                     f"{p['normalized_inner_product']:.6f} | {p['differences']['four_momentum']:.6e} |")
    lines += ["", "## Measured angular power", "",
              "Complex orthonormal harmonics with Condon–Shortley convention. Every analytic power above l=2 is zero.",
              "Small measured higher-order powers are quadrature leakage. The m-resolved coefficients are in coefficients.csv.", "",
              "| State | " + " | ".join(f"P{ell}" for ell in range(result["l_max"]+1)) + " |",
              "| --- | " + " | ".join("---:" for _ in range(result["l_max"]+1)) + " |"]
    for s in states:
        lines.append("| " + s["label"] + " | " + " | ".join(f"{s['power'][str(ell)]:.6e}" for ell in range(result["l_max"]+1)) + " |")
    lines += ["", "## Convergence", "",
              "| N | Max pair Q difference / (4*pi) | Max relative L2 error | Min L2 / sqrt(4*pi) |",
              "| --- | ---: | ---: | ---: |"]
    for row in result["convergence"]:
        lines.append(f"| {row['sample_count']:,} | {row['max_normalized_four_momentum_difference']:.6e} | "
                     f"{row['max_l2_relative_error']:.6e} | {row['minimum_normalized_l2_distance']:.6e} |")
    lines += ["", "## Checks", ""] + [f"- {'PASS' if passed else 'FAIL'}: {name}" for name, passed in result["checks"].items()]
    lines += ["", "## Figures", ""] + [f"- [{Path(name).stem}]({name})" for name in result["outputs"]["figures"] if name.endswith(".png")]
    lines += ["", "## Interpretation", "",
              ("Distinct directional states share E, p, and M within the declared numerical targets, while "
               "their full-state distances stay finite. Higher angular modes encode information discarded by Q."
               if result["passed"] else "One or more numerical targets failed. Resolve the recorded discrepancies before claiming numerical agreement."),
              "This identifies a known property of a representation; it establishes no new physical observable or particle structure.",
              "", "Relative errors at a zero reference are null. Finite grids are not exactly isotropic and are not nested.",
              "No guaranteed monotonic convergence rate is assumed. All tolerances and provenance are in summary.json.", ""]
    (output / "report.md").write_text("\n".join(lines), encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, nargs="+", default=[100, 500, 2000, 10000])
    parser.add_argument("--l-max", type=int, default=6, help="Highest measured harmonic degree (2 through 12)")
    parser.add_argument("--output-dir", type=Path, help="Otherwise use results/03_angular_modes/runs/<UTC run ID>")
    args = parser.parse_args(argv)
    if len(set(args.samples)) < 2 or min(args.samples) < 2:
        parser.error("--samples requires two or more distinct resolutions >= 2")
    if not 2 <= args.l_max <= 12:
        parser.error("--l-max must be from 2 to 12")
    now = datetime.now(timezone.utc)
    run_id = now.strftime("%Y%m%dT%H%M%S_%fZ")
    output = (args.output_dir or ROOT / "results/03_angular_modes/runs" / run_id).resolve()
    if output.exists() and any(p.is_file() and p.name != ".gitkeep" for p in output.rglob("*")):
        parser.error(f"Output contains existing files; choose a fresh --output-dir: {output}")
    source = provenance()
    result = run_experiment(args.samples, l_max=args.l_max)
    result.update({
        "schema_version": 1, "experiment": "03_angular_modes", "run_id": run_id,
        "created_utc": now.isoformat(), "provenance": source,
        "conventions": {"c": 1, "metric": "+---", "density": "per solid angle",
                        "quadrupoles": {"q_z": "(3*n_z^2-1)/2", "q_xy": "n_x^2-n_y^2"},
                        "harmonics": "orthonormal complex Y_lm, Condon-Shortley; a_lm=integral rho*conj(Y_lm)",
                        "angles": "theta=colatitude from +z; phi=azimuth from +x toward +y",
                        "normalizations": "Q errors / (4*pi); L2 and coefficient errors / sqrt(4*pi); power errors / (4*pi)",
                        "q_difference_norm": "Euclidean norm of (delta A,delta B), not a Minkowski norm",
                        "zero_reference": "relative error is null; zero Q residual gives null separation_ratio with explicit flag"},
        "sampling": {"method": "unchanged midpoint-z Fibonacci sphere", "weights": "4*pi/N",
                     "deterministic": True, "seed": None, "moment_corrections": False, "density_clipping": False},
        "references": ["https://dlmf.nist.gov/14.30", "https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html"],
        "outputs": {"summary": "summary.json", "tables": [], "report": "report.md", "figures": [], "complete": False},
    })
    output.mkdir(parents=True, exist_ok=True)
    summary = output / "summary.json"
    summary.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    result["outputs"]["tables"] = write_tables(result, output)
    from plotting import make_figures
    result["outputs"]["figures"] = make_figures(result, output)
    write_report(result, output)
    result["outputs"]["complete"] = True
    summary.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"Experiment 03: {'PASS' if result['passed'] else 'UNRESOLVED'}")
    for row in result["convergence"]:
        print(f"  N={row['sample_count']:>6,}: max delta-Q/(4pi)={row['max_normalized_four_momentum_difference']:.6g}; "
              f"minimum L2/sqrt(4pi)={row['minimum_normalized_l2_distance']:.6g}")
    print(f"Saved report: {output / 'report.md'}")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
