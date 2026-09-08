"""Standalone calibration figures from recorded measurements, using the Agg backend."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import ScalarFormatter
import numpy as np

from projection_lab.sphere import uniform_directions


TEAL = "#087f8c"
ORANGE = "#ea7b36"
DARK = "#25324b"
PURPLE = "#8056a5"
AREA = 4.0 * np.pi


def _axes(title: str, subtitle: str) -> tuple:
    fig, ax = plt.subplots(figsize=(8.4, 5.7), layout="constrained")
    fig.suptitle(title, fontsize=16, fontweight="bold", color=DARK)
    ax.set_title(subtitle, fontsize=10, color=DARK, pad=12)
    ax.grid(True, alpha=0.18)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=DARK)
    return fig, ax


def _save(fig, directory: Path, stem: str, *, vector: bool = True) -> list[str]:
    formats = ("png", "svg") if vector else ("png",)
    paths = []
    try:
        for extension in formats:
            filename = f"{stem}.{extension}"
            fig.savefig(directory / filename, dpi=180, facecolor="white", bbox_inches="tight")
            paths.append(f"figures/{filename}")
    finally:
        plt.close(fig)
    return paths


def _series(rows: list[dict], key: str) -> np.ndarray:
    return np.array([np.nan if row[key] is None else row[key] for row in rows], dtype=float)


def make_figures(result: dict, output: Path) -> list[str]:
    """Write five PNG figures and four SVG companions; return relative paths.

    Numerical curves and errors use saved measurements without recomputing them.
    The sphere view reconstructs the run's deterministic sampling rule solely to
    depict rho. Exact-zero errors are never replaced with artificial positives.
    """
    directory = Path(output) / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    cases = result["cases"]
    counts = sorted({row["sample_count"] for row in cases["isotropic"]})
    coarse, finest = counts[0], counts[-1]
    dipoles = {
        count: sorted(
            (row for row in cases["dipole"] if row["sample_count"] == count),
            key=lambda row: row["parameters"]["a"],
        )
        for count in counts
    }
    a_values = np.array([row["parameters"]["a"] for row in dipoles[finest]])
    a_curve = np.linspace(a_values[0], a_values[-1], 501)
    paths = []
    style = {
        "font.family": "DejaVu Sans", "font.size": 11,
        "axes.labelcolor": DARK, "text.color": DARK,
        "legend.frameon": False, "svg.fonttype": "none",
    }
    with plt.rc_context(style):
        fig, ax = _axes(
            "Balanced directional content has invariant mass",
            r"Dipole sphere: $\rho(\hat n)=1+a\,n_x$; continuum $A=4\pi$; $c=1$",
        )
        ax.plot(a_curve, AREA * np.sqrt(1.0 - a_curve**2 / 9.0), color=DARK,
                linewidth=2.1, label=r"Analytic $M=4\pi\sqrt{1-a^2/9}$")
        for count, color, marker in ((coarse, ORANGE, "x"), (finest, TEAL, "o")):
            rows = dipoles[count]
            ax.plot([row["parameters"]["a"] for row in rows], _series(rows, "M"),
                    linestyle="none", marker=marker, markersize=4.7, color=color,
                    markerfacecolor="none", markeredgewidth=1.0, label=f"Numerical N = {count:,}")
        ax.set(xlabel=r"Directional anisotropy $a$", ylabel=r"Invariant mass $M$  ($c=1$)")
        ax.margins(x=0.025, y=0.14)
        ax.legend(loc="lower center", fontsize=10)
        paths += _save(fig, directory, "mass_vs_anisotropy")

        fig, ax = _axes(
            "Directional bias produces net momentum",
            f"Signed component and vector magnitude; numerical N = {finest:,}; c = 1",
        )
        ax.plot(a_curve, AREA * a_curve / 3.0, color=DARK, linewidth=2,
                label=r"Analytic $B_x=4\pi a/3$")
        ax.plot(a_curve, AREA * np.abs(a_curve) / 3.0, color=ORANGE,
                linewidth=2, linestyle="--", label=r"Analytic $|\mathbf{B}|=4\pi|a|/3$")
        ax.plot(a_values, [row["B"][0] for row in dipoles[finest]], linestyle="none",
                marker="o", markersize=4.2, markerfacecolor="none", color=TEAL,
                label=r"Numerical $B_x$")
        ax.plot(a_values, _series(dipoles[finest], "B_magnitude"), linestyle="none",
                marker="x", markersize=4.4, color=ORANGE, label=r"Numerical $|\mathbf{B}|$")
        ax.axhline(0, color=DARK, linewidth=0.7, alpha=0.45)
        ax.set(xlabel=r"Directional anisotropy $a$", ylabel=r"Net momentum  ($c=1$)")
        ax.margins(x=0.025, y=0.12)
        ax.legend(loc="lower right", fontsize=9)
        paths += _save(fig, directory, "momentum_vs_anisotropy")

        fig, ax = _axes(
            "Sphere integration converges with resolution",
            "Identical continuum states on non-nested, unsymmetrized Fibonacci grids",
        )
        isotropic = {row["sample_count"]: row for row in cases["isotropic"]}
        iso_errors = np.array([isotropic[count]["B_magnitude"] / AREA for count in counts])
        vector_errors = np.array([
            max(row["errors"]["B"]["normalized_error"] for row in dipoles[count])
            for count in counts
        ])
        mass_errors = np.array([
            max((row["errors"]["M"]["normalized_error"]
                 if row["errors"]["M"]["normalized_error"] is not None else np.nan)
                for row in dipoles[count])
            for count in counts
        ])
        zero_notes, invalid_notes = [], []
        for values, color, marker, label, short_name in (
            (iso_errors, TEAL, "o", r"Isotropic $|\mathbf{B}|/(4\pi)$", "isotropic momentum"),
            (vector_errors, ORANGE, "s", r"Max dipole $\|\mathbf{B}-\mathbf{B}_{\rm exact}\|/(4\pi)$", "dipole vector"),
            (mass_errors, PURPLE, "^", r"Max dipole $|M-M_{\rm exact}|/(4\pi)$", "dipole mass"),
        ):
            zero_counts = [f"{count:,}" for count, value in zip(counts, values) if value == 0]
            if zero_counts:
                zero_notes.append(f"{short_name}: N = {', '.join(zero_counts)}")
            if np.any(~np.isfinite(values)):
                invalid_notes.append(short_name)
            visible = np.where((values > 0) & np.isfinite(values), values, np.nan)
            ax.loglog(counts, visible, color=color, marker=marker, markersize=6,
                      linewidth=1.7, label=label)
        target = result.get("tolerances", {}).get("sphere_normalized_absolute", 1e-5)
        ax.axhline(target, color=DARK, linestyle="--", linewidth=1.2,
                   label=f"Predeclared finest-grid target: {target:g}")
        ax.set(xlabel=r"Number of sphere samples $N$", ylabel="Absolute error / analytic directional content")
        ax.set_xticks(counts)
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.grid(True, which="minor", alpha=0.07)
        ax.legend(loc="upper right", fontsize=9)
        notes = ["Maximum errors use the full recorded anisotropy sweep; strict stepwise decrease is not required."]
        if zero_notes:
            notes.append("Exact zeros omitted from log scale — " + "; ".join(zero_notes) + ".")
        if invalid_notes:
            notes.append("Undefined errors omitted — " + ", ".join(invalid_notes) + ".")
        fig.supxlabel("\n".join(notes), fontsize=8.5, color=DARK)
        paths += _save(fig, directory, "error_vs_samples")

        opposing = sorted(cases["opposing"], key=lambda row: row["parameters"]["p_minus"])
        p_minus = np.array([row["parameters"]["p_minus"] for row in opposing])
        p_curve = np.linspace(p_minus[0], p_minus[-1], 501)
        fig, ax = _axes(
            "Removing the opposing beam reduces invariant mass",
            r"Two integrated point contributions: $p_+=1$ and $p_-:1\rightarrow0$; $c=1$",
        )
        ax.plot(p_curve, 2.0 * np.sqrt(p_curve), color=DARK, linewidth=2.1,
                label=r"Analytic $M=2\sqrt{p_-}$")
        ax.plot(p_minus, _series(opposing, "M"), linestyle="none", marker="o",
                markersize=4.5, markerfacecolor="none", color=TEAL, label="Numerical sum of null momenta")
        ax.set(xlabel=r"Opposing contribution $p_-$  (decreasing from left to right)",
               ylabel=r"Invariant mass $M$  ($c=1$)")
        ax.set_xlim(p_minus[-1] + 0.025, p_minus[0] - 0.025)
        ax.set_ylim(-0.06, 2.2)
        ax.legend(loc="lower left", fontsize=10)
        paths += _save(fig, directory, "opposing_beam_mass")

        # Reconstruct only the pictured density; all calibration values above
        # come from result. Evenly spaced indices never change the measured grid.
        directions = uniform_directions(finest)
        display_count = min(finest, 1200)
        display_indices = np.linspace(0, finest - 1, display_count, dtype=int)
        shown = directions[display_indices]
        fig = plt.figure(figsize=(13.5, 5.2), layout="constrained")
        fig.suptitle("A biased sphere still contains momentum in many directions", fontsize=16,
                     fontweight="bold", color=DARK)
        axes, colored_points = [], None
        phi, theta = np.meshgrid(np.linspace(0, 2 * np.pi, 18), np.linspace(0, np.pi, 10))
        unit_x, unit_y, unit_z = np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)
        for panel, bias in enumerate((float(a_values[0]), 0.0, float(a_values[-1])), start=1):
            ax = fig.add_subplot(1, 3, panel, projection="3d")
            axes.append(ax)
            rho = 1.0 + bias * shown[:, 0]
            points = shown * rho[:, None]
            ax.plot_wireframe(unit_x, unit_y, unit_z, color="#b7c0ca", alpha=0.32, linewidth=0.45)
            colored_points = ax.scatter(points[:, 0], points[:, 1], points[:, 2], c=rho,
                                        cmap="viridis", norm=Normalize(0, 2), s=7,
                                        alpha=0.9, edgecolors="none", depthshade=False)
            ax.set_title(f"a = {bias:+.2f}" if bias else "a = 0: isotropic", fontsize=12, pad=10)
            ax.set(xlim=(-2, 2), ylim=(-2, 2), zlim=(-2, 2),
                   xticks=(-2, 0, 2), yticks=(-2, 0, 2), zticks=(-2, 0, 2),
                   xlabel=r"$\rho n_x$", ylabel=r"$\rho n_y$", zlabel=r"$\rho n_z$")
            ax.set_box_aspect((1, 1, 1))
            ax.view_init(elev=22, azim=35)
            ax.tick_params(labelsize=8, pad=0)
            for coordinate in (ax.xaxis, ax.yaxis, ax.zaxis):
                coordinate.pane.fill = False
        colorbar = fig.colorbar(colored_points, ax=axes, location="right", shrink=0.72,
                                pad=0.025, fraction=0.025, ticks=(0, 0.5, 1, 1.5, 2))
        colorbar.set_label(r"Density $\rho(\hat n)=1+a n_x$")
        fig.supxlabel(
            f"Radius and color encode density. Gray wireframe: unit sphere. c = 1.\n"
            f"Source grid: N = {finest:,}; displayed: {display_count:,} deterministic sample indices per panel.",
            fontsize=9, color=DARK,
        )
        paths += _save(fig, directory, "directional_sphere", vector=False)
    return paths
