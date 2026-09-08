"""Comparable maps and measurement plots for Experiment 03."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

AREA = 4 * np.pi
COLORS = {"A": "#25324b", "B": "#087f8c", "C": "#dd7835", "D": "#8b5eb2",
          "E": "#25324b", "F": "#087f8c", "G": "#dd7835"}


def make_figures(result: dict, output: Path) -> list[str]:
    directory = Path(output) / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    finest = result["sample_counts"][-1]
    rows = [s for s in result["states"] if s["sample_count"] == finest]

    def save(fig, stem, vector=True):
        try:
            for extension in (("png", "svg") if vector else ("png",)):
                file = directory / f"{stem}.{extension}"
                fig.savefig(file, dpi=180, bbox_inches="tight", facecolor="white")
                paths.append(file.relative_to(output).as_posix())
        finally:
            plt.close(fig)

    style = {"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none",
             "axes.spines.top": False, "axes.spines.right": False,
             "axes.titlepad": 12, "legend.frameon": False}
    with plt.rc_context(style):
        # These display-grid values evaluate the same analytic states. They are
        # never used to replace or correct the separate Fibonacci quadrature.
        longitude, latitude = np.meshgrid(np.linspace(-np.pi, np.pi, 361), np.linspace(-np.pi/2, np.pi/2, 181))
        nx, ny, nz = np.cos(latitude)*np.cos(longitude), np.cos(latitude)*np.sin(longitude), np.sin(latitude)
        shared_norm = Normalize(vmin=0, vmax=2.5)
        for group, labels, shape, stem in [
            ("Rest", ["A", "B", "C", "D"], (2, 2), "different_states_same_four_momentum"),
            ("Moving", ["E", "F", "G"], (1, 3), "moving_states_same_four_momentum"),
        ]:
            fig, axes = plt.subplots(*shape, figsize=(12, 7.8) if group == "Rest" else (15, 4.7),
                                     subplot_kw={"projection": "mollweide"}, layout="constrained")
            axes = np.atleast_1d(axes).ravel()
            for ax, label in zip(axes, labels):
                spec = result["definitions"][label]
                rho = 1 + spec["dipole"]*nx + spec["alpha"]*(3*nz*nz-1)/2 + spec["beta"]*(nx*nx-ny*ny)
                artist = ax.pcolormesh(longitude, latitude, rho, cmap="viridis",
                                      norm=shared_norm, shading="auto", rasterized=True)
                ax.set_title(f"{label}: " + spec["formula"], fontsize=11, fontweight="bold")
                ax.grid(alpha=.25, color="white")
                ax.tick_params(labelsize=8)
            fig.colorbar(artist, ax=axes.tolist(), shrink=.78, pad=.035, label=r"Density $\rho$ (same scale in every map)")
            fig.suptitle("Different directional states, same four-momentum" if group == "Rest" else
                         "The same construction with shared nonzero momentum", fontsize=16, fontweight="bold")
            fig.supxlabel("Mollweide maps of the stated polynomials; shared density range 0 to 2.5.\n"
                          + ("Rest group: analytic E = M = 4π, p = 0." if group == "Rest" else
                             "Moving group: analytic E = 4π, p = (2π/3, 0, 0)."), fontsize=10)
            save(fig, stem, vector=False)

        fig, ax = plt.subplots(figsize=(13, 4.8), layout="constrained")
        ax.axis("off")
        fig.suptitle("Same E, p, and M despite different angular structure", fontsize=16, fontweight="bold")
        ax.set_title(f"Within-group comparison at N = {finest:,}; c = 1. Residuals are retained, not forced to zero.", fontsize=10)
        cells = [[s["label"], s["group"], f"{s['A']:.8f}", f"{s['B'][0]:.6e}", f"{s['B'][1]:.6e}",
                  f"{s['B'][2]:.6e}", f"{s['M']:.8f}" if s["M"] is not None else "undefined"] for s in rows]
        table = ax.table(cellText=cells, colLabels=["State", "Group", "A = E", "Bx", "By", "Bz", "M"],
                         cellLoc="center", loc="center", colWidths=[.06, .10, .16, .18, .18, .16, .16])
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1, 2)
        for (row, col), cell in table.get_celld().items():
            cell.set_edgecolor("white")
            if row == 0:
                cell.set_facecolor("#25324b")
                cell.set_text_props(color="white", weight="bold")
            else:
                cell.set_facecolor("#eef6f5" if rows[row-1]["group"] == "rest" else "#fff3e9")
        fig.supxlabel("A–D share the rest-frame target. E–G share a different, nonzero-momentum target.\n"
                      "Full precision, analytic values, and individual errors are in states.csv and summary.json.", fontsize=10)
        save(fig, "integrated_quantities")

        fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
        for col, group in enumerate(("rest", "moving")):
            members = [s for s in rows if s["group"] == group]
            ax = axes[0, col]
            width = .75 / len(members)
            for index, s in enumerate(members):
                x = np.arange(3) + (index-(len(members)-1)/2)*width
                ax.bar(x, [s["power"][str(ell)] for ell in range(3)], width=width, color=COLORS[s["label"]], label=s["label"])
            ax.set(title=f"{group.capitalize()} states: retained low-order power", xticks=[0, 1, 2],
                   xlabel=r"Degree $\ell$", ylabel=r"$P_\ell = \sum_m |a_{\ell m}|^2$")
            ax.grid(axis="y", alpha=.2)
            ax.legend(ncol=len(members))
            low = axes[1, col]
            higher = np.arange(3, result["l_max"]+1)
            for s in members:
                values = np.array([s["power"][str(ell)] for ell in higher])
                low.semilogy(higher, np.where(values > 0, values, np.nan), "o-", markersize=4,
                             color=COLORS[s["label"]], label=s["label"])
            low.set(title="Measured leakage; analytic power here is zero", xlabel=r"Degree $\ell$",
                    ylabel=r"Measured $P_\ell$", xticks=higher)
            low.grid(alpha=.2)
            if not len(higher):
                low.text(.5, .5, "No degrees above 2 requested", transform=low.transAxes, ha="center")
        fig.suptitle("Hidden structure appears in higher angular modes", fontsize=16, fontweight="bold")
        fig.supxlabel(f"N = {finest:,}. l = 2 distinguishes the states. Small l ≥ 3 powers are integration error.\n"
                      "Power discards m-resolved information; coefficients.csv retains the full measured decomposition.", fontsize=10)
        save(fig, "angular_mode_power")

        fig, axes = plt.subplots(1, 2, figsize=(13, 6.4), layout="constrained", sharey=True)
        for ax, group in zip(axes, ("rest", "moving")):
            counts = result["sample_counts"]
            members = {n: [p for p in result["pairs"] if p["group"] == group and p["sample_count"] == n] for n in counts}
            for key, label, color, marker in [
                ("A", r"max $|\Delta A|/(4\pi)$", "#25324b", "o"),
                ("B_magnitude", r"max $\Delta|\mathbf{B}|/(4\pi)$", "#dd7835", "s"),
                ("B_vector", r"max $\|\Delta\mathbf{B}\|/(4\pi)$", "#8b5eb2", "^"),
                ("M", r"max $|\Delta M|/(4\pi)$", "#087f8c", "x"),
            ]:
                values = np.array([max(p["differences"][key] if p["differences"][key] is not None else np.nan
                                       for p in members[n])/AREA for n in counts])
                ax.loglog(counts, np.where(values > 0, values, np.nan), marker=marker, color=color,
                          linewidth=1.3, markersize=5, label=label)
            minimum = [min(p["normalized_l2_distance"] for p in members[n]) for n in counts]
            ax.loglog(counts, minimum, "D--", color="#c14859", label=r"min $D_{ij}/\sqrt{4\pi}$", markersize=5)
            ax.set(title=f"{group.capitalize()} group: all matched pairs", xlabel="Sphere sample count N",
                   xticks=counts, xticklabels=[f"{n:,}" for n in counts])
            ax.grid(which="both", alpha=.15)
            ax.legend(fontsize=9, loc="upper right", bbox_to_anchor=(1, .82),
                      frameon=True, facecolor="white", framealpha=.95, edgecolor="none")
        axes[0].set_ylabel("Dimensionless comparison diagnostics")
        fig.suptitle("Full-state distance remains finite as moment differences shrink", fontsize=16, fontweight="bold")
        fig.supxlabel("Conservative comparison: largest moment residual and smallest full-state distance within each group.\n"
                      "Q-component and mass residuals use scale 4π; density L2 distances use √(4π). Exact zeros are omitted on log axes.", fontsize=9)
        save(fig, "distance_vs_moment_convergence")
    return paths
