"""Figures from recorded Experiment 05 measurements and declared field definitions."""

from __future__ import annotations

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from projection_lab.phase import state, phase_diagnostics, loops
from projection_lab.sphere import uniform_directions

BLUE, ORANGE = '#176f98', '#c45826'
NAMES = {'constant': 'Constant', 'global': 'Global shift', 'smooth_plus': 'Smooth +',
         'smooth_minus': 'Smooth −', 'vortex_right': 'Vortex right', 'vortex_left': 'Vortex left'}


def map_grid():
    lon, lat = np.meshgrid(np.linspace(-180, 180, 241), np.linspace(-89.8, 89.8, 121))
    phi, lam = np.radians(lon), np.radians(lat)
    n = np.stack((np.cos(lam)*np.cos(phi), np.cos(lam)*np.sin(phi), np.sin(lam)), axis=-1)
    return lon, lat, n.reshape(-1, 3)


def make_figures(result, output):
    target = output/'figures'
    target.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'figure.facecolor': 'white', 'savefig.facecolor': 'white'})
    files = []
    def save(fig, stem):
        for extension in ('png', 'svg'):
            path = target/f'{stem}.{extension}'
            fig.savefig(path, dpi=170, bbox_inches='tight')
            files.append(path.relative_to(output).as_posix())
        plt.close(fig)
    count = result['sample_counts'][-1]
    states = {s['label']: s for s in result['states'] if s['sample_count'] == count}
    responses = {(r['label'], r['probe']): r for r in result['responses'] if r['sample_count'] == count}
    lon, lat, directions = map_grid()

    labels = list(NAMES)
    fig, axes = plt.subplots(2, 6, figsize=(17, 6), layout='constrained', sharex=True, sharey=True)
    for col, label in enumerate(labels):
        psi = state(label, directions).reshape(lon.shape)
        density = axes[0, col].pcolormesh(lon, lat, np.abs(psi)**2, cmap='viridis', vmin=0, vmax=.12, rasterized=True)
        phase = axes[1, col].pcolormesh(lon, lat, np.angle(psi), cmap='twilight', vmin=-np.pi, vmax=np.pi, rasterized=True)
        axes[0, col].set_title(NAMES[label])
        axes[1, col].set_xlabel('Longitude (°)')
        axes[1, col].set_xticks([-180, 0, 180])
    axes[0, 0].set_ylabel('Density ρ\nLatitude (°)')
    axes[1, 0].set_ylabel('Phase χ\nLatitude (°)')
    fig.colorbar(density, ax=axes[0], label='ρ = |ψ|² / solid angle', shrink=.8)
    fig.colorbar(phase, ax=axes[1], label='Principal phase (rad)', ticks=[-np.pi, 0, np.pi], shrink=.8)
    fig.suptitle('Same directional amplitude, different phase', fontsize=19)
    fig.supxlabel('Amplitude matches within each family. Vortex zeros at ±z; the phase seam is a plotting branch, not a physical defect.', fontsize=11)
    save(fig, '01_same_amplitude_different_phase')

    fig = plt.figure(figsize=(12, 6), layout='constrained')
    n = uniform_directions(190)
    th, ph = np.meshgrid(np.linspace(0, np.pi, 24), np.linspace(0, 2*np.pi, 36))
    xyz = np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)
    for idx, (label, color) in enumerate((('smooth_plus', BLUE), ('smooth_minus', ORANGE)), start=1):
        ax = fig.add_subplot(1, 2, idx, projection='3d')
        ax.plot_surface(*xyz, color='#d5e3e9', alpha=.12, linewidth=0)
        _, current = phase_diagnostics(lambda p: state(label, p), n, 1/np.sqrt(count))
        ax.quiver(*n.T, *current.T, color=color, length=2, normalize=False, arrow_length_ratio=.3, linewidth=.9)
        ax.set(xlabel='x', ylabel='y', zlabel='z', title=f"{NAMES[label]}: χ = {'+' if idx == 1 else '−'}2z")
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=18, azim=-55)
    fig.suptitle('Phase adds directional flow information', fontsize=19)
    fig.supxlabel('j = ρ ∇ₛχ, evaluated numerically. Arrows display 2j. Opposite-current correlation = −1; no evolution is assumed.', fontsize=11)
    save(fig, '02_directional_phase_current')

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), layout='constrained')
    colors = plt.get_cmap('tab10')
    loop_names = list(loops(32))
    for idx, loop_name in enumerate(loop_names):
        for ax, rows, xkey in ((axes[0], result['loops'], 'sample_count'), (axes[1], result['loop_refinement'], 'loop_samples')):
            selected = [r for r in rows if r['loop'] == loop_name and r['label'] == 'mixed_plus']
            ax.plot([r[xkey] for r in selected], [r['gradient_circulation'] for r in selected], 'o-', color=colors(idx), label=loop_name.replace('_', ' '))
    for ax in axes:
        ax.axhline(0, color='black', linewidth=.8, linestyle='--')
        ax.set_xscale('log')
        ax.set_yscale('symlog', linthresh=1e-10)
        ax.set_ylabel('∮ ∇ₛχ · dℓ (rad; symmetric log scale)')
        ax.grid(alpha=.2)
    axes[0].set(xlabel='Sphere samples N; h = 1/√N', title='Sphere + derivative + loop refinement')
    axes[1].set(xlabel='Loop vertices M; N and h fixed', title=f'Independent loop refinement at N = {count:,}')
    axes[1].legend(fontsize=8, loc='upper right')
    fig.suptitle('Smooth phase gradient has zero closed-loop winding', fontsize=18)
    fig.supxlabel('χ = 2z + 0.7xy. Line-integral errors approach zero with joint refinement; at fixed h, derivative error sets a floor. Wrapped W stays at roundoff.', fontsize=10)
    save(fig, '03_smooth_zero_circulation')

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), layout='constrained')
    psi = state('vortex_right', directions).reshape(lon.shape)
    im = axes[0].pcolormesh(lon, lat, np.angle(psi), cmap='twilight', vmin=-np.pi, vmax=np.pi, rasterized=True)
    for name, points in loops(400).items():
        if name not in ('north_small', 'south_small', 'both_complement'):
            continue
        longitude = np.degrees(np.arctan2(points[:, 1], points[:, 0]))
        latitude = np.degrees(np.arcsin(points[:, 2]))
        jumps = np.where(np.abs(np.diff(longitude)) > 180)[0]+1
        for indices in np.split(np.arange(len(points)), jumps):
            axes[0].plot(longitude[indices], latitude[indices], color='white', linewidth=2)
    axes[0].text(0, 84, '+z core: ψ=0, W=+1', ha='center', va='center', bbox={'facecolor': 'white', 'alpha': .9, 'edgecolor': 'none'})
    axes[0].text(0, -84, '−z core: ψ=0, W=−1', ha='center', va='center', bbox={'facecolor': 'white', 'alpha': .9, 'edgecolor': 'none'})
    axes[0].set(xlabel='Longitude (°)', ylabel='Latitude (°)', title='Right vortex: √(3/8π) (x + iy)')
    fig.colorbar(im, ax=axes[0], label='Phase (rad)', shrink=.7, ticks=[-np.pi, 0, np.pi])
    x = np.arange(3)
    names = ['north_small', 'south_small', 'both_complement']
    for idx, ncount in enumerate(result['sample_counts']):
        vals = [next(r['sphere_interpolated_winding'] for r in result['loops'] if r['sample_count'] == ncount and r['label'] == 'vortex_right' and r['loop'] == name) for name in names]
        axes[1].plot(x+(idx-1)*.04, vals, 'o', markersize=9-idx*2, label=f'N={ncount:,}')
    axes[1].plot(x, [1, -1, 0], 'kx', markersize=12, label='Analytic')
    axes[1].set(xticks=x, xticklabels=['North cap', 'South cap', 'Both-core domain'], ylabel='W = ∮ dχ / 2π', ylim=(-1.35, 1.35), title='Winding reconstructed from sphere samples')
    axes[1].axhline(0, color='gray', linewidth=.8)
    axes[1].legend(loc='upper right', fontsize=9)
    fig.suptitle('Phase defects create quantized winding', fontsize=19)
    fig.supxlabel('Local loops use outward surface orientation. The both-core domain is the complement of the small +x cap; its boundary is reversed.', fontsize=10)
    save(fig, '04_defects_quantized_winding')

    fig, axes = plt.subplots(2, 1, figsize=(12, 7), gridspec_kw={'height_ratios': [1, 1.8]}, layout='constrained')
    table_rows = []
    for label in ('vortex_right', 'vortex_left'):
        s = states[label]
        ws = [next(r['winding'] for r in result['loops'] if r['sample_count'] == count and r['label'] == label and r['loop'] == name) for name in ('north_small', 'south_small')]
        table_rows.append([NAMES[label], f"{s['A']:.9f}", *[f'{v:.2e}' for v in s['B']], f"{s['M']:.9f}", f"{s['orientation_vector'][2]:+.6f}", *[f'{v:+.0f}' for v in ws]])
    axes[0].axis('off')
    table = axes[0].table(cellText=table_rows, colLabels=['State', 'E', 'px', 'py', 'pz', 'M', 'H_z', 'W north', 'W south'], loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 2.1)
    for label, color, marker in [('vortex_right', BLUE, 'o'), ('vortex_left', ORANGE, 'x')]:
        powers = states[label]['rho_power']
        axes[1].semilogy([int(l) for l in powers], list(powers.values()), marker+'-', color=color, label=NAMES[label])
    axes[1].set(xlabel='Spherical harmonic degree ℓ', ylabel='Density angular power Pℓ', title='Identical amplitude multipoles; opposite phase orientation')
    axes[1].legend()
    axes[1].grid(alpha=.2)
    pair = next(p for p in result['pairs'] if p['sample_count'] == count and p['left'] == 'vortex_right')
    fig.suptitle('Opposite handedness, identical four-momentum', fontsize=19)
    fig.supxlabel(f"N={count:,}; amplitude L² distance={pair['amplitude_l2_distance']:.2e}; current correlation={pair['current_correlation']:.6f}. H_z is orientation relative to +z.", fontsize=11)
    save(fig, '05_opposite_handedness')

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), layout='constrained')
    for ax, labels_pair, probe in ((axes[0], ('smooth_plus', 'smooth_minus'), 'smooth_plus'), (axes[1], ('vortex_right', 'vortex_left'), 'vortex_right')):
        for idx, label in enumerate(labels_pair):
            r = responses[label, probe]
            values = [r['amplitude_response'], r['overlap_magnitude_squared']]
            bars = ax.bar(np.arange(2)+(idx-.5)*.32, values, width=.32, color=[BLUE, ORANGE][idx], label=NAMES[label])
            ax.bar_label(bars, fmt='%.5f', padding=4, fontsize=10)
        ax.set(xticks=[0, 1], xticklabels=['Amplitude-only detector', 'Phase-sensitive |C|²'], ylabel='Response (continuum norm = 1)', ylim=(0, 1.22), title=f'Fixed probe: {NAMES[probe]}')
        ax.legend(loc='upper center', fontsize=9)
    fig.suptitle('Amplitude-blind equality, phase-sensitive distinction', fontsize=18)
    fig.supxlabel('One unchanged probe per panel. Smooth contrast → 1 − [sin(4)/4]²; vortex contrast → 1. No dynamics or direct stored-phase readout.', fontsize=10)
    save(fig, '06_phase_sensitive_interaction')
    return files
