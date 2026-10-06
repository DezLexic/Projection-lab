"""Measured interaction responses and residuals; PNG and vector exports."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

COLORS = dict(zip('ABCDEFG', ['#34445b', '#087f8c', '#d76729', '#8051a5', '#34445b', '#087f8c', '#d76729']))
SCALE = (4*np.pi)**2


def make_figures(result, output):
    directory = output/'figures'
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    n = result['sample_counts'][-1]
    rows = [r for r in result['responses'] if r['sample_count'] == n]

    def save(fig, stem):
        for suffix in ('png', 'svg'):
            p = directory/f'{stem}.{suffix}'
            fig.savefig(p, dpi=180, facecolor='white')
            paths.append(p.relative_to(output).as_posix())
        plt.close(fig)

    with plt.rc_context({'font.size': 10, 'font.family': 'DejaVu Sans', 'svg.fonttype': 'none',
                         'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False}):
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout='constrained')
        fig.suptitle('Low-order interaction cannot see hidden angular structure', fontsize=15)
        for col, labels in enumerate(('ABCD', 'EFG')):
            values = [next(r['R_low'] for r in rows if r['label'] == label and r['probe'] == 'z') for label in labels]
            axes[0, col].scatter(list(labels), values, c=[COLORS[x] for x in labels], s=65, zorder=3)
            axes[0, col].axhline(SCALE, color='#999999', ls='--', label='Continuum response')
            axes[0, col].set(ylim=(156, 160), ylabel='Raw response R_low', title=f"{'Rest' if col == 0 else 'Moving'} group | z probe | N={n:,}")
            axes[0, col].legend(loc='upper right')
            axes[1, col].bar(list(labels), np.array(values)-SCALE, color=[COLORS[x] for x in labels])
            axes[1, col].set(ylabel='R_low minus continuum (raw units)', xlabel='State', title='Magnified integration residual (not a signal)')
            axes[1, col].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
            axes[1, col].axhline(0, color='#999999', lw=.8)
        save(fig, '01_low_order_control')

        fig, axes = plt.subplots(1, 2, figsize=(11, 5), layout='constrained', sharey=True)
        fig.suptitle('Quadrupole-sensitive interaction distinguishes identical four-momenta', fontsize=14)
        for ax, labels, title in zip(axes, ('ABCD', 'EFG'), ('Rest group', 'Moving group')):
            for offset, probe, marker in ((-.12, 'z', 'o'), (.12, 'x', 's')):
                measured = [next(r['R_quad'] for r in rows if r['label'] == label and r['probe'] == probe) for label in labels]
                analytic = [next(r['analytic_quad'] for r in rows if r['label'] == label and r['probe'] == probe) for label in labels]
                positions = np.arange(len(labels))+offset
                ax.scatter(positions, measured, marker=marker, s=65, label=f'{probe} probe, measured', zorder=3)
                ax.scatter(positions, analytic, marker='_', s=180, c='#222222', label='Analytic' if probe == 'z' else None, zorder=4)
            ax.axhline(SCALE, ls='--', color='#999999')
            ax.set(xticks=np.arange(len(labels)), xticklabels=list(labels), ylabel='Raw response R_quad', title=title, xlabel='State')
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='outside lower center', ncols=3)
        save(fig, '02_quadrupole_probe')

        fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained', sharex=True, sharey=True)
        fig.suptitle('Interaction signature depends on hidden directional orientation', fontsize=15)
        for row, labels in enumerate(('ABCD', 'EFG')):
            for col, plane in enumerate(('xz', 'yz')):
                ax = axes[row, col]
                for label in labels:
                    data = [r for r in result['sweep'] if r['label'] == label and r['plane'] == plane]
                    ax.plot([r['angle_degrees'] for r in data], [r['R_quad'] for r in data], c=COLORS[label], lw=2, label=label)
                    ax.plot([r['angle_degrees'] for r in data][::8], [r['analytic_quad'] for r in data][::8], ls='none', marker='.', c='#222222', ms=3)
                ax.set(title=f"{'Rest' if row == 0 else 'Moving'} group | {plane} meridian", xlabel='Probe axis angle from +z (degrees)', ylabel='Raw response R_quad', xticks=[0, 45, 90, 135, 180], ylim=(156, 159.7))
                ax.legend(ncols=len(labels), loc='lower center')
                ax.grid(alpha=.15)
        fig.supxlabel('Lines: measured; black dots: analytic. Targets are fixed. This is a response signature, not literal scattering.', fontsize=10)
        save(fig, '03_orientation_signatures')

        fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
        fig.suptitle('Four-momentum differences vanish while interaction differences remain', fontsize=14)
        counts = [r['sample_count'] for r in result['convergence']]
        for key, title, style in [('A', 'max delta E / (4pi)', 'o-'), ('B_vector', 'max norm(delta p) / (4pi)', 's-'),
                                  ('B_magnitude', 'max delta |p| / (4pi)', '^-'), ('M', 'max delta M / (4pi)', 'x--'),
                                  ('R_low', 'max delta R_low / (4pi)^2', 'd-')]:
            scale = SCALE if key == 'R_low' else 4*np.pi
            axes[0].loglog(counts, [r[f'max_delta_{key}']/scale for r in result['convergence']], style, label=title)
        axes[0].set(xlabel='Sphere sample count N', ylabel='Dimensionless residual', title='Matched-group integration errors')
        axes[0].legend(fontsize=8)
        axes[0].grid(alpha=.15)
        axes[1].semilogx(counts, [r['max_delta_R_quad']/SCALE for r in result['convergence']], 'o-', label='Maximum quadrupole contrast')
        axes[1].semilogx(counts, [r['AB_z_signal']/SCALE for r in result['convergence']], 's--', label='A/B, z probe contrast')
        axes[1].axhline(.0096, color='#333333', ls=':', label='Analytic 0.0096')
        axes[1].set(xlabel='Sphere sample count N', ylabel='Response contrast / (4pi)^2', ylim=(0, .012), title='Finite interaction sensitivity')
        axes[1].legend(fontsize=8)
        axes[1].grid(alpha=.15)
        save(fig, '04_convergence')
    return paths
