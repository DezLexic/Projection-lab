"""Measured Experiment 07 figures; exact zero residuals stay visible as zero."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, GREEN = '#2459a6', '#c35a16', '#16806a'


def make_figures(r, output):
    folder = output/'figures'
    folder.mkdir()
    paths = []
    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False,
                         'axes.spines.right': False, 'svg.fonttype': 'none'})

    def start(title):
        fig, ax = plt.subplots(figsize=(10, 6))
        fig.suptitle(r['title'], fontsize=13, y=.98)
        ax.set_title(title, fontsize=13, pad=18)
        ax.grid(alpha=.18)
        return fig, ax

    def angle_axis(ax):
        ax.set_xlabel(r'Continuous rotation angle $\theta$ (radians)')
        ax.set_xticks([0,1,2,3,4], ['0', r'$\pi$', r'$2\pi$', r'$3\pi$', r'$4\pi$'])
        ax.set_xlim(0,4)
        for x in (0,2,4):
            ax.axvline(x,color='#777777',lw=.8,ls=':')

    def save(fig,name,note):
        fig.text(.5,.035,note,ha='center',va='bottom',fontsize=10,color='#374151')
        fig.tight_layout(rect=(0,.10,1,.93))
        for suffix in ('png','svg'):
            path = folder/f'{name}.{suffix}'
            fig.savefig(path,dpi=170,facecolor='white')
            paths.append(path.relative_to(output).as_posix())
        plt.close(fig)

    fig,ax = start('Same vector orientation, different lifted state')
    rows = r['rotation_sweep']
    theta = [x['theta_over_pi'] for x in rows]
    for key,label,color,style in [('vector',r'$\|\Lambda(\theta)-I_4\|_F$',BLUE,'-'),
            ('spin_plus',r'$\|S(\theta)-I_2\|_F$',ORANGE,'-'),
            ('spin_minus',r'$\|S(\theta)+I_2\|_F$',GREEN,'--')]:
        ax.plot(theta,[x[key] for x in rows],label=label,color=color,ls=style,lw=2)
    angle_axis(ax)
    ax.set_ylabel('Matrix distance (Frobenius norm)')
    ax.legend(loc='upper right',fontsize=10)
    save(fig,'01_vector_and_lift','At 2π: Λ = I₄, S = −I₂.     At 4π: Λ = I₄, S = +I₂.')

    fig,ax = start('S and −S produce the same Lorentz transformation')
    errors = np.array([x['sign_error'] for x in r['covering']])
    ax.scatter(np.arange(len(errors)),errors,color=BLUE,s=16,zorder=3)
    ax.set_ylim(-1e-16,1e-15)
    ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    ax.set_xlabel('Deterministic test index: identity, boosts, rotations, random SL(2,C)')
    ax.set_ylabel(r'$\|\Lambda(S)-\Lambda(-S)\|_F$')
    save(fig,'02_covering_sign',f'{len(errors)} tests; maximum = {max(errors):.3e}. Exact zeros are plotted without a log floor.')

    fig,ax = start('Vector observable returns after 2π while spinor sign does not')
    rows = [x for x in r['spinor_sweep'] if x['state']=='generic']
    ax.plot(theta,[x['spinor_distance'] for x in rows],color=ORANGE,lw=2,label=r'$\|\psi(\theta)-\psi(0)\|_2$')
    ax.plot(theta,[x['vector_distance'] for x in rows],color=BLUE,lw=2,label=r'$\|n(\theta)-n(0)\|_2$')
    angle_axis(ax)
    ax.set_ylabel('Euclidean distance from initial state / orientation')
    ax.legend(loc='upper right',fontsize=10)
    save(fig,'03_spinor_and_observable','Generic ψ₀ = (√0.3, √0.7 exp(0.6i)); nᵢ = ψ†σᵢψ / ψ†ψ. No particle-spin identification.')

    fig,ax = start('Relative sign is visible through interference')
    rows = r['interference']
    for key,label,color in [('plus',r'$I_+=\cos^2(\theta/4)$',BLUE),('minus',r'$I_-=\sin^2(\theta/4)$',ORANGE)]:
        ax.plot(theta,[x[f'analytic_{key}'] for x in rows],color=color,lw=2,label=label)
        ax.scatter(theta[::40],[x[key] for x in rows[::40]],facecolors='none',edgecolors=color,s=35,
                   label=f'Numerical {key}',zorder=3)
    angle_axis(ax)
    ax.set_ylabel('Normalized coherent recombination diagnostic')
    ax.legend(loc='center right',fontsize=10)
    save(fig,'04_relative_interference','Mathematical coherent-branch diagnostic with ψ₀ = (1, 0); not a new physical experiment proposal.')

    fig,ax = start('Experiment 06 holonomy and its spin lift\ndescribe the same Lorentz motion')
    rows = r['holonomy']
    points = ax.scatter([max(abs(x['a']),abs(x['b'])) for x in rows], [x['mismatch'] for x in rows],
                        c=[abs(x['b']) for x in rows],cmap='viridis',s=35,edgecolor='white',linewidth=.4)
    ax.set_xscale('log')
    ax.set_xlabel('Loop strength max(|a|, |b|), dimensionless rapidity')
    ax.set_ylabel(r'$\|\Lambda(H_{\mathrm{spin}})-H_{\mathrm{vector}}\|_F$')
    ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    fig.colorbar(points,ax=ax,label='|b|')
    save(fig,'05_holonomy_lift','Exact four-factor boost products, including finite boost terms. No rotation-only approximation.')

    fig,ax = start('Same Lorentz endpoint, different lifted path endpoint')
    ax.axis('off')
    data = []
    for row, endpoint in zip(r['path_controls'],('+I₂','−I₂','+I₂')):
        data.append([row['path'], 'I₄', endpoint,
                     f"{row['vector_identity']:.2e}",f"{row['expected_spin_error']:.2e}"])
    table = ax.table(cellText=data,colLabels=['Continuous path','Lorentz\nendpoint','Lifted\nendpoint',
        'Vector return\nerror','Expected lift\nerror'],cellLoc='center',loc='center',
        colWidths=[.25,.16,.16,.21,.22])
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    table.scale(1,3.3)
    for (i,j),cell in table.get_celld().items():
        cell.set_edgecolor('white')
        cell.set_facecolor('#dce6f3' if i==0 else ('#fff0dc' if i==2 else '#f0f3f7'))
    save(fig,'06_path_endpoints','512 incremental steps; 32/128/512-step checks retained. Established interpretation: π₁(SO(3)) = ℤ₂.')
    return paths
