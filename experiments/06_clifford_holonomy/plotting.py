"""Six figures drawn only from recorded Experiment 06 measurements."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


def make_figures(r,output):
    target = output/'figures'
    target.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'figure.facecolor':'white','savefig.facecolor':'white'})
    files = []
    def save(fig,stem):
        for ext in ('png','svg'):
            path = target/f'{stem}.{ext}'
            fig.savefig(path,dpi=170,bbox_inches='tight')
            files.append(path.relative_to(output).as_posix())
        plt.close(fig)
    diagonal = [x for x in r['order_sweep'] if x['a'] == x['b']]
    e = np.array([x['a'] for x in diagonal])
    fig,ax = plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    fig.suptitle('Scalar phase commutes; orientation does not')
    ax[0].plot(e,[x['order_difference'] for x in diagonal],label='Lorentz orientation')
    scalar = [x for x in r['scalar'][:31**2] if x['a'] == x['b']]
    ax[0].plot(e,[x['order_difference'] for x in scalar],label='Scalar U(1)',ls='--')
    ax[0].set(xlabel='Equal parameters a = b (dimensionless)',ylabel='Order difference (Frobenius / scalar absolute)',xscale='log')
    ax[0].legend()
    values = np.array([x['order_difference'] for x in r['order_sweep']]).reshape(31,31)
    mesh = ax[1].pcolormesh(e,e,values,norm=LogNorm(),shading='auto',cmap='viridis')
    ax[1].set(xlabel='b (dimensionless)',ylabel='a (dimensionless)',xscale='log',yscale='log')
    fig.colorbar(mesh,ax=ax[1],label=r'$\|U_x U_y-U_y U_x\|_F$')
    save(fig,'01_order_sensitivity')

    loops = r['loop_sweep']
    fig,ax = plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    fig.suptitle('Zero net increments can retain holonomy')
    ax[0].plot(e,[x['holonomy_norm'] for x in loops],label='Lorentz loop')
    ax[0].plot(e,[x['scalar_loop_residual'] for x in loops],ls='--',label='Scalar phase loop (roundoff)')
    ax[0].set(xlabel=r'$\epsilon$ (dimensionless)',ylabel='Distance from identity',xscale='log')
    ax[0].legend()
    ax[1].loglog(e,[x['holonomy_norm'] for x in loops],label=r'$\|H-I\|_F$')
    ax[1].loglog(e,np.sqrt(2)*e**2,'--',label=r'Leading $\sqrt{2}\,\epsilon^2$')
    ax[1].set(xlabel=r'$\epsilon$ (dimensionless)',ylabel='Lorentz distance from identity')
    ax[1].legend()
    save(fig,'02_zero_sum_holonomy')

    fig,ax = plt.subplots(2,2,figsize=(12,8),layout='constrained')
    fig.suptitle('Small-loop holonomy approaches a spatial rotation generator')
    ax[0,0].loglog(e,[x['Jz'] for x in loops],label='Jz coefficient of log(H)')
    ax[0,0].loglog(e,e**2,'--',label=r'$\epsilon^2$')
    ax[0,0].set(ylabel='Rotation coefficient')
    ax[0,0].legend()
    ax[0,1].loglog(e,[abs(x['Kx']) for x in loops],label='|Kx| (Kx < 0)')
    ax[0,1].loglog(e,[abs(x['Ky']) for x in loops],ls=':',lw=3,label='|Ky| (Ky > 0)')
    ax[0,1].loglog(e,e**3/2,'--',label=r'$\epsilon^3/2$')
    ax[0,1].set(ylabel='Boost coefficient magnitude')
    ax[0,1].legend()
    for key in ('Jx','Jy','Kz'):
        ax[1,0].plot(e,[x[key] for x in loops],label=key,ls={'Jx':'-','Jy':'--','Kz':':' }[key])
    ax[1,0].set(xscale='log',ylabel='Other signed coefficients (zero control)',ylim=(-1e-12,1e-12))
    ax[1,0].legend()
    small = r['small_loops']
    ax[1,1].loglog([x['epsilon'] for x in small],[x['normalized_generator_error'] for x in small],'o-',label=r'$\|(H-I)/\epsilon^2-J_z\|_F$')
    ax[1,1].loglog(e,e,'--',label=r'Leading $\epsilon$')
    ax[1,1].set(ylabel='Normalized generator error')
    ax[1,1].legend()
    for a in ax.flat:
        a.set_xlabel(r'$\epsilon$ (dimensionless)')
    save(fig,'03_generator_convergence')

    fig,ax = plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    fig.suptitle('Holonomy axis follows the cross product of directions')
    rows = r['directions']
    expected = np.array([x['expected_vector'] for x in rows])
    measured = np.array([x['measured_vector'] for x in rows])
    for i,label in enumerate('xyz'):
        ax[0].scatter(expected[:,i],measured[:,i],s=18,alpha=.65,label=f'J{label} component')
    ax[0].plot([-1,1],[-1,1],'k--',lw=1,label='Exact prediction')
    ax[0].set(xlabel='Component of n1 × n2',ylabel='Projected commutator component')
    ax[0].legend()
    expected_mag = [x['cross_magnitude'] for x in rows]
    ax[1].scatter(expected_mag,[x['measured_magnitude'] for x in rows],label='Exact commutator',s=25)
    ax[1].scatter(expected_mag,[np.linalg.norm(x['loop_normalized_rotation']) for x in rows],label=r'log(H) rotation / $\epsilon^2$, $\epsilon=.01$',marker='+')
    ax[1].scatter([0,1],[rows[0]['measured_magnitude'],rows[2]['measured_magnitude']],marker='s',s=80,facecolors='none',edgecolors='black',label='Parallel / perpendicular controls')
    ax[1].plot([0,1],[0,1],'k--',lw=1)
    ax[1].set(xlabel='|n1 × n2|',ylabel='Rotation coefficient-vector magnitude')
    ax[1].legend(loc='upper left',fontsize=8)
    save(fig,'04_direction_cross_product')

    fig,ax = plt.subplots(figsize=(8.5,6),layout='constrained')
    fig.suptitle('Same directional totals, different ordered history')
    d = np.array(r['history_distances'])
    mesh = ax.imshow(d,cmap='magma',vmin=0)
    labels = ['S1: X Y X⁻¹ Y⁻¹','S2: Y X Y⁻¹ X⁻¹','S3: X X⁻¹ Y Y⁻¹','S4: X Y Y⁻¹ X⁻¹']
    ax.set_xticks(range(4),['S1','S2','S3','S4'])
    ax.set_yticks(range(4),labels)
    for i in range(4):
        for j in range(4):
            ax.text(j,i,f'{d[i,j]:.3g}',ha='center',va='center',color='black' if d[i,j] > .75*d.max() else 'white')
    ax.set_xlabel('PROJECT INTERPRETATION / TOY MAPPING\nκ = 1.5, d = 0.2; all directional totals = 0')
    fig.colorbar(mesh,ax=ax,label=r'$D_{ij}=\|R_i-R_j\|_F$')
    save(fig,'05_history_distances')

    fig,ax = plt.subplots(figsize=(10,4.8),layout='constrained')
    fig.suptitle('Vector orientation returns after 2pi')
    ax.plot([x['theta_over_pi'] for x in r['rotation_sweep']],[x['identity_distance'] for x in r['rotation_sweep']],label=r'$\|\exp(\theta J_z)-I\|_F$')
    ax.scatter([x['theta_over_pi'] for x in r['rotation_controls']],[x['identity_distance'] for x in r['rotation_controls']],color='#bc442a',zorder=3,label='0, π, 2π, 4π controls')
    ax.set(xlabel='Rotation parameter θ',ylabel='Frobenius distance from identity',xticks=[0,1,2,3,4],xticklabels=['0','π','2π','3π','4π'])
    ax.text(.5,.90,'This is NOT spinor behavior.',transform=ax.transAxes,ha='center',fontweight='bold')
    ax.legend(loc='upper right')
    save(fig,'06_vector_rotation_return')
    return files
