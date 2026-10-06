"""Evidence plots and a self-contained scientific report for Experiment 08."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

AREA = 4*np.pi


def plot_results(output, r, arrays):
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'figure.dpi': 120})
    directory = output/'figures'
    directory.mkdir()
    paths = []

    def save(fig, stem):
        fig.tight_layout()
        for suffix in ('png', 'svg'):
            path = directory/f'{stem}.{suffix}'
            fig.savefig(path, dpi=160, bbox_inches='tight')
            paths.append(f'figures/{path.name}')
        plt.close(fig)

    finest = max(x['N'] for x in r['final_states'])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    rows = [x for x in r['baseline'] if x['N']==finest]
    ax.plot([x['amplitude'] for x in rows], [x['M'] for x in rows], lw=2.5)
    ax.set(xlabel='Isotropic amplitude c0', ylabel='Invariant mass M',
           title='Directional mass alone is continuous')
    ax.text(.04, .83, 'M = 4π c0\nNo smallest positive mass', transform=ax.transAxes)
    ax.grid(alpha=.2)
    save(fig, '01_continuous_mass')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    selected = ['dipole', 'q_z', 'mixed_low', 'random_1']
    for name in selected:
        rows = [x for x in r['trajectories'] if x['run']==f'diffusion_{finest}' and x['initial']==name]
        axes[0].semilogy([x['time'] for x in rows],
                        [max(sum(x[f'centered_P{k}'] for k in range(1, 7)), 1e-30) for x in rows], label=name)
    rows = [x for x in r['trajectories'] if x['run']==f'diffusion_{finest}' and x['initial']=='mixed_low']
    for ell in (1, 2, 3, 4):
        axes[1].semilogy([x['time'] for x in rows], [max(x[f'centered_P{ell}'], 1e-30) for x in rows], label=f'l={ell}')
    axes[0].set(ylabel='Total non-monopole power', title='Several initial patterns')
    axes[1].set(ylabel='Mean-subtracted P_l', title='Mixed low-order pattern')
    for ax in axes:
        ax.set_xlabel('Surface evolution time')
        ax.legend()
        ax.grid(alpha=.2)
    fig.suptitle('Surface dynamics from several initial patterns')
    save(fig, '02_surface_diffusion')

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), subplot_kw={'projection':'mollweide'})
    n = arrays[f'directions_{finest}']
    lon = np.arctan2(n[:, 1], n[:, 0])
    lat = np.arcsin(n[:, 2])
    for ax, rule in zip(axes, ('diffusion', 'cubic')):
        values = arrays[f'{rule}_{finest}'][:, 0]
        mappable = ax.scatter(lon, lat, c=values, vmin=0, vmax=2, s=5, cmap='viridis', rasterized=True)
        ax.set_title(f'{rule.capitalize()}: isotropic ρ = 1')
        ax.grid(alpha=.2)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
    fig.suptitle('Stable directional surface patterns — one angular shape family')
    fig.colorbar(mappable, ax=axes, orientation='horizontal', shrink=.55, pad=.15, label='Directional density ρ (shared scale)')
    # Colorbar spans both axes; manual margins avoid tight_layout's incompatible-axes warning.
    for suffix in ('png', 'svg'):
        path = directory/f'03_stable_patterns.{suffix}'
        fig.savefig(path, dpi=160, bbox_inches='tight')
        paths.append(f'figures/{path.name}')
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    rows = [x for x in r['final_states'] if x['N']==finest]
    labels = [x['initial'] for x in rows if x['rule']=='diffusion']
    matrix = np.array([[next(x['convergence_time'] for x in rows if x['initial']==label and x['rule']==rule)
                        for rule in ('diffusion','cubic')] for label in labels])
    im = ax.imshow(matrix, aspect='auto', cmap='Blues', vmin=0)
    for i in range(len(labels)):
        for j in range(2):
            ax.text(j, i, f'isotropic · t={matrix[i,j]:.1f}', ha='center', va='center',
                    color='white' if matrix[i,j] > matrix.max()*.6 else 'black')
    ax.set_yticks(range(len(labels)), labels)
    ax.set_xticks([0,1], ['Diffusion', 'Diffusion + cubic reaction'])
    ax.set_title('Initial conditions → final state families\nAll primary starts have A(0) = 4π')
    fig.colorbar(im, ax=ax, label='First sustained convergence time')
    save(fig, '04_initial_to_final')

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    scales = np.linspace(0,2,201)
    axes[0].plot(scales, AREA*scales, label='Stable constants: M=4π c')
    axes[0].set(xlabel='Conserved mean density c', ylabel='Stable mass', title='Diffusion: continuous stable family')
    params = sorted({(x['a']/x['b'], x['M']) for x in r['parameters'] if x['initial']=='isotropic'})
    axes[1].plot([x[0] for x in params], [x[1] for x in params], 'o', label='Tested parameter grid')
    ratio = np.linspace(2/3,1.5,201)
    axes[1].plot(ratio, AREA*np.sqrt(ratio), label='M=4π √(a/b)')
    axes[1].set(xlabel='Reaction coefficient ratio a/b', title='Cubic: one positive mass at fixed a,b')
    for ax in axes:
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    fig.suptitle('Stable-state mass values — no discrete angular spectrum')
    save(fig, '05_stable_mass_values')

    fig, ax = plt.subplots(figsize=(8, 4.5))
    for rule in ('diffusion','cubic'):
        rows = [x for x in r['scaling'] if x['N']==finest and x['rule']==rule]
        ax.plot([x['scale'] for x in rows], [x['M'] for x in rows], 'o-', label=rule)
    ax.set(xlabel='Starting multiplier of evolved ρ*', ylabel='Final invariant mass', title='Scaling test')
    ax.legend()
    ax.grid(alpha=.2)
    save(fig, '06_scaling_test')

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    resolutions = sorted({x['N'] for x in r['final_states']})
    for rule in ('diffusion','cubic'):
        groups = [[x for x in r['final_states'] if x['N']==N and x['rule']==rule] for N in resolutions]
        axes[0,0].plot(resolutions, [np.mean([x['M'] for x in g]) for g in groups], 'o-', label=rule)
        axes[0,1].loglog(resolutions, [max(abs(x['M']-AREA) for x in g) for g in groups], 'o-', label=rule)
    axes[0,0].set(ylabel='Primary final M', title='One mass at chosen initial/parameter scale')
    axes[0,0].set_ylim(0, 14)
    axes[0,0].ticklabel_format(axis='y', useOffset=False)
    axes[0,1].set(ylabel='Maximum |M − 4π|', title='Mass residual')
    axes[1,0].loglog(resolutions, [max(x['relative_error'] for x in r['decay_rates'] if x['N']==N) for N in resolutions], 'o-', label='Decay calibration')
    axes[1,0].loglog(resolutions, [x['raw_power_distance'] for x in r['rotations']], 's-', label='Rotated-control power distance')
    axes[1,0].set(ylabel='Error / diagnostic distance', title='Angular discretization improves')
    axes[1,1].loglog(resolutions, [max(x['max_A_drift'] for x in r['final_states'] if x['N']==N and x['rule']=='diffusion') for N in resolutions], 'o-', label='Conservation roundoff')
    axes[1,1].set(ylabel='Maximum |A(t) − A(0)|', title='Exact flux conservation; floating-point residual')
    for ax in axes.ravel():
        ax.set_xlabel('Number of equal-area cells N')
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    fig.suptitle('Resolution convergence — no qualifying mass gap at any N')
    save(fig, '07_resolution_convergence')

    fig, axes = plt.subplots(1,2,figsize=(10,4.5))
    for m_kind in ('zonal','sectoral'):
        rows = [x for x in r['decay_rates'] if x['N']==finest and
                (x['m']==0 if m_kind=='zonal' else x['m']==x['ell'])]
        axes[0].plot([x['ell'] for x in rows], [x['measured_rate'] for x in rows], 'o-', label=m_kind)
    ell = np.arange(1,5)
    axes[0].plot(ell, .2*ell*(ell+1), 'k--', label='D l(l+1)')
    axes[0].set(xlabel='Angular degree l', ylabel='Amplitude decay rate', title='Diffusion eigenmode calibration')
    for rule in ('diffusion','cubic'):
        rows = [x for x in r['time_refinement'] if x['rule']==rule]
        axes[1].loglog([x['dt'] for x in rows], [x['reference_L2'] for x in rows], 'o-', label=rule)
    axes[1].set(xlabel='Timestep', ylabel='L2 error vs dt=0.00625 at t=1', title='Independent time refinement')
    for ax in axes:
        ax.legend()
        ax.grid(alpha=.2)
    save(fig, '08_decay_and_time_calibration')
    return paths


def report(r):
    finest = max(x['N'] for x in r['final_states'])
    rows = [x for x in r['final_states'] if x['N']==finest]
    out = ['# Experiment 08 — Stable Directional Modes', '',
        'The sphere is an effective directional state space. This experiment makes no claim about literal particle interior structure.', '',
        f"**Status: {', '.join(r['classification'])}.** No nontrivial stable angular pattern or qualifying mass gap was found.", '',
        '## Equations, assumptions and numerical method', '',
        '`rho_t = D Delta_S2 rho` is the smoothness-only negative control. It conserves A and preserves positivity. B and M are not conserved: the continuum dipole decays at 2D, so M approaches A.', '',
        '`rho_t = D Delta_S2 rho + a rho - b rho^3`, with D,a,b>0, adds one standard local growth/saturation term to test whether an amplitude preference also stabilizes angular structure. It preserves positivity but does not conserve A: dA/dt = a A - b integral(rho^3). No coefficient was fit to a mass spacing.', '',
        'Main D=0.2, a=b=1. Radius=1; c=1; dOmega weights sum to 4π. Primary initial A=4π. The 27-point parameter grid uses D={0.16,0.2,0.24}, a,b={0.8,1,1.2}, with all eleven initial patterns at N=512.', '',
        'The local finite-volume grid uses z=cos(theta) and periodic phi, with N=16×32=512, 32×64=2048, 70×140=9800. Neighbor face fluxes use (1-z_face²)/dz²; azimuth rates use 1/[(1-z_mid²)dphi²]. Polar face flux is zero. The symmetric matrix has nonnegative off-diagonal entries and zero row/column sums. The midpoint polar approximation is checked by zonal and sectoral harmonic decay, not assumed rotationally exact.', '',
        'Diffusion uses backward Euler: (I-dt D L)rho_next=rho. Its M-matrix inverse preserves nonnegativity and constants. The cubic reaction uses its exact scalar positive flow in two half steps around diffusion. Overall time accuracy is first order; dt=0.05 for main runs, dt=0.002 for decay calibration. Separate dt={0.1,0.05,0.025,0.0125} comparisons use dt=0.00625 at t=1 as reference. No density clipping, timestep renormalization, or mass normalization is performed.', '',
        '## Initial conditions and stability', '',
        'Isotropic, dipole (1+0.5 n_x), q_z (1+0.8 q_z), q_xy (1+0.4 q_xy), mixed l=2 (1+0.8 q_z+0.4 q_xy), l=3 (1+0.5 P_3(n_z)), mixed low order (1+0.5 n_x+0.8 q_z), deterministic random seeds 1–3, and rotated q_z (axis x). Here q_z=(3n_z²−1)/2 and q_xy=n_x²−n_y². Random fields are bounded sums of directional polynomials of degrees 1–4. Only the primary initial fields are normalized to A=4π.', '',
        'Convergence requires five consecutive diagnostic intervals (each 0.5 time units) with weighted L2 field-change rate <1e-7, semidiscrete RHS L2 <1e-7, relative RHS L2/||rho|| <1e-7 for positive states, and every A, B component, |B|, M, L2, anisotropy, raw/centered P_l derivative <1e-7. The maximum horizon is 80. Exact zero is checked separately: stationary does not imply stable. Small positive starts from 1e-8 to 0.1 demonstrate departure from cubic vacuum. No periodic states are asserted.', '',
        'Both rules are gradient flows. Diffusion decreases the Dirichlet energy; cubic reaction-diffusion decreases integral[D|grad rho|²/2 − a rho²/2 + b rho⁴/4]. A nonstationary exact periodic orbit cannot dissipate energy and recur.', '',
        '## Final stable families and invariant masses', '',
        'All primary states converge to the same isotropic shape. Complete-link clustering is applied separately to mass, P_0..P_6, and full weighted L2 state distance (absolute thresholds 1e-5). All ordered pair distances are saved. Rotational invariance of P_l is necessary but not sufficient for equivalence; the explicit q_z→q_x control is a known analytic rotation, with quadrature errors measured. Final isotropic states need no alignment.', '',
        '| Rule / representative at finest N | A | Bx | By | Bz | M | Full L2 |',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for rule in ('diffusion','cubic'):
        x = next(x for x in rows if x['rule']==rule and x['initial']=='isotropic')
        out.append(f"| {rule} | {x['A']:.12g} | {x['Bx']:.3g} | {x['By']:.3g} | {x['Bz']:.3g} | {x['M']:.12g} | {x['L2']:.12g} |")
    out += ['', 'Continuum families: diffusion has rho=c for every c≥0, A=M=4πc, B=0, ||rho||₂=√(4π)c. Cubic has one stable nonnegative positive state rho=√(a/b), A=M=4π√(a/b), B=0, ||rho||₂=√(4πa/b). Its vacuum has A=B=M=0 but is unstable for a>0.', '',
        'For a positive stationary cubic solution, the minimum satisfies rho_min≥√(a/b), while the maximum satisfies rho_max≤√(a/b). The strong maximum principle makes any nonzero nonnegative stationary solution positive on the connected sphere; therefore it is constant. The same extrema argument holds for the connected positive-weight grid. This rules out hidden positive stationary angular families for this particular equation, beyond the finite set of starts.', '',
        '### Harmonic powers', '',
        'Continuum isotropic P0=4πc² and P_l=0 for l>0. Raw midpoint quadrature can give small even-degree leakage for a constant; it is retained and separately compared to mean-subtracted power. This is quadrature error, not persistent angular structure.', '',
        '| N | P0 (diffusion isotropic) | P1 | P2 | P3 | P4 | P5 | P6 |',
        '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for x in r['final_states']:
        if x['rule']=='diffusion' and x['initial']=='isotropic':
            out.append('| '+str(x['N'])+' | '+' | '.join(f"{x[f'P{k}']:.5g}" for k in range(7))+' |')
    out += ['', '### Scale, parameter and resolution controls', '',
        'Scale factors 0.25,0.5,0.75,1,1.25,1.5,2 multiply an actually evolved rho_star. Diffusion retains the scaled copies; cubic returns every positive scaled start to its preferred amplitude. Neither selects multiple angular families.', '',
        '| Starting multiplier | Diffusion final M | Cubic final M |', '| ---: | ---: | ---: |']
    for s in (.25,.5,.75,1.,1.25,1.5,2.):
        x = [next(x for x in r['scaling'] if x['N']==finest and x['rule']==rule and x['scale']==s) for rule in ('diffusion','cubic')]
        out.append(f"| {s:g} | {x[0]['M']:.10g} | {x[1]['M']:.10g} |")
    p = r['parameters']
    out += ['', f"All {len(p)} parameter-grid runs converged: {all(x['converged'] for x in p)}. Observed positive masses range from {min(x['M'] for x in p):.10g} to {max(x['M'] for x in p):.10g}. They track the continuous coefficient scale 4π√(a/b); D changes relaxation, not the constant equilibrium.", '',
        '| N | Max main absolute mass error | Max diffusion A drift | Max decay relative error | Max final anisotropy L2 |',
        '| ---: | ---: | ---: | ---: | ---: |']
    for N in sorted({x['N'] for x in r['final_states']}):
        group = [x for x in r['final_states'] if x['N']==N]
        out.append(f"| {N} | {max(abs(x['M']-AREA) for x in group):.4g} | {max(x['max_A_drift'] for x in group if x['rule']=='diffusion'):.4g} | {max(x['relative_error'] for x in r['decay_rates'] if x['N']==N):.4g} | {max(x['anisotropy_L2'] for x in group):.4g} |")
    out += ['', 'Conservation is exact algebraically; accumulated solver roundoff need not decrease with N. Mass errors likewise reach the stopping/roundoff floor. Angular decay and rotation/quadrature errors refine. No nonzero gap is plotted versus N because none qualifies at any tested N. Final state arrays permit direct inspection; convergence to the same analytic constant supplies a common-grid-independent shape reference.', '',
        '## Plain answers', '',
        'A. Directional mass alone has **no gap**: M=4πc can approach zero continuously.',
        'B. The simplest dynamics selects **isotropy**, retaining the conserved amplitude.',
        'C. **No multiple angular shape families** were found for either rule; diffusion has a continuous amplitude family.',
        'D. **No discrete angular mass spectrum**. Cubic has one positive attractor at a fixed, chosen coefficient scale.',
        'E. Arbitrary amplitude scaling **survives diffusion**, and **does not survive cubic reaction** at fixed a,b.',
        'F. Diffusion has **no smallest nonzero stable mass**. Cubic has one positive stable mass at fixed coefficients, but its zero equilibrium is unstable; this is classified as **single attractor**, not a qualifying mass gap.',
        'G. **No qualifying apparent gap** exists to survive refinement. The cubic single-attractor mass converges across N.',
        'H. Relaxation and amplitude selection follow the **chosen dynamics in the continuum**. Discrete Laplacian decay rates are not mass levels; finite-grid leakage is measured.',
        'I. **Yes**, any assigned m=M[rho] can enter `(Box+m²)phi=0` and `(i gamma^mu partial_mu−m)psi=0` in c=hbar=1, without modifying those standard equations. This is parameter assignment, not a derivation of either field equation.', '',
        '## Interpretation and limitations', '',
        'PASS-B applies to the continuous isotropic amplitude family of diffusion; PASS-C applies to one isotropic attractor at fixed A (diffusion) or fixed a,b (cubic). PASS-A is not supported. PASS-D is not established: the one added nonlinearity also fails to support stable angular structure. The tested rules provide no claim about the Standard Model, Yang–Mills, physical momenta of directional arrows, or literal particle substructure. Stable directional patterns must precede mass assignment; no target spectrum was used to design the rule. Implementation stops after Experiment 08.', '',
        '## Verification', '']
    out += [f"- {key}: {'PASS' if value else 'FAIL'}" for key, value in r['checks'].items()]
    out += ['', '## Artifacts', '',
        'Full measurements: final_states.csv, trajectories.csv, baseline.csv, scaling.csv, vacuum_scan.csv, parameters.csv, pairs.csv, decay_rates.csv, decay_traces.csv, rotations.csv, time_refinement.csv. Raw and mean-subtracted spectra through l=6 are recorded. states.npz stores primary initial densities, directions, and every final ensemble; column order follows the matching CSV rows (primary initial order follows final_states.csv). summary.json retains parameters, checks, source hashes and compact results.', '']
    for stem in ('01_continuous_mass','02_surface_diffusion','03_stable_patterns','04_initial_to_final',
                 '05_stable_mass_values','06_scaling_test','07_resolution_convergence','08_decay_and_time_calibration'):
        out.append(f'- [{stem}](figures/{stem}.png) (also SVG)')
    # Keep the A–I answers as separate paragraphs in rendered Markdown.
    return '\n'.join(('\n'+line if len(line)>2 and line[0] in 'ABCDEFGHI' and line[1:3]=='. ' else line)
                     for line in out)+'\n'
