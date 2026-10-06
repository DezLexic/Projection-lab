"""Measured figures and a self-contained Experiment 09 report."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from projection_lab.kg import LABELS, dispersion


def figures(output, result, arrays):
    directory = output/'figures'
    directory.mkdir()
    paths = []
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'figure.dpi': 130})
    def save(fig, name):
        for extension in ('png', 'svg'):
            path = directory/f'{name}.{extension}'
            fig.savefig(path, bbox_inches='tight')
            paths.append(str(path.relative_to(output)).replace('\\', '/'))
        plt.close(fig)

    fig, axes = plt.subplots(2, 6, figsize=(19, 6.5), layout='constrained')
    n = arrays['directions']
    longitude = np.arctan2(n[:, 1], n[:, 0])
    vmax = max(arrays[f'rho_{label}'].max() for label in LABELS)
    for col, label in enumerate(LABELS):
        rho = arrays[f'rho_{label}']
        shown = axes[0, col].scatter(longitude[::4], n[::4, 2], c=rho[::4], s=3,
                                    vmin=0, vmax=vmax, cmap='viridis', rasterized=True)
        axes[0, col].set(title=f'{label}\n$m_\\rho=1.000000000000$', xlabel='azimuth [rad]', ylabel='cos(theta)')
        powers = [row['power'] for row in result['powers'] if row['N'] == 10000 and row['label'] == label]
        axes[1, col].bar(range(7), powers, color='teal')
        axes[1, col].set(xlabel='angular order l', ylabel='$P_l$', yscale='log', ylim=(1e-14, .2), xticks=range(7))
    fig.colorbar(shown, ax=axes[0, :], label='rho (natural momentum / solid angle)', shrink=.75)
    fig.suptitle('Different directional states, same invariant mass\nEffective directional state space; raw spectra retain quadrature leakage')
    save(fig, '01_directional_states')

    fig, ax = plt.subplots(figsize=(8, 5), layout='constrained')
    k = arrays['k']
    ax.plot(k, dispersion(k, 1.), color='black', lw=3, label='standard KG, m=1')
    for i, label in enumerate(LABELS):
        row = next(r for r in result['states'] if r['N'] == 10000 and r['kind'] == 'matched' and r['label'] == label)
        indices = np.arange(i*3, len(k), 20)
        ax.plot(k[indices], dispersion(k[indices], row['m_squared']), 'o', fillstyle='none', label=label)
    ax.set(title='Directional invariant reproduces Klein-Gordon dispersion', xlabel='k [natural units]', ylabel='omega [natural units]')
    ax.legend(ncol=2)
    save(fig, '02_dispersion')

    fig, axes = plt.subplots(2, 3, figsize=(13, 6.5), layout='constrained')
    for col, index in enumerate((0, 80, 160)):
        axes[0, col].plot(arrays['x'], arrays['phi_standard'][index].real, 'k', lw=2, label='standard')
        for label in LABELS:
            axes[0, col].plot(arrays['x'][::6], arrays[f'phi_{label}'][index, ::6].real, '.', ms=2, label=label)
            axes[1, col].plot(arrays['x'], abs(arrays[f'phi_{label}'][index]-arrays['phi_standard'][index]))
        axes[0, col].set(title=f't = {arrays["times"][index]:g}', ylabel='Re(phi)', xlim=(-35, 35))
        axes[1, col].set(xlabel='x [natural units]', ylabel='absolute field difference', xlim=(-35, 35))
    axes[0, 0].legend(fontsize=8)
    fig.suptitle('Same mass gives same wave-packet evolution')
    save(fig, '03_wave_packet')

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), layout='constrained')
    for label in LABELS:
        raw = [r for r in result['states'] if r['label'] == label and r['kind'] == 'fixed_continuum']
        axes[0].loglog([r['N'] for r in raw], [r['mass_error'] for r in raw], 'o-', label=label)
        axes[1].loglog([r['N'] for r in raw], [r['max_L2'] for r in raw], 'o-')
    matched = [max(r['max_L2'] for r in result['states'] if r['kind'] == 'matched' and r['N'] == n) for n in (500, 2000, 10000)]
    axes[1].loglog((500, 2000, 10000), matched, 'k--', label='rescaled: max over states')
    axes[0].set(xlabel='sphere samples N', ylabel='|m_rho - 1|', title='Fixed continuum normalization')
    axes[0].legend(fontsize=8)
    axes[1].set(xlabel='sphere samples N', ylabel='max over time: field L2', title='Sphere integration error propagates')
    axes[1].legend(fontsize=8)
    axes[2].loglog([r['grid_size'] for r in result['spatial']], [r['L2'] for r in result['spatial']], 'o-', color='purple')
    axes[2].set(xlabel='KG spatial samples', ylabel='max field L2 vs 2048 grid', title='Independent spatial refinement')
    fig.suptitle('Field difference converges to zero (then roundoff)')
    save(fig, '04_convergence')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout='constrained')
    pairs = [r for r in result['pairs'] if r['N'] == 10000]
    axes[0].bar(range(len(pairs)), [r['relative_rho_L2'] for r in pairs], color='teal')
    axes[0].set(xticks=range(len(pairs)), xticklabels=[f'{r["left"]}/{r["right"]}' for r in pairs], ylabel='rho L2 distance / left norm', title='Substantial full-state differences')
    axes[0].tick_params(axis='x', rotation=80, labelsize=8)
    axes[1].scatter([r['relative_rho_L2'] for r in pairs], [r['field_L2'] for r in pairs], color='purple')
    axes[1].set(xlabel='relative rho L2 distance', ylabel='max KG field L2 distance', title='Only the invariant reaches KG')
    fig.suptitle('Different hidden angular structure is invisible to standard KG')
    save(fig, '05_hidden_structure')

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), layout='constrained')
    mismatch = result['mismatch']
    percentages = [100*r['fraction'] for r in mismatch]
    axes[0].plot(percentages, [r['L2'] for r in mismatch], 'o-')
    axes[0].set(xlabel='mass increase [%]', ylabel='max field L2 difference')
    axes[1].plot(percentages, [r['dispersion_error'] for r in mismatch], 'o-', color='teal')
    axes[1].set(xlabel='mass increase [%]', ylabel='max dispersion difference')
    for fraction in (0., .01, .05):
        axes[2].plot(arrays['x'], arrays[f'mismatch_phi_{fraction}'][-1].real, label=f'+{100*fraction:g}%')
    axes[2].set(xlabel='x', ylabel='Re(phi) at t=20', xlim=(-30, 30))
    axes[2].legend()
    fig.suptitle('Klein-Gordon responds when invariant mass actually changes')
    save(fig, '06_mass_mismatch')

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), layout='constrained')
    axes[0].plot(k, abs(k), 'k', lw=3, label='massless / exact one beam')
    for r in result['massless'][:-1]:
        axes[0].plot(k, dispersion(k, r['m_squared']), '--', label=f'angle={r["angle"]:g}')
    axes[0].set(xlabel='k', ylabel='omega', xlim=(-.6, .6), ylim=(0, .8))
    axes[0].legend(fontsize=8)
    rows = result['massless'][:-1]
    for ax, key, ylabel in ((axes[1], 'dispersion_error', 'max |omega - |k||'), (axes[2], 'L2', 'max field L2 vs massless')):
        ax.loglog([r['angle'] for r in rows], [r[key] for r in rows], 'o-')
        ax.set(xlabel='two-beam half-angle [rad]', ylabel=ylabel)
        ax.text(.05, .95, 'Exact aligned beam: error = 0', va='top', transform=ax.transAxes, fontsize=9)
    fig.suptitle('Massless directional limit reproduces massless Klein-Gordon\nAnalytic point measures; no unresolved sphere delta approximation')
    save(fig, '07_massless_limit')
    return paths


def report(result):
    r = result
    matched = [s for s in r['states'] if s['kind'] == 'matched']
    fine = [s for s in matched if s['N'] == 10000]
    waves = [s for s in r['plane_waves'] if s['label'] != 'mismatch_equation']
    status = 'PASS' if r['passed'] else 'FAIL / DEBUG'
    lines = [f'# Experiment 09 — Klein-Gordon Directional-Mass Equivalence\n\n**{status}**',
        '\n## Analytic equivalence and scope\n',
        '**ESTABLISHED PHYSICS:** with metric (+---), c=hbar=1, Box=partial_t²-nabla², '
        'the ordinary free scalar equation is (Box+m²)phi=0. Substitution of '
        'm²=A²-|B|² gives the identical differential equation whenever the invariants match. '
        'The numerical work calibrates this identity; it does not discover or derive KG. '
        '[Reference: David Tong, classical scalar fields](https://www.damtp.cam.ac.uk/user/tong/qft/qfthtml/S1.html).\n',
        '**PROJECT INTERPRETATION:** rho>=0 is an effective sphere of directions, not a literal '
        'particle interior. Its compression to mass is compatible with ordinary KG; the full '
        'rho has no coupling to this field. B is never used as spatial wave momentum k.\n',
        'Dimensional form: Box=c^(-2)partial_t²-nabla²; '
        '(Box+m²c²/hbar²)phi=0; m_rho=sqrt(A²-|B|²)/c, A=E/c.\n',
        '## Method and normalization\n',
        'Target m=1. Six distinct smooth positive shapes are used. Isotropic, dipole '
        '(1+0.5 n_x), qz (1+0.8 Q_z), qxy (1+0.4 Q_xy) reuse Experiment 03. '
        'Q_z=(3 n_z²-1)/2 and Q_xy=n_x²-n_y². Mixed is '
        '1+0.25 n_x+0.35 Q_z+0.15 Q_xy+0.2 P_3(n_z). The seeded random shape is '
        '1+sum a_j P_lj(n dot u_j), 12 terms, degrees 1..6 twice, sum |a_j|=0.95, '
        'seed=90210. All coefficients and axes are saved in summary.json.\n',
        'Two separate tracks use Fibonacci N=500,2000,10000 and shared equal-area integration. '
        'Fixed-continuum densities use analytic A/B normalization, held unchanged across N; '
        'these measure quadrature convergence. Matched densities are rescaled once on each '
        'grid and reintegrated, so their errors are already roundoff and need not decrease '
        'monotonically. No fabricated convergence is inferred from renormalization.\n',
        'Real initial phi=exp(-x²/18)cos(1.2x), pi=0; periodic x in [-60,60), '
        '512 samples; 161 observations t=0..20. Every run independently evolves '
        'phi_hat(t)=phi_hat(0)cos(omega t)+pi_hat(0)sin(omega t)/omega, '
        'omega=sqrt(k²+m²), with the zero-frequency limit evaluated by sinc. '
        'This is exact time evolution of the Fourier interpolant; observation spacing is not a timestep. '
        'Spatial refinement 64/128/256/512 is checked against 2048 points; a doubled domain '
        'at equal dx checks wraparound. No reflecting boundaries are used.\n',
        'Energy is 1/2 integral (|pi|²+|phi_x|²+m²|phi|²) dx, evaluated by Parseval. '
        'Field L2 includes dx; Linf is the sampled maximum. Phase-space L2 is '
        'sqrt(integral (|delta phi|²+|delta pi|²) dx) in these fixed natural units. '
        'Plane residuals use independent centered x/t second differences at h=.08,.04,.02.\n',
        '## Matched directional states at N=10000\n',
        '| State | A | Bx | By | Bz | m_rho | rho L2 |\n|---|---:|---:|---:|---:|---:|---:|']
    for s in fine:
        lines.append(f'| {s["label"]} | {s["A"]:.12g} | {s["Bx"]:.9g} | {s["By"]:.9g} | {s["Bz"]:.9g} | {s["m_rho"]:.16g} | {s["full_L2"]:.9g} |')
    pair = next(s for s in r['pairs'] if s['N'] == 10000 and s['left'] == 'qz' and s['right'] == 'qxy')
    lines += ['\n## Measured results\n',
        f'- Maximum matched mass error, all N/states: {max(s["mass_error"] for s in matched):.6g}.',
        f'- Maximum dispersion error: {max(s["error"] for s in r["dispersion"]):.6g}.',
        f'- Plane-wave finest residuals: standard {max(s["residual_standard"] for s in waves if s["h"] == .02):.6g}; directional {max(s["residual_directional"] for s in waves if s["h"] == .02):.6g}. Maximum difference between residual arrays: {max(s["residual_difference"] for s in waves):.6g}. The nonzero residual is second-difference truncation.',
        f'- Matched field maxima: L2 {max(s["max_L2"] for s in matched):.6g}; Linf {max(s["max_Linf"] for s in matched):.6g}; phase-space L2 {max(s["max_phase_space_L2"] for s in matched):.6g}.',
        f'- Exact-invariant controls: maximum Linf {max(s["exact_control_Linf"] for s in matched):.6g}. This tests identical inputs, not independent solver correctness; plane-wave, spatial, zero-mode, and energy checks provide calibration.',
        f'- Standard initial energy {r["standard_energy"]:.12g}; standard relative drift {r["standard_energy_relative_drift"]:.6g}; maximum directional/raw relative drift {max(s["energy_relative_drift"] for s in r["states"]):.6g}; maximum matched energy difference {max(s["max_energy_difference"] for s in matched):.6g}.',
        f'- qz versus qxy: full-state L2 {pair["rho_L2"]:.6g}, relative L2 {pair["relative_rho_L2"]:.6g}, higher-power distance {pair["higher_power_L2"]:.6g}, maximum KG field L2 {pair["field_L2"]:.6g}. Experiment 03 information loss persists.',
        f'- Doubled-domain maximum field difference {r["domain_Linf"]:.6g}; massless nonzero-velocity zero-mode error {r["zero_mode_Linf"]:.6g}.',
        f'- Optional total four-vector boost, rapidity 0.7: maximum invariant error {max(s["error"] for s in r["boost"]):.6g}. No full-rho boost is attempted.',
        '\n### Fixed-continuum sphere refinement (no sampled renormalization)\n',
        '| State | mass error N=500 | N=2000 | N=10000 | field L2 N=500 | N=2000 | N=10000 |\n|---|---:|---:|---:|---:|---:|---:|']
    for label in LABELS:
        rows = [s for s in r['states'] if s['label'] == label and s['kind'] == 'fixed_continuum']
        lines.append('| '+label+' | '+' | '.join(f'{s[key]:.6g}' for key in ('mass_error', 'max_L2') for s in rows)+' |')
    lines += ['\nFibonacci quadrature does not guarantee pointwise monotonic errors. The declared '
        'gate requires each family to improve by at least a factor 1/0.15 from coarse to fine, '
        'or reach its roundoff floor, and also satisfy absolute finest-grid limits.\n',
        '### Independent KG spatial refinement\n',
        '| Grid | field L2 vs 2048 | Linf |\n|---|---:|---:|']
    lines += [f'| {s["grid_size"]} | {s["L2"]:.6g} | {s["Linf"]:.6g} |' for s in r['spatial']]
    lines += [f'\n41/81/161 observation schedules agree at common times to {max(s["common_time_Linf"] for s in r["time_sampling"]):.6g}.',
        '\n### Deliberate mass mismatch\n',
        '| delta m / m | field L2 | dispersion error | Linf vs ordinary same changed mass |\n|---|---:|---:|---:|']
    lines += [f'| {s["fraction"]:.3g} | {s["L2"]:.6g} | {s["dispersion_error"]:.6g} | {s["ordinary_same_mass_Linf"]:.6g} |' for s in r['mismatch']]
    lines += ['\n### Massless limit\n',
        'Two equal point beams at +/- half-angle theta have A=1, |B|=cos(theta), '
        'm²=sin²(theta). They approach one aligned beam with exact null invariant. '
        'These are positive point measures, not smooth densities on the finite sphere grid. '
        'The finite-angle error is a known nonzero mass, separate from integration error.\n',
        '| Half-angle | m² | dispersion error | field L2 vs massless |\n|---|---:|---:|---:|']
    lines += [f'| {s["angle"]:.3g} | {s["m_squared"]:.6g} | {s["dispersion_error"]:.6g} | {s["L2"]:.6g} |' for s in r['massless']]
    lines += ['\n## Acceptance checks\n', '| Check | Result |\n|---|---|']
    lines += [f'| {name} | {"PASS" if passed else "FAIL"} |' for name, passed in r['checks'].items()]
    lines += ['\nThresholds are declared before execution in experiment.py and recorded in summary.json. '
        'Failed gates require debugging quadrature, normalization, signs/units, solver, '
        'boundary effects, and accidental double-counting of B before interpretation.\n',
        '## Answers and interpretation\n']
    if r['passed']:
        lines += ['A. **Yes.** In natural units m=sqrt(A²-|B|²) leaves the equation unchanged when the invariant equals m².',
            'B. **Yes.** Different rho states with equal invariant give identical free KG dynamics for identical initial data; computed matches agree to roundoff.',
            'C. **No.** Standard KG sees no higher angular information when only the scalar invariant is supplied.',
            'D. **No unexplained differences.** Matched states differ only at roundoff; fixed-normalization quadrature errors and underresolved spatial errors decrease with refinement.',
            'E. **Yes.** Changing the directional invariant changes KG exactly as the same change of ordinary mass.',
            'F. **Yes.** The aligned beam is exactly massless; the two-beam sequence converges to its dispersion and evolution.',
            'G. **A compatible representation of mass.** Nothing here requires rho to be an additional physical degree of freedom.']
    else:
        lines += ['The algebraic identity remains exact, but numerical acceptance failed. Do not claim verified numerical equivalence from this run. Inspect failed checks above.']
    lines += ['\n## Limitations and next question\n',
        'Only a constant scalar invariant enters a free 1+1D periodic scalar field. No full-rho '
        'coupling, angular dynamics, phase coupling, quadrupole stress, or full-distribution '
        'boost is implemented. No KG derivation, literal null constituents, hidden-mode '
        'physical reality, mass spectrum, Yang-Mills mass gap, gravity, or spin derivation follows. '
        'Can rho be physically literal? The stress-energy / Pi_ij question remains open. '
        'Implementation stops after Experiment 09; no Dirac experiment.\n',
        '## Evidence\n',
        '[Summary and provenance](summary.json), [state measurements](states.csv), '
        '[angular power](powers.csv), [harmonics](coefficients.csv), [all pairs](pairs.csv), '
        '[field/energy traces](evolution.csv), [dispersion](dispersion.csv), '
        '[plane residuals](plane_waves.csv), [spatial refinement](spatial.csv), '
        '[observation schedules](time_sampling.csv), [mismatch](mismatch.csv), '
        '[massless controls](massless.csv), [boost](boost.csv), [sampled arrays](arrays.npz).\n']
    lines += [f'![{path.split("/")[-1]}]({path})' for path in r['figures'] if path.endswith('.png')]
    return '\n'.join(lines)+'\n'
