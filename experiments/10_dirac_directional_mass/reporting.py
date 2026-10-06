"""Figures and a self-contained report, using measured Experiment 10 outputs."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from projection_lab.kg import LABELS


def figures(output, result, arrays):
    directory = output/'figures'
    directory.mkdir()
    paths = []
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 130})
    colors = dict(zip(LABELS, plt.get_cmap('tab10').colors))
    def save(fig, name):
        for extension in ('png', 'svg'):
            path = directory/f'{name}.{extension}'
            fig.savefig(path, bbox_inches='tight')
            paths.append(path.relative_to(output).as_posix())
        plt.close(fig)
    def overlay(ax, x, standard, key, stride=12):
        ax.plot(x, standard, 'k-', lw=2, label='standard')
        for i, label in enumerate(LABELS):
            indices = np.arange(i, len(x), stride)
            ax.plot(x[indices], key(label)[indices], '.', ms=3, color=colors[label], label=label)

    fig, axes = plt.subplots(2, 6, figsize=(19, 6.8), layout='constrained')
    n = arrays['directions']
    longitude = np.arctan2(n[:, 1], n[:, 0])
    vmax = max(arrays[f'rho_{label}'].max() for label in LABELS)
    for col, label in enumerate(LABELS):
        shown = axes[0, col].scatter(longitude[::4], n[::4, 2], c=arrays[f'rho_{label}'][::4], s=3,
                                    vmin=0, vmax=vmax, cmap='viridis', rasterized=True)
        axes[0, col].set(title=f'{label}\n$m_\\rho=1$ (to roundoff)', xlabel='azimuth [rad]', ylabel='cos(theta)')
        powers = [r['power'] for r in result['powers'] if r['N'] == 10000 and r['label'] == label]
        axes[1, col].bar(range(7), powers, color=colors[label])
        axes[1, col].set(xlabel='angular order l', ylabel='$P_l$', yscale='log', ylim=(1e-14, .2), xticks=range(7))
    fig.colorbar(shown, ax=axes[0, :], label='rho [natural momentum / solid angle]', shrink=.7)
    fig.suptitle('Different directional states, same Dirac mass\nEffective directional state space; low angular power includes quadrature leakage')
    save(fig, '01_directional_states')

    fig, ax = plt.subplots(figsize=(9, 5), layout='constrained')
    k = arrays['k']
    ax.plot(k, np.sqrt(k*k+1), 'k', lw=2, label='standard analytic branches')
    ax.plot(k, -np.sqrt(k*k+1), 'k', lw=2)
    for i, label in enumerate(LABELS):
        rows = [r for r in result['spectra'] if r['N'] == 10000 and r['label'] == label and r['py'] == r['pz'] == 0][i::9]
        for branch in ('E_plus_1', 'E_minus_1'):
            ax.plot([r['px'] for r in rows], [r[branch] for r in rows], 'o', fillstyle='none', ms=5,
                    color=colors[label], label=label if branch == 'E_plus_1' else None)
    ax.set(title='Directional invariant reproduces Dirac energy spectrum', xlabel='k [natural units]', ylabel='E [natural units]')
    ax.text(.03, .52, 'Each sign is doubly degenerate', transform=ax.transAxes)
    ax.legend(ncol=3, loc='upper center', fontsize=8)
    save(fig, '02_energy_spectrum')

    fig, ax = plt.subplots(figsize=(9, 4.7), layout='constrained')
    for label in LABELS:
        rows = [r for r in result['spectra'] if r['N'] == 10000 and r['label'] == label and r['py'] == r['pz'] == 0]
        ax.plot([r['px'] for r in rows], [r['h_squared'] for r in rows], '.-', lw=.7, ms=3, label=label)
    ax.set(title='Dirac squared reproduces the Klein-Gordon mass shell', xlabel='k [natural units]',
           ylabel=r'$\|H_\rho^2-(k^2+m_\rho^2)I\|_F$')
    ax.legend(ncol=3)
    save(fig, '03_kg_bridge')

    fig, axes = plt.subplots(2, 3, figsize=(13, 6.6), layout='constrained')
    x, times = arrays['x'], arrays['times']
    for col, index in enumerate((0, len(times)//2, len(times)-1)):
        overlay(axes[0, col], x, arrays['psi_standard_generic'][index, :, 0].real,
                lambda label: arrays[f'psi_{label}'][index, :, 0].real)
        overlay(axes[1, col], x, arrays['density_standard_generic'][index], lambda label: arrays[f'density_{label}'][index])
        axes[0, col].set(title=f't = {times[index]:g}', ylabel='Re(psi component 1)', xlim=(-35, 35))
        axes[1, col].set(xlabel='x [natural units]', ylabel='probability density', xlim=(-35, 35))
    axes[0, 0].legend(ncol=2, fontsize=7)
    fig.suptitle('Same mass gives same Dirac wave-packet evolution\nGeneric four-component packet; curves and directional samples overlap')
    save(fig, '04_wave_packet')

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
    rho, field = np.zeros((6, 6)), np.zeros((6, 6))
    for row in result['pairs']:
        if row['N'] == 10000:
            i, j = LABELS.index(row['left']), LABELS.index(row['right'])
            rho[i, j] = rho[j, i] = row['rho_L2']
            field[i, j] = field[j, i] = row['field_L2']
    for ax, values, title in zip(axes, (rho, field), ('Full directional-state L2 distance', 'Maximum spinor L2 distance (all packets/times)')):
        im = ax.imshow(values, cmap='viridis', vmin=0)
        ax.set(title=title, xticks=range(6), yticks=range(6), xticklabels=LABELS, yticklabels=LABELS)
        ax.tick_params(axis='x', rotation=35)
        fig.colorbar(im, ax=ax, shrink=.8)
    pair = next(r for r in result['pairs'] if r['N'] == 10000 and r['left'] == 'qz' and r['right'] == 'qxy')
    fig.suptitle('Different hidden directional structure is invisible to free Dirac\n'
                 f"qz/qxy at k=1.2: ||delta H||={pair['H_difference']:.1e}, max |delta E|={pair['spectrum_difference']:.1e}, "
                 f"density/current error <= {max(pair['density_Linf'], pair['current_Linf']):.1e}")
    save(fig, '05_hidden_structure')

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.8), layout='constrained')
    overlay(axes[0], x, arrays['density_standard_generic'][-1], lambda label: arrays[f'density_{label}'][-1])
    overlay(axes[1], x, arrays['current_standard_generic'][-1, :, 0], lambda label: arrays[f'current_{label}'][-1, :, 0])
    overlay(axes[2], times, arrays['spin_standard_spin_polarized'][:, 2], lambda label: arrays[f'spin_polarized_{label}'][:, 2], stride=7)
    axes[0].set(title='Generic packet, t=20', xlabel='x', ylabel='probability density', xlim=(-35, 35))
    axes[1].set(title='Generic packet, t=20', xlabel='x', ylabel='j_x', xlim=(-35, 35))
    axes[2].set(title='Initially z-polarized packet', xlabel='time', ylabel=r'$\langle\Sigma_z\rangle$')
    axes[0].legend(ncol=2, fontsize=7)
    fig.suptitle('Dirac observables remain unchanged\nAll current and spin axes are tested; physical spin is Sigma/2')
    save(fig, '06_observables')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), layout='constrained')
    rows = [r for r in result['mismatch'] if r['packet'] == 'generic']
    fractions = [100*r['fraction'] for r in rows]
    for key, label in (('spectrum', 'max eigenvalue difference'), ('plus_projector', 'positive projector'), ('minus_projector', 'negative projector')):
        axes[0].plot(fractions, [r[key] for r in rows], 'o-', label=label)
    for key, label in (('L2', 'spinor L2'), ('density_Linf', 'density Linf'), ('current_Linf', 'current Linf')):
        axes[1].plot(fractions, [r[key] for r in rows], 'o-', label=label)
    for ax in axes:
        ax.set(xlabel='mass increase [%]', ylabel='difference from m=1')
        ax.legend(fontsize=8)
    fig.suptitle('Dirac responds when invariant mass actually changes\nDirectional and ordinary changed-mass runs agree to roundoff')
    save(fig, '07_mass_mismatch')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), layout='constrained')
    for i in (0, 2):
        axes[0].plot(k, (-1 if i == 0 else 1)*abs(k), 'k', lw=2, label='standard +/-|k|' if i == 0 else None)
        axes[0].plot(k[::5], arrays['massless_values'][::5, i], 'o', fillstyle='none', label='aligned directional' if i == 0 else None)
    axes[0].set(xlabel='k', ylabel='E', title='A=|B|=1; m=0')
    for key, style, label in (('massless_standard', '-', 'standard'), ('massless_directional', '.', 'directional')):
        density = np.sum(abs(arrays[key][-1])**2, axis=-1)
        stride = 1 if style == '-' else 6
        axes[1].plot(x[::stride], density[::stride], style, label=label)
    axes[1].set(xlabel='x', ylabel='probability density at t=20', xlim=(-35, 35))
    for ax in axes:
        ax.legend(fontsize=8)
    fig.suptitle('Directional massless limit reproduces massless Dirac\nAt k=0, H=0 and U=I; signed eigenspaces are undefined there')
    save(fig, '08_massless_limit')

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout='constrained')
    floor = 1e-17
    for label in LABELS:
        for kind, style in (('fixed_continuum', '-o'), ('matched', ':s')):
            rows = [r for r in result['states'] if r['label'] == label and r['kind'] == kind]
            for ax, key in zip(axes[:2], ('mass_error', 'max_L2')):
                ax.loglog([r['N'] for r in rows], [max(floor, r[key]) for r in rows], style,
                          color=colors[label], ms=3, label=label if kind == 'fixed_continuum' else None)
    for name in ('positive', 'negative', 'mixed', 'generic', 'spin_polarized'):
        rows = [r for r in result['spatial'] if r['packet'] == name]
        axes[2].loglog([r['grid_size'] for r in rows], [max(floor, r['L2']) for r in rows], 'o-', label=name)
    axes[0].set(xlabel='sphere samples N', ylabel='|m_rho - m_target|')
    axes[1].set(xlabel='sphere samples N', ylabel='max spinor L2 (packets and times)')
    axes[2].set(xlabel='Fourier grid size', ylabel='spinor L2 vs 2048-point reference')
    axes[0].legend(ncol=2, fontsize=8)
    axes[2].legend(fontsize=8)
    fig.suptitle('Field difference converges to zero\nSolid: fixed continuum density; dotted: sampled mass matching. Values <1e-17 shown at floor.')
    save(fig, '09_convergence')
    return paths


def report(r):
    matched = [s for s in r['states'] if s['kind'] == 'matched']
    packet = [s for s in r['packets'] if s['kind'] == 'matched']
    peak = lambda rows, key: max(s[key] for s in rows)
    status = 'PASS' if r['passed'] else 'FAIL / DEBUG'
    lines = ['# Experiment 10 — Dirac Directional-Mass Equivalence', '',
        f"**{status}**: {sum(r['checks'].values())}/{len(r['checks'])} declared checks passed.", '',
        '## Analytic equivalence before numerical testing', '',
        '**ESTABLISHED DIRAC PHYSICS.** In natural units c=hbar=1, the standard equation is '
        '`(i gamma^mu partial_mu - m) psi = 0`. Its directional form is '
        '`[i gamma^mu partial_mu - sqrt(A^2-|B|^2)] psi = 0`. For a fixed invariant '
        '`A^2-|B|^2=m^2` and `m>=0`, the nonnegative square root equals m. The equations '
        'and Hamiltonians are algebraically identical before any numerical test.', '',
        '**PROJECT INTERPRETATION.** Only the scalar invariant is supplied to standard free Dirac. '
        'No gamma, alpha, beta, spin operator or spinor component depends on the full rho. '
        'This tests compatibility / reparameterization, not a derivation of Dirac, spin, '
        'spin-1/2, Pauli matrices, 4pi behavior, or antiparticles.', '',
        '## Convention and method', '',
        'Dirac basis, eta=diag(+1,-1,-1,-1): beta=gamma^0=diag(I2,-I2), '
        'alpha_i=[[0,sigma_i],[sigma_i,0]], gamma^i=[[0,sigma_i],[-sigma_i,0]]. '
        'sigma_x=[[0,1],[1,0]], sigma_y=[[0,-i],[i,0]], sigma_z=diag(1,-1). '
        'Sigma_i=diag(sigma_i,sigma_i); physical S_i=Sigma_i/2.', '',
        'H=alpha.p+beta*m. NumPy inverse FFT uses exp(+ikx); -i partial_x maps to +k. '
        'This is one spatial dimension plus time, retaining a four-component spinor. '
        'Each Fourier mode uses U=cos(Et)I-i t sinc(Et/pi)H, E=sqrt(k^2+m^2), '
        'with U=I when E=0. Observation times are not integration steps. '
        'N_x=512, periodic length=120, t=0..20 at 61 times. Momentum sweep k=-4..4 '
        'has 81 points and three additional non-axis momenta. Both signed branches '
        'are doubly degenerate for E>0.', '',
        'Numerical eigenspinors are orthonormal columns of eigh, sorted by eigenvalue; '
        'the first/last two span negative/positive energy. Only their projectors VV^dagger '
        'are compared, including an independent (I +/- H/E)/2 check. No basis phase or '
        'unitary rotation within a degenerate subspace is interpreted physically.', '',
        'All packets are prepared once using ordinary m=1 and reused byte-for-byte in '
        'every directional evolution: positive projected, negative projected, mixed '
        '(weights .64/.36), generic localized four-component, and initially Sigma_z=+1. '
        'The envelope is exp(-x^2/(4*3^2)+1.2ix); generic components have additional '
        'momentum offsets (0,-.3,.2,-.5). Initial projection uses a common upper z-up seed.', '',
        'Field L2 is sqrt(dx sum_x,a |delta psi_a|^2); Linf is the largest component '
        'magnitude. Matrix residuals are Frobenius norms; Clifford residuals are maximum '
        'absolute entries. Density=psi^dagger psi, j_i=psi^dagger alpha_i psi, '
        'and normalized <Sigma_i> are tested on all three axes. Norm and energy are '
        'spatial integrals; absolute energy drift is also scaled by max(1,sqrt(<H^2>)) '
        'because positive and negative energy can cancel.', '',
        '## Gamma-matrix calibration', '', '| Check | Max entry residual |', '|---|---:|']
    lines += [f'| {key} | {value:.6g} |' for key, value in r['calibration'].items()]
    lines += ['', '## Directional states', '',
        'Target m=1. Experiment 09 construction is reused unchanged, including deterministic '
        'seed 90210. A=integral rho dOmega, B=integral rho n dOmega. Positive densities '
        'are rescaled once and independently reintegrated. Full moments below use N=10000; '
        'states.csv records all three sphere resolutions and unrescaled continuum controls.', '',
        '| Family | A | Bx | By | Bz | m_rho |', '|---|---:|---:|---:|---:|---:|']
    lines += [f"| {s['label']} | {s['A']:.16g} | {s['Bx']:.9g} | {s['By']:.9g} | {s['Bz']:.9g} | {s['m_rho']:.16g} |"
              for s in matched if s['N'] == 10000]
    measures = {
        'Matched mass error': peak(matched, 'mass_error'),
        'Signed energy spectrum difference': peak(r['spectra'], 'spectrum_error'),
        'Spectrum/degeneracy error against analytic branches': peak(r['spectra'], 'own_spectrum_error'),
        'Positive-energy projector difference': peak(r['spectra'], 'plus_projector'),
        'Negative-energy projector difference': peak(r['spectra'], 'minus_projector'),
        'H squared minus (p squared + m_rho squared) I': peak(r['spectra'], 'h_squared'),
        'H squared using directly integrated A squared - B squared': peak(r['spectra'], 'invariant_h_squared'),
        'Full spinor L2 difference': peak(packet, 'L2'),
        'Full spinor Linf difference': peak(packet, 'Linf'),
        **{f'Component {i+1} Linf difference': peak(packet, f'component_{i}_Linf') for i in range(4)},
        'Density Linf difference': peak(packet, 'density_Linf'),
        'Current Linf difference (all axes)': peak(packet, 'current_Linf'),
        'Spin expectation difference (all axes)': peak(packet, 'spin_Linf'),
        'Energy expectation difference': peak(packet, 'energy_difference'),
        'Exact-invariant spinor L2 difference': peak(r['exact_controls'], 'L2'),
        'Rest positive-energy phase error': peak(r['rest'], 'plus_phase_error'),
        'Rest negative-energy phase error': peak(r['rest'], 'minus_phase_error'),
        'Norm drift (all runs)': peak(r['conservation'], 'norm_drift'),
        'Absolute energy drift (all runs)': peak(r['conservation'], 'energy_drift'),
        'Scaled energy drift (all runs)': peak(r['conservation'], 'scaled_energy_drift'),
        'Massless zero-mode error': r['zero_mode_Linf'], 'Doubled-domain Linf error': r['domain_Linf']}
    lines += ['', '## Spectrum, projectors, evolution, observables and rest phase', '',
        'Maxima include all families, packets, times and sphere resolutions where applicable.', '',
        '| Measurement | Maximum |', '|---|---:|']
    lines += [f'| {key} | {value:.6g} |' for key, value in measures.items()]
    pair = next(s for s in r['pairs'] if s['N'] == 10000 and s['left'] == 'qz' and s['right'] == 'qxy')
    lines += ['', f"For qz/qxy, rho L2={pair['rho_L2']:.6g}, relative L2={pair['relative_rho_L2']:.6g}, "
        f"higher-angular-power distance={pair['higher_power_L2']:.6g}; spinor L2={pair['field_L2']:.6g}. "
        'Figure 5 compares all pairs. H squared reproduces the same mass shell used by '
        'Klein-Gordon; neither theory is derived from the other. At rest, the upper/lower '
        'two components acquire exp(-imt)/exp(+imt). This standard temporal phase does '
        'not physically cause spin. Negative energy is not negative invariant mass.', '',
        '## Deliberate mass mismatch', '',
        'The mixed directional density is scaled by 1, 1.01, 1.02 and 1.05, reintegrated, '
        'and compared both with m=1 and ordinary m=1+fraction. The table shows the generic '
        'packet; mismatch.csv contains all five packets and all ordinary-control observables.', '',
        '| Increase | Spectrum | P+ | P- | Spinor L2 | Density Linf | Current Linf | Ordinary same-mass L2 |',
        '|---|---:|---:|---:|---:|---:|---:|---:|']
    lines += [f"| {s['fraction']:.0%} | {s['spectrum']:.6g} | {s['plus_projector']:.6g} | {s['minus_projector']:.6g} | "
              f"{s['L2']:.6g} | {s['density_Linf']:.6g} | {s['current_Linf']:.6g} | {s['ordinary_L2']:.6g} |"
              for s in r['mismatch'] if s['packet'] == 'generic']
    lines += ['', '## Massless limit', '',
        'Two equal point beams at +/-theta to z have A=1, |B|=cos(theta), and '
        'm^2=sin^2(theta). theta=0 is the exact aligned point measure. A smooth finite '
        'sphere density cannot realize a nonzero exact null state. No unresolved sampled '
        'delta peak is used. The existing initial packets are reused with massless H. '
        'At k=m=0, all four energies vanish; positive/negative projectors are undefined '
        'and deliberately excluded there, while the identity propagator is tested.', '',
        '| Beam angle | m_rho | Spectrum vs +/-abs(k) | Spinor L2 vs massless |', '|---|---:|---:|---:|']
    lines += [f"| {s['angle']:.6g} | {s['m_rho']:.6g} | {s['spectrum']:.6g} | {s['L2']:.6g} |"
              for s in r['massless'] if s['packet'] == 'generic']
    lines += ['', '## Numerical convergence and conservation', '',
        'Fixed-continuum normalization measures sphere quadrature error; matching the sampled '
        'invariant at each N already reaches roundoff. Exact-target controls remove quadrature '
        'entirely. The table takes the worst family and packet, preventing state selection '
        'from hiding integration error. The Duhamel bound for normalized identical initial '
        'data, ||delta psi(t)||_2 <= |t| |delta m|, is checked on every fixed-continuum '
        'state with a roundoff allowance: H differences are exactly beta delta_m.', '',
        '| Sphere N | Fixed-continuum mass error | Fixed-continuum spinor L2 | Matched spinor L2 |', '|---|---:|---:|---:|']
    for n in (500, 2000, 10000):
        raw = [s for s in r['states'] if s['N'] == n and s['kind'] == 'fixed_continuum']
        fitted = [s for s in matched if s['N'] == n]
        lines.append(f"| {n} | {peak(raw, 'mass_error'):.6g} | {peak(raw, 'max_L2'):.6g} | {peak(fitted, 'max_L2'):.6g} |")
    lines += ['', '| Fourier grid | Worst spinor L2 vs 2048-point reference |', '|---|---:|']
    for n in (64, 128, 256, 512):
        lines.append(f"| {n} | {peak([s for s in r['spatial'] if s['grid_size'] == n], 'L2'):.6g} |")
    lines += ['', 'Conservation uses all observed times; compare standard, integrated and exact controls:', '',
              '| Run type | Max norm drift | Max absolute energy drift |', '|---|---:|---:|']
    for kind in ('standard', 'matched', 'fixed_continuum', 'exact', 'mismatch', 'massless'):
        rows = [s for s in r['conservation'] if s['kind'] == kind]
        lines.append(f"| {kind} | {peak(rows, 'norm_drift'):.6g} | {peak(rows, 'energy_drift'):.6g} |")
    lines += ['', '## Answers A–J', '']
    if r['passed']:
        lines += [
            'A. **Yes.** For fixed matched nonnegative mass, sqrt(A^2-|B|^2) can replace m without changing free Dirac predictions.', '',
            'B. **Yes.** Very different rho states with the same invariant give identical signed energy spectra, up to roundoff here.', '',
            'C. **Yes.** The same initial spinor gives identical evolution; all four components are checked.', '',
            'D. **Yes.** Both positive and negative energy branches and their eigenspace projectors remain unchanged.', '',
            "E. **Yes.** Dirac's built-in spin structure and the measured spin dynamics remain unchanged.", '',
            'F. **No.** Standard free Dirac sees none of the higher angular information when only m_rho is supplied.', '',
            'G. **Yes.** Changing the invariant affects Dirac exactly as the corresponding ordinary mass change.', '',
            'H. **Yes.** The aligned directional null limit reproduces massless Dirac, including the zero mode.', '',
            'I. **No spin or antiparticle physics was derived from rho.** Dirac retains its already-existing structure.', '',
            'J. **A compatible representation of invariant mass.** Together with Experiment 09, this supports compatibility '
            'with both standard free scalar and standard free spin-1/2 relativistic dynamics when used solely as a mass '
            'representation; it supplies no evidence for an additional physical degree of freedom.']
    else:
        lines += ['Numerical verification is unresolved. The conditional algebraic identity still holds, but answers '
                  'claiming measured success are withheld until the failed checks below are debugged.']
    lines += ['', '## Limitations and next question', '',
        'Constant free mass only; finite periodic domain, finite momentum/time samples, one spatial '
        'dimension with four spinor components, and selected packets. Three off-axis momenta test '
        'the matrix algebra beyond the sweep. Exact mode evolution eliminates time integration '
        'error, not aliasing or quadrature error; those are separately refined. No interacting, '
        'space-dependent-mass, quantum-field vacuum, or stress-energy model is supplied. No '
        'literal null constituents or observable hidden modes are established. Whether rho '
        'can be physically literal, and whether its second moment Pi_ij can meet stress-energy '
        'consistency, remain questions. Implementation stops after Experiment 10.', '',
        '## Checks and evidence', '', '| Check | Pass |', '|---|---|']
    lines += [f'| {key} | {value} |' for key, value in r['checks'].items()]
    lines += ['', 'Thresholds were declared in TOLERANCES before measurement and are stored in summary.json. '
        'The strict JSON includes source hashes, runtime versions, command, timestamp and Git state. '
        'CSV tables retain individual observations; arrays.npz retains directional densities, '
        'initial packets, standard fields, and representative directional fields. Earlier results are preserved.', '',
        '## Figures', '']
    lines += [f'- [{path}]({path})' for path in r.get('figures', [])]
    return '\n'.join(lines)+'\n'
