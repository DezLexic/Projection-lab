"""Human-readable evidence and bounded interpretation of Experiment 06."""


def write_report(r,output):
    lines = ['# Experiment 06 — Clifford holonomy','',
        f"**{'PASS' if r['passed'] else 'FAIL / UNRESOLVED'}** — {r['outcome']}.",'',
        '## ESTABLISHED LORENTZ/CLIFFORD MATHEMATICS','',
        'Real 4×4 vector/tetrad representation, coordinates (t,x,y,z), eta=diag(1,-1,-1,-1), c=1. Parameters are dimensionless.',
        'Active column vectors: in Ux Uy, Uy acts first. Sequence labels denote printed group words, equivalently chronological frame updates F ← F U.',
        'A loop means a group commutator word with zero signed parameter totals; no closed spacetime trajectory is asserted.',
        'All matrix distances are Frobenius norms in the fixed laboratory basis, not Lorentz-invariant observables.','',
        '### Exact generators','']
    for name,matrix in r['generators'].items():
        lines += [name,'```text',*[' '.join(f'{v:2.0f}' for v in row) for row in matrix],'```','']
    lines += ['Jx=[Ky,Kz], Jy=[Kz,Kx], Jz=[Kx,Ky]. With epsilon_xyz=+1:',
        '`[Ki,Kj]=epsilon_ijk Jk`, `[Ji,Jj]=-epsilon_ijk Jk`, `[Ji,Kj]=-epsilon_ijk Kk`.',
        'Thus positive Jz takes +x toward -y. The cross-product vector labels J(v), not the opposite right-handed rotation convention.','',
        '### Analytic calibration and expansion','',
        'Independent boost benchmark: B00=cosh(a), B0i=Bi0=sinh(a)n_i, Bij=delta_ij+(cosh(a)-1)n_i n_j.',
        'For rotation generators, exp(theta J)=I+sin(theta)J+(1-cos(theta))J². Finite inverses, determinant +1 and time orientation are checked.',
        'BCH gives log(H)=ab Jz + (a²b/2)Ky - (ab²/2)Kx + O((|a|+|b|)^4).',
        'For a=b=epsilon: log(H)=epsilon² Jz + epsilon³(Ky-Kx)/2 + epsilon⁴ Jz/3 + O(epsilon⁵).',
        'Consequently ||H-I||_F ~ sqrt(2) epsilon², normalized linear-generator error ~ epsilon, boost coefficient norm ~ epsilon³/sqrt(2).','',
        f"Maximum finite metric residual: **{r['max_metric_residual']:.9g}**.",
        f"Maximum algebra/commutator residual: **{max(x['residual'] for x in r['algebra']):.9g}**.",
        f"Maximum independent elementary-transformation error: {max(x['analytic_residual'] for x in r['finite_calibration']):.9g}.",
        f"Maximum independent loop-product error: {max(x['analytic_product_residual'] for x in r['loop_sweep']):.9g}.",'',
        '### Scalar and ordering controls','',
        f"Scalar U(1): {len(r['scalar'])} pairs; maximum order difference {max(x['order_difference'] for x in r['scalar']):.9g}; maximum loop residual {max(x['loop_residual'] for x in r['scalar']):.9g}.",
        'Independent scalar increments commute; exp(ia)exp(ib)exp(-ia)exp(-ib)=1.',
        'Lorentz order sweep: 31×31 log-spaced (a,b) pairs in [0.01,1]. Zero-parameter controls are saved separately.',
        f"||UxUy-UyUx||_F ranges from {min(x['order_difference'] for x in r['order_sweep']):.9g} to {max(x['order_difference'] for x in r['order_sweep']):.9g}.",'',
        '### Loop scaling and extracted coefficients','',
        'Principal log(H) is least-squares projected onto vec(Kx,Ky,Kz,Jx,Jy,Jz), with Frobenius Gram matrix 2I and rcond=1e-12.',
        'Imaginary log, off-algebra residual, Lie-algebra metric condition, and exponential reconstruction are audited. No finite boost components are discarded.',
        'The independent (H-I)/epsilon² diagnostic is not assumed to lie in the algebra. The six projected coefficients and off-algebra residual of unnormalized H-I are also saved as linear_coefficients and linear_projection_residual.','',
        '| epsilon | ||H-I|| | normalized error | Kx | Ky | Kz | Jx | Jy | Jz |',
        '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for x in r['small_loops']:
        lines.append('| '+' | '.join(f'{x[k]:.10g}' for k in ('epsilon','holonomy_norm','normalized_generator_error','Kx','Ky','Kz','Jx','Jy','Jz'))+' |')
    lines += ['',f"Log-log slopes using epsilon={r['scaling']['fit_epsilons']}: holonomy {r['scaling']['holonomy_slope']:.8f}; boost coefficients {r['scaling']['boost_slope']:.8f}; Jz correction {r['scaling']['Jz_correction_slope']:.8f}.",'',
        '### Finite loop is not a pure rotation','',
        'Use the unique lab-frame decomposition H=B R, where B is the rotation-free boost carrying e0 to H e0 and R fixes e0.',
        'With u=H_spatial,0 and gamma=H00: B00=gamma, B0i=Bi0=u_i, Bij=delta_ij+u_i u_j/(gamma+1); R=B^-1 H.',
        'The reported right-handed z angle of R is distinct from the Jz coefficient of log(H).','',
        '| epsilon | ||H-I|| | residual boost rapidity | R right-handed z angle (rad) |',
        '| ---: | ---: | ---: | ---: |']
    for x in [r['small_loops'][-1],r['small_loops'][0],r['loop_sweep'][-1]]:
        f = x['finite_decomposition']
        lines.append(f"| {x['epsilon']:.4g} | {x['holonomy_norm']:.10g} | {f['boost_rapidity']:.10g} | {f['rotation_angle_z_right_handed']:.10g} |")
    directions = r['directions']
    lines += ['', '### Arbitrary directions','',
        '64 deterministic random pairs (NumPy seed 606), plus parallel, antiparallel and perpendicular controls.',
        'Bilinearity and antisymmetry give [K(n1),K(n2)]=J(n1×n2). Since the J Gram matrix is 2I, ||[K(n1),K(n2)]||_F=sqrt(2)|n1×n2|.',
        f"Maximum commutator residual {max(x['commutator_residual'] for x in directions):.9g}; projected coefficient-vector error {max(x['coefficient_error'] for x in directions):.9g}.",
        f"At epsilon=.01, maximum normalized loop-rotation vector error {max(x['loop_normalized_vector_error'] for x in directions):.9g}; maximum unit-axis error {max(x['loop_axis_error'] or 0 for x in directions):.9g}.",
        'Parallel/antiparallel axes are undefined (JSON null), not assigned a physical axis. The perpendicular coefficient magnitude is 1.','',
        '## PROJECT INTERPRETATION / TOY MAPPING','',
        'a_i=kappa delta_tau_i, kappa=1.5, d=.2, giving a=.3. This is an imposed mathematical mapping, not evidence that delta_tau generates physical boosts or equals proper time.',
        'S1=X Y X^-1 Y^-1; S2=Y X Y^-1 X^-1; S3=X X^-1 Y Y^-1; S4=X Y Y^-1 X^-1.',
        'Every sequence has the exact same signed-step multiset, four step magnitudes .2, and zero x/y/z delta_tau totals.','',
        '| Sequence | ||R-I|| | scalar phase residual |', '| --- | ---: | ---: |']
    for x in r['histories']:
        lines.append(f"| {x['sequence']} | {x['identity_distance']:.10g} | {x['scalar_phase_residual']:.10g} |")
    lines += ['', '| D_ij | S1 | S2 | S3 | S4 |','| --- | ---: | ---: | ---: | ---: |']
    for i,row in enumerate(r['history_distances']):
        lines.append(f'| S{i+1} | '+' | '.join(f'{x:.9g}' for x in row)+' |')
    lines += ['', '## 2pi negative control','', '| theta | ||exp(theta Jz)-I|| |','| --- | ---: |']
    for x in r['rotation_controls']:
        lines.append(f"| {x['theta_over_pi']} pi | {x['identity_distance']:.10g} |")
    lines += ['', '**Noncommuting Lorentz orientation and holonomy do NOT by themselves produce spinor 4pi behavior in the vector representation.**','',
        '## Checks and numerical limitations','',
        'Thresholds were declared before running: absolute numerical residual 1e-10; finite signal >1e-6; fitted slope error <.08; final normalized generator error <.015; Jz leading relative error <.001; unit-axis error <1e-6.',
        'Threshold sensitivity at 1e-12, 1e-10, 1e-8 also changes least-squares rcond and compares independently recomputed hyperbolic-function products. This is not a claim that expm exposes a tunable tolerance or a higher-precision arithmetic study.',
        'The tested principal logs are real and reconstruct H within tolerance. Large arbitrary loops outside the sampled range may require separate logarithm branch analysis.',
        'Finite-loop boost terms are expected; there was no unexplained departure from known Lorentz composition. No Wigner rotation for a different loop, frame, or factorization is substituted as a benchmark.','']
    lines += [f"- {name}: {'PASS' if passed else 'FAIL'}" for name,passed in r['checks'].items()]
    lines += ['', '## Plain answers','',
        'A. Yes. Orientation retains order information absent from the commuting scalar-phase control.',
        'B. Yes. Signed directional totals can vanish while the ordered transformation is nonidentity.',
        'C. Jz=[Kx,Ky], with log(H)=ab Jz to leading order in this convention.',
        'D. Yes. Arbitrary-direction commutators follow J(n1×n2); parallel directions commute.',
        'E. The retained effect is known Lorentz/Wigner-type geometry. Nothing beyond that appeared; the finite word includes a residual boost.',
        'F. No. This vector representation already returns at 2pi, and also at 4pi.',
        'G. A future test needs the double cover Spin^+(1,3) ≅ SL(2,C) → SO^+(1,3), with kernel {+1,-1}, or its spatial restriction Spin(3) ≅ SU(2) → SO(3); a continuous path lift from a chosen initial sheet; and a spin representation on which the central -1 acts nontrivially. If assessing state return, retain the lifted sign and specify vector versus projective-ray equality. This extra structure must be explicitly introduced and audited, not forced through a half-angle rule. None is implemented here.',
        'See [John Baez, spinors and the Lorentz double cover](https://math.ucr.edu/home/baez/week196.html) for the double-cover background. A sign on an isolated quantum state is not itself a distinct ray; an operational phase comparison would require a reference.',
        'The experiment does not derive time-caused rotation, physical boosts from delta_tau, particle spin, or a Clifford algebra from scalar phase. Experiment 07 remains unimplemented.','',
        '## Evidence','', '[Full measurements, conventions, tolerances and provenance](summary.json)','']
    lines += [f'- [{p}]({p})' for p in r['outputs']['tables']+r['outputs']['figures']]
    (output/'report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
