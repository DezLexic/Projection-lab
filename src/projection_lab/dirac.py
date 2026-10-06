"""Standard free Dirac theory, Dirac basis, eta=(+---), c=hbar=1.

Only a nonnegative scalar mass enters this module; no directional density does.
Spinors have final axis 4. Spatial evolution is periodic in x with all four
components retained. NumPy's inverse FFT uses exp(+ikx), so -i d_x maps to +k.
"""
import numpy as np


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
I4 = np.eye(4, dtype=complex)
BETA = np.diag([1, 1, -1, -1]).astype(complex)
ALPHA = np.array([np.kron([[0, 1], [1, 0]], s) for s in PAULI])
GAMMA = np.concatenate((BETA[None], np.array([BETA @ a for a in ALPHA])))
SIGMA = np.array([np.kron(np.eye(2), s) for s in PAULI])
PACKETS = ('positive', 'negative', 'mixed', 'generic', 'spin_polarized')


def valid_mass(mass):
    if not np.isscalar(mass) or np.iscomplexobj(mass) or not np.isfinite(mass) or mass < 0:
        raise ValueError('mass must be a finite nonnegative real scalar.')
    return float(np.real(mass))


def hamiltonian(momentum, mass):
    """H=alpha.p+beta*m for momentum shape (..., 3)."""
    mass = valid_mass(mass)
    p = np.asarray(momentum, dtype=float)
    if p.ndim < 1 or p.shape[-1] != 3 or not np.all(np.isfinite(p)):
        raise ValueError('momentum must be finite with final axis 3.')
    return np.einsum('...i,ijk->...jk', p, ALPHA) + mass * BETA


def calibration():
    """Maximum absolute entry residuals, except where explicitly Frobenius."""
    metric = np.diag([1, -1, -1, -1])
    anticom = lambda a, b: a @ b + b @ a
    return dict(
        clifford=max(float(np.max(abs(anticom(GAMMA[i], GAMMA[j])-2*metric[i, j]*I4)))
                     for i in range(4) for j in range(4)),
        alpha_square=float(np.max(abs(ALPHA @ ALPHA-I4))),
        beta_square=float(np.max(abs(BETA @ BETA-I4))),
        alpha_beta=float(np.max(abs(ALPHA @ BETA+BETA @ ALPHA))),
        alpha_anticommutator=max(float(np.max(abs(anticom(ALPHA[i], ALPHA[j])-2*(i == j)*I4)))
                                for i in range(3) for j in range(3)),
        hermiticity=float(max(np.max(abs(ALPHA-ALPHA.conj().transpose(0, 2, 1))),
                             np.max(abs(BETA-BETA.conj().T)))))


def energy_projectors(momentum, mass):
    """Numerical rank-two projectors; degenerate basis rotations cancel out.

    eigh sorts eigenvalues: columns 0:2 span E<0, columns 2:4 span E>0.
    At p=m=0 neither signed subspace is defined, so callers must exclude that point.
    """
    h = hamiltonian(momentum, mass)
    values, vectors = np.linalg.eigh(h)
    if np.any(values[..., 2] <= 0):
        raise ValueError('Signed energy projectors are undefined at p=m=0.')
    minus, plus = vectors[..., :2], vectors[..., 2:]
    project = lambda v: v @ v.conj().swapaxes(-1, -2)
    return values, project(plus), project(minus)


def propagator(momentum, mass, time):
    """Exact exp(-iHt); t*sinc(Et/pi) equals sin(Et)/E, including E=0."""
    h = hamiltonian(momentum, mass)
    if not np.isscalar(time) or not np.isfinite(time):
        raise ValueError('time must be a finite scalar.')
    e = np.sqrt(np.sum(np.asarray(momentum)**2, axis=-1)+mass**2)
    return np.cos(e*time)[..., None, None]*I4 - 1j*(time*np.sinc(e*time/np.pi))[..., None, None]*h


def wave_numbers(size, length):
    if not np.isfinite(length) or length <= 0:
        raise ValueError('length must be positive and finite.')
    k = 2*np.pi*np.fft.fftfreq(size, d=length/size)
    return np.column_stack((k, np.zeros((size, 2))))


def evolve(psi0, length, times, mass):
    """Exact independent Fourier modes, not a PDE time stepping method.

Norm and energy are spatial integrals. Current contains all three local
components; spin is <Sigma>, so physical S=<Sigma>/2. Energy drift is absolute
(mixed signed energies may cancel); energy_scale is conserved sqrt(<H^2>).
"""
    psi0 = np.asarray(psi0, dtype=complex)
    times = np.asarray(times, dtype=float)
    if psi0.ndim != 2 or psi0.shape[1] != 4 or psi0.shape[0] < 2 or not np.all(np.isfinite(psi0)):
        raise ValueError('psi0 must be finite with shape (N>=2, 4).')
    if times.ndim != 1 or not times.size or not np.all(np.isfinite(times)):
        raise ValueError('times must be a nonempty finite vector.')
    p = wave_numbers(len(psi0), length)
    h = hamiltonian(p, mass)
    e = np.sqrt(p[:, 0]**2+mass**2)
    initial = np.fft.fft(psi0, axis=0, norm='ortho')
    hi = np.einsum('nij,nj->ni', h, initial)
    et = times[:, None]*e
    modes = (np.cos(et)[..., None]*initial[None]
             - 1j*(times[:, None]*np.sinc(et/np.pi))[..., None]*hi[None])
    psi = np.fft.ifft(modes, axis=1, norm='ortho')
    dx = length/len(psi0)
    density = np.sum(abs(psi)**2, axis=-1)
    norm = dx*np.sum(density, axis=1)
    current = np.einsum('tna,iad,tnd->tni', psi.conj(), ALPHA, psi, optimize=True).real
    spin = dx*np.einsum('tna,iad,tnd->ti', psi.conj(), SIGMA, psi, optimize=True).real
    spin = np.divide(spin, norm[:, None], out=np.zeros_like(spin), where=norm[:, None] != 0)
    hm = np.einsum('nij,tnj->tni', h, modes)
    energy = dx*np.sum((modes.conj()*hm).real, axis=(1, 2))
    return dict(psi=psi, density=density, current=current, spin=spin, norm=norm, energy=energy,
                energy_scale=float(np.sqrt(dx*np.sum(abs(hi)**2))))


def initial_packets(size, length, mass=1.):
    """Same standard-mass initial arrays are passed to every directional run.

Positive/negative packets are projected from a common z-up seed. Mixed uses
0.8 positive + 0.6i negative. Generic is localized in all four components.
The additional spin control starts exactly polarized along Sigma_z=+1.
"""
    x = (np.arange(size)/size-.5)*length
    envelope = np.exp(-x*x/(4*3.**2)+1j*1.2*x)
    seed = envelope[:, None]*np.array([1, 0, 0, 0])
    p = wave_numbers(size, length)
    _, plus, minus = energy_projectors(p, mass)
    modes = np.fft.fft(seed, axis=0, norm='ortho')
    normalize = lambda s: s/np.sqrt(length/size*np.sum(abs(s)**2))
    projected = lambda proj: normalize(np.fft.ifft(np.einsum('nij,nj->ni', proj, modes), axis=0, norm='ortho'))
    positive, negative = projected(plus), projected(minus)
    generic = envelope[:, None]*np.array([1, .4j, .3, -.2j])[None]
    generic *= np.exp(1j*x[:, None]*np.array([0, -.3, .2, -.5]))
    return x, dict(positive=positive, negative=negative,
        mixed=normalize(.8*positive+.6j*negative), generic=normalize(generic), spin_polarized=normalize(seed))


def compare(run, reference, length):
    """Per-observation errors; L2 includes dx, Linf is max component magnitude."""
    delta = run['psi']-reference['psi']
    dx = length/delta.shape[1]
    result = dict(L2=np.sqrt(dx*np.sum(abs(delta)**2, axis=(1, 2))),
        Linf=np.max(abs(delta), axis=(1, 2)),
        density_Linf=np.max(abs(run['density']-reference['density']), axis=1),
        current_Linf=np.max(abs(run['current']-reference['current']), axis=(1, 2)),
        spin_Linf=np.max(abs(run['spin']-reference['spin']), axis=1),
        energy_difference=abs(run['energy']-reference['energy']))
    result.update({f'component_{i}_Linf': np.max(abs(delta[..., i]), axis=1) for i in range(4)})
    return result
