"""Free Klein-Gordon calibration: (+---), c=hbar=1, fixed scalar mass squared.

The directional state is effective state space, not particle interior structure.
Only its invariant is supplied to the Fourier solver; B is never a wave number.
"""
import numpy as np
from scipy.special import eval_legendre

from projection_lab.analysis import directional_moments
from projection_lab.angular_states import construct_states
from projection_lab.relativity import four_vector, minkowski_norm_squared

LABELS = ('isotropic', 'dipole', 'qz', 'qxy', 'mixed', 'random')
RANDOM_SEED = 90210


def random_parameters():
    rng = np.random.default_rng(RANDOM_SEED)
    axes = rng.normal(size=(12, 3))
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    coefficients = rng.uniform(-1, 1, 12)
    coefficients *= .95 / np.sum(abs(coefficients))
    return axes, coefficients, np.tile(np.arange(1, 7), 2)


def directional_states(directions, target_mass=1.):
    """Return continuum-normalized positive densities with analytic mass target.

    All shapes have mean 1. Orthogonality gives B=(4*pi/3)*dipole vector;
    higher Legendre orders integrate to zero in A and B. No quadrature fit here.
    The random shape is globally >=0.05, since |P_l|<=1 and sum |a_j|=.95.
    """
    if not np.isfinite(target_mass) or target_mass <= 0:
        raise ValueError('target_mass must be positive and finite.')
    old = construct_states(directions)
    x, y, z = np.asarray(directions).T
    axes, coefficients, orders = random_parameters()
    shapes = dict(isotropic=old['A'], dipole=old['E'], qz=old['B'], qxy=old['C'],
                  mixed=1+.25*x+.35*(3*z*z-1)/2+.15*(x*x-y*y)+.2*eval_legendre(3, z),
                  random=1+sum(a*eval_legendre(int(l), directions@axis)
                               for axis, a, l in zip(axes, coefficients, orders)))
    dipoles = {label: np.zeros(3) for label in LABELS}
    dipoles['dipole'] = np.array([.5, 0, 0])
    dipoles['mixed'] = np.array([.25, 0, 0])
    dipoles['random'] = np.sum(coefficients[orders == 1, None]*axes[orders == 1], axis=0)
    states, references = {}, {}
    for label, shape in shapes.items():
        scale = target_mass/(4*np.pi*np.sqrt(1-np.dot(dipoles[label], dipoles[label])/9))
        states[label] = scale*shape
        references[label] = dict(scale=float(scale), A=float(4*np.pi*scale),
                                 B=(4*np.pi*scale*dipoles[label]/3).tolist())
    return states, references


def invariant(directions, rho, weights):
    a, b = directional_moments(directions, rho, weights)
    mass_squared = minkowski_norm_squared(four_vector(a, b))
    if mass_squared < 0:
        raise ValueError('Negative signed invariant; debug quadrature before taking square root.')
    return a, b, mass_squared


def match_mass(directions, rho, weights, target_mass=1.):
    """Rescale once, then independently reintegrate in the caller."""
    if not np.isfinite(target_mass) or target_mass <= 0:
        raise ValueError('target_mass must be positive and finite.')
    _, _, mass_squared = invariant(directions, rho, weights)
    if mass_squared == 0:
        raise ValueError('A null state cannot be rescaled to a positive mass.')
    return rho*(target_mass/np.sqrt(mass_squared))


def dispersion(k, mass_squared):
    if not np.isscalar(mass_squared) or not np.isfinite(mass_squared) or mass_squared < 0:
        raise ValueError('mass_squared must be a finite nonnegative scalar.')
    k = np.asarray(k, dtype=float)
    if not np.all(np.isfinite(k)):
        raise ValueError('Wave numbers must be finite.')
    return np.sqrt(k*k+mass_squared)


def evolve(phi0, pi0, length, times, mass_squared):
    """Exact Fourier mode evolution on a periodic interval, including omega=0.

    Returns complex arrays (time, x), even for real initial data. Energy uses
    1/2 integral (|pi|²+|phi_x|²+m²|phi|²), via Parseval, consistently for both.
    Time values are observations, not integration steps. No CFL constraint.
    """
    phi0, pi0 = np.asarray(phi0, dtype=complex), np.asarray(pi0, dtype=complex)
    times = np.asarray(times, dtype=float)
    if (phi0.ndim != 1 or len(phi0) < 2 or phi0.shape != pi0.shape
            or not np.all(np.isfinite(phi0)) or not np.all(np.isfinite(pi0))):
        raise ValueError('Initial field and velocity must be matching finite vectors.')
    if not np.isscalar(length) or not np.isfinite(length) or length <= 0:
        raise ValueError('length must be positive and finite.')
    if times.ndim != 1 or len(times) == 0 or not np.all(np.isfinite(times)):
        raise ValueError('times must be a nonempty finite vector.')
    k = 2*np.pi*np.fft.fftfreq(len(phi0), d=length/len(phi0))
    omega = dispersion(k, mass_squared)
    phase = times[:, None]*omega
    cosine = np.cos(phase)
    sine_over_omega = times[:, None]*np.sinc(phase/np.pi)
    f0, v0 = np.fft.fft(phi0), np.fft.fft(pi0)
    field = cosine*f0+sine_over_omega*v0
    velocity = -omega*np.sin(phase)*f0+cosine*v0
    energy = length/(2*len(phi0)**2)*np.sum(abs(velocity)**2+omega**2*abs(field)**2, axis=1)
    return dict(phi=np.fft.ifft(field, axis=1), pi=np.fft.ifft(velocity, axis=1),
                energy=energy)


def packet(grid_size=512, length=120.):
    x = (np.arange(grid_size)/grid_size-.5)*length
    phi0 = np.exp(-x*x/18)*np.cos(1.2*x)
    return x, phi0, np.zeros_like(phi0)


def compare(run, reference, length):
    dx = length/run['phi'].shape[1]
    delta, delta_pi = run['phi']-reference['phi'], run['pi']-reference['pi']
    return dict(L2=np.sqrt(dx*np.sum(abs(delta)**2, axis=1)),
                Linf=np.max(abs(delta), axis=1),
                phase_space_L2=np.sqrt(dx*np.sum(abs(delta)**2+abs(delta_pi)**2, axis=1)),
                energy_difference=abs(run['energy']-reference['energy']))


def plane_wave_residual(k, solution_mass_squared, equation_mass_squared, h):
    """Independent centered second differences of exp(i(kx-omega*t)).

    Sample a fixed interior x,t mesh and evaluate offsets analytically: no
    periodicity assumption or boundary stencil contamination. Return max |R|.
    """
    omega = dispersion(k, solution_mass_squared)
    x, t = np.meshgrid(np.linspace(-2, 2, 17), np.linspace(0, 2, 13))
    def field(x, t):
        return np.exp(1j*(k*x-omega*t))
    center = field(x, t)
    dtt = (field(x, t+h)-2*center+field(x, t-h))/h**2
    dxx = (field(x+h, t)-2*center+field(x-h, t))/h**2
    return dtt-dxx+equation_mass_squared*center
