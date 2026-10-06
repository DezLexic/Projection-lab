"""Point lights, an opaque sphere, and geometric shadows. No field-density model."""
from dataclasses import dataclass, field
import numpy as np


@dataclass
class LightSource:
    """Editable point source; angles are degrees and distance is from the origin."""

    id: int
    azimuth: float = 0.0
    elevation: float = 0.0
    distance: float = 3.4
    enabled: bool = True
    visible: bool = True
    show_shadow: bool = True
    show_rays: bool = True
    color: str = '#e6b85d'
    orbit_speed: float = 18.0
    reset_azimuth: float = field(init=False)

    def __post_init__(self):
        self.set_coordinates(self.azimuth, self.elevation, self.distance)

    @property
    def position(self):
        azimuth, elevation = np.deg2rad([self.azimuth, self.elevation])
        return self.distance * np.array([
            np.cos(elevation)*np.cos(azimuth),
            np.cos(elevation)*np.sin(azimuth), np.sin(elevation)])

    def set_coordinates(self, azimuth=None, elevation=None, distance=None):
        a = self.azimuth if azimuth is None else float(azimuth)
        e = self.elevation if elevation is None else float(elevation)
        d = self.distance if distance is None else float(distance)
        if not np.isfinite([a, e, d]).all() or not -90 <= e <= 90 or d <= 1:
            raise ValueError('Use finite angles, elevation -90..90 and distance > 1')
        self.azimuth, self.elevation, self.distance = a % 360, e, d
        self.reset_azimuth = self.azimuth

    def advance(self, seconds, speed=1.0):
        self.azimuth = (self.azimuth + self.orbit_speed*seconds*speed) % 360

    def reset(self):
        self.azimuth = self.reset_azimuth

    @classmethod
    def default(cls, source_id, ordinal):
        axes = [(0, 0), (90, 0), (0, 90), (180, 0), (270, 0), (0, -90)]
        if ordinal < len(axes):
            azimuth, elevation = axes[ordinal]
        else:
            # An extensible low-discrepancy sphere sequence; existing lights
            # never move when another light is added.
            k = ordinal - len(axes) + 1
            azimuth = (k * 137.50776405003785) % 360
            z = 2*((k * np.sqrt(2)) % 1)-1
            elevation = np.rad2deg(np.arcsin(z))
        return cls(source_id, azimuth, elevation,
                   orbit_speed=18.0 + 3.0*(ordinal % 5))


def _light(light, radius):
    light = np.asarray(light, dtype=float)
    if light.shape != (3,) or not np.isfinite(light).all():
        raise ValueError("light must be a finite 3-vector")
    if not np.isfinite(radius) or radius <= 0 or np.linalg.norm(light) <= radius:
        raise ValueError("the light must lie outside a positive-radius sphere")
    return light


def is_shadowed(points, light, radius=1.0):
    """True if the segment light->point meets the sphere strictly before point.

    Tangency before the endpoint counts as blocked. The light itself and the
    near sphere surface are not blocked. Interior points may be blocked; the
    surrounding-space overlap calculation explicitly excludes the solid object.
    """
    light = _light(light, radius)
    x = np.asarray(points, dtype=float)
    if x.shape[-1:] != (3,) or not np.isfinite(x).all():
        raise ValueError("points must have finite (...,3) coordinates")
    delta = x - light
    aa = np.sum(delta*delta, axis=-1)
    bb = np.sum(delta*light, axis=-1)
    cc = light @ light - radius**2
    disc = bb*bb-aa*cc
    tolerance = 32*np.finfo(float).eps * (bb*bb+aa*cc)
    # Rationalized entry root avoids subtracting nearly equal positive numbers.
    denominator = -bb + np.sqrt(np.maximum(disc, 0))
    entry = np.divide(cc, denominator, out=np.full_like(aa, np.inf), where=denominator > 0)
    return (aa > 0) & (bb < 0) & (disc >= -tolerance) & (entry < 1-1e-12)


def plane_frame(normal):
    n = np.asarray(normal, dtype=float)
    n = n/np.linalg.norm(n)
    ref = np.eye(3)[np.argmin(np.abs(n))]
    u = np.cross(n, ref)
    u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def tangent_ring(light, radius=1.0, segments=64):
    light = _light(light, radius)
    distance = np.linalg.norm(light)
    n = light/distance
    u, v = plane_frame(n)
    phi = np.arange(segments)*2*np.pi/segments
    return (radius**2/distance*n + radius*np.sqrt(1-(radius/distance)**2)
            * (np.cos(phi)[:, None]*u + np.sin(phi)[:, None]*v))


def shadow_surface(light, radius=1.0, reach=5.0, segments=64, cap_rings=12):
    """Closed analytic umbra boundary clipped by a concentric viewing sphere.

    Returns vertices and triangular indices, with no renderer dependency.
    The near boundary follows the occluder's rear spherical cap: no geometry
    fills the space between the point light and the sphere. The far spherical
    cap is only the visualization cutoff, not a physical end to the shadow.
    """
    light = _light(light, radius)
    if not np.isfinite(reach) or reach <= radius:
        raise ValueError("reach must exceed sphere radius")
    d = np.linalg.norm(light)
    n = light/d
    u, v = plane_frame(n)
    phi = np.arange(segments)*2*np.pi/segments
    radial = np.cos(phi)[:, None]*u + np.sin(phi)[:, None]*v
    slope2 = radius**2/(d*d-radius**2)
    far_z = (slope2*d - np.sqrt((1+slope2)*reach**2-slope2*d*d))/(1+slope2)
    near_angle, far_angle = np.arccos(radius/d), np.arccos(np.clip(far_z/reach, -1, 1))
    vertices, faces = [], []

    def ring(r, angle):
        start = len(vertices)
        vertices.extend(r*(np.cos(angle)*n + np.sin(angle)*radial))
        return np.arange(start, start+segments)

    def bridge(a, b):
        for j in range(segments):
            k = (j+1) % segments
            faces.extend(((a[j], b[j], a[k]), (a[k], b[j], b[k])))

    near, far = ring(radius, near_angle), ring(reach, far_angle)
    bridge(near, far)
    for r, angle, first in ((radius, near_angle, near), (reach, far_angle, far)):
        previous = first
        for theta in np.linspace(angle, np.pi, cap_rings+1)[1:-1]:
            current = ring(r, theta)
            bridge(previous, current)
            previous = current
        pole = len(vertices)
        vertices.append(-r*n)
        for j in range(segments):
            faces.append((previous[j], pole, previous[(j+1) % segments]))
    return np.asarray(vertices), np.asarray(faces, dtype=int)


def shadow_counts(points, sources, radius=1.0):
    """Count enabled sources blocked at each sample, excluding the solid sphere."""
    points = np.asarray(points, dtype=float)
    counts = np.zeros(points.shape[:-1], dtype=np.uint32)
    for source in sources:
        if source.enabled:
            counts += is_shadowed(points, source.position, radius)
    counts[np.sum(points*points, axis=-1) <= radius**2] = 0
    return counts


class ShadowField:
    """Cell-center samples inside the viewing sphere, cached per source."""

    def __init__(self, resolution=48, reach=5.0, radius=1.0):
        self.resolution, self.reach, self.radius = resolution, reach, radius
        self.spacing = 2*reach/resolution
        axis = -reach + (np.arange(resolution)+.5)*self.spacing
        self.points = np.stack(np.meshgrid(axis, axis, axis, indexing='ij'), axis=-1).reshape(-1, 3, order='F')
        norm2 = np.sum(self.points*self.points, axis=1)
        self.outside = (norm2 > radius**2) & (norm2 <= reach**2)
        self.counts = np.zeros(len(self.points), dtype=np.uint32)
        self._cache = {}
        self.version = 0

    def update(self, sources):
        changed = False
        enabled = {source.id for source in sources if source.enabled}
        for source_id in set(self._cache)-enabled:
            _, mask = self._cache.pop(source_id)
            self.counts -= mask
            changed = True
        for source in sources:
            if not source.enabled:
                continue
            position = tuple(source.position)
            old = self._cache.get(source.id)
            if old is not None and old[0] == position:
                continue
            if old is not None:
                self.counts -= old[1]
            mask = is_shadowed(self.points, position, self.radius) & self.outside
            self._cache[source.id] = (position, mask)
            self.counts += mask
            changed = True
        if changed:
            self.version += 1
        return changed
