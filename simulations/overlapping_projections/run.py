"""Headless smoke check for the literal light/sphere shadow geometry."""
from pathlib import Path
import sys
import numpy as np
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from simulations.overlapping_projections.model import LightSource, ShadowField, is_shadowed, tangent_ring, shadow_counts


def main():
    light = np.array([3.4, 0., 0.])
    ring = tangent_ring(light)
    assert np.allclose(np.linalg.norm(ring, axis=1), 1)
    assert np.allclose(np.sum(ring*(light-ring), axis=1), 0)
    assert is_shadowed([-2, 0, 0], light)
    assert not is_shadowed([2, 0, 0], light)
    print('PASS: tangent rays touch the sphere; the shadow lies behind it.')
    sources = [LightSource(1), LightSource(2, azimuth=25)]
    assert shadow_counts([[-2, 0, 0], [2, 0, 0], [0, 0, 0]], sources).tolist() == [2, 0, 0]
    field = ShadowField()
    field.update(sources)
    before = field.counts.copy()
    sources[1].advance(2)
    field.update(sources)
    assert np.any(before != field.counts)
    sources[1].enabled = False
    field.update(sources)
    assert field.counts.max() == 1
    print('PASS: overlap evolves with motion; disabled lights do not contribute.')


if __name__ == '__main__':
    main()
