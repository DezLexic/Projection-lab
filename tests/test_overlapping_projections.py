"""Geometric tests for a point light blocked by a solid sphere."""
from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from simulations.overlapping_projections.model import is_shadowed, tangent_ring, shadow_surface
from simulations.overlapping_projections.model import LightSource, ShadowField, shadow_counts


def test_segment_not_infinite_line():
    light = [3, 0, 0]
    points = [[2, 0, 0], [1, 0, 0], [-2, 0, 0], [4, 0, 0], [0, 2, 0], light, [.5, 0, 0]]
    assert is_shadowed(points, light).tolist() == [False, False, True, False, False, False, True]


def test_tangency_before_endpoint():
    light = np.array([3., 0, 0])
    ring = tangent_ring(light)
    np.testing.assert_allclose(np.linalg.norm(ring, axis=1), 1, atol=1e-14)
    np.testing.assert_allclose(np.sum(ring*(light-ring), axis=1), 0, atol=1e-14)
    assert is_shadowed(light+1.1*(ring-light), light).all()
    assert not is_shadowed(light+.9*(ring-light), light).any()


def test_rotation_invariance():
    rng = np.random.default_rng(23)
    points = rng.uniform(-5, 5, (4000, 3))
    light = np.array([3., 1., -2.])
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    np.testing.assert_array_equal(is_shadowed(points, light), is_shadowed(points@rotation, light@rotation))


def test_independent_segment_closest_approach_reference():
    rng = np.random.default_rng(7)
    points = rng.uniform(-5, 5, (10000, 3))
    light = np.array([3., 1., 0.])
    delta = points-light
    t = np.clip(-np.sum(delta*light, axis=1)/np.sum(delta*delta, axis=1), 0, 1)
    closest = light+t[:, None]*delta
    expected = np.sum(closest*closest, axis=1) < 1
    np.testing.assert_array_equal(is_shadowed(points, light), expected)


def test_shadow_mesh_is_closed_and_starts_at_sphere():
    light = np.array([3.4, 0., 0.])
    vertices, triangles = shadow_surface(light)
    assert np.isfinite(vertices).all()
    # Nothing on the source side of the tangency plane.
    assert vertices[:, 0].max() <= 1/3.4+1e-12
    assert np.linalg.norm(vertices, axis=1).min() >= 1-1e-12
    edges = np.sort(np.concatenate((triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]])), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    assert np.all(counts == 2)
    # All vertices except the sphere-contact boundary are in the shadow.
    outside = np.linalg.norm(vertices, axis=1) > 1+1e-10
    assert is_shadowed(vertices[outside], light).all()


@pytest.mark.parametrize('light,radius', [([0, 0, 0], 1), ([1, 0, 0], 1), ([3, 0, 0], 0), ([np.nan, 0, 0], 1)])
def test_invalid_light(light, radius):
    with pytest.raises(ValueError):
        is_shadowed([0, 0, 0], light, radius)


def test_overlap_counts_enabled_vs_display_and_solid_exclusion():
    sources = [LightSource(1), LightSource(2), LightSource(3, azimuth=180)]
    points = [[-2, 0, 0], [2, 0, 0], [0, 0, 0], [0, 2, 0]]
    np.testing.assert_array_equal(shadow_counts(points, sources), [2, 1, 0, 0])
    sources[0].show_shadow = sources[0].visible = sources[0].show_rays = False
    np.testing.assert_array_equal(shadow_counts(points, sources), [2, 1, 0, 0])
    sources[0].enabled = False
    np.testing.assert_array_equal(shadow_counts(points, sources), [1, 1, 0, 0])


def test_cached_field_matches_direct_counts_after_edits_and_removal():
    field = ShadowField(resolution=20)
    sources = [LightSource.default(i+1, i) for i in range(8)]
    for action in range(5):
        if action == 1:
            sources[0].set_coordinates(azimuth=42, elevation=-32, distance=2)
        elif action == 2:
            sources[1].enabled = False
        elif action == 3:
            sources.pop(2)
        elif action == 4:
            sources.clear()
        assert field.update(sources)
        expected = shadow_counts(field.points, sources)
        expected[~field.outside] = 0
        np.testing.assert_array_equal(field.counts, expected)
        assert not field.update(sources)


def test_default_positions_and_coordinate_validation():
    sources = [LightSource.default(i+1, i) for i in range(20)]
    np.testing.assert_allclose([s.position for s in sources[:6]],
                              3.4*np.concatenate((np.eye(3), -np.eye(3))), atol=1e-14)
    assert len({tuple(np.round(s.position, 6)) for s in sources}) == 20
    for invalid in [dict(distance=1), dict(elevation=91), dict(azimuth=np.nan)]:
        with pytest.raises(ValueError):
            sources[0].set_coordinates(**invalid)
