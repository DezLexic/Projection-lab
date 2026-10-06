"""Optional off-screen verification of the one-light visual checkpoint."""
import pytest
import os
import sys
from time import perf_counter
pytest.importorskip('pyvista')
from simulations.overlapping_projections.viewer import make_preview, cone_mesh
from simulations.overlapping_projections.viewer import ShadowCaster
from simulations.overlapping_projections.viewer import ShadowSandbox
from simulations.overlapping_projections.model import LightSource, is_shadowed
import numpy as np
import pyvista as pv


def test_single_light_preview():
    mesh = cone_mesh([3.4, 0, 0])
    assert mesh.n_open_edges == 0
    pl = make_preview(off_screen=True)
    try:
        image = pl.screenshot(return_img=True)
        assert image.shape[:2] == (800, 1200)
        assert image.std() > 10
    finally:
        pl.close()


def test_two_independent_casters():
    pl = pv.Plotter(off_screen=True)
    try:
        first = ShadowCaster(pl, LightSource.default(1, 0))
        second = ShadowCaster(pl, LightSource.default(2, 1))
        original = first.shadow.mapper.dataset.points.copy()
        for caster in (first, second):
            points = caster.shadow.mapper.dataset.points
            outside = np.linalg.norm(points, axis=1) > 1+1e-5
            assert is_shadowed(points[outside], caster.source.position).all()
        second.source.set_coordinates(azimuth=170, elevation=35)
        second.update_geometry()
        np.testing.assert_array_equal(first.shadow.mapper.dataset.points, original)
        second.remove()
        assert first.shadow in pl.renderer.actors.values()
    finally:
        pl.close()


def test_controls_move_select_toggle_and_remove():
    app = ShadowSandbox(off_screen=True)
    try:
        camera = tuple(app.scene_renderer.camera.position)
        original = app.sources[0].position.copy()
        source = app.add_light()
        slider = app.sliders['azimuth']
        slider.GetRepresentation().SetValue(135)
        slider.InvokeEvent('InteractionEvent')
        assert source.azimuth == 135
        np.testing.assert_allclose(app.sources[0].position, original)
        np.testing.assert_allclose(app.casters[source.id].marker.position, source.position)
        app.toggle_source('enabled')
        assert not app.casters[source.id].shadow.visibility
        app.select_offset(-1)
        assert app.selected.id == 1
        assert app.sliders['azimuth'].GetRepresentation().GetValue() == 0
        app.toggle_global('show_rays')
        assert all(not c.rays.visibility for c in app.casters.values())
        app.remove_selected()
        app.remove_selected()
        assert app.selected is None and not app.casters
        assert not app.sliders['azimuth'].GetEnabled()
        app.add_light()
        assert app.selected.id == 3
        assert tuple(app.scene_renderer.camera.position) == camera
        assert app.plotter.screenshot(return_img=True).std() > 10
    finally:
        app.plotter.close()


def test_overlap_only_threshold_visibility_and_empty_result():
    app = ShadowSandbox(off_screen=True)
    try:
        app.add_light()
        app.set_coordinate('azimuth', 25)
        assert app.overlap_actor is not None and app.overlap_actor.visibility
        mesh = app.overlap_actor.mapper.dataset
        assert mesh.n_cells > 0
        assert mesh.cell_data['Shadow count'].min() == 2
        app.toggle_global('overlap_only')
        assert all(not c.shadow.visibility and not c.rays.visibility for c in app.casters.values())
        counts = app.field.counts.copy()
        app.toggle_global('hide_cones')
        assert all(c.shadow.visibility for c in app.casters.values())
        np.testing.assert_array_equal(app.field.counts, counts)
        app.add_light()
        app.set_coordinate('elevation', 0)
        app.set_coordinate('azimuth', 15)
        app.set_minimum_overlap(3)
        assert app.overlap_actor.mapper.dataset.cell_data['Shadow count'].min() == 3
        app.toggle_source('enabled')
        assert not app.overlap_actor.visibility
        app.set_minimum_overlap(2)
        assert app.overlap_actor.visibility
        app.select_offset(-1)
        app.set_coordinate('azimuth', 180)
        assert not app.overlap_actor.visibility
    finally:
        app.plotter.close()


def test_play_pause_edit_reset_and_camera_independence():
    app = ShadowSandbox(off_screen=True)
    try:
        app.add_light()
        app.set_coordinate('azimuth', 25)
        app.set_coordinate('elevation', 10)
        source = app.selected
        first_counts = app.field.counts.copy()
        camera = tuple(app.scene_renderer.camera.position)
        app.toggle_play()
        app.advance(1)
        assert source.azimuth == 46
        assert source.elevation == 10 and source.distance == 3.4
        assert not np.array_equal(app.field.counts, first_counts)
        app.set_coordinate('azimuth', 75)
        app.set_speed(2)
        app.advance(.5)
        assert source.azimuth == 96
        app.toggle_play()
        app.advance(100)
        assert source.azimuth == 96
        app.reset_animation()
        assert source.azimuth == 75 and app.sources[0].azimuth == 0
        assert source.elevation == 10 and source.distance == 3.4
        assert not app.playing
        assert tuple(app.scene_renderer.camera.position) == camera
    finally:
        app.plotter.close()


def test_real_vtk_mouse_buttons_sliders_picking_and_camera_during_play():
    app = ShadowSandbox(off_screen=True)
    try:
        app.plotter.show(auto_close=False, interactive=False)
        iren = app.plotter.iren
        # Use the same VTK mouse events as the visible window, not just methods.
        iren._mouse_left_button_click(70, 740)
        assert len(app.sources) == 2
        iren._mouse_left_button_click(70, 190)
        assert app.playing
        iren._mouse_left_button_press(105, 618)
        iren._mouse_move(190, 618)
        iren._mouse_left_button_release()
        assert 170 < app.selected.azimuth < 230
        # Project the first marker to screen coordinates and click it.
        renderer = app.scene_renderer
        renderer.SetWorldPoint(*app.sources[0].position, 1)
        renderer.WorldToDisplay()
        x, y, _ = renderer.GetDisplayPoint()
        iren._mouse_left_button_click(round(x), round(y))
        assert app.selected_id == 1
        before = np.array(renderer.camera.position)
        iren._mouse_left_button_press(950, 620)
        iren._mouse_move(1000, 650)
        iren._mouse_left_button_release()
        assert not np.allclose(renderer.camera.position, before)
        before_zoom = renderer.camera.distance
        iren.interactor.MouseWheelForwardEvent()
        assert renderer.camera.distance != before_zoom
        camera = tuple(renderer.camera.position)
        app._last_tick -= .1
        iren.interactor.InvokeEvent('TimerEvent')
        assert app.sources[0].azimuth > 0
        assert tuple(renderer.camera.position) == camera
        iren._mouse_left_button_click(70, 190)
        assert not app.playing
    finally:
        app.plotter.close()


@pytest.mark.skipif(sys.platform != 'win32' or os.environ.get('PROJECTION_LAB_NATIVE_TEST') != '1',
                    reason='Opt-in Windows native timer check opens a viewer briefly')
def test_windows_timer_really_fires_after_play():
    app = ShadowSandbox(off_screen=False)
    try:
        app.plotter.show(auto_close=False, interactive=False)
        app.toggle_play()
        start = perf_counter()
        while perf_counter()-start < .6:
            app.plotter.iren.process_events()
        assert app.sources[0].azimuth > 0
        app.toggle_play()
        azimuth = app.sources[0].azimuth
        start = perf_counter()
        while perf_counter()-start < .15:
            app.plotter.iren.process_events()
        assert app.sources[0].azimuth == azimuth
    finally:
        app.plotter.close()
