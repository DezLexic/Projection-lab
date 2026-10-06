"""Interactive multi-light sandbox using the verified one-light geometry."""
from pathlib import Path
import sys
from time import perf_counter
import numpy as np
if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from simulations.overlapping_projections.model import LightSource, ShadowField, tangent_ring, shadow_surface


def cone_mesh(light, radius=1.0, reach=5.0, hide_contact=False):
    import pyvista as pv
    points, faces = shadow_surface(light, radius, reach)
    if hide_contact:
        # The opaque sphere supplies this contact surface. Avoid coincident
        # translucent polygons on its surface; the mathematical mesh is closed.
        on_object = np.isclose(np.linalg.norm(points, axis=1), radius)
        faces = faces[~np.all(on_object[faces], axis=1)]
    return pv.PolyData(points, np.column_stack((np.full(len(faces), 3), faces))).compute_normals(
        consistent_normals=True, auto_orient_normals=True)


class ShadowCaster:
    """The original one-light scene primitive, with independently owned actors."""

    def __init__(self, plotter, source):
        import pyvista as pv
        self.plotter, self.source = plotter, source
        self.marker = plotter.add_mesh(pv.Sphere(radius=.13), color=source.color,
                                       lighting=False, reset_camera=False)
        self.halo = plotter.add_mesh(pv.Sphere(radius=.20, theta_resolution=12, phi_resolution=8), color='#ffffff',
                                     style='wireframe', opacity=.5,
                                     pickable=False, reset_camera=False)
        self.shadow = plotter.add_mesh(cone_mesh(source.position, hide_contact=True),
                                       color=source.color, opacity=.20,
                                       smooth_shading=True, lighting=False,
                                       pickable=False, reset_camera=False)
        self.rays = plotter.add_mesh(self.ray_mesh(), color=source.color, opacity=.55,
                                     pickable=False, reset_camera=False)
        self._shape_distance = None
        self.update_geometry()

    def ray_mesh(self):
        import pyvista as pv
        points = np.vstack((self.source.position, tangent_ring(self.source.position)[::8]))
        return pv.PolyData(points, lines=np.array([[2, 0, j] for j in range(1, 9)]))

    def update_geometry(self):
        self.marker.position = self.source.position
        self.halo.position = self.source.position
        # Orbiting changes only orientation. Reuse the exact analytical mesh,
        # rebuilding its shape only when the source distance changes.
        if self._shape_distance != self.source.distance:
            self._base = cone_mesh([self.source.distance, 0, 0], hide_contact=True)
            self.shadow.mapper.dataset = self._base.copy()
            self._shape_distance = self.source.distance
        a, e = np.deg2rad([self.source.azimuth, self.source.elevation])
        rotation = np.array([[np.cos(e)*np.cos(a), -np.sin(a), -np.sin(e)*np.cos(a)],
                             [np.cos(e)*np.sin(a), np.cos(a), -np.sin(e)*np.sin(a)],
                             [np.sin(e), 0, np.cos(e)]])
        mesh = self.shadow.mapper.dataset
        mesh.points = self._base.points @ rotation.T
        for base_data, data in ((self._base.point_data, mesh.point_data),
                                (self._base.cell_data, mesh.cell_data)):
            if 'Normals' in base_data:
                data['Normals'] = base_data['Normals'] @ rotation.T
        self.rays.mapper.dataset = self.ray_mesh()

    def set_visibility(self, *, selected=False, lights=True, shadows=True, rays=True):
        source = self.source
        self.marker.visibility = source.visible and lights
        self.marker.prop.opacity = 1 if source.enabled else .25
        self.halo.visibility = selected and self.marker.visibility
        self.shadow.visibility = source.enabled and source.show_shadow and shadows
        self.rays.visibility = source.enabled and source.show_rays and rays

    def remove(self):
        for actor in (self.marker, self.halo, self.shadow, self.rays):
            self.plotter.remove_actor(actor, reset_camera=False, render=False)


def make_preview(*, off_screen=False, sources=None):
    import pyvista as pv
    sources = [LightSource(1)] if sources is None else sources
    pl = pv.Plotter(off_screen=off_screen, window_size=(1200, 800), title='Shadow sandbox - geometry preview')
    pl.set_background('#18212b')
    pl.add_mesh(pv.Sphere(radius=1, theta_resolution=96, phi_resolution=64),
                color='#e0e4e7', smooth_shading=True, opacity=1)
    for source in sources:
        caster = ShadowCaster(pl, source)
        caster.set_visibility(selected=source is sources[0])
    pl.add_text(f'{len(sources)} light(s). Analytical shadows.', position='upper_left', font_size=19, color='#e7ecf2')
    pl.add_text('Drag to rotate / scroll to zoom', position='lower_left', font_size=11, color='#97a7b8')
    pl.camera_position = [(4, -13, 7), (0, 0, 0), (0, 0, 1)]
    return pl


class ShadowSandbox:
    """Own scene state, reusable casters and a separate, fixed control viewport."""

    def __init__(self, *, off_screen=False):
        import pyvista as pv
        self.plotter = pv.Plotter(off_screen=off_screen, window_size=(1200, 800),
                                  shape=(1, 2), col_weights=[.30, .70], border=False,
                                  title='Shadow sandbox')
        self.sources = []
        self.casters = {}
        self.selected_id = None
        self.next_id = 1
        self.ordinal = 0
        self.show_lights = self.show_shadows = self.show_rays = True
        self.show_overlap = True
        self.overlap_only = False
        self.hide_cones = True
        self.minimum_overlap = 2
        self.playing = False
        self.speed = 1.0
        self._last_tick = perf_counter()
        self.field = ShadowField()
        self.overlap_actor = None
        self._overlap_key = None
        self.grid = pv.ImageData(dimensions=(self.field.resolution+1,)*3,
                                 spacing=(self.field.spacing,)*3,
                                 origin=(-self.field.reach,)*3)
        self._syncing = True
        self.buttons, self.labels, self.sliders = {}, {}, {}
        self.plotter.subplot(0, 1)
        self.scene_renderer = self.plotter.renderer
        self.plotter.set_background('#18212b', all_renderers=False)
        self.plotter.enable_depth_peeling(number_of_peels=8, occlusion_ratio=0)
        self.plotter.add_mesh(pv.Sphere(radius=1, theta_resolution=96, phi_resolution=64),
                              color='#e0e4e7', smooth_shading=True, pickable=False)
        self.plotter.add_text('Drag to rotate / scroll to zoom / click a light to select',
                              position='lower_left', font_size=10, color='#97a7b8')
        self.status = self.plotter.add_text('', position=(.025, .06), viewport=True,
                                            font_size=8, color='#a9becd')
        self.legend = self.plotter.add_text(
            'SHADOW COUNT   1: amber   2: teal   3: pale blue   4+: white',
            position=(.025, .95), viewport=True, font_size=8, color='#c5dae4')
        self.plotter.camera_position = [(5.4, -17.55, 9.45), (0, 0, 0), (0, 0, 1)]
        self.plotter.subplot(0, 0)
        self.plotter.set_background('#101820', all_renderers=False)
        self._build_panel()
        self.plotter.iren.add_observer('LeftButtonPressEvent', self._click)
        self._syncing = False
        self.add_light()
        # One short callback per VTK event; never run a blocking animation loop.
        self.plotter.iren.add_observer('TimerEvent', self._on_timer)
        self.timer_id = None

    @property
    def selected(self):
        return next((s for s in self.sources if s.id == self.selected_id), None)

    def _text(self, key, text, x, y, size=15, color='#dde5ed'):
        actor = self.plotter.add_text(text, position=(x, y), viewport=True,
                                     font_size=size, color=color, render=False)
        actor.GetTextProperty().SetFontSize(size)
        self.labels[key] = actor
        return actor

    def _button(self, key, text, x, y, width, callback):
        actor = self._text(key, text, x, y)
        actor.GetTextProperty().SetBackgroundColor(.14, .21, .28)
        actor.GetTextProperty().SetBackgroundOpacity(1)
        self.buttons[key] = (x, y-.004, width, .029, callback)

    def _slider(self, key, label, y, bounds, value, callback):
        self._text(key+'_label', label, .06, y+.025)
        widget = self.plotter.add_slider_widget(
            callback, bounds, value=value, pointa=(.08, y), pointb=(.91, y),
            title='', color='#a7c5d6', interaction_event='always',
            slider_width=.018, tube_width=.006)
        rep = widget.GetRepresentation()
        rep.SetShowSliderLabel(False)
        rep.SetSliderLength(.025)
        rep.SetEndCapLength(.006)
        rep.SetEndCapWidth(.018)
        self.sliders[key] = widget

    def _build_panel(self):
        self._text('title', 'LIGHTS', .06, .962, 18, '#f0c674')
        self._button('add', '  Add Light  ', .06, .915, .40, self.add_light)
        self._button('remove', '  Remove  ', .54, .915, .40, self.remove_selected)
        self._button('previous', ' < Previous ', .06, .872, .43, lambda: self.select_offset(-1))
        self._button('next', ' Next > ', .57, .872, .37, lambda: self.select_offset(1))
        self._text('selected', '', .06, .834)
        for key, label, y, bounds, value in [
            ('azimuth', 'Azimuth', .772, (0, 360), 0),
            ('elevation', 'Elevation', .712, (-90, 90), 0),
            ('distance', 'Distance', .652, (1.15, 4.5), 3.4),
        ]:
            self._slider(key, label, y, bounds, value,
                         lambda value, key=key: self.set_coordinate(key, value))
        for key, label, y in [('enabled', 'Enabled', .607),
                              ('show_shadow', 'Show shadow', .572),
                              ('show_rays', 'Show rays', .537)]:
            self._button(key, label, .06, y, .88, lambda key=key: self.toggle_source(key))
        self._text('overlap_title', 'OVERLAP', .06, .490, 17, '#f0c674')
        for key, label, y in [('show_overlap', 'Show overlap', .450),
                              ('overlap_only', 'Overlap only', .415),
                              ('hide_cones', 'Hide cones in overlap only', .380)]:
            self._button(key, label, .06, y, .88, lambda key=key: self.toggle_global(key))
        self._slider('minimum_overlap', 'Minimum overlap: 2', .316, (2, 3), 2,
                     self.set_minimum_overlap)
        self._text('animation_title', 'ANIMATION', .06, .269, 17, '#f0c674')
        self._button('play', '  Play  ', .06, .230, .40, self.toggle_play)
        self._button('reset', '  Reset  ', .54, .230, .40, self.reset_animation)
        self._slider('speed', 'Speed: 1.0x', .165, (.1, 3), 1, self.set_speed)
        self._text('global_title', 'GLOBAL', .06, .120, 17, '#f0c674')
        for key, label, x in [('show_lights', 'Lights', .06),
                               ('show_shadows', 'Shadows', .36),
                               ('show_rays', 'Rays', .73)]:
            self._button('global_'+key, label, x, .077, .28,
                         lambda key=key: self.toggle_global(key))
        self._text('hint', 'Click labels to toggle', .06, .024, 13, '#97a7b8')

    def _click(self, *_):
        x, y = self.plotter.iren.get_event_position()
        width, height = self.plotter.window_size
        if x < width*.30:
            px, py = x/(width*.30), y/height
            for left, bottom, w, h, callback in self.buttons.values():
                if left <= px <= left+w and bottom <= py <= bottom+h:
                    callback()
                    return
        else:
            from vtkmodules.vtkRenderingCore import vtkPropPicker
            picker = vtkPropPicker()
            picker.PickFromListOn()
            for caster in self.casters.values():
                if caster.marker.visibility:
                    picker.AddPickList(caster.marker)
            picker.Pick(x, y, 0, self.scene_renderer)
            for source_id, caster in self.casters.items():
                if picker.GetActor() == caster.marker:
                    self.select(source_id)
                    break

    def add_light(self):
        self.plotter.subplot(0, 1)
        source = LightSource.default(self.next_id, self.ordinal)
        self.next_id += 1
        self.ordinal += 1
        self.sources.append(source)
        self.casters[source.id] = ShadowCaster(self.plotter, source)
        self.selected_id = source.id
        self.refresh()
        return source

    def remove_selected(self):
        source = self.selected
        if source is None:
            return
        index = self.sources.index(source)
        self.plotter.subplot(0, 1)
        self.casters.pop(source.id).remove()
        self.sources.remove(source)
        self.selected_id = self.sources[min(index, len(self.sources)-1)].id if self.sources else None
        self.refresh()

    def select(self, source_id):
        if source_id in self.casters:
            self.selected_id = source_id
            self.refresh()

    def select_offset(self, offset):
        if self.sources:
            index = self.sources.index(self.selected)
            self.select(self.sources[(index+offset) % len(self.sources)].id)

    def set_coordinate(self, key, value):
        if self._syncing or self.selected is None:
            return
        self.selected.set_coordinates(**{key: value})
        self.casters[self.selected_id].update_geometry()
        self.refresh()

    def toggle_source(self, key):
        if self.selected is not None:
            setattr(self.selected, key, not getattr(self.selected, key))
            self.refresh()

    def toggle_global(self, key):
        setattr(self, key, not getattr(self, key))
        if key == 'overlap_only' and self.overlap_only:
            self.show_overlap = True
        elif key == 'show_overlap' and not self.show_overlap:
            self.overlap_only = False
        self.refresh()

    def set_minimum_overlap(self, value):
        if not self._syncing:
            self.minimum_overlap = min(max(2, int(round(value))), max(2, len(self.sources)))
            self.refresh()

    def toggle_play(self):
        self.playing = not self.playing
        self._last_tick = perf_counter()
        # Windows timers created before interactor initialization can return
        # an ID without ever firing. Start the timer on the first Play click.
        if self.playing and self.timer_id is None:
            if not self.plotter.iren.interactor.GetInitialized():
                self.plotter.iren.initialize()
            self.timer_id = self.plotter.iren.create_timer(40)
        self.refresh()

    def reset_animation(self):
        self.playing = False
        for source in self.sources:
            source.reset()
            self.casters[source.id].update_geometry()
        self.refresh()

    def set_speed(self, value):
        if not self._syncing:
            self.speed = float(value)
            self.refresh()

    def _on_timer(self, *_):
        now = perf_counter()
        elapsed = min(now-self._last_tick, .25)
        self._last_tick = now
        self.advance(elapsed)

    def advance(self, seconds):
        if not self.playing or not self.sources:
            return
        for source in self.sources:
            if source.enabled:
                source.advance(seconds, self.speed)
                self.casters[source.id].update_geometry()
        self.refresh()

    def _update_overlap(self):
        import pyvista as pv
        self.field.update(self.sources)
        self.minimum_overlap = min(self.minimum_overlap, max(2, len(self.sources)))
        key = (self.field.version, self.minimum_overlap)
        visible = self.show_overlap or self.overlap_only
        if visible and key != self._overlap_key:
            self.grid.cell_data['Shadow count'] = self.field.counts
            mask = self.field.counts >= self.minimum_overlap
            self.plotter.subplot(0, 1)
            if mask.any():
                # Keep boundaries of each count band, including a 3-light core
                # enclosed by a 2-light shell. A single exterior loses that core.
                surfaces = []
                for level in (2, 3, 4):
                    band = mask & ((self.field.counts == level) if level < 4 else (self.field.counts >= 4))
                    if band.any():
                        surfaces.append(self.grid.extract_cells(band).extract_surface(algorithm='dataset_surface'))
                mesh = surfaces[0].append_polydata(*surfaces[1:]) if len(surfaces) > 1 else surfaces[0]
                if self.overlap_actor is None:
                    self.overlap_actor = self.plotter.add_mesh(
                        mesh, scalars='Shadow count', preference='cell',
                        cmap=['#54b5bf', '#b3dbe6', '#f0f5f5'], clim=(2, 4),
                        opacity=.40, lighting=False, show_scalar_bar=False,
                        pickable=False, reset_camera=False, render=False)
                else:
                    self.overlap_actor.mapper.dataset = mesh
            elif self.overlap_actor is not None:
                self.overlap_actor.mapper.dataset = pv.PolyData()
            self._overlap_key = key
        if self.overlap_actor is not None:
            self.overlap_actor.visibility = visible and bool(np.any(self.field.counts >= self.minimum_overlap))
        enabled = sum(source.enabled for source in self.sources)
        if enabled < self.minimum_overlap:
            message = f'Overlap needs {self.minimum_overlap} enabled lights (currently {enabled}).'
        elif not np.any(self.field.counts >= self.minimum_overlap):
            message = 'No overlap at this threshold in the viewing region. Move lights closer together.'
        else:
            message = f'Sampled regions blocked by {self.minimum_overlap}+ lights / {enabled} enabled'
        self.status.SetInput(message if visible else 'Overlap hidden')

    def refresh(self):
        self._update_overlap()
        for source_id, caster in self.casters.items():
            caster.set_visibility(selected=source_id == self.selected_id,
                                  lights=self.show_lights,
                                  shadows=self.show_shadows and not (self.overlap_only and self.hide_cones),
                                  rays=self.show_rays and not self.overlap_only)
        self._syncing = True
        source = self.selected
        index = self.sources.index(source)+1 if source else 0
        self.labels['selected'].SetInput(f'Selected light: {index} / {len(self.sources)}')
        for key, title in [('azimuth', 'Azimuth'), ('elevation', 'Elevation'), ('distance', 'Distance')]:
            widget = self.sliders[key]
            widget.SetEnabled(source is not None)
            value = getattr(source, key) if source else 0
            widget.GetRepresentation().SetValue(value)
            suffix = ' deg' if key != 'distance' else ''
            self.labels[key+'_label'].SetInput(f'{title}: {value:.1f}{suffix}' if source else title+': --')
        for key, label in [('enabled', 'Enabled'), ('show_shadow', 'Show shadow'), ('show_rays', 'Show rays')]:
            checked = source is not None and getattr(source, key)
            self.labels[key].SetInput(f'[{"x" if checked else " "}] {label}')
        for key, label in [('show_lights', 'Lights'), ('show_shadows', 'Shadows'), ('show_rays', 'Rays')]:
            self.labels['global_'+key].SetInput(f'[{"x" if getattr(self, key) else " "}] {label}')
        for key, label in [('show_overlap', 'Show overlap'), ('overlap_only', 'Overlap only'),
                            ('hide_cones', 'Hide cones in overlap only')]:
            checked = getattr(self, key) or (key == 'show_overlap' and self.overlap_only)
            self.labels[key].SetInput(f'[{"x" if checked else " "}] {label}')
        minimum = self.sliders['minimum_overlap']
        minimum.GetRepresentation().SetMaximumValue(max(3, len(self.sources)))
        minimum.GetRepresentation().SetValue(self.minimum_overlap)
        minimum.SetEnabled(len(self.sources) > 2)
        self.labels['minimum_overlap_label'].SetInput(f'Minimum overlap: {self.minimum_overlap}')
        self.labels['play'].SetInput('  Pause  ' if self.playing else '  Play  ')
        self.labels['speed_label'].SetInput(f'Speed: {self.speed:.1f}x')
        self._syncing = False
        self.scene_renderer.ResetCameraClippingRange()
        self.plotter.render()


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screenshot', type=Path)
    args = parser.parse_args()
    sandbox = ShadowSandbox(off_screen=args.screenshot is not None)
    pl = sandbox.plotter
    if args.screenshot:
        args.screenshot.parent.mkdir(parents=True, exist_ok=True)
    pl.show(screenshot=str(args.screenshot) if args.screenshot else None)


if __name__ == '__main__':
    main()
