"""Self-contained Manim CE toy: one coefficient vector, complementary planes.

No physical evolution law is supplied. See README.md for (+---) conventions.
Unicode/Pango labels deliberately avoid an external TeX dependency.
"""

import numpy as np
from manim import (
    Arrow, Circle, DecimalNumber, DEGREES, Line,
    Polygon, Rectangle, Text, ThreeDAxes, ThreeDScene, ValueTracker,
    VGroup, smooth,
)

TIME_MAGNITUDE = 1.0
COEFFICIENTS = np.array([0.70, 0.50, np.sqrt(0.26)])
# Ordered plane bases matter: yz, zx, xy (not xz).
PLANE_AXES = ((1, 2), (2, 0), (0, 1))
CYAN = "#48DBEE"
ROTATION_COLORS = ("#D18AFF", "#AD9CFF", "#F2B2EE")
WHITE, MUTED, GRID = "#EAF0FA", "#9AAAC2", "#34445D"
SUBS = ("x", "y", "z")


def sector_coefficients(theta, coefficients=COEFFICIENTS):
    """Six bivector coordinates, not six spacetime coordinates."""
    return np.cos(theta) * coefficients, np.sin(theta) * coefficients


def plane_point(index, angle, radius=1.8):
    """Display-space point in the ordered complementary spatial plane."""
    u, v = PLANE_AXES[index]
    result = np.zeros(3)
    result[u], result[v] = radius * np.cos(angle), radius * np.sin(angle)
    return result


def point(x, y):
    return np.array([x, y, 0.0])


def label(text, x, y, size=24, color=WHITE):
    # Unicode has no subscript z; use consistent plain indices in all labels.
    text = text.replace("ₓ", "x").replace("ᵧ", "y").replace("𝓏", "z")
    return Text(text, font="Sans", font_size=size, color=color).move_to(point(x, y))


def number(getter, x, y, color=WHITE, places=3):
    mob = DecimalNumber(getter(), num_decimal_places=places, font_size=23,
                        mob_class=Text, color=color)
    def update(m):
        # DecimalNumber replaces glyph objects on value changes. Register the
        # new family in the 3D camera, removing old glyphs to avoid retaining them.
        camera = getattr(m, "fixed_camera", None)
        if camera is not None:
            camera.remove_fixed_in_frame_mobjects(m)
        m.set_value(getter()).move_to(point(x, y))
        if camera is not None:
            camera.add_fixed_in_frame_mobjects(m)

    mob.add_updater(update)
    mob.update()
    return mob


def meter(getter, x, y, color):
    track = Line(point(x, y), point(x + 1.7, y), color=GRID, stroke_width=5)
    bar = Line(point(x, y), point(x + 1.7, y), color=color, stroke_width=5)

    def update(mob):
        value = float(getter())
        mob.put_start_and_end_on(point(x, y), point(x + 1.7 * max(value, 1e-7), y))
        mob.set_opacity(1 if value > 1e-10 else 0)

    bar.add_updater(update)
    bar.update()
    return VGroup(track, bar)


def progression_tile(index, theta, y):
    """Three views of the SAME schematic t direction; no fourth spatial axis."""
    origin = point(-6.85, y - 0.35)
    tile = Rectangle(width=0.78, height=0.78, stroke_width=0,
                     fill_color=CYAN, fill_opacity=0.15).move_to(origin + point(.39, .39))
    axes = VGroup(
        Arrow(origin, origin + point(0, .94), buff=0, color=MUTED,
              stroke_width=1.5, tip_length=.10),
        Arrow(origin, origin + point(.94, 0), buff=0, color=MUTED,
              stroke_width=1.5, tip_length=.10),
        label("t", -6.85, y + .78, 18, CYAN),
        label("xyz"[index], -5.77, y - .35, 18, MUTED),
    )
    flow = VGroup(*[
        Arrow(origin + point(x, .10), origin + point(x, .68), buff=0,
              stroke_width=2 + 2 * COEFFICIENTS[index], tip_length=.10, color=CYAN)
        for x in (.20, .44, .68)
    ])

    def update(_):
        weight = sector_coefficients(theta.get_value())[0][index]
        tile.set_fill(opacity=.23 * weight)
        flow.set_opacity(weight)

    flow.add_updater(update)
    update(flow)
    return VGroup(tile, axes, flow)


def rotation_plane(index, theta, center):
    """Persistent circle and planar arrowheads; alpha=0 is u, increasing toward v.

    This is an oriented plane glyph, not a computed particle trajectory.
    All disks have equal display radius; coefficient weights affect alpha/width.
    """
    u, v = PLANE_AXES[index]
    # An orientation-preserving map from Circle's xy plane to this ordered plane.
    transform = np.column_stack((np.eye(3)[u], np.eye(3)[v], np.eye(3)[index]))
    color = ROTATION_COLORS[index]
    disk = Circle(radius=1.8, stroke_width=0, fill_color=color, fill_opacity=.12)
    rim = Circle(radius=1.8, color=color, stroke_width=2 + 3 * COEFFICIENTS[index])
    disk.apply_matrix(transform).shift(center)
    rim.apply_matrix(transform).shift(center)
    tips = VGroup()
    for angle in (.5, 2.6, 4.7):
        head = plane_point(index, angle)
        tangent = plane_point(index, angle + np.pi / 2, radius=1)
        radial = plane_point(index, angle, radius=1)
        tips.add(Polygon(center + head + .11 * tangent,
                         center + head - .16 * tangent + .085 * radial,
                         center + head - .16 * tangent - .085 * radial,
                         stroke_width=0, fill_color=color, fill_opacity=1))
    group = VGroup(disk, rim, tips)

    def update(_):
        weight = sector_coefficients(theta.get_value())[1][index]
        disk.set_fill(opacity=.20 * weight)
        rim.set_stroke(opacity=weight)
        tips.set_opacity(weight)

    group.add_updater(update)
    update(group)
    return group


class ThreeComponentTimeRotation(ThreeDScene):
    """Four chapters, one stable 3D view, and a short quaternion coda."""

    def construct(self):
        self.camera.background_color = "#0B101B"
        phi, azimuth = 66 * DEGREES, -42 * DEGREES
        self.set_camera_orientation(phi=phi, theta=azimuth, focal_distance=10000)
        screen_right = np.array([-np.sin(azimuth), np.cos(azimuth), 0])
        screen_up = np.array([-np.cos(phi) * np.cos(azimuth),
                              -np.cos(phi) * np.sin(azimuth), np.sin(phi)])
        center = 3.5 * screen_right - .15 * screen_up
        theta = ValueTracker(0)
        self.add(theta)

        def fixed(*mobs):
            self.add_fixed_in_frame_mobjects(*mobs)
            for root in mobs:
                for mob in root.get_family():
                    if isinstance(mob, DecimalNumber):
                        mob.fixed_camera = self.camera

        fixed(label("One progression · three complementary planes", 0, 3.98, 32),
              label("SPECULATIVE TOY  /  one time magnitude, directional coefficients", 0, 3.48, 19, MUTED),
              Line(point(.1, -2.65), point(.1, 2.65), color=GRID, stroke_width=1),
              label("TIME–SPACE SCHEMATICS", -3.7, 2.68, 21, CYAN),
              label("SPATIAL ROTATION PLANES", 3.6, 2.68, 21, ROTATION_COLORS[0]),
              label("Repeated t is the same direction in each inset", -3.65, 2.27, 16, MUTED),
              label("x → yz     y → zx     z → xy", 3.6, 2.27, 21, MUTED),
              label("No derivation of physical mass, spin, or Wick rotation", 0, -4.08, 18, MUTED))

        axes = ThreeDAxes(x_range=[-2.3, 2.3, 1], y_range=[-2.3, 2.3, 1],
                         z_range=[-2.3, 2.3, 1], x_length=4.6, y_length=4.6,
                         z_length=4.6, axis_config={"color": GRID, "stroke_width": 2,
                                                  "include_ticks": False})
        axes.shift(center)
        self.add(axes)
        for i, name in enumerate("xyz"):
            axis_label = Text(name, font="Sans", font_size=23, color=WHITE)
            axis_label.move_to(center + 2.52 * np.eye(3)[i])
            self.add_fixed_orientation_mobjects(axis_label)

        rows = []
        for i, (suffix, plane) in enumerate(zip(SUBS, ("y ∧ z", "z ∧ x", "x ∧ y"))):
            y = 1.22 - i * 1.47
            fixed(progression_tile(i, theta, y))
            fixed(label(f"K{suffix} = t ∧ {'xyz'[i]}", -4.15, y + .32, 23, CYAN),
                  label("→", -2.63, y + .32, 23, MUTED),
                  label(f"J{suffix} = {plane}", -1.24, y + .32, 23, ROTATION_COLORS[i]))
            row = VGroup(
                label(f"t{suffix} = {COEFFICIENTS[i]:.3f}", -4.24, y - .12, 20),
                meter(lambda i=i: sector_coefficients(theta.get_value())[0][i], -5.05, y - .51, CYAN),
                meter(lambda i=i: sector_coefficients(theta.get_value())[1][i], -2.52, y - .51, ROTATION_COLORS[i]),
                number(lambda i=i: sector_coefficients(theta.get_value())[0][i], -2.97, y - .51, CYAN),
                number(lambda i=i: sector_coefficients(theta.get_value())[1][i], -.46, y - .51, ROTATION_COLORS[i]),
            )
            rows.append(row)
            self.add(rotation_plane(i, theta, center))

        chapter = label("01  /  One t direction, three time–space planes", 0, -3.43, 23)
        fixed(chapter)
        self.wait(3)
        self.remove(chapter)
        chapter = label("02  /  Fixed coefficients: (0.70, 0.50, √0.26)", 0, -3.43, 23)
        fixed(chapter, *rows,
              label("tₓ² + tᵧ² + t𝓏² = t² = 1", -3.75, -2.62, 24),
              label("θ =", 2.2, -2.62, 23),
              number(lambda: theta.get_value() / DEGREES, 3.08, -2.62, places=1),
              label("degrees", 4.25, -2.62, 20, MUTED))
        self.wait(3)
        self.remove(chapter)
        chapter = label("03  /  T(θ) = cos θ T_progression + sin θ T_rotation", 0, -3.43, 24)
        fixed(chapter)
        sector_names = VGroup(label("cos θ · tᵢ", -4.15, 1.94, 16, CYAN),
                             label("sin θ · tᵢ", -1.65, 1.94, 16, ROTATION_COLORS[0]))
        fixed(sector_names)
        self.play(theta.animate.set_value(np.pi / 4), run_time=5, rate_func=smooth)
        self.wait(2)
        self.play(theta.animate.set_value(np.pi / 2), run_time=5, rate_func=smooth)
        self.wait(2)

        # Plane labels appear only when their corresponding geometry is present.
        # Place at different points on the rims, facing the viewer.
        for i, angle in enumerate((1.0, 2.45, 3.65)):
            name = Text(f"J{SUBS[i]}", font="Sans", font_size=22, color=ROTATION_COLORS[i])
            name.move_to(center + plane_point(i, angle, radius=2.05))
            self.add_fixed_orientation_mobjects(name)
        self.remove(chapter)
        summary = VGroup(
            label("04  /  T_progression = tₓKₓ + tᵧKᵧ + t𝓏K𝓏", 0, -3.20, 23, CYAN),
            label("I T_progression = T_rotation = tₓJₓ + tᵧJᵧ + t𝓏J𝓏", 0, -3.64, 23, ROTATION_COLORS[0]),
        )
        fixed(summary)
        self.wait(4)
        self.remove(summary)
        fixed(label("Quaternion analogy:  i ↔ Jₓ,   j ↔ Jᵧ,   k ↔ J𝓏", 0, -3.20, 23),
              label("i² = j² = k² = ijk = −1     /     algebra, not a spin derivation", 0, -3.64, 21, MUTED))
        self.wait(4)
