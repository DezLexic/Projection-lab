"""Manim CE scenes: a speculative geometric analogy, not a physical model.

Run from this directory; see README.md. Text uses Pango, so no TeX is needed.
Each ring arrow is rotated in place around its fixed tail; no replacement or
endpoint interpolation is used (the latter would shorten it during rotation).
"""

import numpy as np
from manim import (
    Arc, Arrow, Circle, DecimalNumber, Dot, LEFT, Line,
    ManimColor, ParametricFunction, Rectangle, Scene, Text, UP, ValueTracker,
    VGroup, interpolate_color, smooth,
)

from model import ARROW_COUNT, M0, basis, channels, directional_state, weight

CYAN = ManimColor("#48DBEE")
PURPLE = ManimColor("#D18AFF")
WHITE = "#EAF0FA"
MUTED = "#9AAAC2"
GRID = "#34445D"
PANEL = "#111B2B"
FONT = "Sans"


def point(x, y):
    return np.array([x, y, 0.0])


def label(text, x, y, size=24, color=WHITE):
    return Text(text, font=FONT, font_size=size, color=color).move_to(point(x, y))


def number(get_value, x, y, color=WHITE, places=3, size=25):
    # DecimalNumber otherwise defaults to MathTex, which would require TeX.
    result = DecimalNumber(
        get_value(), num_decimal_places=places, font_size=size,
        mob_class=Text, color=color,
    ).move_to(point(x, y))
    result.add_updater(lambda mob: mob.set_value(get_value()).move_to(point(x, y)))
    return result


def panel(x, y, width, height):
    return Rectangle(
        width=width, height=height, stroke_color=GRID, stroke_width=1,
        fill_color=PANEL, fill_opacity=0.55,
    ).move_to(point(x, y))


def ring_field(theta, center, radius=2.15, arrow_length=0.36):
    """32 persistent arrows; display radius is independent of model R=1."""
    ring = Circle(radius=radius, color=GRID, stroke_width=2).move_to(center)
    arrows = VGroup()
    for alpha in np.linspace(0, 2 * np.pi, ARROW_COUNT, endpoint=False):
        radial, _ = basis(alpha)
        tail = center + radius * np.append(radial, 0)
        q = directional_state(alpha, theta.get_value()) / M0
        arrow = Arrow(tail, tail + arrow_length * np.append(q, 0), buff=0,
                      color=CYAN, stroke_width=2.8, tip_length=0.10,
                      max_tip_length_to_length_ratio=0.3)
        arrow.previous_theta = theta.get_value()

        def turn(mob, tail=tail):
            angle = theta.get_value()
            mob.rotate(angle - mob.previous_theta, about_point=tail)
            mob.previous_theta = angle
            mob.set_color(interpolate_color(CYAN, PURPLE, angle / (np.pi / 2)))

        arrow.add_updater(turn)
        arrows.add(arrow)
    return VGroup(ring, arrows)


def meter(theta, component, y, color):
    left, width = 1.15, 4.8
    title = "m / m₀ = cos θ" if component == 0 else "s / m₀ = sin θ"
    name = label(title, 2.6, y + 0.30, 22, color).align_to(point(left, 0), LEFT)
    track = Rectangle(width=width, height=0.16, stroke_width=0,
                      fill_color=GRID, fill_opacity=1).move_to(point(left + width / 2, y))
    bar = Rectangle(width=width, height=0.16, stroke_width=0,
                    fill_color=color, fill_opacity=1)

    def resize(mob):
        value = channels(theta.get_value())[component] / M0
        mob.stretch_to_fit_width(max(width * value, 1e-6))
        mob.move_to(point(left + mob.width / 2, y))
        mob.set_opacity(1 if value > 1e-10 else 0)

    bar.add_updater(resize)
    resize(bar)
    value = number(lambda: channels(theta.get_value())[component] / M0,
                   6.55, y + 0.1, color)
    return VGroup(name, track, bar, value)


class MassSpinRing(Scene):
    """Three coordinated regions and a small W-plane inset inside the ring."""

    def construct(self):
        self.camera.background_color = "#0B101B"
        theta = ValueTracker(0)
        self.add(theta)
        self.add(label("One magnitude, two directional channels", 0, 3.96, 34))
        self.add(label("SPECULATIVE TOY  /  dimensionless m₀ = 1", 0, 3.42, 18, MUTED))
        self.add(panel(-3.65, -0.18, 7.5, 6.55),
                 panel(4.05, 1.74, 6.9, 2.70), panel(4.05, -1.77, 6.9, 3.93))
        self.add(label("LOCAL DIRECTION ON THE RING", -3.65, 2.68, 18, MUTED))
        self.add(ring_field(theta, point(-3.65, -0.2), radius=1.95))

        # The inset is the complex W plane, distinct from the z plane at right.
        origin, scale = point(-4.05, -0.60), 1.05
        wp = lambda z: origin + scale * point(z.real, z.imag)
        self.add(Line(wp(-0.15), wp(1.12), color=GRID, stroke_width=1),
                 Line(wp(-0.15j), wp(1.12j), color=GRID, stroke_width=1),
                 Arc(radius=scale, angle=np.pi / 2, arc_center=origin,
                     color=GRID, stroke_width=1))
        self.add(label("W = exp(−m + i s)", -3.65, 1.08, 23),
                 label("Re", -2.78, -0.79, 15, MUTED),
                 label("Im", -4.29, 0.56, 15, MUTED))
        path = ParametricFunction(lambda t: wp(weight(t)), t_range=[0, np.pi / 2],
                                 color=GRID, stroke_width=2)
        ray = Line(origin, wp(weight(0)), color=CYAN, stroke_width=2)
        ray.add_updater(lambda mob: mob.put_start_and_end_on(origin, wp(weight(theta.get_value()))))
        dot = Dot(wp(weight(0)), radius=0.07, color=WHITE)
        dot.add_updater(lambda mob: mob.move_to(wp(weight(theta.get_value()))))
        self.add(path, ray, dot,
                 label("|W|", -4.08, -1.11, 19, MUTED),
                 number(lambda: abs(weight(theta.get_value())), -3.35, -1.11, size=20))
        self.add(label("exp(−1) → exp(i)", -3.65, -1.58, 18, MUTED))
        self.add(label("qθ(α) = m r̂(α) + s t̂(α)", -3.65, -2.92, 25))
        self.add(label("Fixed tails · fixed arrow lengths · counterclockwise", -3.65, -3.28, 16, MUTED))

        self.add(label("CHANNEL PROJECTIONS", 4.05, 2.76, 18, MUTED),
                 meter(theta, 0, 2.04, CYAN), meter(theta, 1, 1.30, PURPLE))
        self.add(label("m² + s² = m₀²", 2.80, 0.71, 24),
                 label("conserved", 6.02, 0.71, 19, MUTED))

        # Equal axis scales are essential: this is a quarter circle, not ellipse.
        z_origin, z_scale = point(2.20, -3.02), 2.28
        zp = lambda m, s: z_origin + z_scale * point(m / M0, s / M0)
        self.add(label("INTERNAL m–s PLANE", 4.05, -0.12, 18, MUTED))
        self.add(Arrow(zp(0, 0), zp(1.17 * M0, 0), buff=0, color=GRID, stroke_width=2),
                 Arrow(zp(0, 0), zp(0, 1.12 * M0), buff=0, color=GRID, stroke_width=2),
                 Arc(radius=z_scale, angle=np.pi / 2, arc_center=z_origin,
                     color=MUTED, stroke_width=2))
        self.add(label("mass-like", 3.71, -3.49, 20, CYAN),
                 label("spin-like", 1.37, -1.65, 20, PURPLE).rotate(np.pi / 2),
                 label("m₀", 4.57, -3.27, 18, CYAN),
                 label("m₀", 1.82, -0.74, 18, PURPLE))
        z_dot = Dot(zp(M0, 0), radius=0.09, color=WHITE)
        z_dot.add_updater(lambda mob: mob.move_to(zp(*channels(theta.get_value()))))
        z_ray = Line(z_origin, zp(M0, 0), color=WHITE, stroke_width=2)
        z_ray.add_updater(lambda mob: mob.put_start_and_end_on(z_origin, zp(*channels(theta.get_value()))))
        radial_projection = Line(zp(M0, 0), zp(M0, 0) + UP * 1e-6, color=PURPLE, stroke_width=2)

        def update_projection(mob):
            m, s = channels(theta.get_value())
            mob.put_start_and_end_on(zp(m, 0), zp(m, max(s, 1e-6)))
            mob.set_opacity(0.6 if s > 1e-6 else 0)

        radial_projection.add_updater(update_projection)
        self.add(radial_projection, z_ray, z_dot,
                 label("zθ = m + i s", 6.02, -1.28, 23),
                 label("θ =", 5.62, -1.93, 24),
                 number(lambda: np.degrees(theta.get_value()), 6.39, -1.93, places=1),
                 label("°", 6.95, -1.86, 22))
        stage = label("radial", 6.02, -2.63, 22, CYAN)
        self.add(stage)
        self.add(label("Geometric analogy only · no quantum-spin derivation · no physical Wick rotation",
                       0, -4.10, 17, MUTED))
        self.wait(2)
        stage.become(label("rotating", 6.02, -2.63, 22, MUTED))
        self.play(theta.animate.set_value(np.pi / 4), run_time=5, rate_func=smooth)
        stage.become(label("equal parts", 6.02, -2.63, 22))
        self.wait(2)
        stage.become(label("rotating", 6.02, -2.63, 22, MUTED))
        self.play(theta.animate.set_value(np.pi / 2), run_time=5, rate_func=smooth)
        stage.become(label("circulation", 6.02, -2.63, 22, PURPLE))
        self.wait(3)


class ExponentialEndpoints(Scene):
    """Illustrative u sweep: real monotonic decay versus constant-modulus phase.

    u is only an evaluation parameter. The requested W_theta is its u=1 value.
    This scene keeps theta fixed at each endpoint rather than treating theta
    as decay time, which would incorrectly suggest |W_theta| decreases.
    """

    def construct(self):
        self.camera.background_color = "#0B101B"
        u = ValueTracker(0)
        self.add(u)
        self.add(label("Attenuation and phase: the exponential picture", 0, 3.85, 33),
                 label("SPECULATIVE TOY  /  m₀ = 1", 0, 3.30, 18, MUTED),
                 label("Wθ(u) = exp[u(−m + i s)]", 0, 2.61, 29))
        self.add(label("θ = 0:  exp(−u)", -3.8, 1.83, 29, CYAN),
                 label("θ = π/2:  exp(i u)", 3.8, 1.83, 29, PURPLE))
        # Left is a real graph; right is a complex plane with an equal scale.
        real_origin = point(-6.15, -1.65)
        rp = lambda x, y: real_origin + point(4.3 * x, 2.6 * y)
        self.add(Line(rp(0, 0), rp(1.12, 0), color=GRID),
                 Line(rp(0, 0), rp(0, 1.13), color=GRID),
                 label("u", -1.28, -1.94, 22, MUTED),
                 label("1", -6.43, 0.95, 20, MUTED),
                 label("1", -1.85, -1.94, 20, MUTED))
        self.add(ParametricFunction(lambda t: rp(t, np.exp(-t)), t_range=[0, 1],
                                    color=CYAN, stroke_width=3))
        real_dot = Dot(rp(0, 1), radius=0.10, color=WHITE)
        real_dot.add_updater(lambda mob: mob.move_to(rp(u.get_value(), np.exp(-u.get_value()))))
        self.add(real_dot)
        complex_origin, scale = point(3.55, -0.3), 1.65
        cp = lambda z: complex_origin + scale * point(z.real, z.imag)
        self.add(Circle(radius=scale, color=GRID).move_to(complex_origin),
                 Line(cp(-1.13), cp(1.17), color=GRID, stroke_width=1),
                 Line(cp(-1.13j), cp(1.17j), color=GRID, stroke_width=1),
                 label("Re", 5.78, -0.58, 19, MUTED),
                 label("Im", 3.22, 1.29, 19, MUTED),
                 Arc(radius=scale, angle=1, arc_center=complex_origin, color=PURPLE, stroke_width=4))
        phase_dot = Dot(cp(1), radius=0.10, color=WHITE)
        phase_dot.add_updater(lambda mob: mob.move_to(cp(np.exp(1j * u.get_value()))))
        ray = Line(complex_origin, cp(1), color=PURPLE, stroke_width=2)
        ray.add_updater(lambda mob: mob.put_start_and_end_on(complex_origin, cp(np.exp(1j * u.get_value()))))
        self.add(ray, phase_dot,
                 label("real monotonic decay", -3.8, -2.57, 25, CYAN),
                 label("pure phase · |W| = 1", 3.8, -2.57, 25, PURPLE),
                 label("u =", -0.4, -3.30, 25), number(lambda: u.get_value(), 0.45, -3.30, places=2),
                 label("u is an illustrative parameter; u = 1 gives the requested Wθ", 0, -3.94, 20, MUTED))
        self.wait(1)
        self.play(u.animate.set_value(1), run_time=6, rate_func=smooth)
        self.add(label("W₀ = exp(−1)", -3.8, -3.24, 23, CYAN),
                 label("Wπ/₂ = exp(i)", 3.8, -3.24, 23, PURPLE))
        self.wait(3)


class CirculationDiagnostic(Scene):
    """A zero first moment coexists with a nonzero oriented line integral."""

    def construct(self):
        self.camera.background_color = "#0B101B"
        theta = ValueTracker(0)
        self.add(theta)
        self.add(label("What the net vector misses", 0, 3.80, 36),
                 label("SPECULATIVE TOY  /  R = m₀ = 1", 0, 3.23, 18, MUTED))
        self.add(ring_field(theta, point(-3.8, 0), radius=2.05))
        self.add(label("∫ qθ(α) dα = 0", -3.8, 0.20, 30),
                 label("for every θ", -3.8, -0.37, 22, MUTED))
        self.add(label("Net vector", 3.63, 2.25, 23, MUTED),
                 label("0", 3.63, 1.57, 38))
        self.add(label("Γ = ∮ q · dℓ = 2π R m₀ sin θ", 3.63, 0.36, 28),
                 label("Γ / (2π R m₀)", 2.60, -0.54, 24, PURPLE),
                 number(lambda: np.sin(theta.get_value()), 5.17, -0.54, PURPLE))
        self.add(label("radial: Γ = 0", 3.63, -1.45, 23, CYAN),
                 label("tangential: Γ = 2π R m₀", 3.63, -2.06, 23, PURPLE),
                 label("Positive loop orientation: counterclockwise", 3.63, -2.76, 17, MUTED))
        self.add(label("Zero net vector ≠ zero underlying directional structure", 0, -3.66, 28),
                 label("A geometric diagnostic; no identification with intrinsic particle spin", 0, -4.17, 17, MUTED))
        self.wait(2)
        self.play(theta.animate.set_value(np.pi / 2), run_time=8, rate_func=smooth)
        self.wait(3)
