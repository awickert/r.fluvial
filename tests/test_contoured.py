"""
Tests for rivernetworkx.contoured — the landscape-contoured grid.

No GRASS and no model. The surfaces are formulas whose lines of steepest
descent are known, and the same formulas sampled onto a raster and onto
scattered points, to show that the lines do not depend on how the surface is
stored.

The valley:   z = SH * |x| + SC * y.  A channel lies along x = 0 and flows
              towards -y. Either side is a plane, and a line of steepest
              descent is straight: from (x0, y0) it reaches the channel at
              y0 - |x0| SC / SH after an arc length of |x0| hypot(1, SC / SH).
The bowl:     z = A x^2 + B y^2.  Its lines of steepest descent are
              y = y0 (x / x0)^(B / A), and all end at the origin.
The ridge:    z = -x^2 / 200 + SC * y, with a channel along x = -300 and
              another along x = +300, both flowing towards -y, and a divide
              along x = 0.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import rivernetworkx as rnx  # noqa: E402
from rivernetworkx import contoured as cg  # noqa: E402

SH, SC = 0.2, 0.05
A, B = 1e-3, 2e-3


def valley():
    return cg.AnalyticSurface(
        lambda x, y: SH * np.abs(x) + SC * y,
        lambda x, y: (SH * np.sign(x), SC + 0 * y))


def bowl():
    return cg.AnalyticSurface(
        lambda x, y: A * x**2 + B * y**2,
        lambda x, y: (2 * A * x, 2 * B * y))


def channel(x=0.0, cat=1, y_top=1000.0, spacing=10.0):
    y = np.arange(y_top, -spacing / 2, -spacing)
    return {'cat': cat, 'tostream': 0, 'x': np.full(y.size, x), 'y': y}


def one_channel():
    return rnx.build_graph([channel()])


def a_point_at_the_origin():
    """A network that is one short segment ending at the origin."""
    return rnx.build_graph([{'cat': 1, 'tostream': 0,
                             'x': np.array([0.0, 0.0]), 'y': np.array([0.0, -1.0])}])


# ---------------------------------------------------------------- surfaces

def test_raster_surface_gives_back_a_plane_and_is_nan_outside():
    yy, xx = np.mgrid[0:5, 0:7]
    r = cg.RasterSurface(2.0 * xx + 3.0 * yy, x0=10.0, y0=20.0, dx=2.0, dy=4.0)
    # z = 2 (x - 10) / 2 + 3 (y - 20) / 4
    x, y = np.array([10.0, 13.0, 21.9]), np.array([20.0, 27.0, 35.9])
    assert r.elevation(x, y) == pytest.approx((x - 10.0) + 0.75 * (y - 20.0))
    gx, gy = r.gradient(x, y)
    assert gx == pytest.approx(1.0) and gy == pytest.approx(0.75)
    assert np.isnan(r.elevation(9.9, 25.0)) and np.isnan(r.elevation(15.0, 36.1))
    assert np.isnan(r.gradient(22.1, 25.0)[0])


def test_raster_cells_are_cut_along_their_lower_diagonal():
    """A valley from corner to corner: no sill between its two low nodes."""
    # Low at (x, y) = (1, 0) and (0, 1).
    r = cg.RasterSurface(np.array([[5.0, 1.0], [0.0, 5.0]]))
    t = np.linspace(0.0, 1.0, 11)
    assert r.elevation(1.0 - t, t) == pytest.approx(1.0 - t)   # along the valley
    assert r.elevation(0.5, 0.5) == pytest.approx(0.5)          # bilinear: 2.75
    assert r.elevation(0.25, 0.25) == pytest.approx(2.75)       # up the side to 5
    assert r.elevation(0.75, 0.75) == pytest.approx(2.75)
    # And the other way about.
    r = cg.RasterSurface(np.array([[1.0, 5.0], [5.0, 0.0]]))
    assert r.elevation(t, t) == pytest.approx(1.0 - t)
    assert r.elevation(0.75, 0.25) == pytest.approx(2.75)


def test_raster_gradient_is_the_gradient_of_its_own_elevation():
    """On rough ground too: a step along -gradient goes down the surface."""
    rng = np.random.default_rng(3)
    r = cg.RasterSurface(rng.normal(size=(30, 40)), x0=5.0, y0=-2.0, dx=3.0, dy=2.0)
    x = rng.uniform(5.0, 5.0 + 39 * 3.0, 4000)
    y = rng.uniform(-2.0, -2.0 + 29 * 2.0, 4000)
    gx, gy = r.gradient(x, y)
    h = 1e-6
    # Away from the triangles' edges, where the gradient jumps.
    u, v = ((x - 5.0) / 3.0) % 1, ((y + 2.0) / 2.0) % 1
    clear = ((np.minimum(u, 1 - u) > 1e-3) & (np.minimum(v, 1 - v) > 1e-3)
             & (np.abs(u - v) > 1e-3) & (np.abs(u + v - 1) > 1e-3))
    assert clear.sum() > 3000
    fx = (r.elevation(x + h, y) - r.elevation(x - h, y)) / (2 * h)
    fy = (r.elevation(x, y + h) - r.elevation(x, y - h)) / (2 * h)
    assert gx[clear] == pytest.approx(fx[clear], abs=1e-6)
    assert gy[clear] == pytest.approx(fy[clear], abs=1e-6)


def test_lines_follow_a_valley_that_runs_diagonally_across_a_raster():
    """z = SH |x - y| / sqrt(2) + SC (x + y) / sqrt(2), on nodes 10 m apart:
    the valley floor is the diagonal, and the channel is its lower part."""
    g = np.arange(0.0, 1001.0, 10.0)
    xx, yy = np.meshgrid(g, g)
    raster = cg.RasterSurface(SH * np.abs(xx - yy) / 2**0.5
                              + SC * (xx + yy) / 2**0.5, dx=10.0)
    d = np.arange(300.0, -0.5, -10.0)
    net = rnx.build_graph([{'cat': 1, 'tostream': 0, 'x': d, 'y': d}])
    x0, y0 = np.array([700.0, 500.0, 900.0]), np.array([900.0, 650.0, 700.0])
    lines = cg.trace(raster, net, x0, y0, step=2.0)
    for line in lines:
        assert line.status == cg.ARRIVED and line.foot == (1, 0)
        assert np.all(np.diff(line.z) < 0)
        assert (line.x[-1], line.y[-1]) == pytest.approx((300.0, 300.0), abs=3.0)


def test_triangulated_surface_gives_back_a_plane():
    rng = np.random.default_rng(0)
    x, y = rng.uniform(0, 100, 200), rng.uniform(0, 100, 200)
    t = cg.TriangulatedSurface(x, y, 0.3 * x - 0.1 * y + 5.0)
    qx, qy = rng.uniform(20, 80, 30), rng.uniform(20, 80, 30)
    assert t.elevation(qx, qy) == pytest.approx(0.3 * qx - 0.1 * qy + 5.0)
    gx, gy = t.gradient(qx, qy)
    assert gx == pytest.approx(0.3) and gy == pytest.approx(-0.1)
    assert np.isnan(t.elevation(-50.0, 50.0))


# ------------------------------------------------------------------- lines

def test_lines_down_a_valley_side_are_the_straight_lines_they_should_be():
    x0 = np.array([300.0, 150.0, -300.0, -40.0])
    y0 = np.array([900.0, 500.0, 700.0, 300.0])
    lines = cg.trace(valley(), one_channel(), x0, y0, step=2.0)
    for line, xs, ys in zip(lines, x0, y0):
        assert line.status == cg.ARRIVED
        cat, i = line.foot
        y_foot = 1000.0 - 10.0 * i
        assert cat == 1
        # Within the channel's vertex spacing and the reach of a step.
        y_arrive = ys - abs(xs) * SC / SH
        # The foot is the channel vertex nearest where the line comes down.
        assert abs(y_foot - y_arrive) <= 5.0 + 2.0
        # Its last point is on the channel, within a step of where it should be.
        assert line.x[-1] == 0.0 and line.y[-1] == pytest.approx(y_arrive, abs=2.0)
        assert line.s[-1] == pytest.approx(abs(xs) * np.hypot(1.0, SC / SH), abs=2.0)
        # Straight, until the last step onto the channel.
        on = SC * (line.x[:-1] - xs) * np.sign(xs) - SH * (line.y[:-1] - ys)
        assert np.abs(on).max() < 1e-9
        assert np.all(np.diff(line.s) > 0) and np.all(np.diff(line.z[:-1]) < 0)
        # The channel flows towards -y: +x is its left.
        assert line.bank == (1 if xs > 0 else -1)
        assert line.width is None and line.divide is None


def test_lines_in_a_bowl_follow_their_curve():
    x0, y0 = np.array([400.0, 300.0, -350.0]), np.array([300.0, -400.0, 200.0])
    for step, tolerance in ((4.0, 0.2), (1.0, 0.02)):
        lines = cg.trace(bowl(), a_point_at_the_origin(), x0, y0, step=step)
        for line, xs, ys in zip(lines, x0, y0):
            assert line.status == cg.ARRIVED and line.foot == (1, 0)
            far = np.hypot(line.x, line.y) > 20.0
            curve = ys * (line.x[far] / xs)**(B / A)
            assert np.abs(line.y[far] - curve).max() < tolerance


def test_the_same_lines_from_a_raster_and_from_scattered_points():
    """The lines belong to the surface and not to how it is stored."""
    x0, y0 = np.array([400.0, 300.0, -350.0]), np.array([300.0, -400.0, 200.0])
    net = a_point_at_the_origin()
    exact = cg.trace(bowl(), net, x0, y0, step=2.0)

    g = np.arange(-500.0, 501.0, 10.0)
    xx, yy = np.meshgrid(g, g)
    raster = cg.RasterSurface(A * xx**2 + B * yy**2, x0=-500.0, y0=-500.0, dx=10.0)

    rng = np.random.default_rng(1)
    px, py = rng.uniform(-500, 500, 20000), rng.uniform(-500, 500, 20000)
    scattered = cg.TriangulatedSurface(px, py, A * px**2 + B * py**2)

    # On facets the gradient jumps from one to the next, and near the bottom
    # of the bowl, where it is small, a line wanders: the lines are caught
    # 15 m out on all three surfaces.
    exact = cg.trace(bowl(), net, x0, y0, step=2.0, reach=15.0)
    for surface, tolerance in ((raster, 5.0), (scattered, 5.0)):
        lines = cg.trace(surface, net, x0, y0, step=2.0, reach=15.0)
        for line, ref in zip(lines, exact):
            # The network here is two vertices a meter apart: the same segment.
            assert line.status == cg.ARRIVED and line.foot[0] == ref.foot[0]
            assert line.s[-1] == pytest.approx(ref.s[-1], abs=tolerance)
            n = min(line.x.size, ref.x.size) - 5
            off = np.hypot(line.x[:n] - ref.x[:n], line.y[:n] - ref.y[:n])
            assert off.max() < tolerance


def test_every_seed_gives_a_line_and_its_status_says_how_it_ended():
    flat = cg.AnalyticSurface(lambda x, y: 0 * x + 0 * y, lambda x, y: (0 * x, 0 * y))
    line, = cg.trace(flat, one_channel(), [500.0], [500.0], step=2.0)
    assert line.status == cg.STALLED and line.foot is None and line.x.size == 1

    _, xx = np.mgrid[0:11, 0:11]
    tilted = cg.RasterSurface(1.0 * xx, dx=10.0)          # falls towards -x
    far = rnx.build_graph([channel(x=5000.0)])
    line, = cg.trace(tilted, far, [50.0], [50.0], step=2.0)
    assert line.status == cg.LEFT and line.foot is None
    assert line.x[-1] == pytest.approx(0.0, abs=2.0)

    line, = cg.trace(valley(), one_channel(), [300.0], [900.0], step=2.0, max_steps=10)
    assert line.status == cg.UNFINISHED and line.x.size == 11

    line, = cg.trace(valley(), one_channel(), [0.5], [500.0], step=2.0)
    assert line.status == cg.ARRIVED and line.foot == (1, 50)   # it began in reach
    assert line.x.tolist() == [0.5, 0.0] and line.s[-1] == 0.5

    # A pit smaller than the step: the ground stops falling, and the line stops.
    pit = cg.AnalyticSurface(lambda x, y: np.hypot(x, y), lambda x, y: (
        x / np.maximum(np.hypot(x, y), 1e-30), y / np.maximum(np.hypot(x, y), 1e-30)))
    line, = cg.trace(pit, rnx.build_graph([channel(x=5000.0)]), [10.5], [0.0], step=2.0)
    assert line.status == cg.STALLED and abs(line.x[-1]) <= 2.0 / 2**6


def test_a_line_follows_the_floor_of_a_hollow_down_to_the_channel_head():
    """The valley with a channel in its lower part only: above the head the
    lines from either side meet on the valley floor and follow it down."""
    net = rnx.build_graph([channel(y_top=300.0)])
    lines = cg.trace(valley(), net, [200.0, -120.0], [900.0, 800.0], step=2.0)
    for line, xs, ys in zip(lines, (200.0, -120.0), (900.0, 800.0)):
        assert line.status == cg.ARRIVED and line.foot == (1, 0)
        assert (line.x[-1], line.y[-1]) == pytest.approx((0.0, 300.0), abs=2.0)
        down = abs(xs) * np.hypot(1.0, SC / SH)        # to the valley floor
        along = ys - abs(xs) * SC / SH - 300.0         # and down it to the head
        assert line.s[-1] == pytest.approx(down + along, rel=0.02)
        assert np.all(np.diff(line.z) < 0)
        floor = line.s > down + 4.0
        assert np.abs(line.x[floor]).max() < 1.0


def test_a_line_looks_round_it_when_the_gradient_gives_no_way_down():
    """The ground falls towards -y, but the gradient it is given points along
    x: neither a step nor the crease rule goes lower, and the ring does."""
    liar = cg.AnalyticSurface(lambda x, y: 0 * x + y,
                              lambda x, y: (1 + 0 * x, 0 * y))
    xs = np.arange(-100.0, 101.0, 10.0)
    net = rnx.build_graph([{'cat': 1, 'tostream': 0, 'x': xs, 'y': 0 * xs}])
    line, = cg.trace(liar, net, [0.0], [50.0], step=2.0)
    assert line.status == cg.ARRIVED and line.y[-1] == 0.0
    assert np.all(np.diff(line.z) < 0)
    assert np.abs(line.x).max() < 1.0 and line.s[-1] == pytest.approx(50.0, abs=1.0)


# ----------------------------------------------------------- the two grids

def ridge_and_two_valleys():
    surface = cg.AnalyticSurface(
        lambda x, y: -x**2 / 200.0 + SC * y,
        lambda x, y: (-x / 100.0, SC + 0 * y))
    net = rnx.build_graph([channel(x=-300.0, cat=1), channel(x=300.0, cat=2)])
    yd = np.arange(950.0, 400.0, -50.0)
    sx, sy, k = cg.seeds_beside(np.zeros(yd.size), yd, offset=1.0)
    lines = cg.trace(surface, net, sx, sy, step=2.0, divide=k)
    return cg.ContouredGrid(net, lines), yd


def test_seeds_beside_a_divide_are_mates_that_go_to_the_two_valleys():
    grid, yd = ridge_and_two_valleys()
    assert len(grid.lines) == 2 * yd.size
    assert all(line.status == cg.ARRIVED for line in grid.lines)
    mates = grid.mates()
    assert sorted(mates) == list(range(yd.size))
    for pair in mates.values():
        a, b = (grid.lines[k] for k in pair)
        assert {a.foot[0], b.foot[0]} == {1, 2}
        assert np.hypot(a.x[0] - b.x[0], a.y[0] - b.y[0]) == pytest.approx(2.0)
        # West valley: the line comes in from the east, the channel's left
        # looking towards -y; and the reverse.
        for line in (a, b):
            assert line.bank == (1 if line.foot[0] == 1 else -1)
    assert sorted(grid.lines_at(1) + grid.lines_at(2)) == list(range(2 * yd.size))
    k = grid.lines_at(1)[0]
    assert k in grid.lines_at(*grid.lines[k].foot)


def test_the_network_and_its_lines_are_one_tree():
    grid, _ = ridge_and_two_valleys()
    kind, of, at, parent = grid.as_tree()
    n = kind.size
    # Every network vertex once, and every line point but its foot.
    net_points = sum(grid.index.segments[c][3] for c in (1, 2))
    line_points = sum(line.x.size - 1 for line in grid.lines)
    assert n == net_points + line_points
    assert (kind == 'network').sum() == net_points
    # Each point comes before the one it passes to.
    has = parent >= 0
    assert np.all(parent[has] > np.arange(n)[has])
    # One way out for each segment, and no loops: following parents ends.
    assert (~has).sum() == 2 and np.all(kind[~has] == 'network')
    reached = np.zeros(n, dtype=bool)
    for start in range(n):
        k, steps = start, 0
        while k >= 0 and not reached[k]:
            reached[k] = True
            k, steps = parent[k], steps + 1
            assert steps <= n
    assert reached.all()
    # A line's last point but one passes to its foot.
    k = 0
    line = grid.lines[k]
    mine = np.flatnonzero((kind == 'line') & (of == k))
    assert mine.size == line.x.size - 1 and np.all(parent[mine[:-1]] == mine[1:])
    foot = parent[mine[-1]]
    assert kind[foot] == 'network' and (of[foot], at[foot]) == line.foot
    # Lines that did not arrive are kept and stay out of the tree.
    grid.lines.append(cg.SlopeLine(x=np.zeros(3), y=np.zeros(3), z=np.zeros(3),
                                   s=np.arange(3.0), status=cg.STALLED))
    assert grid.as_tree()[0].size == n


def test_two_segments_that_join_pass_to_the_segment_below():
    records = [
        {'cat': 1, 'tostream': 3,
         'x': np.array([-20.0, -10.0, 0.0]), 'y': np.array([50.0, 40.0, 30.0])},
        {'cat': 2, 'tostream': 3,
         'x': np.array([20.0, 10.0, 0.0]), 'y': np.array([50.0, 40.0, 30.0])},
        {'cat': 3, 'tostream': 0,
         'x': np.zeros(4), 'y': np.array([30.0, 20.0, 10.0, 0.0])}]
    grid = cg.ContouredGrid(rnx.build_graph(records))
    kind, of, at, parent = grid.as_tree()
    assert np.all(kind == 'network')
    first3 = int(np.flatnonzero((of == 3) & (at == 0))[0])
    for cat in (1, 2):
        last = np.flatnonzero(of == cat)[-1]
        assert parent[last] == first3
    assert (parent == -1).sum() == 1 and of[parent == -1][0] == 3
    assert np.all(parent[parent >= 0] > np.arange(kind.size)[parent >= 0])
