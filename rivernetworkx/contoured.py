############################################################################
#
# MODULE:       rivernetworkx.contoured
#
# AUTHOR(S):    Andrew Wickert
#
# PURPOSE:      The landscape-contoured grid: a river network (grid 1) and
#               the lines of steepest descent that run down the hillsides to
#               it (grid 2). Structure only: no process law and no model.
#               No GRASS dependencies and no assumption about how the land
#               surface is stored; a surface is anything that gives an
#               elevation and a gradient at a point.
#
# COPYRIGHT:    (c) 2026 Andrew Wickert
#
#               This program is free software under the GNU General Public
#               License (>=v3). Read the file COPYING that comes with GRASS
#               for details.
#
#############################################################################

"""
The landscape-contoured grid.

Two grids, joined in one way only:

1. **The network.** The convergent drainage network, as ``core.build_graph``
   makes it: segments with their vertices ordered downstream. A problem on it
   is one-dimensional and is solved in one pass, O(N).
2. **The lines.** Lines of steepest descent, each traced from a seed on a
   hillside (usually beside a divide) down to the network, where it ends on
   one network vertex: its *foot*. A line touches the network at its foot and
   touches nothing else, so the lines can all be solved at once.

"Down one hillside and up the next" is two lines with one foot, from opposite
banks. Lines that start either side of one point of a divide share a
``divide`` id; they are recorded as mates and are not joined, because a
divide passes no flux and joining them would close loops. Without loops the
network and its lines are together a tree (``ContouredGrid.as_tree``): each
line can be eliminated onto its foot, the network solved in one pass, and the
lines recovered, exactly.

The surface is not assumed to be a rectangular grid. ``trace`` asks a surface
for two things, ``elevation(x, y)`` and ``gradient(x, y)``, and a raster, a
triangulation of scattered points, and a formula all answer them here.
"""

from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import networkx as nx

from .core import OFFMAP

# Where a line looks for a way down when the gradient has not given it one:
# the points of a ring about it.
_RING = np.linspace(0.0, 2.0 * np.pi, 32, endpoint=False)
RING = (np.cos(_RING), np.sin(_RING))

# How a line ended.
ARRIVED = 'arrived'          # on the network: it has a foot
STALLED = 'stalled'          # the surface went flat under it (a pit, a flat)
LEFT = 'left'                # it ran off the surface
UNFINISHED = 'unfinished'    # it used all of its steps


# --------------------------------------------------------------------------
# Surfaces: anything with elevation(x, y) and gradient(x, y)
# --------------------------------------------------------------------------

class AnalyticSurface:
    """A surface given by two functions of (x, y): z, and (dz/dx, dz/dy)."""

    def __init__(self, elevation, gradient):
        self._z, self._g = elevation, gradient

    def elevation(self, x, y):
        return np.asarray(self._z(np.asarray(x, float), np.asarray(y, float)),
                          dtype=float)

    def gradient(self, x, y):
        gx, gy = self._g(np.asarray(x, float), np.asarray(y, float))
        return np.asarray(gx, dtype=float), np.asarray(gy, dtype=float)


class RasterSurface:
    """
    A surface on a rectangular grid of nodes.

    ``z[i, j]`` is the elevation at ``(x0 + j * dx, y0 + i * dy)``. Each cell
    of four nodes is cut into two triangles along its lower diagonal (the one
    whose two ends sum lower), and the elevation is linear on each. A valley
    that runs corner to corner across a cell then falls steadily along it;
    bilinear elevations would put a sill at the cell's middle, between the
    two low nodes, and make every node of a diagonal valley a pit. The
    gradient is that of the triangle a point is on: the gradient of this
    surface and of no other, so that a step along it goes down this surface.
    (A smoother direction, interpolated from the nodes' gradients, was tried
    first; on a lidar DEM it sent more than half of the lines up the surface
    they were measured on within a few steps.) The direction of steepest
    descent therefore jumps from one triangle to the next, and where two
    triangles face each other across an edge the line runs down the edge.
    Outside the grid both are NaN.
    """

    def __init__(self, z, x0=0.0, y0=0.0, dx=1.0, dy=None):
        self.z = np.asarray(z, dtype=float)
        self.x0, self.y0 = float(x0), float(y0)
        self.dx = float(dx)
        self.dy = self.dx if dy is None else float(dy)

    def _weights(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        ny, nx = self.z.shape
        u, v = (x - self.x0) / self.dx, (y - self.y0) / self.dy
        inside = (u >= 0) & (u <= nx - 1) & (v >= 0) & (v <= ny - 1)
        u = np.where(inside, u, 0.0)
        v = np.where(inside, v, 0.0)
        j = np.minimum(u.astype(int), nx - 2)
        i = np.minimum(v.astype(int), ny - 2)
        return inside, i, j, u - j, v - i

    def elevation(self, x, y):
        inside, i, j, fu, fv = self._weights(x, y)
        a, b = self.z[i, j], self.z[i, j + 1]
        c, d = self.z[i + 1, j], self.z[i + 1, j + 1]
        # Cut along a-d: the triangles a, b, d and a, c, d.
        ad = np.where(fu >= fv, a + fu * (b - a) + fv * (d - b),
                      a + fv * (c - a) + fu * (d - c))
        # Cut along b-c: the triangles a, b, c and b, c, d.
        bc = np.where(fu + fv <= 1, a + fu * (b - a) + fv * (c - a),
                      d + (1 - fu) * (c - d) + (1 - fv) * (b - d))
        return np.where(inside, np.where(a + d < b + c, ad, bc), np.nan)

    def gradient(self, x, y):
        inside, i, j, fu, fv = self._weights(x, y)
        a, b = self.z[i, j], self.z[i, j + 1]
        c, d = self.z[i + 1, j], self.z[i + 1, j + 1]
        cut_ad = a + d < b + c
        # The triangle with the edge a-b (the cell's low-v side), or the
        # one with the edge c-d.
        low = np.where(cut_ad, fu >= fv, fu + fv <= 1)
        du = np.where(low, b - a, d - c)
        dv = np.where(cut_ad, np.where(low, d - b, c - a),
                      np.where(low, c - a, d - b))
        return (np.where(inside, du / self.dx, np.nan),
                np.where(inside, dv / self.dy, np.nan))


class TriangulatedSurface:
    """
    A surface through scattered points, on their Delaunay triangulation.

    The elevation is linear over each triangle and the gradient is that
    plane's, constant over the triangle. Outside the triangulation both are
    NaN. Needs SciPy.
    """

    def __init__(self, x, y, z):
        from scipy.spatial import Delaunay
        self._pts = np.column_stack((np.asarray(x, float), np.asarray(y, float)))
        self._z = np.asarray(z, dtype=float)
        self._tri = Delaunay(self._pts)
        # Each triangle's plane: z = a x + b y + c.
        p = self._pts[self._tri.simplices]              # (triangles, 3, 2)
        zt = self._z[self._tri.simplices]               # (triangles, 3)
        A = np.dstack((p, np.ones(zt.shape)))
        self._plane = np.linalg.solve(A, zt[..., None])[..., 0]

    def _triangle(self, x, y):
        q = np.column_stack((np.ravel(x).astype(float), np.ravel(y).astype(float)))
        return q, self._tri.find_simplex(q)

    def elevation(self, x, y):
        q, t = self._triangle(x, y)
        abc = self._plane[np.maximum(t, 0)]
        z = abc[:, 0] * q[:, 0] + abc[:, 1] * q[:, 1] + abc[:, 2]
        return np.where(t >= 0, z, np.nan).reshape(np.shape(x))

    def gradient(self, x, y):
        _, t = self._triangle(x, y)
        abc = self._plane[np.maximum(t, 0)]
        shape = np.shape(x)
        return (np.where(t >= 0, abc[:, 0], np.nan).reshape(shape),
                np.where(t >= 0, abc[:, 1], np.nan).reshape(shape))


# --------------------------------------------------------------------------
# The network's vertices, to find a line's foot among
# --------------------------------------------------------------------------

class NetworkIndex:
    """
    Every vertex of every segment of a ``core.build_graph`` network.

    ``cat[k]`` and ``index[k]`` say which segment vertex ``k`` is on and where
    along it (0 is the segment's upstream end); ``x[k]``, ``y[k]`` are where it
    is; ``tangent[k]`` is the unit vector downstream along the channel there.
    ``nearest`` needs SciPy.
    """

    def __init__(self, G):
        cats, idx, xs, ys, tx, ty = [], [], [], [], [], []
        ends = []                     # each segment's last vertex, and its node
        self.segments = {}

        def point(node):
            """A node's own vertex, or nothing (the off-map outlet has none)."""
            px = np.atleast_1d(np.asarray(G.nodes[node].get('x', []), dtype=float))
            py = np.atleast_1d(np.asarray(G.nodes[node].get('y', []), dtype=float))
            ok = ~(np.isnan(px[:1]) | np.isnan(py[:1])) if px.size and py.size else []
            return (px[:1], py[:1]) if np.any(ok) else (np.zeros(0), np.zeros(0))

        for u, v, data in G.edges(data=True):
            # build_graph keeps a segment's first vertex on its upstream node,
            # and its last on its downstream node unless that is the outlet.
            # Here a segment's vertices run from its upstream node's down to
            # the last on the edge: a junction is the first vertex of the
            # segment below it, and is counted once.
            hx, hy = point(u)
            x = np.concatenate((hx, np.asarray(data['x'], dtype=float)))
            y = np.concatenate((hy, np.asarray(data['y'], dtype=float)))
            ex, ey = point(v)
            xe, ye = np.concatenate((x, ex)), np.concatenate((y, ey))
            if xe.size > 1:
                ddx, ddy = np.gradient(xe), np.gradient(ye)
            else:
                ddx, ddy = np.zeros(xe.size), np.zeros(xe.size)
            norm = np.hypot(ddx, ddy)
            norm[norm == 0] = 1.0
            cat = data.get('cat', u)
            self.segments[cat] = (u, v, len(cats), x.size)
            ends.append((len(cats) + x.size - 1, v))
            cats.extend([cat] * x.size)
            idx.extend(range(x.size))
            xs.extend(x)
            ys.extend(y)
            tx.extend((ddx / norm)[:x.size])
            ty.extend((ddy / norm)[:x.size])
        self.cat = np.array(cats, dtype=int)
        self.index = np.array(idx, dtype=int)
        self.x = np.array(xs, dtype=float)
        self.y = np.array(ys, dtype=float)
        self.tangent = np.column_stack((tx, ty)) if cats else np.zeros((0, 2))
        # The vertex that each vertex passes to: the next down its segment,
        # and from a segment's last vertex the first of the segment below
        # (-1 where it passes off the map).
        self.below = np.arange(1, self.x.size + 1)
        start = {u: k for (u, v, k, m) in self.segments.values() if m}
        for last, v in ends:
            self.below[last] = start.get(v, -1)
        self._tree = None

    def nearest(self, x, y):
        """
        Where the channels pass nearest each point.

        The channels are the straight pieces between each vertex and the one
        it passes to, not the vertices alone: a line that comes down between
        two vertices has still reached the channel. Returns the distance to
        the nearest piece, the point on it (x and y), and the number of that
        piece's vertex nearer to the point. The pieces tried are those at the
        four vertices nearest the point.
        """
        qx, qy = np.ravel(x).astype(float), np.ravel(y).astype(float)
        if self._tree is None:
            from scipy.spatial import cKDTree
            self._tree = cKDTree(np.column_stack((self.x, self.y)))
            # Each piece by its upper vertex; a vertex with nothing below is
            # a piece of no length.
            self._b = np.where(self.below >= 0, self.below, np.arange(self.x.size))
            above = [[] for _ in range(self.x.size)]
            for a, b in enumerate(self._b):
                if b != a:
                    above[b].append(a)
            width = max(1, max(len(a) for a in above))
            self._above = np.array([a + [k] * (width - len(a))
                                    for k, a in enumerate(above)])
        _, near = self._tree.query(np.column_stack((qx, qy)),
                                   k=min(4, self.x.size))
        near = near.reshape(qx.size, -1)
        # The pieces that start at those vertices and the pieces that end there.
        a = np.concatenate([near] + [self._above[near][:, :, j]
                                     for j in range(self._above.shape[1])], axis=1)
        b = self._b[a]
        ax, ay, bx, by = self.x[a], self.y[a], self.x[b], self.y[b]
        ex, ey = bx - ax, by - ay
        length2 = ex**2 + ey**2
        t = np.where(length2 > 0, ((qx[:, None] - ax) * ex + (qy[:, None] - ay) * ey)
                     / np.where(length2 > 0, length2, 1.0), 0.0)
        t = np.clip(t, 0.0, 1.0)
        cx, cy = ax + t * ex, ay + t * ey
        d = np.hypot(qx[:, None] - cx, qy[:, None] - cy)
        best = np.argmin(d, axis=1)
        row = np.arange(qx.size)
        vertex = np.where(t[row, best] <= 0.5, a[row, best], b[row, best])
        return d[row, best], cx[row, best], cy[row, best], vertex


# --------------------------------------------------------------------------
# Grid 2: the lines
# --------------------------------------------------------------------------

@dataclass
class SlopeLine:
    """
    One line of steepest descent, from its seed down.

    ``x``, ``y``, ``z`` are its points and ``s`` the arc length from the seed
    [the units of x and y]. ``status`` says how it ended. If it arrived, its
    last point is on the channel, ``foot`` is the network vertex nearest that
    point, as (segment cat, index along the segment, counted from the
    segment's upstream end), and ``bank`` is +1 if it came in from the
    channel's left looking downstream and -1 from its right.
    ``divide`` is shared by the lines seeded either side of one point of a
    divide, and is None for a lone seed. ``width`` is the flow tube's width
    along the line, for whatever fills it in; tracing leaves it None.
    """
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    s: np.ndarray
    status: str
    foot: Optional[tuple] = None
    bank: int = 0
    divide: Optional[int] = None
    width: Optional[np.ndarray] = None


def seeds_beside(x, y, offset):
    """
    Two seeds for each point of a divide: one ``offset`` to either side.

    ``x``, ``y`` are the divide's vertices in order. Returns the seeds' x and
    y, and for each the number of the divide vertex it sits beside, so that
    ``trace`` can mark the two as mates.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    tx, ty = np.gradient(x), np.gradient(y)
    norm = np.hypot(tx, ty)
    norm[norm == 0] = 1.0
    nx_, ny_ = -ty / norm, tx / norm                    # the divide's left
    k = np.arange(x.size)
    return (np.concatenate((x + offset * nx_, x - offset * nx_)),
            np.concatenate((y + offset * ny_, y - offset * ny_)),
            np.concatenate((k, k)))


def trace(surface, network, x, y, step, reach=None, divide=None,
          max_steps=100000, flat=1e-12, shorter=6):
    """
    Trace a line of steepest descent from each seed to the network.

    Each line follows -grad z in steps of arc length ``step`` (a midpoint
    rule: the direction is taken half a step on). It ends when it comes
    within ``reach`` of a channel, at the point of the channel nearest it,
    and the network vertex nearest that point is its foot; when the gradient
    under it falls below ``flat``; when it is in a pit (no step takes it
    lower, along the floor of a crease or to any of 32 points round it, down
    to ``step`` halved ``shorter`` times); when it runs off the surface; or
    after ``max_steps``.
    Nothing is dropped: every seed gives a ``SlopeLine``, and its ``status``
    says which of these happened.

    ``surface`` has ``elevation(x, y)`` and ``gradient(x, y)``. ``network``
    is a ``NetworkIndex`` (or a graph, from which one is made). ``reach``
    defaults to ``step``. ``divide``, if given, is each seed's ``divide`` id.
    """
    if not isinstance(network, NetworkIndex):
        network = NetworkIndex(network)
    reach = step if reach is None else reach
    x = np.atleast_1d(np.asarray(x, dtype=float)).copy()
    y = np.atleast_1d(np.asarray(y, dtype=float)).copy()
    n = x.size
    xs, ys = [[v] for v in x], [[v] for v in y]
    status = np.array([UNFINISHED] * n, dtype=object)
    foot = np.full(n, -1)
    z = np.asarray(surface.elevation(x, y), dtype=float)

    def unit_descent(px, py):
        gx, gy = surface.gradient(px, py)
        g = np.hypot(gx, gy)
        off = np.isnan(g)
        still = ~off & (g < flat)
        g = np.where(off | still, 1.0, g)
        return -gx / g, -gy / g, off, still

    def arrive(who, px, py):
        """Mark the lines, of ``who``, that are within reach of the network."""
        if who.size == 0 or network.x.size == 0:
            return np.zeros(who.size, dtype=bool)
        d, cx, cy, k = network.nearest(px, py)
        there = d <= reach
        status[who[there]] = ARRIVED
        foot[who[there]] = k[there]
        # Its last point is on the channel.
        for i, ex, ey in zip(who[there], cx[there], cy[there]):
            if xs[i][-1] != ex or ys[i][-1] != ey:
                xs[i].append(ex)
                ys[i].append(ey)
        return there

    def stride(px, py, h):
        """One step of length ``h`` from each point: where to, how high, and
        whether it ran off the surface or found the ground flat."""
        ux, uy, off, still = unit_descent(px, py)
        ux2, uy2, off2, still2 = unit_descent(px + 0.5 * h * ux, py + 0.5 * h * uy)
        qx, qy = px + h * ux2, py + h * uy2
        qz = np.asarray(surface.elevation(qx, qy), dtype=float)
        return qx, qy, qz, off | off2 | np.isnan(qz), still | still2

    live = np.arange(n)
    live = live[~arrive(live, x, y)]
    for _ in range(max_steps):
        if live.size == 0:
            break
        px, py = x[live], y[live]
        nx_, ny_, nz, gone, still = stride(px, py, step)
        # Steepest descent goes down. Where a step does not, it has crossed
        # a crease: the floor of a hollow, where the lines from either side
        # meet and the way down is along the floor. The line then takes the
        # direction between the two it finds, here and across the crease,
        # with the step halved until that takes it lower. It is in a pit
        # only if nothing round it at any of those distances is lower.
        up = ~gone & ~still & (nz >= z[live])
        h = step
        for _ in range(shorter + 1):
            if not up.any():
                break
            w = np.flatnonzero(up)
            ax, ay, off, flat0 = unit_descent(px[w], py[w])
            bx, by, off2, _ = unit_descent(px[w] + h * ax, py[w] + h * ay)
            cx, cy = ax + bx, ay + by
            norm = np.hypot(cx, cy)
            turn = ~(off | off2 | flat0) & (norm > 1e-9)
            norm = np.where(turn, norm, 1.0)
            qx, qy = px[w] + h * cx / norm, py[w] + h * cy / norm
            qz = np.asarray(surface.elevation(qx, qy), dtype=float)
            lower = turn & (qz < z[live][w])
            v = w[lower]
            nx_[v], ny_[v], nz[v] = qx[lower], qy[lower], qz[lower]
            up[v] = False
            # Still not lower (at a corner where several faces meet, the two
            # directions are not enough): look all the way round at this
            # distance and take the lowest point, if it is lower.
            w = w[~lower]
            if w.size:
                rx = px[w][:, None] + h * RING[0][None, :]
                ry = py[w][:, None] + h * RING[1][None, :]
                rz = np.asarray(surface.elevation(rx, ry), dtype=float)
                rz = np.where(np.isnan(rz), np.inf, rz)
                k = np.argmin(rz, axis=1)
                row = np.arange(w.size)
                lower = rz[row, k] < z[live][w]
                v = w[lower]
                nx_[v], ny_[v] = rx[row, k][lower], ry[row, k][lower]
                nz[v] = rz[row, k][lower]
                up[v] = False
            h = 0.5 * h
        status[live[gone]] = LEFT
        status[live[(still | up) & ~gone]] = STALLED
        keep = ~(gone | still | up)
        live = live[keep]
        x[live], y[live], z[live] = nx_[keep], ny_[keep], nz[keep]
        for i in live:
            xs[i].append(x[i])
            ys[i].append(y[i])
        live = live[~arrive(live, x[live], y[live])]

    lines = []
    for i in range(n):
        lx, ly = np.array(xs[i]), np.array(ys[i])
        at, bank = None, 0
        if status[i] == ARRIVED:
            k = foot[i]
            at = (int(network.cat[k]), int(network.index[k]))
            # The side it came in from: its last point off the channel.
            off = np.flatnonzero((lx != lx[-1]) | (ly != ly[-1]))
            if off.size:
                came = np.array([lx[off[-1]] - lx[-1], ly[off[-1]] - ly[-1]])
                t = network.tangent[k]
                bank = int(np.sign(t[0] * came[1] - t[1] * came[0]))
        s = np.concatenate(([0.0], np.cumsum(np.hypot(np.diff(lx), np.diff(ly)))))
        lines.append(SlopeLine(
            x=lx, y=ly, z=np.asarray(surface.elevation(lx, ly), dtype=float),
            s=s, status=str(status[i]), foot=at, bank=bank,
            divide=None if divide is None else int(divide[i])))
    return lines


# --------------------------------------------------------------------------
# The two grids together
# --------------------------------------------------------------------------

@dataclass
class ContouredGrid:
    """
    The network and its lines.

    ``network`` is a ``core.build_graph`` graph and ``lines`` a list of
    ``SlopeLine``. Lines that did not arrive are kept, with their status, and
    take no part in ``as_tree``.
    """
    network: nx.DiGraph
    lines: list = field(default_factory=list)
    outlet: int = OFFMAP

    def __post_init__(self):
        self.index = NetworkIndex(self.network)

    def lines_at(self, cat, index=None):
        """The numbers of the lines whose foot is on a segment (or one vertex)."""
        return [k for k, line in enumerate(self.lines)
                if line.foot is not None and line.foot[0] == cat
                and (index is None or line.foot[1] == index)]

    def mates(self):
        """For each ``divide`` id, the numbers of the lines that share it."""
        out = {}
        for k, line in enumerate(self.lines):
            if line.divide is not None:
                out.setdefault(line.divide, []).append(k)
        return out

    def as_tree(self):
        """
        Every point of the network and of the arrived lines as one tree.

        Returns ``kind``, ``of``, ``at``, ``parent``: for each point, 'network'
        or 'line'; the segment's cat or the line's number; its index along
        that; and the number of the point it passes to (-1 for a point that
        passes off the map). A network vertex passes to the next vertex down
        its segment, and a segment's last vertex to the first vertex of the
        segment below it. A line's point passes to the next point down the
        line, and its last point but one to its foot: the line's last point
        is on the channel and is stood for by the foot, a network vertex.

        The points are in an order in which every point comes before the one
        it passes to: all of the lines first, each from its seed down, then
        the network from its heads down. One sweep through them in that order
        gathers; one sweep back distributes.
        """
        G, ix = self.network, self.index
        # Segments, upstream ones first.
        segs = [(u, v) for u in nx.topological_sort(G) for v in G.successors(u)]
        first = {}                    # segment cat -> number of its first vertex
        kind, of, at, parent = [], [], [], []
        line_pts = []
        for k, line in enumerate(self.lines):
            if line.status != ARRIVED:
                continue
            m = line.x.size - 1       # its last point is its foot
            line_pts.append((k, len(kind), m))
            kind += ['line'] * m
            of += [k] * m
            at += list(range(m))
            parent += [0] * m         # filled in below
        base = len(kind)
        count = base
        for u, v in segs:
            cat = G.edges[u, v].get('cat', u)
            first[cat] = count
            count += ix.segments[cat][3]
        for u, v in segs:
            cat = G.edges[u, v].get('cat', u)
            m = ix.segments[cat][3]
            below = [G.edges[v, w].get('cat', v) for w in G.successors(v)]
            for i in range(m):
                kind.append('network')
                of.append(cat)
                at.append(i)
                if i < m - 1:
                    parent.append(first[cat] + i + 1)
                elif below and ix.segments[below[0]][3] > 0:
                    parent.append(first[below[0]])
                else:
                    parent.append(-1)
        for k, start, m in line_pts:
            cat, i = self.lines[k].foot
            for j in range(m):
                parent[start + j] = start + j + 1 if j < m - 1 else first[cat] + i
        return (np.array(kind, dtype=object), np.array(of), np.array(at),
                np.array(parent, dtype=int))
