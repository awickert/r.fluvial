"""Unit tests for rivernetworkx.valleyheads: valley heads from tangential
curvature along flow paths. GRASS-free, synthetic surfaces. The check that the
module reproduces the dev prototype node for node is in
dev/valleyheads_trout/README.md.
"""
import numpy as np

from rivernetworkx import dreich as D
from rivernetworkx import valleyheads as V

S = 0.2          # downslope gradient of the test surfaces
A_MAX = 0.2      # the trough's x^2 coefficient where it is fully formed
Y0, Y1 = 30.0, 50.0   # the trough opens linearly between these distances downslope


def _trough(cellsize, width=40.0, length=80.0):
    """A plane sloping south that opens into a parabolic trough: z = -S y +
    a(y) x^2, a rising from 0 at Y0 to A_MAX at Y1. On the axis the tangential
    curvature is 2 a(y) / sqrt(1 + S^2)."""
    x = np.arange(-width / 2, width / 2 + cellsize / 2, cellsize)
    y = np.arange(0, length + cellsize / 2, cellsize)      # row 0 is the crest
    a = A_MAX * np.clip((y - Y0) / (Y1 - Y0), 0, 1)
    return x, y, 100.0 - S * y[:, None] + a[:, None] * x[None, :] ** 2


def _route(z, cellsize):
    fi = D.build_flowinfo(z.astype(np.float32), cellsize=cellsize)
    D.contributing_area(fi)
    D.build_svector(fi)
    D.distance_from_outlet(fi)
    return fi


def test_tangential_curvature_of_a_parabolic_trough():
    x = np.arange(-10, 11.0)
    y = np.arange(0, 30.0)
    a = 0.03
    z = 50.0 - S * y[:, None] + a * x[None, :] ** 2
    tc = V.tangential_curvature(z, 1.0, smoothing_length=0)
    assert np.allclose(tc[5:-5, 10], 2 * a / np.sqrt(1 + S ** 2), rtol=1e-6)
    # a ridge of the same shape has the opposite sign
    tc = V.tangential_curvature(50.0 - S * y[:, None] - a * x[None, :] ** 2, 1.0, 0)
    assert np.all(tc[5:-5, 10] < 0)


def test_tangential_curvature_smoothing_is_a_length():
    """The same surface on cells half the size, smoothed over the same length,
    has the same curvature at the same place. Read where the trough begins
    to open, Y0: unsmoothed, the curvature there is zero, so what is read is
    what the smoothing brought in from downslope."""
    out = []
    for cs in (1.0, 0.5):
        x, y, z = _trough(cs)
        tc = V.tangential_curvature(z, cs, smoothing_length=3.0)
        out.append(tc[np.searchsorted(y, Y0), np.searchsorted(x, 0.0)])
    assert out[0] > 0.01
    assert abs(out[0] - out[1]) < 0.05 * out[0]


def test_uppermost_sustained():
    m = np.array([1, 0, 1, 0, 0, 1, 1, 0, 1, 1, 1], dtype=bool)
    assert V.uppermost_sustained(m, reach=1) == 2        # index 0 is never returned
    assert V.uppermost_sustained(m, reach=5, frac=0.6) == 2       # 3 of m[2:7]
    assert V.uppermost_sustained(m, reach=5, frac=0.7) == 5       # 4 of m[5:10]
    assert V.uppermost_sustained(m, reach=3, frac=1.0) == 8
    assert V.uppermost_sustained(np.zeros(6, dtype=bool), reach=3) == -1


def test_valley_profile_runs_from_the_crest_to_the_first_junction():
    x, y, z = _trough(1.0)
    fi = _route(z, 1.0)
    sources = D.get_sources(fi, 200)
    assert sources.size > 0
    for s in sources:
        path = V.valley_profile(fi, s)
        assert fi['row_of'][path[0]] == 0                      # starts on the crest
        assert np.all(fi['recv'][path[:-1]] == path[1:])       # one flow path
        assert s in path
        # it ends where a tributary a fifth the size of the trunk joins, or the outlet
        last, above = path[-1], path[-2]
        step = fi['ncontrib'][last] - fi['ncontrib'][above] - 1
        assert step >= 0.2 * fi['ncontrib'][above] or fi['recv'][last] == last
        # and no such junction lies on it between the source and its end
        k = int(np.flatnonzero(path == s)[0])
        nc = fi['ncontrib'][path]
        assert np.all(nc[k + 1:-1] - nc[k:-2] - 1 < 0.2 * nc[k:-2])


def test_valley_head_is_where_the_trough_reaches_the_threshold():
    thr = 0.10
    y_thr = Y0 + (Y1 - Y0) * thr * np.sqrt(1 + S ** 2) / (2 * A_MAX)   # 35.1
    for cs in (1.0, 2.0):
        x, y, z = _trough(cs)
        fi = _route(z, cs)
        tc = V.tangential_curvature(z, cs, smoothing_length=0)
        out = V.valley_heads(fi, tc, D.get_sources(fi, int(200 / cs ** 2)),
                             threshold=thr, along_length=cs, sustain_length=6.0)
        assert np.all(out['head'] >= 0)
        yh = y[fi['row_of'][out['head']]]
        assert np.all(np.abs(yh - y_thr) <= 1.5 * cs), (cs, yh, y_thr)
        assert np.all(out['index'] == [np.flatnonzero(
            V.valley_profile(fi, s) == h)[0] for s, h in zip(out['source'], out['head'])])


def test_no_valley_head_on_a_plane():
    y = np.arange(0, 40.0)
    z = 100.0 - S * y[:, None] + np.zeros((1, 21))
    fi = _route(z, 1.0)
    tc = V.tangential_curvature(z, 1.0, 0)
    out = V.valley_heads(fi, tc, D.get_sources(fi, 20))
    assert out['source'].size > 0 and np.all(out['head'] == -1)
