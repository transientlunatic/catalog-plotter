import numpy as np

from catplot.plotting import Posterior2DPlotter


def test_compute_credible_threshold_on_gaussian():
    # create a normalized-ish 2D Gaussian grid
    sigma = 1.0
    x_pts = np.linspace(-6, 6, 200)
    y_pts = np.linspace(-6, 6, 200)
    xx, yy = np.meshgrid(x_pts, y_pts)
    z = np.exp(-(xx ** 2 + yy ** 2) / (2 * sigma ** 2))

    plotter = Posterior2DPlotter()
    thresh = plotter.compute_credible_threshold(z, x_pts, y_pts, credible_fraction=0.90)

    dx = x_pts[1] - x_pts[0]
    dy = y_pts[1] - y_pts[0]
    area = dx * dy
    flat = z.ravel()
    vals = flat[np.isfinite(flat)]
    total_mass = np.sum(vals) * area
    enclosed = np.sum(vals[vals >= thresh]) * area
    frac = enclosed / total_mass
    assert abs(frac - 0.90) < 5e-3


def test_bilinear_interp_simple():
    p = Posterior2DPlotter()
    p.x_pts = np.array([0.0, 1.0])
    p.y_pts = np.array([0.0, 1.0])
    # z arranged as rows (y) x cols (x)
    p.z = np.array([[0.0, 1.0], [2.0, 3.0]])

    val = p.bilinear_interp(0.5, 0.5)
    assert np.isclose(val, 1.5)


def test_find_nearest_seg_point():
    p = Posterior2DPlotter()
    seg = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]])
    segs = [seg]
    best_seg, best_idx = p.find_nearest_seg_point(segs, 0.9, 0.1)
    assert best_seg is seg
    assert best_idx == 1


def test_place_label_inside_with_mock_text():
    class DummyText:
        def __init__(self, pos):
            self._pos = pos
            self._alpha = None

        def get_position(self):
            return self._pos

        def set_position(self, p):
            self._pos = p

        def set_alpha(self, a):
            self._alpha = a

    p = Posterior2DPlotter()
    # simple grid with high center value
    p.x_pts = np.linspace(-1, 1, 5)
    p.y_pts = np.linspace(-1, 1, 5)
    xx, yy = np.meshgrid(p.x_pts, p.y_pts)
    p.z = np.exp(-((xx ** 2 + yy ** 2) / 0.1))
    p.delta_x = float(p.x_pts[-1] - p.x_pts[0])
    p.delta_y = float(p.y_pts[-1] - p.y_pts[0])

    # create a small square contour around center
    seg = np.array([[ -0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]])
    segs = [seg]

    txt = DummyText((0.9, 0.9))
    thresh = p.compute_credible_threshold(p.z, p.x_pts, p.y_pts, credible_fraction=0.5)
    ok = p.place_label_inside(txt, segs, thresh)
    assert ok is True
    # final position should be inside or at least not the original far corner
    xfin, yfin = txt.get_position()
    assert abs(xfin) < 0.3 and abs(yfin) < 0.3
