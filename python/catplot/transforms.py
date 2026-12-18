import numpy as np

def ms2q(pts):
    """Transformation function from component masses to chirp mass and mass ratio"""
    pts = np.atleast_2d(pts)

    m1 = pts[:, 0]
    m2 = pts[:, 1]
    assert (m1 > 0).all() and (m2 > 0).all()
    mc = np.power(m1 * m2, 3.0 / 5.0) * np.power(m1 + m2, -1.0 / 5.0)
    if not np.isfinite(mc).all():
        idx_bad = np.where(np.logical_not(np.isfinite(mc)))
        print("ms2q(): infinite or nan value encountered in chirp mass")
        print("idx:", idx_bad)
        print("mc:", mc[idx_bad])
        print("m1:", m1[idx_bad])
        print("m2:", m2[idx_bad])
    q = m2 / m1
    return np.column_stack([mc, q])
