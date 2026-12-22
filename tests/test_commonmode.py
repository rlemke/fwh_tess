"""Common-mode fits and the gap measure used by the singles vetoes."""

import numpy as np

from tesstransit import commonmode as cm
from tesstransit.singles import max_gap_min, trapezoid

CAD = 2 / 1440


def _t() -> np.ndarray:
    return np.arange(1325.0, 1335.0, CAD)


def test_a_shared_dip_is_explained_by_the_median_of_the_others() -> None:
    rng = np.random.default_rng(0)
    t = _t()
    shared = trapezoid(t, 1330.0, 0.25, 2e-3)
    ens = -shared + 1e-4 * rng.standard_normal(len(t))
    f = 1 - shared + 3e-4 * rng.standard_normal(len(t))
    kept, tstat = cm.fit_with_ensemble(t, f, ens, 1330.0, 0.25)
    assert kept < 0.3 and abs(tstat) > 10


def test_a_transit_on_one_star_is_kept() -> None:
    rng = np.random.default_rng(1)
    t = _t()
    ens = 1e-4 * rng.standard_normal(len(t))
    f = 1 - trapezoid(t, 1330.0, 0.25, 2e-3) + 3e-4 * rng.standard_normal(len(t))
    kept, _ = cm.fit_with_ensemble(t, f, ens, 1330.0, 0.25)
    assert kept > 0.9


def test_components_explain_a_systematic_of_varying_sign() -> None:
    # PDC leaves a residual with a different sign on each star: a median cancels
    # it, free coefficients on the leading components do not.
    rng = np.random.default_rng(2)
    t = _t()
    shape = trapezoid(t, 1330.0, 0.25, 1.0)
    S = np.array(
        [s * 2e-3 * shape + 2e-4 * rng.standard_normal(len(t)) for s in (1, -1) * 6],
        np.float32,
    )
    sel = np.abs(t - 1330.0) < 1.0
    C = cm._components(S, np.arange(len(S)), np.flatnonzero(sel))
    assert C is not None
    f = 1 - 1.5e-3 * shape + 3e-4 * rng.standard_normal(len(t))
    assert cm.fit_with_components(f[sel], t[sel], C, 1330.0, 0.25) < 0.3
    g = 1 - trapezoid(t, 1330.4, 0.25, 1.5e-3) + 3e-4 * rng.standard_normal(len(t))
    assert cm.fit_with_components(g[sel], t[sel], C, 1330.4, 0.25) > 0.7


def test_max_gap_min() -> None:
    t = _t()
    assert max_gap_min(t, 1330.0, 0.25) == 2.0
    t2 = t[~((t > 1330.1) & (t < 1330.2))]
    assert 140 < max_gap_min(t2, 1330.0, 0.25) < 150
    assert max_gap_min(t2, 1333.0, 0.25) == 2.0
