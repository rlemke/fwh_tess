"""vet() when the window at phase 0.5 holds no data."""

from __future__ import annotations

import math

import numpy as np

from tesstransit import vet as vt


def test_a_secondary_window_in_the_gap_is_unmeasured_not_an_error():
    # One transit at 1002 and P = 20 d over 10 days: phase 0.5 (1012) is outside.
    t = np.linspace(1000.0, 1010.0, 5000)
    rng = np.random.default_rng(3)
    f = 1.0 + rng.normal(0, 1e-4, len(t))
    f[np.abs(t - 1002.0) < 0.05] -= 2e-3
    v = vt.vet(t, f, 20.0, 1002.0, 0.1)
    assert math.isnan(v.secondary_ppm) and math.isnan(v.secondary_snr)
    assert "secondary" not in vt.eb_like(v, 2000.0)
