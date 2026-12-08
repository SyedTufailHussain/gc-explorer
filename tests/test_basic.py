# offline tests, no downloads

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from gcexplorer.clusters import hugs_id_from_name
from gcexplorer import crossmatch as cm
from gcexplorer.cmd import ridge_line, classify


def test_hugs_id():
    assert hugs_id_from_name("NGC 6397") == "ngc6397"
    assert hugs_id_from_name("NGC 362") == "ngc0362"
    assert hugs_id_from_name("NGC 104") == "ngc0104"


def _fake_field(n_stars=2000, seed=1):
    rng = np.random.default_rng(seed)
    ra0, dec0 = 100.0, -50.0
    dx = rng.uniform(-30, 30, n_stars) / 3600 / np.cos(np.radians(dec0))
    dy = rng.uniform(-30, 30, n_stars) / 3600
    return pd.DataFrame({"ra": ra0 + dx, "dec": dec0 + dy})


def test_match_finds_true_counterparts():
    stars = _fake_field(n_stars=50)
    # X-ray sources 0.2" north of the first five stars, error radius 1"
    xr = pd.DataFrame({
        "ra": stars["ra"].values[:5],
        "dec": stars["dec"].values[:5] + 0.2 / 3600,
        "err_ellipse_r0": np.ones(5),
    })
    pairs = cm.match(xr, stars)
    for i in range(5):
        got = pairs.loc[pairs["xray_idx"] == i, "star_idx"].tolist()
        assert i in got


def test_chance_rate_scales_with_density():
    xr = pd.DataFrame({"ra": [100.0] * 4, "dec": [-50.0 + k * 5 / 3600 for k in range(4)],
                       "err_ellipse_r0": [1.0] * 4})
    sparse, _ = cm.chance_matches(xr, _fake_field(200))
    dense, _ = cm.chance_matches(xr, _fake_field(20000))
    assert dense > sparse


def test_blue_outlier_is_flagged():
    rng = np.random.default_rng(0)
    mag = rng.uniform(17, 23, 5000)
    col = 0.6 + 0.12 * (mag - 17) + rng.normal(0, 0.02, mag.size)
    mag = np.append(mag, 21.0)
    col = np.append(col, 0.2)  # one blue star
    c, m, s = ridge_line(mag, col)
    labels, _ = classify(mag, col, c, m, s)
    assert labels[-1] == "blue of MS"
    # no real turnoff in fake data so the top end gets labelled 'bright', skip it
    faint = mag[:-1] > 17.5
    assert (labels[:-1][faint] == "on MS").mean() > 0.95
