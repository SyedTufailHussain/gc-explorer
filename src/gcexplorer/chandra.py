"""Chandra Source Catalog 2.1 query (TAP/ADQL).

CSC hardness ratios: s = 0.5-1.2, m = 1.2-2, h = 2-7 keV
    hard_ms = (m-s)/(m+s),  hard_hm = (h-m)/(h+m)
qLMXBs are soft (low in both), CVs/ABs harder.
"""

import numpy as np
import pandas as pd
import pyvo
from astropy.coordinates import SkyCoord
import astropy.units as u

from .cache import DATA_DIR

TAP_URL = "https://cda.cfa.harvard.edu/csc21tap"

COLUMNS = [
    "name", "ra", "dec", "err_ellipse_r0", "significance", "conf_flag", "var_flag",
    "flux_aper_b", "flux_aper_s", "flux_aper_m", "flux_aper_h",
    "hard_ms", "hard_ms_lolim", "hard_ms_hilim",
    "hard_hm", "hard_hm_lolim", "hard_hm_hilim",
]


def query_csc(center, radius_arcmin, use_cache=True):
    # CSC master sources within radius_arcmin of center, cached as csv
    tag = f"csc21_{center.ra.deg:.4f}_{center.dec.deg:+.4f}_{radius_arcmin:.2f}.csv"
    cache = DATA_DIR / tag
    if use_cache and cache.exists():
        df = pd.read_csv(cache)
    else:
        # CIRCLE didn't work on this service, so query a box and cut to a circle after
        r_deg = radius_arcmin / 60
        dra = r_deg / np.cos(np.radians(center.dec.deg))
        query = (
            f"SELECT {', '.join('m.' + c for c in COLUMNS)} FROM csc21.master_source m "
            f"WHERE m.ra BETWEEN {center.ra.deg - dra} AND {center.ra.deg + dra} "
            f"AND m.dec BETWEEN {center.dec.deg - r_deg} AND {center.dec.deg + r_deg}"
        )
        service = pyvo.dal.TAPService(TAP_URL)
        df = service.search(query).to_table().to_pandas()
        DATA_DIR.mkdir(exist_ok=True)
        df.to_csv(cache, index=False)
    src = SkyCoord(df["ra"].values * u.deg, df["dec"].values * u.deg)
    df["r_arcmin"] = src.separation(center).arcmin
    return df[df["r_arcmin"] <= radius_arcmin].reset_index(drop=True)
