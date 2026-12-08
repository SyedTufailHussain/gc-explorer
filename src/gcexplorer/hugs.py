"""HUGS catalogues (Piotto+2015, Nardiello+2018). Missing mags are -99.9999."""

import numpy as np
import pandas as pd

from .cache import cached_download

BASE_URL = "https://archive.stsci.edu/hlsps/hugs"
FILTERS = ["F275W", "F336W", "F438W", "F606W", "F814W"]


def _column_names():
    names = ["x", "y"]
    for f in FILTERS:
        names += [f, f"{f}_rms", f"{f}_qfit", f"{f}_sharp", f"{f}_nfound", f"{f}_ngood"]
    names += ["memb_prob", "ra", "dec", "id", "iteration"]
    return names


def hugs_filename(cluster_id, method=1):
    return f"hlsp_hugs_hst_wfc3-uvis-acs-wfc_{cluster_id}_multi_v1_catalog-meth{method}.txt"


def load_hugs(cluster_id, method=1):
    # method 1 = brighter stars, 2/3 better for faint stars in crowded fields
    fname = hugs_filename(cluster_id, method)
    path = cached_download(f"{BASE_URL}/{cluster_id}/{fname}", fname)
    df = pd.read_csv(path, comment="#", sep=r"\s+", header=None, names=_column_names())
    for f in FILTERS:
        bad = df[f] < -90
        df.loc[bad, [f, f"{f}_rms"]] = np.nan
    df.loc[df["memb_prob"] < 0, "memb_prob"] = np.nan
    return df


def good_photometry(df, f1="F606W", f2="F814W", max_rms=0.1, min_qfit=0.9):
    ok = df[f1].notna() & df[f2].notna()
    for f in (f1, f2):
        ok &= (df[f"{f}_rms"] < max_rms) & (df[f"{f}_qfit"] > min_qfit)
    return ok
