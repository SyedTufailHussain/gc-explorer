"""X-ray to HUGS matching.

Chance matches are estimated by shifting all X-ray positions (8" in 8 directions)
and matching again - anything matched after the shift is a coincidence.
"""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

# systematic error (arcsec) added in quadrature to the CSC 95% radius
SYSTEMATIC_ARCSEC = 0.3


def match_radius_arcsec(xray_df, systematic=SYSTEMATIC_ARCSEC):
    r95 = xray_df["err_ellipse_r0"].fillna(1.0).values
    return np.hypot(r95, systematic)


def in_footprint(xray_df, stars_df, radius_arcsec=10.0, min_stars=5):
    # HUGS field isn't a rectangle, so "in field" = at least min_stars stars nearby
    xr = SkyCoord(xray_df["ra"].values * u.deg, xray_df["dec"].values * u.deg)
    st = SkyCoord(stars_df["ra"].values * u.deg, stars_df["dec"].values * u.deg)
    idx_x, _, _, _ = st.search_around_sky(xr, radius_arcsec * u.arcsec)
    counts = np.bincount(idx_x, minlength=len(xray_df))
    return counts >= min_stars


def match(xray_df, stars_df, offset_arcsec=(0.0, 0.0)):
    # all (xray, star) pairs inside the match radius
    # offset_arcsec shifts the X-ray positions (for the chance test)
    dra, ddec = offset_arcsec
    dec0 = np.radians(xray_df["dec"].values)
    xr = SkyCoord(
        (xray_df["ra"].values + dra / 3600 / np.cos(dec0)) * u.deg,
        (xray_df["dec"].values + ddec / 3600) * u.deg,
    )
    st = SkyCoord(stars_df["ra"].values * u.deg, stars_df["dec"].values * u.deg)
    radii = match_radius_arcsec(xray_df)
    idx_x, idx_s, sep, _ = st.search_around_sky(xr, radii.max() * u.arcsec)
    sep = sep.arcsec
    keep = sep <= radii[idx_x]
    return pd.DataFrame({
        "xray_idx": xray_df.index.values[idx_x[keep]],
        "star_idx": stars_df.index.values[idx_s[keep]],
        "sep_arcsec": sep[keep],
    })


def chance_matches(xray_df, stars_df, shift_arcsec=8.0, n_dirs=8):
    counts = []
    for k in range(n_dirs):
        ang = 2 * np.pi * k / n_dirs
        m = match(xray_df, stars_df, (shift_arcsec * np.cos(ang), shift_arcsec * np.sin(ang)))
        counts.append(m["xray_idx"].nunique())
    return float(np.mean(counts)), float(np.std(counts))
