"""MS ridge line and colour offsets in the CMD.

Blue of the MS: WDs, CVs, He WDs. Red: binaries, sub-subgiants.
Only a rough first sort, not a classification.
"""

import numpy as np


def ridge_line(mag, col, bin_width=0.25, min_per_bin=20):
    # median colour + 1.4826*MAD per bin. Only keep it below the turnoff,
    # above that the bins mix SGB/RGB/HB and the median jumps around
    edges = np.arange(np.nanmin(mag), np.nanmax(mag) + bin_width, bin_width)
    centres, med, sig, num = [], [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (mag >= lo) & (mag < hi) & np.isfinite(col)
        if sel.sum() < min_per_bin:
            continue
        c = col[sel]
        m = np.median(c)
        centres.append(0.5 * (lo + hi))
        med.append(m)
        sig.append(1.4826 * np.median(np.abs(c - m)))
        num.append(sel.sum())
    centres, med, sig, num = map(np.array, (centres, med, sig, num))
    to = turnoff_mag(centres, med, num)
    keep = centres >= to - 0.5
    return centres[keep], med[keep], sig[keep]


def turnoff_mag(centres, med, num=None):
    # bluest point of the ridge, using only well populated bins
    # (otherwise a sparse HB bin got picked as the turnoff)
    if num is not None:
        dense = num >= 0.25 * num.max()
        return centres[dense][np.argmin(med[dense])]
    return centres[np.argmin(med)]


def classify(mag, col, centres, med, sig, n_sigma=4.0):
    to = turnoff_mag(centres, med)
    ridge = np.interp(mag, centres, med)
    scatter = np.interp(mag, centres, sig)
    offset = (col - ridge) / np.maximum(scatter, 0.02)
    labels = np.where(offset < -n_sigma, "blue of MS",
             np.where(offset > n_sigma, "red of MS", "on MS"))
    labels = np.where(mag < to + 0.5, "bright (SGB/RGB/BSS)", labels)
    labels = np.where(np.isfinite(col) & np.isfinite(mag), labels, "no colour")
    return labels, offset
