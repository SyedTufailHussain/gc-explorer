# 4-panel summary plot

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

from .wdtracks import load_track, apparent_track

LABEL_STYLE = {
    "blue of MS": dict(color="#1f5fbf", marker="o"),
    "red of MS": dict(color="#c0392b", marker="s"),
    "on MS": dict(color="#7f7f7f", marker="D"),
    "bright (SGB/RGB/BSS)": dict(color="#e08e0b", marker="^"),
    "no colour": dict(color="k", marker="x"),
}


def optical_cmd(ax, stars, cluster, counterparts, ridge=None, faint=None):
    col = stars["F606W"] - stars["F814W"]
    ax.scatter(col, stars["F606W"], s=1, c="0.6", lw=0, rasterized=True)
    ax.scatter([], [], s=8, c="0.6", label="HUGS stars (good photometry)")
    allmags = stars["F606W"]
    if faint is not None and len(faint):
        ax.scatter(faint["F606W"] - faint["F814W"], faint["F606W"], s=1, c="#c9a0dc", lw=0,
                   rasterized=True)
        ax.scatter([], [], s=8, c="#c9a0dc", label="fainter, looser quality cut")
        allmags = np.concatenate([allmags, faint["F606W"]])
    if ridge is not None:
        ax.plot(ridge[1], ridge[0], color="0.25", lw=0.8, label="main-sequence ridge")
    for mass, ls in [(0.6, "-"), (0.5, "--"), (0.2, ":")]:
        tr = load_track(mass)
        m, c = apparent_track(tr, cluster.true_dist_mod, cluster.ebv)
        lab = f"{mass:.1f} M$_\\odot$ WD track" + (" (low-mass guide)" if mass < 0.4 else "")
        ax.plot(c, m, ls=ls, color="#2c7fb8", lw=1.2, label=lab)
    _plot_counterparts(ax, counterparts, "F606W", "F814W")
    ax.set_xlim(-0.8, 2.6)
    ax.set_ylim(np.nanmax(allmags) + 0.3, np.nanmin(allmags) - 0.5)
    ax.set_xlabel("F606W $-$ F814W")
    ax.set_ylabel("F606W")
    ax.set_title("Optical CMD (HUGS). WD tracks: V, I used for F606W, F814W (approx.)")
    ax.legend(fontsize=7, loc="upper right")


def uv_cmd(ax, stars, counterparts):
    ok = stars["F275W"].notna()
    s = stars[ok]
    ax.scatter(s["F275W"] - s["F606W"], s["F275W"], s=1, c="0.6", lw=0, rasterized=True)
    _plot_counterparts(ax, counterparts, "F275W", "F606W", mag="F275W")
    ax.set_xlim(-1.5, 5.5)
    if len(s):
        ax.set_ylim(np.nanmax(s["F275W"]) + 0.3, np.nanmin(s["F275W"]) - 0.5)
    ax.set_xlabel("F275W $-$ F606W")
    ax.set_ylabel("F275W")
    ax.set_title("UV CMD: hot objects (WDs, CVs) stand out to the left")


def _plot_counterparts(ax, cp, f1, f2, mag=None):
    mag = mag or f1
    if cp is None or len(cp) == 0:
        return
    for label, style in LABEL_STYLE.items():
        sel = cp["cmd_label"] == label
        if sel.any():
            ax.scatter(cp.loc[sel, f1] - cp.loc[sel, f2], cp.loc[sel, mag], s=36,
                       facecolor="none", edgecolor=style["color"], marker=style["marker"],
                       lw=1.3, label=f"X-ray match: {label}")


def xray_colours(ax, xr):
    ok = xr["hard_ms"].notna() & xr["hard_hm"].notna() & (xr["flux_aper_b"] > 0)
    x = xr[ok]
    xerr = np.vstack([x["hard_ms"] - x["hard_ms_lolim"], x["hard_ms_hilim"] - x["hard_ms"]])
    yerr = np.vstack([x["hard_hm"] - x["hard_hm_lolim"], x["hard_hm_hilim"] - x["hard_hm"]])
    ax.errorbar(x["hard_ms"], x["hard_hm"], xerr=np.abs(xerr), yerr=np.abs(yerr), fmt="none",
                ecolor="0.8", lw=0.6, zorder=1)
    sc = ax.scatter(x["hard_ms"], x["hard_hm"], c=np.log10(x["flux_aper_b"]), s=18,
                    cmap="viridis", zorder=2)
    plt.colorbar(sc, ax=ax, label="log flux 0.5-7 keV (erg/s/cm$^2$)")
    soft = x[x["very_soft"]]
    ax.scatter(soft["hard_ms"], soft["hard_hm"], s=120, facecolor="none", edgecolor="r", lw=1.5,
               zorder=3, label="very soft (qLMXB-like?)")
    # only label the 3 brightest, otherwise it's unreadable
    for k, (_, r) in enumerate(soft.sort_values("flux_aper_b", ascending=False).head(3).iterrows()):
        ax.annotate(r["name"].replace("2CXO ", ""), (r["hard_ms"], r["hard_hm"]),
                    xytext=(8, 10 - 14 * k), textcoords="offset points", fontsize=7, color="r")
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.set_xlabel("HR$_{ms}$ = (M$-$S)/(M+S)")
    ax.set_ylabel("HR$_{hm}$ = (H$-$M)/(H+M)")
    ax.set_title("X-ray colours (Chandra Source Catalog 2.1)")
    ax.legend(fontsize=7, loc="upper left")


def sky_map(ax, stars, xr, cluster, covered):
    c0 = cluster.coord
    def offsets(ra, dec):
        dx = (ra - c0.ra.deg) * np.cos(np.radians(c0.dec.deg)) * 3600
        dy = (dec - c0.dec.deg) * 3600
        return dx, dy
    sx, sy = offsets(stars["ra"].values, stars["dec"].values)
    ax.scatter(sx, sy, s=0.3, c="0.75", lw=0, rasterized=True)
    xx, xy = offsets(xr["ra"].values, xr["dec"].values)
    ax.scatter(xx[covered], xy[covered], s=25, facecolor="none", edgecolor="#d62728", lw=1,
               label="X-ray source in HUGS field")
    ax.scatter(xx[~covered], xy[~covered], s=25, facecolor="none", edgecolor="0.4", lw=1,
               label="X-ray source outside HUGS field")
    for r, ls, lab in [(cluster.r_core_arcmin, "-", "core radius"),
                       (cluster.r_half_arcmin, "--", "half-light radius")]:
        ax.add_patch(Circle((0, 0), r * 60, fill=False, ls=ls, color="k", lw=0.8, label=lab))
    lim = cluster.r_half_arcmin * 60 * 1.05
    ax.set_xlim(lim, -lim)  # east to the left
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("$\\Delta$RA (arcsec, east left)")
    ax.set_ylabel("$\\Delta$Dec (arcsec)")
    ax.set_title("Sky positions")
    ax.legend(fontsize=7, loc="lower left")


def summary_figure(stars, xr, cluster, counterparts, covered, ridge, outpath, note="", faint=None):
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    optical_cmd(axes[0, 0], stars, cluster, counterparts, ridge, faint)
    uv_cmd(axes[0, 1], stars, counterparts)
    xray_colours(axes[1, 0], xr)
    sky_map(axes[1, 1], stars, xr, cluster, covered)
    fig.suptitle(f"{cluster.name}: Hubble (HUGS) and Chandra (CSC 2.1)" + (f"\n{note}" if note else ""),
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(outpath, dpi=140)
    plt.close(fig)
