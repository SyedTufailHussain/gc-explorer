"""Explore one globular cluster in Hubble (HUGS) and Chandra (CSC 2.1) data.

Usage (from the gc-explorer folder):
    python scripts/explore_cluster.py "NGC 6397"
    python scripts/explore_cluster.py "NGC 362" --radius 1.0

Writes to outputs/<cluster>/:
    summary.png          optical CMD, UV CMD, X-ray colours, sky map
    xray_sources.csv     every X-ray source with hardness ratios and its best HUGS match
    counterparts.csv     every (X-ray source, star) pair inside the match radius
    report.txt           summary numbers + chance-match estimate
"""

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gcexplorer.clusters import get_cluster
from gcexplorer.hugs import load_hugs, good_photometry
from gcexplorer.chandra import query_csc
from gcexplorer import crossmatch as cm
from gcexplorer.cmd import ridge_line, classify
from gcexplorer.plots import summary_figure

# very soft = where qLMXBs sit. Use the upper limits of the HRs + significance cut,
# otherwise lots of faint sources with HR=-1 got flagged. (Foreground stars can be soft too.)
SOFT_LIMIT = -0.25
MIN_SIGNIFICANCE = 5.0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cluster", help="Harris catalogue ID, e.g. 'NGC 6397'")
    p.add_argument("--radius", type=float, default=None,
                   help="X-ray search radius in arcmin (default: half-light radius)")
    p.add_argument("--method", type=int, default=1, help="HUGS photometry method (1, 2 or 3)")
    args = p.parse_args()

    cl = get_cluster(args.cluster)
    radius = args.radius or cl.r_half_arcmin
    out = ROOT / "outputs" / cl.hugs_id
    out.mkdir(parents=True, exist_ok=True)

    # HST
    hugs = load_hugs(cl.hugs_id, method=args.method)
    good = good_photometry(hugs)
    stars = hugs[good].copy()
    # looser cut for fainter stars, only for plotting
    faint = hugs[good_photometry(hugs, max_rms=0.2, min_qfit=0.8) & ~good]
    mag, col = stars["F606W"].values, (stars["F606W"] - stars["F814W"]).values
    centres, med, sig = ridge_line(mag, col)
    stars["cmd_label"], stars["cmd_offset_sigma"] = classify(mag, col, centres, med, sig)

    # Chandra
    xr = query_csc(cl.coord, radius)
    xr["very_soft"] = ((xr["hard_ms_hilim"] < SOFT_LIMIT) & (xr["hard_hm_hilim"] < SOFT_LIMIT)
                       & (xr["significance"] >= MIN_SIGNIFICANCE))
    covered = cm.in_footprint(xr, stars)
    xr["in_hugs_field"] = covered

    # match (only in-field sources) + chance matches
    xin = xr[covered]
    pairs = cm.match(xin, stars)
    n_matched = pairs["xray_idx"].nunique()
    chance_mean, chance_std = cm.chance_matches(xin, stars)

    pairs = pairs.merge(stars[["F275W", "F336W", "F438W", "F606W", "F814W", "memb_prob",
                               "cmd_label", "cmd_offset_sigma", "id"]],
                        left_on="star_idx", right_index=True)
    pairs = pairs.merge(xr[["name"]], left_on="xray_idx", right_index=True)
    pairs = pairs.sort_values(["xray_idx", "sep_arcsec"])
    nearest = pairs.groupby("xray_idx").first()
    n_cand = pairs.groupby("xray_idx").size()
    xr["n_candidates"] = n_cand.reindex(xr.index).fillna(0).astype(int)
    for c in ["id", "sep_arcsec", "F606W", "F814W", "cmd_label"]:
        xr[f"nearest_{c}"] = nearest[c].reindex(xr.index)

    # outputs
    note = (f"{len(stars)} well-measured stars; {len(xr)} X-ray sources within {radius:.2f}'; "
            f"{n_matched} of {covered.sum()} in-field sources have a star inside the error circle "
            f"(~{chance_mean:.0f} expected by chance)")
    summary_figure(stars, xr, cl, pairs, covered, (centres, med, sig), out / "summary.png", note,
                   faint=faint)
    cols = ["name", "ra", "dec", "r_arcmin", "significance", "flux_aper_b", "hard_ms", "hard_hm",
            "very_soft", "var_flag", "in_hugs_field", "n_candidates", "nearest_id",
            "nearest_sep_arcsec", "nearest_F606W", "nearest_F814W", "nearest_cmd_label"]
    xr.sort_values("flux_aper_b", ascending=False)[cols].to_csv(out / "xray_sources.csv", index=False)
    pairs.to_csv(out / "counterparts.csv", index=False)

    lines = [
        f"Cluster: {cl.name}  centre {cl.coord.to_string('hmsdms')}",
        f"Harris (2010): E(B-V)={cl.ebv}, (m-M)_V={cl.dist_mod_v}, distance ~{cl.distance_kpc:.1f} kpc, "
        f"r_c={cl.r_core_arcmin}', r_h={cl.r_half_arcmin}'",
        f"HUGS (method {args.method}): {len(hugs)} stars in catalogue, {len(stars)} with good F606W/F814W photometry",
        f"Chandra CSC 2.1: {len(xr)} sources within {radius:.2f}'; {covered.sum()} inside the HUGS field",
        f"Match radius: CSC 95% error radius (+) {cm.SYSTEMATIC_ARCSEC}\" systematic, in quadrature "
        f"(median {np.median(cm.match_radius_arcsec(xin)):.2f}\")",
        f"Sources with >=1 star in the error circle: {n_matched}",
        f"Expected by chance (8 shifted copies, 8\"): {chance_mean:.1f} +/- {chance_std:.1f}",
        f"=> roughly {max(n_matched - chance_mean, 0):.0f} of the matches are likely to be real "
        f"(which ones needs more information: UV/H-alpha colours, variability)",
        "",
        f"Very soft sources (upper limits of HR_ms and HR_hm < {SOFT_LIMIT}, significance >= "
        f"{MIN_SIGNIFICANCE:.0f}), brightest first:",
    ]
    soft = xr[xr["very_soft"]].sort_values("flux_aper_b", ascending=False)
    for _, r in soft.iterrows():
        lines.append(f"  {r['name']}  flux={r['flux_aper_b']:.2e}  HR_ms={r['hard_ms']:.2f}  "
                     f"HR_hm={r['hard_hm']:.2f}  r={r['r_arcmin']:.2f}'")
    lines += ["", "Matched sources by CMD position of the nearest star:"]
    lab_counts = xr.loc[xr["n_candidates"] > 0, "nearest_cmd_label"].value_counts()
    for k, v in lab_counts.items():
        lines.append(f"  {k}: {v}")
    report = "\n".join(lines)
    (out / "report.txt").write_text(report, encoding="utf-8")
    print(report)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
