"""Per-cluster statistics for the clusters of intermediate-depth events (results/<region>/clusters/).

For each outline in cluster_outlines.json (analysis.define_clusters) and each catalog (USGS, USGS + ISC), solved
depths only: depth and time span of the intermediate events, rate, b-value above the region's Mc, inter-event-time CV
against a Poisson process, and the paper's candidate-sequence search (20 days, 20 km, 3-D) with the migration fit.
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path

from region import CLUSTER_METHOD, NAME, RESULTS
from seis_utils import CLUSTER_NAME
from seis_utils import (ANALYSIS_END, CLUSTER_POLYS, DEEP_MAX, DEEP_MIN, PARAMS, b_bootstrap, b_mle, b_reliability, candidate_sequences,
                        cv_poisson_test, hypo_dist_km, load_catalog, migration_fit, overlaps_incomplete, poisson_ci, resolve_overlaps,
                        split_windows)

OUT = os.path.join(RESULTS, "clusters")
START_YEAR, MC_CUT = PARAMS["start_year"], PARAMS["mc_cut"]
SEQ_DAYS, SEQ_KM, SEQ_MIN = 20, 20, 3
EXPLORATORY = " (exploratory)" if CLUSTER_METHOD == "hdbscan" else ""
CATALOGS = [("usgs", "USGS"), ("combined", "USGS + ISC")]
if not CLUSTER_POLYS:
    raise SystemExit("no cluster outlines: run `python -m analysis.define_clusters` first")
os.makedirs(OUT, exist_ok=True)


def sequences(d):
    """Paper-style sequences of the events d: count after dropping subset candidates, and the best migration fit."""
    if len(d) < SEQ_MIN:
        return 0, {}
    dd, cands = candidate_sequences(d, SEQ_DAYS, SEQ_KM, SEQ_MIN)
    cands = resolve_overlaps(cands)
    best = {}
    if cands:
        c = max(cands, key=lambda c: len(c["members"]))
        m = dd.iloc[c["members"]]
        t0 = m.time.iloc[0]
        t = (m.time - t0).dt.total_seconds().values / 86400.0
        r = hypo_dist_km(m.latitude.iloc[0], m.longitude.iloc[0], m.depth.iloc[0], m.latitude.values,
                         m.longitude.values, m.depth.values)
        best = migration_fit(t, r)
        best["largest_sequence_events"] = len(m)
    return len(cands), best


rows = []
panels = {}
for cat, cat_label in CATALOGS:
    df, _ = load_catalog(cat, include_fixed=False, verbose=False)
    for i, poly in enumerate(CLUSTER_POLYS, 1):
        inside = df[Path(poly).contains_points(df[["longitude", "latitude"]].values)]
        inter = inside[inside.depth_class == "intermediate"]
        modern = inter[(inter.time.dt.year >= START_YEAR) & (inter.time < ANALYSIS_END) & (inter.mag >= MC_CUT)]
        years = (ANALYSIS_END - pd.Timestamp(f"{START_YEAR}-01-01")).days / 365.25
        b, b_err, n_b = b_mle(modern.mag.values, MC_CUT)
        b_lo = b_hi = np.nan
        if n_b >= 20:
            _, b_lo, b_hi = b_bootstrap(modern.mag.values, MC_CUT)
        cv, cv_lo, cv_hi, cv_p = cv_poisson_test(modern.time, f"{START_YEAR}-01-01", ANALYSIS_END)
        rate_lo, rate_hi = poisson_ci(len(modern), years)
        n_seq_all, fit_all = sequences(inter)
        n_seq_mc, fit_mc = sequences(inter[inter.mag >= MC_CUT])
        rows.append(dict(catalog=cat_label, cluster=i, n_all_depth_classes=len(inside), n_intermediate=len(inter),
                         depth_median_km=inter.depth.median(), depth_p10_km=inter.depth.quantile(.1),
                         depth_p90_km=inter.depth.quantile(.9), first=inter.time.min(), last=inter.time.max(),
                         max_mag=inter.mag.max(), Mc=MC_CUT, from_year=START_YEAR, n_intermediate_ge_Mc=len(modern),
                         rate_per_yr=len(modern) / years, rate_ci95_low=rate_lo, rate_ci95_high=rate_hi,
                         b_mle=b, b_err=b_err, b_boot95_low=b_lo, b_boot95_high=b_hi, b_label=b_reliability(n_b),
                         cv=cv, cv_poisson_lo=cv_lo, cv_poisson_hi=cv_hi, cv_poisson_p=cv_p,
                         sequences_all_mags=n_seq_all, largest_seq_events_all=fit_all.get("largest_sequence_events", 0),
                         migration_trend_p_all=fit_all.get("trend_perm_p", np.nan),
                         sequences_ge_Mc=n_seq_mc, largest_seq_events_ge_Mc=fit_mc.get("largest_sequence_events", 0)))
        panels[(cat_label, i)] = inter

tab = pd.DataFrame(rows)
_edge = pd.read_csv(os.path.join(RESULTS, "clusters", "clusters.csv"), keep_default_na=False).set_index("cluster").cut_by_box_edge
tab["cut_by_box_edge"] = tab.cluster.map(_edge)     # non-empty: the cluster may continue beyond the study box
if CLUSTER_METHOD == "hdbscan":          # clusters are fragile: report them as exploratory, with their test score
    _mc = pd.read_csv(os.path.join(RESULTS, "robustness", "mc_per_cluster_summary.csv"))
    _score = _mc.assign(catalog=_mc.catalog.map({"usgs": "USGS", "combined": "USGS + ISC"})).dropna(subset=["catalog"])
    tab = tab.merge(_score[["catalog", "cluster", "jaccard_median"]].rename(
        columns={"jaccard_median": "location_test_median_jaccard"}), on=["catalog", "cluster"], how="left")
    tab["result_status"] = "exploratory"
tab.to_csv(os.path.join(OUT, "cluster_summary.csv"), index=False)

for cat_label in [c[1] for c in CATALOGS]:
    keys = [k for k in panels if k[0] == cat_label]
    fig, axs = plt.subplots(len(keys), 2, figsize=(12, 2.4 * len(keys)), squeeze=False)
    for r, k in enumerate(keys):
        d = panels[k]
        axs[r, 0].scatter(d.time, d.mag, s=12, c=d.depth, cmap="viridis", vmin=DEEP_MIN, vmax=DEEP_MAX)
        axs[r, 0].axhline(MC_CUT, color="k", ls=":", lw=0.8)
        axs[r, 0].set_ylabel(f"cluster {k[1]}\nmagnitude")
        axs[r, 1].errorbar(d.time, d.depth, yerr=d.depthError, fmt="o", ms=3, c="#555", lw=0.5)
        axs[r, 1].invert_yaxis(); axs[r, 1].set_ylabel("depth (km)")
    axs[0, 0].set_title(f"{NAME}, {cat_label}: intermediate-depth events per {CLUSTER_NAME} cluster{EXPLORATORY} (dotted = Mc {MC_CUT})", fontsize=10)
    axs[-1, 0].set_xlabel("time"); axs[-1, 1].set_xlabel("time")
    fig.savefig(os.path.join(OUT, f"cluster_time_series_{'usgs' if cat_label == 'USGS' else 'combined'}.png"),
                dpi=140, bbox_inches="tight")
print(tab.round(2).T.to_string())

if split_windows(START_YEAR):        # rate, b-value and Poisson test before and from the split date
    split_rows = []
    for cat, cat_label in CATALOGS:
        df, _ = load_catalog(cat, include_fixed=False, verbose=False)
        inter = df[df.depth_class == "intermediate"]
        xy = inter[["longitude", "latitude"]].values
        masks = [Path(p).contains_points(xy) for p in CLUSTER_POLYS]
        groups = [(f"cluster {i}", inter[m]) for i, m in enumerate(masks, 1)] + [("all intermediate", inter)]
        for group, g in groups:
            for label, start, end in split_windows(START_YEAR):
                d = g[(g.time >= start) & (g.time < end) & (g.mag >= MC_CUT)]
                years = (end - start).total_seconds() / 86400 / 365.25
                b, _, n_b = b_mle(d.mag.values, MC_CUT)
                b_lo = b_hi = np.nan
                if n_b >= 20:
                    _, b_lo, b_hi = b_bootstrap(d.mag.values, MC_CUT)
                else:
                    b = np.nan
                lo, hi = poisson_ci(len(d), years)
                cv, _, _, cv_p = cv_poisson_test(d.time, start, end)
                split_rows.append(dict(catalog=cat_label, group=group, window=label, years=years, n_ge_Mc=len(d),
                                       rate_per_yr=len(d) / years, rate_ci95_low=lo, rate_ci95_high=hi, b_mle=b,
                                       b_boot95_low=b_lo, b_boot95_high=b_hi, cv=cv, cv_poisson_p=cv_p,
                                       includes_incomplete_period=overlaps_incomplete(start, end)))
    pd.DataFrame(split_rows).to_csv(os.path.join(OUT, "cluster_before_after_split.csv"), index=False)
