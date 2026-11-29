"""Robustness of each DBSCAN cluster of intermediate-depth events (results/<region>/robustness/).

Region-generic version of cluster_robustness.py, which scores a single hand-drawn outline. Here every outline in
cluster_outlines.json (analysis.define_clusters) is scored on its own:
  * settings grid: for every DBSCAN radius / minimum size, the share of the cluster's intermediate events that DBSCAN
    puts in one cluster (>= 50 % counts as recovered);
  * Monte Carlo: depths and epicentres are perturbed within their errors (500 runs, seed 0), events are reclassified
    and DBSCAN is rerun; the same share is scored per cluster, under four ways of reading the quoted errors.
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path

from region import NAME, RESULTS
from robustness.cluster_robustness import N_MC, SCENARIOS, SEED, THRESHOLDS, dbscan
from seis_utils import BOX, CLUSTER_POLYS, DEEP_MAX, DEEP_MIN, PARAMS, load_catalog

OUT = os.path.join(RESULTS, "robustness")
EPS_GRID, MIN_GRID = PARAMS["eps_grid"], PARAMS["min_grid"]
EPS_KM, MIN_EVENTS = PARAMS["eps_km"], PARAMS["min_events"]
if not CLUSTER_POLYS:
    raise SystemExit("no cluster outlines: run `python -m analysis.define_clusters` first")
os.makedirs(OUT, exist_ok=True)


def bands_of(df):
    """One boolean mask per outline: the catalog's intermediate events inside it."""
    xy = df[["longitude", "latitude"]].values
    inter = (df.depth_class == "intermediate").values
    return [inter & Path(poly).contains_points(xy) for poly in CLUSTER_POLYS]


def share_in_one(labels, band):
    """Largest share of the band's events that sit in one DBSCAN cluster, and how many clusters they are spread over."""
    n = band.sum()
    lab = labels[band]
    lab = lab[lab >= 0]
    if n == 0:
        return np.nan, 0
    return (np.bincount(lab).max() / n if len(lab) else 0.0), len(np.unique(lab))


def grid(cat, df):
    deep = df[df.depth_class == "intermediate"].reset_index(drop=True)
    bands = bands_of(deep.assign(depth_class="intermediate"))
    rows = []
    for eps in EPS_GRID:
        for mn in MIN_GRID:
            lab = dbscan(deep.latitude.values, deep.longitude.values, eps, mn)
            for k, band in enumerate(bands, 1):
                share, frags = share_in_one(lab, band)
                rows.append(dict(catalog=cat, cluster=k, eps_km=eps, min_events=mn, n_cluster_events=int(band.sum()),
                                 n_clusters_found=len(set(lab[lab >= 0])), share_in_one_cluster=share,
                                 fragments=frags, recovered=bool(share >= 0.5)))
    return pd.DataFrame(rows)


def monte_carlo(cat, df, horiz_default, sigma_scale=1.0, h_fill_scale=1.0):
    rng = np.random.default_rng(SEED)
    n = len(df)
    z, ez = df.depth.values, df.depthError.values
    has_z = np.isfinite(ez)
    has_h = df.horizontalError.notna().values
    eh = np.where(has_h, df.horizontalError.values, horiz_default * h_fill_scale) * sigma_scale
    lat0, lon0 = df.latitude.values, df.longitude.values
    bands = bands_of(df)
    rows = []
    for run in range(N_MC):
        zz = np.where(has_z, z + rng.normal(0, 1, n) * np.nan_to_num(ez) * sigma_scale, z)
        real = has_z & (zz >= DEEP_MIN) & (zz <= DEEP_MAX)
        la = lat0 + rng.normal(0, 1, n) * eh / 110.57
        lo = lon0 + rng.normal(0, 1, n) * eh / (111.32 * np.cos(np.radians(lat0)))
        lab = np.full(n, -1)
        lab[real] = dbscan(la[real], lo[real], EPS_KM, MIN_EVENTS)
        for k, band in enumerate(bands, 1):
            share, frags = share_in_one(lab, band)
            r = dict(catalog=cat, run=run, cluster=k, n_cluster_events=int(band.sum()), share_in_one_cluster=share,
                     fragments=frags, dropped_from_intermediate=int((band & ~real).sum()))
            r.update({f"recovered_{int(t * 100)}": bool(share >= t) for t in THRESHOLDS})
            rows.append(r)
    return pd.DataFrame(rows)


def summarise(runs):
    keys = [k for k in ("scenario", "catalog", "cluster") if k in runs]
    agg = dict(runs=("run", "size"), n_cluster_events=("n_cluster_events", "first"),
               share_median=("share_in_one_cluster", "median"), fragments_median=("fragments", "median"),
               dropped_median=("dropped_from_intermediate", "median"))
    agg.update({f"recovered_{int(t * 100)}_share": (f"recovered_{int(t * 100)}", "mean") for t in THRESHOLDS})
    return runs.groupby(keys).agg(**agg).reset_index()


def main():
    usgs, _ = load_catalog("usgs", include_fixed=False, verbose=False)
    comb, _ = load_catalog("combined", include_fixed=False, verbose=False)
    horiz_default = float(usgs.horizontalError.median())
    print(f"{NAME}: {len(CLUSTER_POLYS)} clusters; horizontal error assumed where missing: {horiz_default:.1f} km")

    g = pd.concat([grid("usgs", usgs), grid("combined", comb)], ignore_index=True)
    g.to_csv(os.path.join(OUT, "dbscan_grid_per_cluster.csv"), index=False)
    clusters = sorted(g.cluster.unique())[:6]
    fig, axs = plt.subplots(len(clusters), 2, figsize=(10, 3.3 * len(clusters)), squeeze=False)
    for r, k in enumerate(clusters):
        for c, cat in enumerate(("usgs", "combined")):
            sub = g[(g.catalog == cat) & (g.cluster == k)]
            d = sub.pivot(index="min_events", columns="eps_km", values="share_in_one_cluster")
            ax = axs[r, c]
            im = ax.imshow(d.values, cmap="Blues", vmin=0, vmax=1, origin="lower", aspect="auto")
            for i in range(d.shape[0]):
                for j in range(d.shape[1]):
                    ax.text(j, i, f"{d.values[i, j]:.0%}", ha="center", va="center", fontsize=8,
                            color="white" if d.values[i, j] > 0.6 else "black")
            ax.set_xticks(range(d.shape[1]), d.columns); ax.set_yticks(range(d.shape[0]), d.index)
            ax.set_title(f"cluster {k}, {'USGS' if cat == 'usgs' else 'USGS + ISC'} "
                         f"({int(sub.n_cluster_events.iloc[0])} events)", fontsize=9)
            if r == len(clusters) - 1:
                ax.set_xlabel("DBSCAN radius (km)")
            if c == 0:
                ax.set_ylabel("min. events")
    fig.colorbar(im, ax=axs, shrink=0.6, label="share of the cluster's events in one DBSCAN cluster")
    fig.savefig(os.path.join(OUT, "dbscan_grid_per_cluster.png"), dpi=170, bbox_inches="tight"); plt.close(fig)

    nodup, _ = load_catalog("combined", include_fixed=False, drop_duplicates=True, verbose=False)
    runs, scen = [], []
    for cat, df in (("usgs", usgs), ("combined", comb), ("combined_nodup", nodup)):
        runs.append(monte_carlo(cat, df, horiz_default))
        for name, s, h in SCENARIOS:
            scen.append(monte_carlo(cat, df, horiz_default, s, h).assign(scenario=name))
    summ = summarise(pd.concat(runs, ignore_index=True))
    summ.to_csv(os.path.join(OUT, "mc_per_cluster_summary.csv"), index=False)
    ssum = summarise(pd.concat(scen, ignore_index=True))
    ssum.to_csv(os.path.join(OUT, "mc_per_cluster_scenarios.csv"), index=False)
    pd.set_option("display.width", 220)
    print(summ.round(2).to_string(index=False))
    print(ssum.round(2).to_string(index=False))
    print("Outputs in", OUT)


if __name__ == "__main__":
    main()
