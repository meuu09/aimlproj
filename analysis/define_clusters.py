"""Define the region's intermediate-depth clusters with DBSCAN and write their outlines (results/<region>/clusters/).

DBSCAN (haversine, radius eps_km, at least min_events events) is run on the intermediate-depth events with solved
depths of the USGS + ISC catalog, all years. Each cluster with at least --min-size events gets an outline: the convex
hull of its events, widened by half the radius. cluster_outlines.json is read by every script that analyses "the
clusters" (seis_utils.in_cluster); nothing is drawn by hand. The settings come from params.json (tune_parameters).
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import MultiPoint
from sklearn.cluster import DBSCAN

from region import CLUSTER_METHOD, NAME, RESULTS
from seis_utils import BOX, EARTH_R, PARAMS, hdbscan_labels, load_catalog

OUT = os.path.join(RESULTS, "clusters")
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--min-size", type=int, default=10, help="smallest cluster that gets an outline and is analysed")
ARGS = p.parse_args()
EPS_KM, MIN_EVENTS = PARAMS["eps_km"], PARAMS["min_events"]
os.makedirs(OUT, exist_ok=True)

df, _ = load_catalog("combined", include_fixed=False)
inter = df[df.depth_class == "intermediate"].reset_index(drop=True)
X = np.radians(inter[["latitude", "longitude"]].values)
dbscan_lab = DBSCAN(eps=EPS_KM / EARTH_R, min_samples=MIN_EVENTS, metric="haversine").fit_predict(X)
HDB = CLUSTER_METHOD == "hdbscan"
if HDB:
    FRAC, MIN_SAMPLES = PARAMS["hdbscan_fraction"], PARAMS["hdbscan_min_samples"]
    inter["raw_label"] = hdbscan_labels(inter.latitude, inter.longitude, FRAC, MIN_SAMPLES)
    s = pd.Series(dbscan_lab[dbscan_lab >= 0]).value_counts()       # kept for the report: why DBSCAN was not used
    pd.DataFrame([dict(eps_km=EPS_KM, min_events=MIN_EVENTS, n_events=len(inter), n_clusters=len(s),
                       largest_share=s.iloc[0] / len(inter))]).to_csv(os.path.join(OUT, "dbscan_comparison.csv"), index=False)
    METHOD = (f"HDBSCAN on epicentres; minimum cluster size {FRAC:.2%} of the events, min_samples {MIN_SAMPLES}")
else:
    inter["raw_label"] = dbscan_lab
    METHOD = f"DBSCAN radius {EPS_KM:g} km, ≥{MIN_EVENTS} events per core"

sizes = inter[inter.raw_label >= 0].raw_label.value_counts()
keep = [k for k in sizes.index if sizes[k] >= ARGS.min_size]            # largest first
rank = {k: i + 1 for i, k in enumerate(keep)}
inter["cluster"] = inter.raw_label.map(rank).fillna(0).astype(int)      # 0 = noise or too small

polys, rows = [], []
for k in keep:
    m = inter[inter.raw_label == k]
    hull = MultiPoint(m[["longitude", "latitude"]].values).convex_hull
    if not HDB:                                      # HDBSCAN groups abut each other: a margin would make them overlap
        hull = hull.buffer(EPS_KM / 2 / 111.0)
    elif hull.geom_type == "Polygon":
        hull = hull.buffer(0.001)                    # keeps the corner events strictly inside
    polys.append([[round(x, 4), round(y, 4)] for x, y in hull.exterior.coords])
    rows.append(dict(cluster=rank[k], n_intermediate=len(m), lon=m.longitude.mean(), lat=m.latitude.mean(),
                     depth_median_km=m.depth.median(), depth_p10_km=m.depth.quantile(.1), depth_p90_km=m.depth.quantile(.9),
                     first=m.time.min().date(), last=m.time.max().date(), max_mag=m.mag.max(),
                     lon_min=m.longitude.min(), lon_max=m.longitude.max(), lat_min=m.latitude.min(), lat_max=m.latitude.max()))
tab = pd.DataFrame(rows)


def edges_touched(r, margin=0.5):
    """Box edges within `margin` degrees of the cluster's events (the cluster may continue beyond the box)."""
    e = [n for n, v, lim in (("south", r.lat_min, BOX["lat"][0]), ("west", r.lon_min, BOX["lon"][0])) if v - lim < margin]
    e += [n for n, v, lim in (("north", r.lat_max, BOX["lat"][1]), ("east", r.lon_max, BOX["lon"][1])) if lim - v < margin]
    return "+".join(e)


tab["cut_by_box_edge"] = [edges_touched(r) for r in tab.itertuples()]
tab.to_csv(os.path.join(OUT, "clusters.csv"), index=False)
inter.drop(columns=["raw_label"]).to_csv(os.path.join(OUT, "intermediate_events_with_cluster.csv"), index=False)
with open(os.path.join(OUT, "cluster_outlines.json"), "w", encoding="utf-8") as f:
    json.dump(dict(region=NAME, method=METHOD, eps_km=EPS_KM, min_events=MIN_EVENTS, min_size=ARGS.min_size,
                   source="USGS + ISC, solved depths, intermediate class, all years",
                   n_intermediate=len(inter), n_in_clusters=int((inter.cluster > 0).sum()),
                   n_clusters_any_size=int((sizes >= 1).sum()), polygons=polys), f)

fig, ax = plt.subplots(figsize=(11, 6.5))
ax.scatter(inter.longitude[inter.cluster == 0], inter.latitude[inter.cluster == 0], s=8, c="#bbb", label="not in a cluster")
COLORS = [c for i, c in enumerate(plt.get_cmap("tab10").colors) if i != 7] + ["black"]    # no grey: that is noise
cmap = lambda i: COLORS[i % len(COLORS)]
for k, poly in zip(rank.values(), polys):
    m = inter[inter.cluster == k]
    ax.scatter(m.longitude, m.latitude, s=14, color=cmap(k - 1), label=f"cluster {k} (N={len(m)}, median depth {m.depth.median():.0f} km)")
    a = np.array(poly)
    ax.plot(a[:, 0], a[:, 1], color=cmap(k - 1), lw=1)
ax.set_xlim(BOX["lon"]); ax.set_ylim(BOX["lat"]); ax.set_aspect(1 / np.cos(np.radians(np.mean(BOX["lat"]))))
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
ax.set_title(f"{NAME}: clusters of intermediate-depth events (solved depths, USGS + ISC, all years)\n"
             f"{METHOD}; outlined if ≥{ARGS.min_size} events", fontsize=10)
ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.02, 1))
fig.savefig(os.path.join(OUT, "clusters_map.png"), dpi=160, bbox_inches="tight")
print(f"{len(inter)} intermediate events -> {len(keep)} clusters with >= {ARGS.min_size} events "
      f"({int((inter.cluster > 0).sum())} events); {METHOD}")
print(tab.round(2).to_string(index=False))
