"""Validation only: where do the paper's hand-drawn cluster polygons fall among the DBSCAN clusters? (himalaya)

Polygons are those of Him_ides python/Figures_5-9.py (commit 33acd38); paper Cluster 1 is the first two together,
Cluster 2 is the Udayapur one. Nothing here feeds back into the clustering.
"""
import os

import numpy as np
import pandas as pd
from matplotlib.path import Path

from region import RESULTS
from seis_utils import load_catalog

PAPER = {"paper cluster 1": [([28, 28, 28.4, 29.5], [86.0, 87.4, 88.2, 86.0]),
                             ([27.5, 27.5, 28.4, 28.0], [87.4, 88.6, 88.2, 87.4])],
         "paper cluster 2": [([26.5, 26.5, 27.25, 27.25], [85.9, 87.0, 87.0, 85.9])]}
OUT = os.path.join(RESULTS, "clusters")

ev = pd.read_csv(os.path.join(OUT, "intermediate_events_with_cluster.csv"))
full, _ = load_catalog("combined", include_fixed=True, verbose=False)
rows = []
for name, polys in PAPER.items():
    def inside(d):
        xy = d[["longitude", "latitude"]].values
        return np.logical_or.reduce([Path(np.c_[lon, lat]).contains_points(xy) for lat, lon in polys])
    sub, everything = ev[inside(ev)], full[inside(full)]
    counts = sub.cluster.fillna(0).astype(int).value_counts().to_dict()
    r = dict(polygon=name, events_all_depth_classes=len(everything), solved_intermediate=len(sub),
             not_in_a_dbscan_cluster=sum(v for k, v in counts.items() if k <= 0),
             by_dbscan_cluster="; ".join(f"cluster {k}: {v}" for k, v in sorted(counts.items()) if k > 0))
    for k, v in counts.items():
        if k > 0:
            r["share_of_polygon_in_main_cluster"] = max(x for c, x in counts.items() if c > 0) / len(sub)
    rows.append(r)
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "paper_polygon_check.csv"), index=False)
print(tab.T.to_string())
