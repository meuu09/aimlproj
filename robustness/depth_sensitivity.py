"""How counts, clusters and temporal statistics change with the intermediate-depth bounds (results/robustness/)."""
import os

import numpy as np
import pandas as pd
from matplotlib.path import Path
from sklearn.cluster import DBSCAN

from seis_utils import PARAMS, DEEP_MAX, DEEP_MIN, CATALOG_END, CLUSTER_POLY, CLUSTER_LABEL, CLUSTER_POLYS, in_cluster, EARTH_R, HERE, cv_poisson_test, depth_class, load_catalog

from region import RESULTS  # noqa: E402
OUT = os.path.join(RESULTS, "robustness")
LOWER, UPPER = [int(DEEP_MIN + k) for k in (0, 10, 20, 30)], [int(DEEP_MAX - 50), int(DEEP_MAX)]   # relative to the region bounds
os.makedirs(OUT, exist_ok=True)


def main():
    """Reclassify with every (lower, upper) pair and summarise."""
    rows = []
    for name, src, nodup in (("usgs", "usgs", False), ("combined", "combined", False),
                             ("combined_nodup", "combined", True)):
        for inc in (False, True):
            df, _ = load_catalog(src, inc, None, nodup, verbose=False)
            inside = in_cluster(df[["longitude", "latitude"]].values)
            for lo in LOWER:
                for up in UPPER:
                    cls = depth_class(df.depth, df.depthError, lo, up)
                    inter = cls == "intermediate"
                    d = df[inter]
                    lab = (DBSCAN(eps=PARAMS["eps_km"] / EARTH_R, min_samples=PARAMS["min_events"], metric="haversine")
                           .fit_predict(np.radians(d[["latitude", "longitude"]].values)) if len(d) >= PARAMS["min_events"]
                           else np.full(len(d), -1))
                    recent = d[d.time.dt.year >= PARAMS["start_year"]]
                    c, c_lo, c_hi, p = cv_poisson_test(recent.time, f'{PARAMS["start_year"]}-01-01', CATALOG_END)
                    rows.append(dict(catalog=name, case="including_fixed" if inc else "excluding_fixed",
                                     lower_km=lo, upper_km=up, n_intermediate=int(inter.sum()),
                                     n_uncertain=int((cls == "uncertain").sum()),
                                     n_intermediate_ge_Mc_from_start=int(((d.mag >= PARAMS["mc_cut"]) & (d.time.dt.year >= PARAMS["start_year"])).sum()),
                                     n_in_cluster_outline=int((inter & inside).sum()),
                                     n_dbscan_clusters=len(set(lab[lab >= 0])),
                                     largest_cluster=int(np.bincount(lab[lab >= 0]).max()) if (lab >= 0).any() else 0,
                                     depth_median=d.depth.median(), cv_from_start=c, cv_poisson_p=p))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "depth_threshold_sensitivity.csv"), index=False)
    pd.set_option("display.width", 200)
    print(t[t.case == "excluding_fixed"].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
