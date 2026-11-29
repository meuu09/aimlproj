"""Derive the analysis settings from a region's own catalogs and write results/<region>/params.json.

Each value is stored with the rule that produced it and the evidence, so the report can quote both.
Rules:
  mc_cut      the authors' Mc (eqcorrscan maximum curvature + 0.4) of the USGS catalog over its last 15 years
              (all depths: completeness is about detection), rounded to 0.1.
  start_year  first 5-year block from which the authors' Mc of every later USGS block stays <= mc_cut + 0.1.
  min_events  4 (2 x the 2 dimensions of an epicentre map, the usual DBSCAN rule of thumb).
  eps_km      knee of the sorted distance to the (min_events - 1)th nearest neighbour of the intermediate-depth
              events (USGS + ISC, solved depths, all years), rounded to 5 km and kept within 10-60 km.
  grids       sensitivity grids centred on those values.
The knee is the point of the sorted curve farthest below the straight line from its first to its last point.
"""
import json
import os

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

from region import NAME, RESULTS
from seis_utils import (CATALOG_END, EARTH_R, PARAMS, _eqcorrscan_or_nan, load_catalog, max_curv, mc_gft)

OUT = RESULTS
BLOCK_YEARS, RECENT_YEARS, MIN_BLOCK_EVENTS = 5, 15, 30
MIN_EVENTS = 4


def authors_mc(mags):
    """The authors' Mc (max curvature on 0.5 bins, +0.4), rounded to 0.1; NaN if the magnitudes are too narrow."""
    return round(float(_eqcorrscan_or_nan(np.asarray(mags, dtype=float)) + 0.4), 1)


def knee(sorted_values):
    """Value at the knee of an increasing curve (farthest below the chord from first to last point)."""
    y = np.asarray(sorted_values, dtype=float)
    x = np.linspace(0, 1, len(y))
    yn = (y - y[0]) / (y[-1] - y[0])
    return float(y[np.argmax(x - yn)])


def main():
    os.makedirs(OUT, exist_ok=True)
    notes = []

    # ---- Mc and start year: USGS, all depths ----
    us, _ = load_catalog("usgs", include_fixed=True, verbose=False)
    recent = us[us.time >= CATALOG_END - pd.DateOffset(years=RECENT_YEARS)]
    mc_cut = authors_mc(recent.mag)
    evidence = dict(n_recent=len(recent), recent_from=str(recent.time.min().date()),
                    mc_authors_plus_0p4=mc_cut, mc_wiemer_wyss_mode=max_curv(recent.mag),
                    mc_goodness_of_fit_90=mc_gft(recent.mag.values))
    gft = evidence["mc_goodness_of_fit_90"]
    if np.isfinite(gft) and abs(gft - mc_cut) > 0.5:
        notes.append(f"authors' Mc ({mc_cut}) and goodness-of-fit Mc ({gft}) differ by more than 0.5")

    blocks = []
    for y0 in range(1970, int(CATALOG_END.year) + 1, BLOCK_YEARS):
        b = us[(us.time.dt.year >= y0) & (us.time.dt.year < y0 + BLOCK_YEARS)]
        mc = authors_mc(b.mag) if len(b) >= MIN_BLOCK_EVENTS else np.nan
        blocks.append(dict(block=f"{y0}-{min(y0 + BLOCK_YEARS - 1, CATALOG_END.year)}", start=y0, n=len(b),
                           mc_authors_plus_0p4=mc, mc_wiemer_wyss_mode=max_curv(b.mag) if len(b) else np.nan))
    tab = pd.DataFrame(blocks)
    tab.to_csv(os.path.join(OUT, "mc_blocks_usgs.csv"), index=False)
    ok = (tab.mc_authors_plus_0p4 <= mc_cut + 0.1).values
    start_year = None
    for i in range(len(tab)):
        if ok[i:].all():
            start_year = int(tab.start[i])
            break
    if start_year is None:
        start_year = int(tab.start.iloc[-2])
        notes.append("no block from which all later blocks are complete; fell back to the second-last block")
    evidence["blocks_file"] = "mc_blocks_usgs.csv"

    # ---- DBSCAN radius: knee of the k-distance curve of intermediate-depth events ----
    co, _ = load_catalog("combined", include_fixed=False, verbose=False)
    inter = co[co.depth_class == "intermediate"]
    eps_evidence = dict(n_intermediate=len(inter))
    eps_km = PARAMS["eps_km"]
    if len(inter) >= 3 * MIN_EVENTS:
        xy = np.radians(inter[["latitude", "longitude"]].values)
        d = NearestNeighbors(n_neighbors=MIN_EVENTS, metric="haversine").fit(xy).kneighbors(xy)[0][:, -1] * EARTH_R
        raw = knee(np.sort(d))
        eps_km = float(np.clip(5 * round(raw / 5), 10, 60))
        eps_evidence.update(knee_km=round(raw, 1), median_kdist_km=round(float(np.median(d)), 1),
                            p90_kdist_km=round(float(np.percentile(d, 90)), 1))
    else:
        notes.append("too few intermediate-depth events to derive eps_km; kept the default")

    values = dict(mc_cut=mc_cut, start_year=start_year, eps_km=eps_km, min_events=MIN_EVENTS,
                  eps_grid=sorted({max(5, int(round(eps_km * f / 5)) * 5) for f in (0.5, 0.67, 1.0, 1.5)}),
                  min_grid=[3, 4, 5, 6],
                  cutoff_grid=[round(mc_cut + k / 10, 1) for k in range(-2, 5)],
                  mc_window=100 if len(us) >= 2000 else 50, mc_step=20 if len(us) >= 2000 else 10)
    rules = dict(mc_cut="authors' Mc (max curvature + 0.4) of USGS events in the last 15 years",
                 start_year="first 5-year block from which every later block has authors' Mc <= mc_cut + 0.1",
                 min_events="2 x 2 dimensions (DBSCAN rule of thumb)",
                 eps_km="knee of the 3rd-neighbour distance curve of intermediate-depth events, to 5 km, 10-60 km",
                 grids="centred on the derived values", mc_window="100 events if the USGS catalog has >= 2000, else 50")
    with open(os.path.join(OUT, "params.json"), "w", encoding="utf-8") as f:
        json.dump(dict(region=NAME, values=values, rules=rules,
                       evidence=dict(mc=evidence, eps=eps_evidence), notes=notes), f, indent=1)
    print(json.dumps(values, indent=1))
    print("evidence:", evidence, eps_evidence)
    for n in notes:
        print("NOTE:", n)


if __name__ == "__main__":
    main()
