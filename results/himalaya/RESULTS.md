# Intermediate-depth seismicity, whole Himalaya: results summary

Region: 26–36°N, 73–96°E, without the Indo-Burman corner (south of 27.5°N and east of 93.5°E; the cut removes 62 USGS
and 237 combined events). The Hindu Kush–Pamir zone is left outside. 1970 to November 2026. The USGS download is M ≥ 3; the ISC Bulletin
rows added in the combined catalog go down to about M 1. Full report: `HIMALAYA_REPORT.md`.
Intermediate = 40–150 km including the depth error. Unless stated, only solved (not analyst-fixed) depths are used.

## Data and settings

| | |
|---|---|
| USGS events | 6,924 |
| ISC Bulletin events | 21,834 |
| Combined catalog | 20,631 (6,774 matched; matches unchanged between 20 s / 100 km and 30 s / 100 km) |
| Intermediate, solved depth | 216 (USGS), 518 (combined) |
| Derived settings (`params.json`) | Mc 4.4, from 1995, DBSCAN radius 60 km, minimum 4 events |

The settings are derived from these same data, so they are not independent of the results.
Mc 4.4 is above the decade Mc of the combined catalog (3.9 from the 1990s). USGS alone is not complete at 4.4 before 2000.

## 1. Spatial clusters (`clusters/`)

DBSCAN on the 518 intermediate events gives 7 clusters with at least 10 events (379 events).

| Cluster | Area | Events | Median depth (km) | Box edge |
|---|---|---|---|---|
| 1 | Nepal–Sikkim | 107 | 72 | |
| 2 | Kashmir–Gilgit | 89 | 61 | cut: west, north |
| 3 | Arunachal–Assam | 73 | 54 | cut: south |
| 4 | Karakoram | 41 | 74 | cut: north |
| 5 | West Nepal–Kumaon | 32 | 64 | |
| 6 | Kishtwar–Chamba | 27 | 63 | |
| 7 | South Tibet | 10 | 88 | |

Clusters 2 and 4 may belong to the Hindu Kush–Pamir / Karakoram system. Area names are approximate.

**Robustness** (`robustness/`):
- Location-error Monte Carlo, combined catalog: each cluster keeps at least half of its events together in 98–100 % of
  runs, also with the errors doubled. The 60 km radius is large compared with the typical errors, so this test is lenient.
- Changing the DBSCAN settings matters more. Share of tested settings that recover each cluster: clusters 1, 3 and 6
  100 %, 2 81 %, 4 75 %, 7 56 %, 5 50 %. USGS alone is weaker (clusters 5 and 7: 25 % and 19 %).
- **The depth threshold matters most.** Intermediate events fall from 518 (lower bound 40 km) to 266 (50 km),
  146 (60 km) and 75 (70 km).

**Check against the paper** (validation only): all 88 solved intermediate events inside the paper's Cluster 1 polygons
are in DBSCAN cluster 1 (which is much larger than the polygons). The paper's Cluster 2 polygon holds only 4 such events,
none in a DBSCAN cluster.

## 2. Change through time (`temporal/`)

Combined catalog, intermediate events, M ≥ 4.4:

| Period | N | Per year | Poisson test p |
|---|---|---|---|
| 1995–1999 | 25 | 5.0 | 0.49 |
| 2000–2009 | 61 | 6.1 | 0.81 |
| 2010–2019 | 52 | 5.2 | 0.23 |
| 2020–2026 | 15 | 2.2 | 0.13 |
| 1995–2026 | 153 | 4.8 | 0.02 |

- Within each period the timing is consistent with a Poisson process. The full span is not, because the rate changes
  between periods (mainly the low value after 2020).
- The drop after 2020 should **not** be read as a real decrease. The share of events with a solved depth also falls
  (0.75 to 0.45). A likely reason is that the reviewed ISC Bulletin lags by some years; this was not verified here.
- Per cluster, no combined-catalog cluster departs from Poisson (all p ≥ 0.25). USGS clusters 1–3 do (p = 0.001–0.025)
  on only 11, 10 and 15 events at M ≥ 4.4; USGS is incomplete at 4.4 in the first years.
- `depth_threshold_sensitivity.csv` reports a CV computed from **all magnitudes**, including incomplete ones. Do not use
  it as a Poisson test.

## 3. Sequences and migration (`migration/`)

With the paper's window (20 days, 20 km), the combined catalog has 2 candidate sequences of intermediate events
(May 1991 and July 2007), each of 3 events. Both are too small to fit migration. The many candidates in the
all-depth search are dominated by shallow events.

## 4. b-values (`clusters/cluster_bvalue_vs_cutoff.png`)

| Group (combined, from 1995, M ≥ 4.4) | N | b | 95 % interval |
|---|---|---|---|
| Cluster 1 | 26 | 1.28 | 1.02–1.71 |
| Cluster 2 | 23 | 2.06 | 1.57–2.90 |
| Cluster 3 | 22 | 1.47 | 1.07–2.22 |
| All clusters pooled | 101 | 1.39 | 1.21–1.66 |
| All intermediate | 153 | 1.40 | 1.24–1.60 |
| Whole region, all depths | 1,477 | 0.91 | 0.87–0.95 |

Clusters 4–7 have fewer than 20 events.
- For intermediate events b rises with the cutoff (pooled: 1.19 at 4.2 to 1.76 at 4.8). They do not follow a single
  Gutenberg–Richter line, so **no single b-value should be quoted**.
- Most of these magnitudes are mb, which saturates for larger events. This can raise b, but real physical differences
  cannot be ruled out; these data do not separate the two.
- The whole region with all magnitude types stays at 0.8–1.1. Restricted to mb (`robustness/bvalue_vs_cutoff.png`) it
  climbs much more steeply, partly because that removes larger events listed with Mw.
- A test on synthetic catalogs (true b = 1) showed the estimator is close to unbiased; with 25 events single results
  ranged from about 0.73 to 1.44 (5–95 %).

## 5. Can the depths be trusted? (`geology/focal_mechanisms.csv`)

26 catalog-intermediate events have a Global CMT solution. CMT centroid depth is at least 40 km for **16 of 26**
(range 12–118 km); the other 10 are shallower. The median size of the catalog–CMT difference is about
20 km and the largest about 48 km. So some intermediate depths are supported independently and many are not
tightly constrained. The sample is small and CMT depths have their own uncertainty. (An earlier version used only the
first page of the CMT search, 9 events; this is corrected.)

A 40 km threshold does not by itself mean mantle: the crust under much of this region, Tibet in particular, is thicker
than 40 km (needs a cited crustal-thickness source in the report). These results cannot separate lower-crustal from
mantle earthquakes.

## Limitations

Global-catalog depth errors; mostly mb magnitudes mixed with other scales; completeness and the share of solved depths
change with time; small samples in most clusters; three clusters cut by the box edge; no relocation. The paper's
physical interpretation (dehydration, eclogitization) is not tested by these catalogs.

Some columns of `clustering/dbscan_2d_vs_3d_summary.csv` (`band_share_*`, `jaccard_outline_*`) were designed for a
single outline. With seven outlines they are not meaningful; use the cluster counts and `adjusted_rand_2d_vs_3d`
(0.98 for the combined catalog).

## Reproduce

```bash
HIM_REGION=himalaya .venv/bin/python run_all.py   # offline once data/himalaya/ exists; migration search takes about 10 min
```
