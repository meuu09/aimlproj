# Temporal evolution of intermediate-depth seismicity beneath Northeast Japan

**Datasets, methods, procedure and results for the Japan analysis**

The same pipeline as for the Himalaya, applied to 35–45° N, 138–146° E. Reference for the methods: Michailos,
Carpenter & Hetényi (2021), *Front. Earth Sci.* 9:742700, which studied the Himalaya, not Japan.

Figure paths are relative to this file (`results/japan/`). Numbers come from the pipeline outputs in `results/japan/`,
`results/japan_40_150/` and `data/japan/`.

---

## 1. Summary

**Question.** Do intermediate-depth earthquakes beneath Northeast Japan cluster in space, change in rate through time,
occur in sequences or migrate? How far can public global catalogs answer this?

"Intermediate depth" was analysed twice:

- **70–300 km (main run):** the usual seismological definition.
- **40–150 km (comparison run):** the range used for the Himalaya.

| Question | 70–300 km | 40–150 km |
|---|---|---|
| Intermediate events (solved depths, all years, M ≥ 3) | 6,887 | 28,661 |
| Spatial groups (exploratory) | 7 | 10 |
| Rate before → from 11 March 2011 (M ≥ 3.9, 1990–2024) | 46.6 → 35.8 per year. **Not resolved:** the size of the change depends on how magnitudes are treated | 112.8 → 200.2 per year. The increase holds under every magnitude treatment tested |
| Random (Poisson-like) timing | Rejected over 1990–2024; depends on period and magnitude treatment | Rejected before and after 2011 |
| Migration | No convincing evidence | No convincing evidence |
| b-value | About 0.9; rises slightly with the cutoff | About 0.8–0.9; rises slightly with the cutoff |

**Main conclusions rest on each depth range as a whole.** Results for individual clusters are exploratory.

---

## 2. Study region

| Item | Value |
|---|---|
| Latitude, longitude | 35° to 45° N, 138° to 146° E |
| Setting | Japan Trench subduction zone, with the Japan–Kuril junction near Hokkaido |
| Definition files | `regions/japan.json` (70–300 km), `regions/japan_40_150.json` (40–150 km) |
| Data folder | `data/japan/`, shared by both runs |

The box was chosen for this project. Several groups of events reach its edges and may continue outside it.

---

## 3. Datasets

### 3.1 USGS ComCat

- 21,945 events, M ≥ 3.0, 1970 to November 2026.
- The depth-type flag was fetched event by event for all of them.

| USGS depth type | Events |
|---|---|
| from location (solved) | 7,320 |
| unknown | 7,298 |
| operator assigned (fixed) | 5,682 |
| constrained by depth phases (solved) | 1,536 |
| from modelling of broad-band P waveforms (solved, two spellings) | 108 |
| from moment-tensor inversion | 1 |

### 3.2 ISC Bulletin

- 120,927 events, one request per year, 1970–2026.
- **ISC download limited to M ≥ 3.** The unrestricted bulletin for Japan was judged too large for this project. The
  request returns an event when any of its magnitudes is at least 3. The limit was checked on the year 2005: the
  filtered download matched the expected events except for 2 of about 1,849, with no extra events.
- M 3 is far above the smallest events the Japanese network records, so **this is not a local-network-level catalog**.

### 3.3 Magnitudes: JMA first

The Japan Meteorological Agency (JMA) magnitude is used wherever it exists. Another agency's magnitude is used only
when JMA has none. Events must be M ≥ 3 on the chosen magnitude.

- Most JMA magnitudes in the ISC files have **no type label** ("untyped"). We do not assume which scale this is.
- JMA preference order: untyped, MV, MD, MG, MW. Then Mw, mb, ML and MS from other agencies.
- No magnitude is converted from one scale to another.
- 43 matched USGS events fell below M 3 on the chosen JMA magnitude and were removed
  (`data/japan/dropped_below_preferred_cutoff.csv`).

### 3.4 Combined catalog

USGS and ISC events are matched one-to-one within 20 s and 100 km, as for the Himalaya.

| Combined catalog | Events |
|---|---|
| Total | 119,554 |
| In both USGS and ISC | 21,593 |
| ISC only | 97,652 |
| USGS only | 309 |
| Magnitude from JMA | 113,110 (94.6 %) |
| Flagged possible duplicates (kept; a second variant drops them) | 1,941 |

Matched pairs differ by a median of 1.11 s and 9.8 km (95th percentile 4.48 s and 31.3 km). Widening the window to
30 s adds only 2 matches.

![Match diagnostics](qc/match_diagnostics.png)

*Figure 1. Time, distance and magnitude differences of matched pairs.*

Most magnitude labels are untyped (95,177), MV (17,213), mb (5,897), MD (718) and MW (289).

### 3.5 Depth quality by location source (solved depths)

| Source | Solved events | Median depth error (km) | 95th percentile (km) |
|---|---|---|---|
| ISC: JMA | 50,297 | 2.0 | 4.0 |
| ISC: ISC | 21,616 | 8.5 | 19.6 |
| USGS | 7,431 | 7.8 | 24.9 |
| ISC: ISC-EHB | 4,518 | 1.6 | 4.4 |
| ISC: NEIC | 543 | 11.5 | 15.7 |

These are the agencies' quoted errors. Different agencies may define them differently.

### 3.6 A break at the end of 2024

**The combined catalog has no JMA magnitude after 31 December 2024.** We did not verify why; reporting delay is one
possibility. Events in 2025–2026 mostly carry USGS or ISC mb. On matched events, USGS mb was usually higher than the
JMA value (median about 0.2 for untyped and 0.4 for MV; this sample covers only events that USGS lists). The yearly
count above M 3.9 jumps accordingly:

| Intermediate events, M ≥ 3.9 | 2024 | 2025 |
|---|---|---|
| 70–300 km | 34 | 79 |
| 40–150 km | 146 | 245 |

**Decision:** rates, Poisson tests and b-values use data only to **31 December 2024**. Maps, clusters, the sequence
search and the descriptive figures use all years. Section 7.4 shows the effect of this choice.

### 3.7 Global CMT

2,257 focal-mechanism solutions in the box, 1976–2026; 2,250 match a catalog event within 30 s and 100 km.

*An earlier version of the download read only the first results page (99 solutions). It now reads all 23 pages and stops
with an error if the file is incomplete.*

---

## 4. Methods

The methods are those of the Himalaya report (`results/himalaya/HIMALAYA_REPORT.md`, Section 4) except where noted.

| Item | Method |
|---|---|
| Depth class | The whole error bar must lie inside the range (z − e and z + e). Otherwise the event is shallow, deep or uncertain |
| Depths used | Solved depths only in the main case; a second case also keeps fixed and unflagged depths |
| Completeness (Mc) | Authors' method: maximum curvature on 0.5 bins, plus 0.4 |
| Rate | Events per year with the exact Poisson 95 % interval |
| Timing | CV of inter-event times compared with simulated Poisson catalogs (two-sided p). CV near 1 is consistent with random timing. p-values are not corrected for the many tests made |
| b-value | Maximum likelihood (Aki–Utsu); bootstrap 95 % interval |
| Sequences | The paper's description: 20 days, 20 km (3-D), at least 3 events; distance-against-time permutation test |

### 4.1 Spatial clustering: HDBSCAN instead of DBSCAN

DBSCAN, used for the Himalaya, did not work here. With its radius derived by the same rule, **one cluster held 97.2 %**
of the clustered events at 70–300 km (radius 20 km, 12 clusters) and **95.8 %** at 40–150 km (10 km, 40 clusters).
Seismicity along the subducting slab is nearly continuous, so DBSCAN chains it together
(`clusters/dbscan_comparison.csv`).

We therefore use **HDBSCAN**, which can separate denser parts of a continuous band.

- Input: epicentres of intermediate events projected to kilometres. Depth is not used.
- Minimum cluster size is a fraction of the number of events. Seven fractions from 0.5 % to 4 % were tried. The rule,
  the same for both runs, picks the value whose result agrees best with its two neighbouring values.
- `min_samples` is fixed at 10; 5 and 20 are sensitivity tests.
- Outlines are the convex hull of each cluster.

| | 70–300 km | 40–150 km |
|---|---|---|
| Chosen fraction (agreement score) | 3 % (0.955) | 2 % (0.879) |
| Clusters | 7 | 10 |
| Events in clusters | 4,557 (66 %) | 20,359 (71 %) |
| Clusters with `min_samples` 5 / 10 / 20 | 6 / 7 / 6 | 7 / 10 / 7 |
| Agreement with the `min_samples` 10 result (5, 20) | 0.60, 0.64 | 0.74, 0.78 |

Agreement is the adjusted Rand index (1 = identical grouping). HDBSCAN was **not** tuned to pass the robustness tests.
Outlines are approximate: the lowest share of a cluster's own events among the clustered events inside its outline is
86 % (70–300) and 87 % (40–150), and about 19 % and 18 % of unclustered events fall inside some outline.

### 4.2 Settings

| Setting | Value (both runs) | How it was chosen |
|---|---|---|
| Mc cutoff | 3.9 | authors' Mc of combined-catalog events in the last 15 years. A goodness-of-fit method gives 3.0, so Mc depends on the method |
| Start year | **1990** | a stated **exception** to the rule (below) |
| Analysis end | 31 December 2024 | Section 3.6 |
| 2011 | split at 11 March 05:46 UTC; 11 March–December 2011 marked incomplete | |

**Start-year exception.** The rule asks for the first 5-year block after which every block has Mc ≤ 4.0. It gives 2015,
because 2010–2014 has Mc 4.4. That block contains the 2011 Tohoku earthquake. After 1985–89 it is the only block above
the cutoff, and Mc is above 3.9 only from 11 March to December 2011. We start in 1990, keep all events and flag that
interval.

| 5-year block | 70–74 | 75–79 | 80–84 | 85–89 | 90–94 | 95–99 | 00–04 | 05–09 | 10–14 | 15–19 | 20–24 | 25–26 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Authors' Mc (all depths) | 4.4 | 3.9 | 3.9 | 4.4 | 3.9 | 3.9 | 3.9 | 3.9 | 4.4 | 3.9 | 3.9 | 3.9 |

The USGS catalog alone would give a cutoff of 4.4.

![Mc through time](robustness/mc_through_time.png)

*Figure 2. Completeness magnitude in moving windows.*

---

## 5. Procedure

`run_all.py` runs the steps in dependency order:

1. Parse ISC and build the combined catalog.
2. Derive settings and define clusters.
3. Quality control, completeness and focal mechanisms.
4. Regional figures and clustering by depth class, for three catalog variants and two depth cases.
5. Temporal summary, sequence search and clustering checks.
6. Robustness: b-values, cluster stability and depth limits.
7. Magnitude sensitivity, per-cluster statistics and b-values.
8. Tests and file checksums.

```bash
HIM_REGION=japan .venv/bin/python run_all.py          # 70–300 km: about 2 hours
HIM_REGION=japan_40_150 .venv/bin/python run_all.py   # 40–150 km: about 6.5 hours
```

The first full 70–300 km run passed all 30 steps. The 40–150 km run was stopped once by low memory and resumed; all 30
steps passed. Afterwards the focal-mechanism download, the 2024 analysis end, the magnitude-sensitivity step and some
figures were added or fixed, and only the affected steps were rerun. The run logs do not record those reruns.

---

## 6. Results: space

### 6.1 70–300 km

![Clusters 70-300](clusters/clusters_map.png)

*Figure 3. HDBSCAN groups of intermediate events, 70–300 km. The maps have no coastline.*

| Cluster | Centre (°N, °E) | Events | Median depth (km) | 10–90 % depth (km) | Largest M | Box edge |
|---|---|---|---|---|---|---|
| 1 | 35.9, 139.7 | 916 | 91 | 74–133 | 6.1 | south |
| 2 | 42.8, 143.3 | 915 | 107 | 82–135 | 7.8 | |
| 3 | 37.1, 141.0 | 768 | 85 | 76–102 | 5.9 | |
| 4 | 44.2, 141.0 | 630 | **238** | 213–268 | 6.6 | west, north |
| 5 | 39.1, 141.6 | 532 | 78 | 72–114 | 6.8 | |
| 6 | 41.2, 141.4 | 414 | 98 | 81–128 | 6.3 | |
| 7 | 43.3, 145.5 | 382 | 94 | 79–135 | 5.9 | east |

Cluster 4, in the north-west, is much deeper than the others.

![Depth section](combined_usgs_isc/excluding_fixed/depth_clusters/DepthClusters_section.png)

*Figure 4. All events projected onto one line along the arc; bars are depth errors. The line's direction (azimuth 200°)
is an approximate project choice, not a fitted trench strike. This is not a cross-section across the slab, so it does
not show the slab's dip.*

![Base map](clustering/base_map.png)

*Figure 5. Epicentres by depth class, with Global CMT mechanisms of intermediate-depth events only.*

### 6.2 40–150 km

![Clusters 40-150](../japan_40_150/clusters/clusters_map.png)

*Figure 6. HDBSCAN groups, 40–150 km.*

| Cluster | Centre (°N, °E) | Events | Median depth (km) | 10–90 % depth (km) | Largest M | Box edge |
|---|---|---|---|---|---|---|
| 1 | 35.8, 140.1 | 4,018 | 62 | 47–85 | 6.7 | south |
| 2 | 36.7, 141.0 | 3,642 | 48 | 44–62 | 6.5 | |
| 3 | 38.5, 141.9 | 2,688 | 52 | 45–61 | 7.4 | |
| 4 | 37.7, 141.6 | 2,544 | 53 | 45–60 | 7.3 | |
| 5 | 42.8, 144.8 | 2,434 | 57 | 45–99 | 7.8 | east |
| 6 | 42.1, 142.7 | 1,999 | 60 | 48–73 | 7.0 | |
| 7 | 41.4, 142.1 | 903 | 61 | 53–69 | 6.3 | |
| 8 | 40.3, 142.2 | 788 | 50 | 44–61 | 6.0 | |
| 9 | 38.8, 141.7 | 716 | 70 | 61–75 | 5.0 | |
| 10 | 39.7, 142.0 | 627 | 56 | 47–68 | 5.9 | |

Most of these have median depths between 48 and 62 km, near the lower limit. The cluster numbers of the two runs are
unrelated.

### 6.3 How stable are the clusters? Mostly not

The **Jaccard score** compares a cluster with its best match after a change: 1 means identical, 0 no overlap. Unlike
"half of the events stay together", it also drops when a cluster merges into a larger one.

**Location test** (500 reruns, locations shifted within their errors, combined catalog; median score):

| 70–300 km cluster | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Errors as 1σ | 0.14 | 0.15 | 0.12 | **0.82** | 0.08 | 0.07 | 0.06 |
| Errors as 90 % bounds | 0.54 | 0.68 | 0.64 | **0.86** | 0.59 | 0.53 | 0.66 |
| Errors doubled | 0.11 | 0.13 | 0.10 | **0.67** | 0.06 | 0.06 | 0.05 |
| **Settings grid:** share of 21 settings with score ≥ 0.5 | 0.14 | 1.00 | 0.19 | 0.52 | 1.00 | 0.62 | 1.00 |

| 40–150 km cluster | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Errors as 1σ | **0.77** | 0.28 | 0.20 | 0.18 | **0.65** | **0.77** | 0.22 | 0.53 | 0.05 | 0.34 |
| Errors as 90 % bounds | 0.82 | 0.28 | 0.20 | 0.18 | 0.69 | 0.82 | 0.64 | 0.67 | 0.05 | 0.76 |
| Errors doubled | 0.64 | 0.25 | 0.18 | 0.18 | 0.52 | 0.55 | 0.19 | 0.32 | 0.04 | 0.26 |
| Settings grid share | 0.57 | 0.71 | 0.90 | 0.95 | 1.00 | 1.00 | 0.76 | 0.81 | 0.71 | 0.29 |

- At 70–300 km only the deep cluster 4 survives location shifts. At 40–150 km, clusters 1, 5 and 6 do best.
- Surviving a change of settings does not mean surviving location errors, and the reverse.
- **Part of the low scores comes from the test itself.** The test counts an event by its shifted point depth, while the
  catalog requires the whole error bar inside the range. In a depth-only check at 70–300 km this raised the number of
  events from 6,887 to 8,631, so the reruns cluster a larger set. We did not separate this effect from true
  sensitivity to location. Exploratory trial runs showed that horizontal shifts alone also lower the scores.
- These scores are why every per-cluster result is labelled **exploratory**.

![Stability grid](robustness/hdbscan_grid_per_cluster.png)

*Figure 7. Settings grid, 70–300 km: each cluster's overlap (Jaccard score) under 21 settings, for USGS and USGS + ISC.*

### 6.4 Effect of the depth limits

| 70–300 km run: lower limit (upper 300 km) | 70 | 80 | 90 | 100 |
|---|---|---|---|---|
| Intermediate events | 6,887 | 5,222 | 4,114 | 3,442 |
| HDBSCAN clusters | 7 | 6 | 5 | 4 |

| 40–150 km run: lower limit (upper 150 km) | 40 | 50 | 60 | 70 |
|---|---|---|---|---|
| Intermediate events | 28,661 | 16,652 | 8,671 | 5,043 |
| HDBSCAN clusters | 10 | 12 | 12 | 5 |

The lower limit changes both the numbers and the spatial picture strongly, especially at 40–150 km. Changing the upper
limit matters less in the 70–300 km run. (`depth_threshold_sensitivity.csv` also lists a CV computed from all
magnitudes, including incomplete ones; do not use it as a Poisson test.)

---

## 7. Results: time

Combined catalog, solved depths, intermediate events, M ≥ 3.9 unless stated. **No declustering** was applied, so
aftershocks are included.

### 7.1 Yearly counts

![Yearly counts 70-300](temporal/annual_counts.png)

![Yearly counts 40-150](../japan_40_150/temporal/annual_counts.png)

*Figures 8 and 9. Yearly counts. The grey area is not used in comparisons. Where the lines separate, some magnitudes
come from agencies other than JMA.*

- **40–150 km:** a very large peak in 2011 (648 events) and counts that stay above the 1990s level afterwards.
- **70–300 km:** no comparable 2011 peak (50 events). The two lines differ mainly before 2003.

### 7.2 By decade

| Period | 70–300: N | per year | Poisson p | b | 40–150: N | per year | Poisson p | b |
|---|---|---|---|---|---|---|---|---|
| 1990–1999 | 518 | 51.8 | 0.10 | 0.82 | 1,010 | 101.0 | 0.72 | 0.79 |
| 2000–2009 | 438 | 43.8 | 0.018 | 0.98 | 1,269 | 126.9 | 0.003 | 0.86 |
| 2010–2019 † | 346 | 34.6 | 0.10 | 0.97 | 2,007 | 200.7 | < 0.001 | 0.87 |
| 2020–2024 | 181 | 36.2 | 0.56 | 0.82 | 868 | 173.5 | < 0.001 | 0.85 |
| 1990–2024 † | 1,483 | 42.4 | 0.001 | 0.89 | 5,154 | 147.3 | < 0.001 | 0.85 |

† includes the incomplete interval in 2011.

### 7.3 Before and from 11 March 2011

| | 70–300: before | from | 40–150: before | from |
|---|---|---|---|---|
| Events | 988 | 495 | 2,389 | 2,765 |
| Per year (95 %) | 46.6 (43.8–49.6) | 35.8 (32.8–39.1) | 112.8 (108.3–117.4) | 200.2 (192.8–207.8) |
| Poisson p | 0.003 | 0.33 | 0.001 | < 0.001 |
| b | 0.89 | 0.91 | 0.83 | 0.86 |

"From" includes the incomplete interval, which can make its count too low. The variants with fixed depths or without
flagged duplicates give nearly the same numbers (`temporal/before_after_split.csv`).

### 7.4 How much do the magnitudes matter?

Rates per year, **before → from** 11 March 2011 (`temporal/magnitude_sensitivity.csv`):

| Version | 70–300, M ≥ 3.9 | 70–300, M ≥ 4.4 | 40–150, M ≥ 3.9 | 40–150, M ≥ 4.4 |
|---|---|---|---|---|
| All magnitudes, to Nov 2026 | 46.6 → 40.9 | 17.0 → 15.9 | 112.8 → 207.5 | 45.5 → 83.3 |
| All magnitudes, to 2024 (**used**) | 46.6 → 35.8 | 17.0 → 13.5 | 112.8 → 200.2 | 45.5 → 77.3 |
| JMA only, to 2024 | 35.4 → 34.7 | 13.8 → 13.0 | 106.1 → 196.9 | 43.0 → 75.4 |
| Other agencies' mb − 0.2, to 2024 | 43.7 → 35.7 | 15.3 → 13.2 | 110.8 → 200.1 | 44.3 → 76.4 |

- **40–150 km:** the higher rate after March 2011 appears in every version. It also remains for 2012–2024 alone
  (about 162–164 per year at M ≥ 3.9), which excludes 2011.
- **70–300 km:** the apparent fall ranges from about 2 % to 23 % at M ≥ 3.9. **We cannot say whether the rate fell.**
  Before 2003 many events use non-JMA magnitudes (about 24 % of the pre-2011 events at this cutoff, against about 6 %
  at 40–150 km).
- Neither alternative is exact. "JMA only" removes events, which lowers earlier counts. The 0.2 shift is one rough
  number for a difference that varies with magnitude type.
- **Timing.** At 40–150 km, Poisson timing is rejected before and from March 2011 in all versions that end in 2024. At
  70–300 km, it is not rejected after March 2011 once the data end in 2024 (p 0.33–0.56). Before March 2011 it is
  rejected at M ≥ 3.9 (p ≤ 0.005) but not clearly at M ≥ 4.4 (p 0.011, 0.050 or 0.18, depending on version). Failing to
  reject does not prove timing is random.
- **b-values** before and after differ by 0.08 or less at M ≥ 3.9 in these versions. We do not interpret a change.

**What the 40–150 km result does not show.** This run includes the depth range just below 40 km, close to the source
region of the 2011 earthquake, and a large 2011 peak is visible. Aftershocks and other triggered activity are plausible
explanations, but **we did not test the cause**: there was no declustering and no separation of plate-interface events.

### 7.5 USGS alone is not suitable for trends here

At M ≥ 3.9, the USGS-only rate at 70–300 km goes from about 14 per year (2000–2009) to 65 (2020–2024), and the share of
USGS events with solved depths changes from about 0.35 to 0.84 between those periods. USGS is also not complete at 3.9.
These changes are likely to come at least partly from reporting; we did not verify this.

### 7.6 Per cluster (exploratory)

![Cluster time series](clusters/cluster_time_series_combined.png)

*Figure 10. 70–300 km clusters, all magnitudes and years. The scarcity of small events before the late 1990s and after
2024 reflects magnitude reporting.*

Rates per year at M ≥ 3.9, before → from March 2011, to 2024:

| 70–300 cluster | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Rate | 5.2 → 5.1 | 7.8 → 5.5 | 4.6 → 4.3 | 5.0 → 3.8 | 3.2 → 1.4 | 3.1 → 2.4 | 2.8 → 2.9 |

| 40–150 cluster | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Before | 19.6 | 12.2 | 3.5 | 2.5 | 16.7 | 13.1 | 7.0 | 3.8 | 3.2 | 1.2 |
| From | 22.6 | 25.3 | 34.8 | 21.6 | 10.5 | 11.9 | 6.4 | 6.6 | 1.4 | 4.3 |

The 40–150 km increase is **not uniform**: clusters 3 and 4 rise about ten-fold, while cluster 5 falls. Clusters 3 and 4
are among the least stable under location errors, so treat their exact boundaries and numbers with caution. The 70–300
differences carry the same magnitude problem as Section 7.4. Full table: `clusters/cluster_before_after_split.csv`.

---

## 8. Results: sequences and migration

The paper's window (20 days, 20 km) was designed for a sparser setting. In Japan it finds many overlapping candidates.

| Combined catalog, intermediate events | 70–300 km | 40–150 km |
|---|---|---|
| Candidates (after removing strict subsets) | 89 | 5,714 |
| Distinct events in them | 298 | 10,951 |
| Candidates large enough for a trend test | 51 | 4,349 |
| With p < 0.05 for a distance–time trend | 5 (10 %) | 283 (6.5 %) |
| … of which moving outward | 4 | 179 |

- By chance alone about 5 % of independent tests would give p < 0.05. These candidates **share events**, so they are not
  independent, and the percentages cannot be compared formally with 5 %.
- We did not estimate how many candidates would arise by chance, nor correct for multiple tests.
- **Conclusion: no convincing evidence of migration. This does not show that migration is absent.** Testing it would
  need declustering or a space–time null model, and preferably relocated events.
- The number of candidates depends strongly on the window (`migration/window_sensitivity.csv`).

![Sequence candidates](migration/sequence_candidates.png)

*Figure 11. The 12 largest candidates (70–300 km). Fitted curves are shown for reference only.*

The full candidate tables (about 230 MB and 314 MB) are not in git; the pipeline recreates them.

---

## 9. Results: b-values

Intermediate events, combined catalog, 1990–2024:

| Cutoff | 3.7 | 3.8 | 3.9 | 4.0 | 4.1 | 4.2 | 4.3 |
|---|---|---|---|---|---|---|---|
| b, 70–300 km | 0.82 | 0.85 | 0.89 | 0.93 | 0.96 | 0.99 | 0.99 |
| b, 40–150 km | 0.82 | 0.83 | 0.85 | 0.86 | 0.88 | 0.91 | 0.91 |
| b, whole region, all depths | 0.79 | 0.81 | 0.82 | 0.82 | 0.84 | 0.86 | 0.87 |

![b against cutoff](clusters/cluster_bvalue_vs_cutoff.png)

*Figure 12. b against cutoff per cluster, 70–300 km (red: USGS; blue: USGS + ISC).*

- With mostly JMA magnitudes, b changes **much less** with the cutoff than with USGS magnitudes (mostly mb).
- It still rises, so quote it **with its cutoff**: for example "b = 0.89 (95 % interval 0.85–0.94) at M ≥ 3.9, 70–300 km".
- Mixed and partly unlabelled magnitude scales limit any physical interpretation or comparison with other regions.

![Magnitude-frequency](combined_usgs_isc/excluding_fixed/Fig3_magnitude_frequency_bvalue.png)

*Figure 13. Magnitude–frequency distribution, 70–300 km. This descriptive figure uses all years, so its counts differ
slightly from the tables.*

---

## 10. Depth check against Global CMT

For intermediate events with a Global CMT solution:

| | 70–300 km | 40–150 km |
|---|---|---|
| Events compared | 200 | 828 |
| CMT depth also at or below the lower limit | 181 (90 %) | 710 (86 %) |
| Median size of the catalog − CMT depth difference | 7.9 km | 6.5 km |
| 95th percentile / largest | 25 / 40 km | 23 / 49 km |

- Most catalog classifications are supported. This applies to the **larger** events that have CMT solutions.
- Differences are often larger than quoted catalog errors. CMT centroid depth is a different quantity from the starting
  depth and has its own uncertainty.
- In the 40–150 km set, 618 of 828 mechanisms (75 %) are thrust. In the 70–300 km set they are mixed: 85 oblique or
  unclassified, 46 normal, 43 thrust, 16 strike-slip and 10 other combinations. This is descriptive only; we did not
  rotate mechanisms into the slab's geometry.

---

## 11. Limitations

1. ISC data limited to M ≥ 3, far above what the Japanese network records.
2. Global-catalog and bulletin depths; no relocation.
3. Mixed magnitude scales; the most common JMA magnitude is unlabelled in our files.
4. No JMA magnitudes after 2024, so recent activity cannot be compared.
5. Non-JMA magnitudes are common before 2003 at 70–300 km and affect the 70–300 km trend.
6. 11 March–December 2011 is incomplete. No declustering.
7. The start year is an exception to the derived rule.
8. Most clusters are unstable; HDBSCAN uses epicentres only; the location test has the counting mismatch in 6.3.
9. Several clusters touch the box edge.
10. The sequence search has no chance (null) estimate.
11. Settings were derived from the data they are applied to.
12. Many statistical tests without multiple-test correction.
13. Maps have no coastline or plate boundary. Town positions are approximate.
14. Some outputs designed for one outline (`band_share_*`, `jaccard_outline_*` in the clustering checks) are not
    meaningful with many clusters.

---

## 12. Conclusions

1. The pipeline runs end to end for Northeast Japan in both depth ranges, with settings derived by stated rules and the
   exceptions recorded.
2. Intermediate-depth activity is abundant and nearly continuous along the slab. DBSCAN merges it; HDBSCAN divides it,
   but most divisions are unstable. At 70–300 km, only the deep north-western group is robust to location errors.
3. At 40–150 km the rate is clearly higher after March 2011, under every magnitude treatment tested. The cause was not
   tested.
4. At 70–300 km the data do not resolve whether the rate changed.
5. Neither depth range gives convincing evidence of migration with this method.
6. A recent change in magnitude source would have created false changes in rate. Checking catalog consistency is
   essential before reading trends.

---

## 13. References

*Check each entry against the original publication before submitting.*

- Michailos, K., Carpenter, N. S. & Hetényi, G. (2021). *Front. Earth Sci.* 9:742700.
- Campello, R. J. G. B., Moulavi, D. & Sander, J. (2013): HDBSCAN.
- Ester, M., Kriegel, H.-P., Sander, J. & Xu, X. (1996): DBSCAN.
- Hubert, L. & Arabie, P. (1985): adjusted Rand index.
- Aki (1965); Utsu (1965): maximum-likelihood b-value.
- Wiemer & Wyss (2000); Woessner & Wiemer (2005): completeness magnitude.
- Garwood (1936): Poisson confidence interval.
- Zoback (1992): faulting-style classification.
- Dziewonski et al. (1981); Ekström et al. (2012): Global CMT.
- International Seismological Centre, *ISC Bulletin*; U.S. Geological Survey, *ANSS Comprehensive Earthquake Catalog*.
