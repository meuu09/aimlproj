# Temporal evolution of intermediate-depth seismicity beneath the Himalaya

**Datasets, methods, procedure and results for the whole-Himalaya analysis**

Reference study: Michailos, Carpenter & Hetényi (2021), *Spatio-Temporal Evolution of Intermediate-Depth Seismicity
Beneath the Himalayas*, Front. Earth Sci. 9:742700, with their code
([kemichai/Him_ides](https://github.com/kemichai/Him_ides), commit `33acd38`).

All figure paths are relative to this file (`results/himalaya/`). Every number comes from the pipeline outputs in this
folder or in `data/himalaya/`.

---

## Contents

1. [Objective and summary](#1-objective-and-summary)
2. [Study region](#2-study-region)
3. [Datasets](#3-datasets)
4. [Methods](#4-methods)
5. [Procedure](#5-procedure)
6. [Results](#6-results)
7. [Discussion](#7-discussion)
8. [Limitations](#8-limitations)
9. [Conclusions](#9-conclusions)
10. [Reproducing the analysis](#10-reproducing-the-analysis)
11. [References](#11-references)

---

## 1. Objective and summary

**Question.** Do intermediate-depth earthquakes (40–150 km) beneath the Himalaya cluster in space, change in rate
through time, occur in sequences or migrate? How far can public global catalogs answer this?

**What differs from the reference study.** The paper's methods are applied to public global catalogs over a much larger
area and a much longer time. Their results are not directly comparable with ours: the data, detection threshold, area
and period all differ. Our clusters come from DBSCAN, not from hand-drawn polygons. The analysis settings are derived
again from the new data.

**Short answers**

| Question | Answer from these data |
|---|---|
| Spatial clustering | Seven DBSCAN clusters; their limits depend on the settings and on the depth threshold |
| Change in rate | The measured rate varies between periods; the low value after 2020 cannot be taken as a real change |
| Clustering in time | None detected within any single period; the full 1995–2026 span departs from Poisson because the rate varies |
| Sequences and migration | Two three-event candidates with the paper's window; migration cannot be tested |
| b-value | No single value is justified for intermediate events |
| Depth reliability | Global CMT depths are also 40 km or more for 16 of 26 testable intermediate events |

---

## 2. Study region

The paper gives no coordinates for a pan-Himalayan region. We chose the largest box we judged to belong to the Himalayan
tectonic setting, to get as many intermediate-depth events as possible.

| Item | Value |
|---|---|
| Latitude | 26° to 36° N |
| Longitude | 73° to 96° E |
| Removed after download | the south-east corner: latitude ≤ 27.5° N **and** longitude ≥ 93.5° E (Indo-Burman arc) |
| Left outside | the Hindu Kush–Pamir zone (west of 73° E, north of 36° N) |
| Effect of the corner cut | 62 USGS events and 237 combined-catalog events removed |
| Definition file | `regions/himalaya.json` |

The box limits are a project choice, not a published tectonic boundary. It also contains much of southern and central
Tibet, and it includes areas administered by several countries.

---

## 3. Datasets

### 3.1 USGS ComCat

- Source: USGS FDSN Event Web Service, retrieved 25 November 2026. The exact query is saved in
  `data/himalaya/usgs_himalaya_M3plus_1970-2026.csv.query.json`.
- Selection: the box above, M ≥ 3.0, up to 14 November 2026.
- Size: **6,924 events**, first in March 1970, M 3.0–7.8.
- Magnitude types: mainly mb (6,416), then moment-magnitude variants and a few others.

**Depth-type flag.** The CSV does not say whether a depth was computed or fixed by an analyst. The flag was fetched
event by event (`fetch/fetch_depth_type.py`). All 6,924 events were retrieved; requests refused by the server's rate
limit were retried.

| USGS depth type | Events |
|---|---|
| operator assigned | 4,939 |
| from location | 1,101 |
| unknown | 693 |
| constrained by depth phases | 168 |
| from modelling of broad-band P waveforms (two spellings) | 22 |
| other | 1 |

### 3.2 ISC Bulletin

- Source: International Seismological Centre, ISF format with all agencies' origins, one request per year, 1970–2026
  (raw files in `data/himalaya/isc_raw/`).
- Parsed: **21,834 events** (`isc_bulletin_events.csv`) and all their origins (`isc_bulletin_origins.csv`).
- **Choice of origin.** Each event takes one complete origin: the first of ISC-EHB, ISC, NEIC and NDI that solved the
  depth freely and quotes a depth error. If none exists, the ISC *prime* origin is used and its depth does not count as
  solved. Location, time and depth are never mixed between origins.
- **Choice of magnitude** (first available): Mw/MW, mb (ISC), mb (NEIC), mb (any), ML (NDI), ML, MS/Ms, else the first
  listed.
- Horizontal and depth errors of ≤ 0 or ≥ 999 km are treated as missing in the combined catalog.

### 3.3 Combined USGS + ISC catalog

Built by `catalog/build_combined_catalog.py`.

1. USGS events are matched one-to-one with ISC prime origins within **20 s and 100 km**. The best pairs
   (smallest Δt/20 s + distance/100 km) are taken first.
2. A matched event keeps the USGS magnitude. It takes the whole ISC origin only if USGS has no solved depth with an
   error and the ISC depth is "from location".
3. Unmatched ISC events with a magnitude are added.
4. Likely duplicates (within 60 s and 50 km) are **flagged, not removed**. USGS rows are never flagged. A second variant
   drops the flagged rows.

| Combined catalog | Events |
|---|---|
| Total | 20,631 |
| Matched USGS + ISC | 6,774 |
| ISC only | 13,707 |
| USGS only | 150 |
| Matched events given the ISC origin | 1,914 |
| Flagged possible duplicates | 121 |

The combined catalog is **not** an M ≥ 3 catalog: ISC-only rows go down to about M 1. All rate and b-value work applies
a magnitude cutoff. Magnitudes are never converted between scales. The main types are mb (13,950), ML (4,127),
Mw (1,251) and MD (982).

**Match check.** Matched pairs have a median difference of 1.34 s and 10.6 km (95th percentile 4.26 s and 36.8 km).
Widening the window from 20 s / 100 km to 30 s / 100 km adds no matches; 30 s / 150 km adds 20.

![USGS–ISC match diagnostics](qc/match_diagnostics.png)

*Figure 1. Time, distance and magnitude differences of matched pairs, from the quality-control step. The histogram uses
the 6,713 pairs it labels as matches.*

### 3.4 Filtering

| Catalog, depth case | Loaded | After box and corner cut | After depth filter (all years) |
|---|---|---|---|
| USGS, solved depths | 6,924 | 6,862 | 1,983 of 6,862 |
| Combined, solved depths | 20,631 | 20,343 | 5,920 of 20,343 |

`qc/filter_funnel.csv` gives the same steps for 1995 onwards (USGS 5,578 → 1,050; combined 18,801 → 5,466).

### 3.5 Quality of the solved depths (all-year solved events, by location source)

From `qc/uncertainty_by_source.csv` (its counts cover the period used by the quality-control step):

| Source | Solved events | Median depth error (km) | 95th percentile (km) |
|---|---|---|---|
| ISC: NDI | 2,402 | 12.8 | 134.9 |
| ISC: ISC | 1,708 | 6.5 | 15.1 |
| USGS | 1,107 | 8.6 | 31.7 |
| ISC: ISC-EHB | 373 | 1.9 | 6.1 |
| ISC: NEIC | 330 | 11.3 | 22.9 |

NDI is the largest source and has a long tail of very large depth errors (282 above 50 km). The error-bar depth rule
below sends such events to "uncertain".

### 3.6 Global CMT

562 moment-tensor solutions in the box, 1977–2026 (`geology/focal_mechanisms.csv`), used to check depths and faulting style.
561 match a catalog event within 30 s and 100 km.

*Correction: an earlier version of this report used only the first page of the search results (98 solutions, ending in
2001). The download now reads every page and stops with an error if the file is incomplete. Only the Global CMT numbers,
the mechanisms on Figure 5 and Section 6.10 changed because of this.*

---

## 4. Methods

Shared functions are in `seis_utils.py`.

### 4.1 Depth classes (use the whole error bar)

| Class | Rule (z = depth, e = depth error) |
|---|---|
| Intermediate | z − e ≥ 40 km and z + e ≤ 150 km |
| Shallow | z + e < 40 km |
| Deep | z − e > 150 km |
| Uncertain | anything else, or no error |

The **main case** uses solved depths only: "from location", "constrained by depth phases" and "from modelling of
broad-band P waveforms". A **second case** also keeps fixed and unflagged depths. They differ little for intermediate
events (combined: 518 and 540), because fixed depths usually have no error and fall in "uncertain".

### 4.2 Magnitude of completeness (Mc)

Mc is the magnitude above which the catalog records essentially all events.

| Method | Description |
|---|---|
| Authors' method | maximum curvature as in EQcorrscan on 0.5-magnitude bins (reimplemented), then + 0.4 |
| Wiemer & Wyss | the most frequent 0.1 bin |
| Goodness of fit | lowest Mc where a Gutenberg–Richter fit explains ≥ 90 % of the counts |
| b-value stability (Cao & Gao) | lowest Mc where b stops changing within its uncertainty |

### 4.3 b-value

- Gutenberg–Richter law: log₁₀N = a − bM.
- Main estimate: maximum likelihood (Aki–Utsu), b = log₁₀e / (mean M − (Mc − ΔM/2)), ΔM = 0.1.
- Uncertainty: b/√N, the Shi–Bolt error, and a bootstrap 95 % interval (2,000 resamples, seed 0; 1,000 for the
  regional cutoff curves).
- The paper's least-squares fit to the cumulative curve is kept for comparison.
- Labels: N ≥ 50 "reliable", 20–49 "rough", below 20 not reported. These labels refer to **sample size only**; they do
  not mean the data follow the law.
- **Estimator check.** On synthetic catalogs with true b = 1 (2,000 trials), N = 25 gave a mean of 1.04 and a 5–95 %
  range of 0.73–1.44. N = 100 gave a mean of 1.00 and 0.85–1.18. This was a one-off check, not a pipeline step.

### 4.4 Rates and clustering in time

- Rate = events per year, with the exact (Garwood) Poisson 95 % interval.
- CV = standard deviation / mean of the inter-event times. About 1 suggests random (Poisson) timing, above 1 suggests
  clustering. The observed CV is compared with 2,000 simulated Poisson catalogs with the same number of events and time
  span, giving a two-sided p-value.
- Many groups, periods and thresholds are tested. The p-values are **not corrected for multiple tests**.

### 4.5 Spatial clustering (DBSCAN)

DBSCAN groups points that have enough neighbours within a radius, and leaves isolated points as noise. We use
great-circle (haversine) distance between epicentres, on intermediate events from the combined catalog (solved depths,
all years). Clusters with at least 10 events get an outline: the convex hull of their events, widened by half the radius.
Later per-cluster analyses use these outlines. A 3-D version is run as a check.

### 4.6 Sequences and migration

As in the paper: for each event, collect later events within **20 days** and **20 km** (3-D distance); a candidate has at
least 3 events. Candidates that are strict subsets of another are dropped (our documented rule). Linear and diffusion
(r = √(4πDt)) curves are fitted, with a permutation test for a distance–time trend where there are enough points.
A grid of windows (5–60 days, 10–50 km) tests sensitivity. The paper's search code was not released, so this is our
implementation of its description.

### 4.7 Robustness tests

| Test | What is varied |
|---|---|
| Location-error Monte Carlo | depths and epicentres perturbed within their errors; 500 runs; four readings of the errors (as 1σ, as 90 % bounds, doubled, larger fill value for missing horizontal errors) |
| DBSCAN settings grid | radius 30, 40, 60, 90 km; minimum 3–6 events |
| Depth thresholds | lower limit 40, 50, 60, 70 km; upper limit 100 or 150 km |
| b-value cutoff | 4.2 to 4.8 |
| Catalog and depth case | USGS, combined, combined without flagged duplicates; with and without fixed depths |

---

## 5. Procedure

### 5.1 Pipeline

```
fetch USGS CSV ─┐
fetch depth types ┼─► combine ─► derive settings ─► DBSCAN clusters ─► all analyses ─► robustness ─► tests, manifest
fetch ISC Bulletin ┘
```

| Order | Step | Script |
|---|---|---|
| 1 | Download USGS catalog and depth types | `fetch/fetch_usgs_catalog.py`, `fetch/fetch_depth_type.py` |
| 2 | Download and parse the ISC Bulletin | `fetch/fetch_isc_bulletin.py` |
| 3 | Build the combined catalog | `catalog/build_combined_catalog.py` |
| 4 | Derive settings | `analysis/tune_parameters.py` |
| 5 | Define clusters | `analysis/define_clusters.py` |
| 6 | Quality control and completeness | `catalog/catalog_qc.py`, `robustness/mc_through_time.py` |
| 7 | Focal mechanisms | `fetch/fetch_focal_mechanisms.py` |
| 8 | Regional figures and DBSCAN by depth class | `analysis/him_ides_himachal.py` (file name is historical; it uses the selected region), `analysis/depth_clusters.py` |
| 9 | Temporal, migration, clustering checks | `analysis/temporal_summary.py`, `migration_search.py`, `clustering_checks.py` |
| 10 | Robustness | `robustness/bvalue_robustness.py`, `cluster_robustness_per_cluster.py`, `depth_sensitivity.py` |
| 11 | Per-cluster results and paper check | `analysis/cluster_summaries.py`, `cluster_bvalues.py`, `paper_polygon_check.py` |
| 12 | Tests and file checksums | `tests/`, `tools/write_manifest.py` |

`run_all.py` runs the offline steps in dependency order. The last full run completed 30 of 30 steps. One temporal-period
bug was fixed afterwards, and that step and the tests were rerun (76 passed, 2 expected failures).

### 5.2 How the settings were derived

Rules and evidence are saved in `params.json`.

| Setting | Value | Rule |
|---|---|---|
| Mc cutoff | **4.4** | authors' Mc of USGS events from the last 15 years (N = 2,187). The most-frequent-bin method gives 4.2; the goodness-of-fit method did not reach 90 % |
| Start year | **1995** | first 5-year block from which every later block has Mc ≤ 4.5 |
| DBSCAN minimum events | **4** | common rule of thumb: twice the number of dimensions |
| DBSCAN radius | **60 km** | knee of the 3rd-neighbour distance curve, limited to 10–60 km |
| Sensitivity grids | radius 30–90 km; cutoff 4.2–4.8 | centred on the values above |

**The radius needs care.** The knee was at **63.2 km**; the final 60 km is set by the upper limit written into the rule.
The curve has no sharp bend (Figure 3), so the radius is weakly determined. The median 3rd-neighbour distance is
24.1 km and the 90th percentile 94.7 km. The settings also come from the same data they are used to analyse.

USGS completeness by 5-year block (`mc_blocks_usgs.csv`):

| Block | 70–74 | 75–79 | 80–84 | 85–89 | 90–94 | 95–99 | 00–04 | 05–09 | 10–14 | 15–19 | 20–24 | 25–26 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Events | 105 | 280 | 249 | 296 | 354 | 611 | 743 | 1,899 | 482 | 816 | 683 | 344 |
| Authors' Mc | 5.4 | 4.9 | 4.9 | 4.9 | 4.9 | 4.4 | 4.4 | 3.9 | 4.4 | 4.4 | 4.4 | 4.4 |

---

## 6. Results

### 6.1 Completeness through time

![Mc through time](robustness/mc_through_time.png)

*Figure 2. Mc in moving windows of 100 events. Dotted line: the 4.4 cutoff.*

- Completeness improves clearly in the mid-1990s.
- The combined catalog mostly sits near 3.9 (authors' method) afterwards.
- For USGS alone, the authors' Mc **rises above 4.4 in a number of windows**, even after 1995, so 4.4 is not guaranteed
  complete there.

By decade (authors' method), USGS is 4.9 for the 1970s–1990s, 3.9 for the 2000s and 4.4 from 2010. The combined catalog
is 3.9 from the 1990s. The value for all combined data from 1995 is 3.9 by the authors' method, but the b-stability
method gives 4.7. Mc therefore depends on the method.

### 6.2 DBSCAN settings

![k-distance curves](clustering/k_distance.png)

*Figure 3. Sorted distance to the 3rd neighbour. Dotted line: 60 km.*

### 6.3 Spatial clusters

![DBSCAN clusters](clusters/clusters_map.png)

*Figure 4. The seven clusters of intermediate-depth events.*

Of the 518 intermediate events, 379 are in the seven clusters. DBSCAN also forms smaller groups (18 in total) that are
not analysed.

| Cluster | Approximate area | Events | Median depth (km) | 10–90 % depth (km) | Largest M | Box edge |
|---|---|---|---|---|---|---|
| 1 | Nepal–Sikkim–southern Tibet | 107 | 72.1 | 54–93 | 6.1 | not cut |
| 2 | Kashmir–Gilgit | 89 | 60.6 | 49–82 | 5.5 | west, north |
| 3 | Arunachal–Assam | 73 | 53.7 | 47–70 | 5.4 | south |
| 4 | Karakoram | 41 | 74.2 | 57–98 | 5.4 | north |
| 5 | Western Nepal–Kumaon | 32 | 64.3 | 53–90 | 5.2 | not cut |
| 6 | Kishtwar–Chamba | 27 | 62.5 | 49–80 | 5.3 | not cut |
| 7 | Southern Tibet | 10 | 87.7 | 76–104 | 5.5 | not cut |

Area names are our descriptive labels. A cluster is flagged as cut when its events come within 0.5° of a box edge; it
may continue outside the box. Clusters 2 and 4 may belong to the Hindu Kush–Pamir or Karakoram systems. Cluster 3 is
also close to the Indo-Burman corner that was removed.

![Base map with focal mechanisms](clustering/base_map.png)

*Figure 5. Epicentres by depth class, cluster outlines and the Global CMT mechanisms of intermediate-depth events. No
fault traces are drawn for this region.*

![DBSCAN by depth class](combined_usgs_isc/excluding_fixed/depth_clusters/DepthClusters_map.png)

*Figure 6. DBSCAN run separately on each depth class. With the 60 km radius, most shallow events join one very large
cluster (3,217 events). The radius was derived for intermediate events and is not meaningful for shallow ones. Some
legends cover part of the maps.*

The epicentres of intermediate events line up along an azimuth of about 115°, with 92 % of their horizontal variance on
that axis (`clustering/pca_strikes.csv`). This describes the shape of the point cloud; it is not a fitted structure.
2-D and 3-D DBSCAN give nearly the same grouping (adjusted Rand index 0.98, combined).

A depth cross-section was also produced (`DepthClusters_section.png`). It is not shown: very large depth errors stretch
its axis to ±1,000 km, and its projection line (azimuth 127°) is fixed in the code.

### 6.4 Comparison with the paper's polygons (check only)

| Paper polygon | Solved intermediate events inside | In DBSCAN cluster |
|---|---|---|
| Cluster 1 (two polygons) | 88 | all 88 in our cluster 1 |
| Cluster 2 (Udayapur) | 4 | none in any cluster |

Our cluster 1 is much larger than the paper's polygons, so containing all 88 does not show that the two have the same
boundary. The polygons played no part in the clustering.

### 6.5 Cluster robustness

**Location errors** (combined catalog). Each cluster kept at least half its events in one group in 98–100 % of Monte
Carlo runs, including with errors doubled. The median share kept together was 94–100 %. The 60 km radius is large
compared with typical errors, so this is a lenient test. With USGS alone, cluster 5 was recovered in 69 % of runs and
cluster 7 in 14 %.

**DBSCAN settings.** Share of the 16 tested settings in which a cluster keeps at least half its events together:

| Cluster | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Combined | 100 % | 81 % | 100 % | 75 % | 50 % | 100 % | 56 % |
| USGS | 56 % | 69 % | 75 % | 75 % | 25 % | 75 % | 19 % |

![DBSCAN settings grid](robustness/dbscan_grid_per_cluster.png)

*Figure 7. Share of each cluster kept in one group, for clusters 1–6 (the script plots at most six; cluster 7 is in
`dbscan_grid_per_cluster.csv`). The score does not penalise merging with neighbouring clusters, so 100 % at 90 km does
**not** show that the cluster stays separate.*

**Depth threshold** (upper limit 150 km):

| Lower limit | 40 km | 50 km | 60 km | 70 km |
|---|---|---|---|---|
| Intermediate events, combined | 518 | 266 | 146 | 75 |
| Intermediate events, USGS | 216 | 112 | 59 | 29 |
| DBSCAN groups, combined | 18 | 7 | 8 | 5 |

Raising the lower limit from 40 to 50 km removes about half of the intermediate events (252 of 518), and the cluster
picture changes substantially. `depth_threshold_sensitivity.csv` also lists a CV computed from all magnitudes,
including incomplete ones; it should not be used as a Poisson test.

### 6.6 Temporal evolution: regional

![Magnitude against time](combined_usgs_isc/excluding_fixed/Fig1_magnitude_vs_time_cumulative.png)

*Figure 8. Magnitude against time and cumulative counts (combined, solved depths, M ≥ 4.4). Sharp steps in the all-event
curve occur in late 2005 and 2015, where many shallow events follow large earthquakes (Kashmir 2005, Nepal 2015). The
intermediate curve has no comparable step.*

![Inter-event times](combined_usgs_isc/excluding_fixed/Fig2_interevent_times.png)

*Figure 9. Inter-event times: all events (grey) and intermediate events (red). Vertical streaks among all events are
bursts.*

Intermediate events, combined catalog, M ≥ 4.4:

| Period | N | Per year | 95 % interval | CV | Poisson p |
|---|---|---|---|---|---|
| 1995–1999 | 25 | 5.00 | 3.24–7.38 | 0.82 | 0.49 |
| 2000–2009 | 61 | 6.10 | 4.67–7.83 | 1.00 | 0.81 |
| 2010–2019 | 52 | 5.20 | 3.88–6.82 | 1.14 | 0.23 |
| 2020–2026 | 15 | 2.18 | 1.22–3.60 | 1.23 | 0.13 |
| **1995–2026** | **153** | **4.80** | 4.07–5.62 | 1.23 | **0.02** |
| 2005–2009 | 37 | 7.40 | | 0.99 | 0.75 |
| 2005–2026 | 104 | 4.76 | 3.89–5.76 | 1.36 | 0.001 |

![Rates by period](temporal/rates_by_decade.png)

*Figure 10. Rates by period for several thresholds. "inc." marks periods where the threshold is below Mc. Open the image
at full size to read it.*

Reading these results:

- No single period departs from Poisson timing. The long spans do. This pattern points to **differences in rate between
  periods** more than short bursts, although a non-significant test on a short period does not prove there are none.
- At M ≥ 4.9 the full span is consistent with Poisson (31 events, p = 0.89).
- Removing the 2 intermediate events in the three months after the October 2005 Kashmir earthquake leaves the result
  unchanged (p = 0.01), so they do not explain it.
- **The drop after 2020 should not be read as a real decrease.** The share of events with a solved depth falls from
  0.75 (2010–2019) to 0.45 (2020–2026). A delay in the reviewed ISC Bulletin is a likely reason, but we did not verify
  it.
- USGS alone gives lower and different rates (1.3–2.8 per year at M ≥ 4.4); its first period is flagged incomplete.

![Per-period summary](combined_usgs_isc/excluding_fixed/Fig6_temporal_evolution_summary.png)

*Figure 11. All depths: rate, Mc and b by period. In 1995–1999 the Mc of this set (4.6) is above the 4.4 cutoff. The
very low 2020–2026 Mc (2.8) reflects the changing mix of small events in the catalog and should not be read as a real
gain in detection without further checks.*

### 6.7 Temporal evolution: per cluster

Combined catalog, M ≥ 4.4 from 1995:

| Cluster | N | Per year (95 % interval) | CV | Poisson p |
|---|---|---|---|---|
| 1 | 26 | 0.82 (0.53–1.20) | 0.96 | 0.84 |
| 2 | 23 | 0.72 (0.46–1.08) | 0.97 | 0.77 |
| 3 | 22 | 0.69 (0.43–1.05) | 0.97 | 0.75 |
| 4 | 13 | 0.41 (0.22–0.70) | 0.90 | 0.86 |
| 5 | 8 | 0.25 (0.11–0.49) | 1.08 | 0.28 |
| 6 | 7 | 0.22 (0.09–0.43) | 0.54 | 0.25 |
| 7 | 2 | 0.06 (0.01–0.23) | – | – |

With the USGS catalog, clusters 1, 2 and 3 give p = 0.001, 0.025 and 0.019 on only 11, 10 and 15 events at M ≥ 4.4.
The combined catalog does not reproduce this, so we do not interpret it. (The rates and p-values in this table use only
events at or above the cutoff.)

![Cluster time series](clusters/cluster_time_series_combined.png)

*Figure 12. All intermediate events in the seven clusters, all magnitudes and years: magnitude (left, coloured by depth) and
depth with errors (right). Dense groups of small events, for example in cluster 2 around
2006–2009, are mostly below the cutoff. Below the cutoff, changes in detection cannot be separated from changes in
activity.*

### 6.8 Sequences and migration

With the paper's window (20 days, 20 km), the combined catalog has **two** candidates among intermediate events:

| Start | Events | Duration | Magnitudes | Cluster | Note |
|---|---|---|---|---|---|
| May 1991 | 3 | 15.7 days | 4.5, 4.6, 4.6 | 5 | also found in USGS alone |
| July 2007 | 3 | 14.9 days | 3.5, 4.4, 3.4 | 2 | combined catalog only |

![Sequence candidates](migration/sequence_candidates.png)

*Figure 13. Distance from the first event against time. The same two candidates repeat across the catalog and depth
variants. Open at full size to read.*

Each has only two events after the first, too few for a trend test. The fitted curves mean nothing physically here.
Other windows (combined, intermediate; number of candidates):

| Days \ km | 10 | 20 | 30 | 50 |
|---|---|---|---|---|
| 5 | 0 | 0 | 0 | 0 |
| 10 | 0 | 0 | 1 | 1 |
| 20 | 0 | 2 | 4 | 6 |
| 30 | 2 | 5 | 7 | 8 |
| 60 | 2 | 6 | 7 | 10 |

Wider windows find more groups, but we did not estimate how many would occur by chance. The many candidates in the
all-depth search are not evidence about intermediate depths.

![Along-arc time plot](combined_usgs_isc/excluding_fixed/Fig4_migration_along_arc.png)

*Figure 14. Position along the arc (azimuth 106°, from all plotted events) against time. Intermediate events are outlined
in red. We see no clear along-arc migration by eye; this is not a statistical test.*

![3-D hypocentres](combined_usgs_isc/excluding_fixed/Fig5_3D_hypocentres.png)

*Figure 15. 3-D view, M ≥ 4.4 from 1995, vertical exaggeration ×2. The depth-axis labels overlap.*

### 6.9 Magnitude–frequency distribution and b-values

![Magnitude-frequency](combined_usgs_isc/excluding_fixed/Fig3_magnitude_frequency_bvalue.png)

*Figure 16. Combined catalog from 1995.*

At M ≥ 4.4, solved depths:

| Catalog | Group | Magnitudes | N | b (maximum likelihood) | 95 % interval | b (least squares) |
|---|---|---|---|---|---|---|
| Combined | all depths | all | 1,477 | 0.91 | 0.87–0.95 | 0.85 |
| Combined | shallow | all | 1,087 | 0.79 | 0.76–0.83 | 0.82 |
| Combined | intermediate | all | 153 | 1.40 | 1.24–1.60 | 1.84 |
| Combined | all depths | mb only | 1,159 | 1.27 | 1.22–1.33 | 2.03 |
| Combined | intermediate | mb only | 140 | 1.63 | 1.45–1.84 | 2.35 |
| USGS | all depths | all | 496 | 1.05 | 0.96–1.16 | 0.81 |
| USGS | intermediate | all | 63 | 1.76 | 1.42–2.23 | 1.59 |

Per cluster (combined, M ≥ 4.4):

| Cluster | N | b | 95 % interval |
|---|---|---|---|
| 1 | 26 | 1.28 | 1.02–1.71 |
| 2 | 23 | 2.06 | 1.57–2.90 |
| 3 | 22 | 1.47 | 1.07–2.22 |
| 4–7 | 2–13 | not reported | |
| All clusters pooled | 101 | 1.39 | 1.21–1.66 |

Dependence on the cutoff, all clusters pooled:

| Cutoff | 4.2 | 4.3 | 4.4 | 4.5 | 4.6 | 4.7 | 4.8 |
|---|---|---|---|---|---|---|---|
| N | 157 | 130 | 101 | 75 | 63 | 43 | 28 |
| b | 1.19 | 1.31 | 1.39 | 1.44 | 1.74 | 1.79 | 1.76 |

![b against cutoff per cluster](clusters/cluster_bvalue_vs_cutoff.png)

*Figure 17. b against cutoff per cluster and pooled; shown only with at least 20 events.*

![b against cutoff, mb only](robustness/bvalue_vs_cutoff.png)

*Figure 18. The same test for the region and for all intermediate events, mb magnitudes only.*

Interpretation:

- If the data followed one Gutenberg–Richter law above completeness, b would stay roughly constant as the cutoff rose.
  For intermediate events it rises, so **a single b-value should not be quoted**.
- Possible causes include saturation of mb for larger events, mixed magnitude scales, incompleteness near the lower
  cutoffs and real physical differences. These data do not separate them.
- With all magnitude types, the whole region stays between about 0.8 and 1.1. With mb only it climbs much more
  steeply, partly because that restriction removes larger events listed with Mw.
- At M ≥ 4.4 the intervals for clusters 1–3 lie above 1. That describes these catalog magnitudes; it does not establish
  a physically high b. Their intervals overlap each other.

### 6.10 Depth reliability: comparison with Global CMT

26 catalog-intermediate events have a Global CMT solution.

| Date | Location (°N, °E) | Mw | CMT centroid depth (km) | Catalog depth ± error (km) |
|---|---|---|---|---|
| 2017-12-06 | 35.72, 77.56 | 5.2 | 118.1 | 74.3 ± 4.3 |
| 2009-12-06 | 35.78, 77.35 | 5.2 | 110.7 | 69.4 ± 2.6 |
| 1992-01-24 | 35.47, 74.50 | 5.5 | 103.4 | 71.9 ± 1.8 |
| 2024-02-26 | 29.68, 88.03 | 5.0 | 98.3 | 89.5 ± 5.4 |
| 2019-05-04 | 26.23, 95.72 | 5.3 | 96.4 | 85.9 ± 4.7 |
| 1996-04-01 | 31.50, 73.46 | 5.2 | 91.7 | 44.1 ± 0.6 |
| 2013-10-20 | 35.76, 77.42 | 5.1 | 89.9 | 96.8 ± 5.1 |
| 2001-07-16 | 33.01, 73.12 | 5.1 | 85.2 | 47.7 ± 2.3 |
| 2010-02-26 | 28.41, 86.73 | 5.2 | 84.5 | 74.7 ± 3.6 |
| 1996-06-09 | 28.33, 92.20 | 5.2 | 83.0 | 78.4 ± 0.9 |
| 2005-03-23 | 26.08, 95.29 | 5.0 | 79.0 | 71.5 ± 2.8 |
| 2005-02-03 | 26.12, 95.56 | 4.9 | 78.6 | 78.9 ± 2.8 |
| 2005-03-26 | 28.26, 87.93 | 4.8 | 69.6 | 77.3 ± 2.0 |
| 2012-05-11 | 26.19, 92.89 | 5.4 | 46.1 | 43.3 ± 2.5 |
| 1980-11-19 | 27.39, 88.75 | 6.3 | 44.1 | 43.5 ± 1.7 |
| 1985-08-01 | 29.16, 95.13 | 5.7 | 40.0 | 43.1 ± 1.1 |
| 1988-08-20 | 26.78, 86.61 | 6.9 | 34.7 | 58.1 ± 1.4 |
| 1987-08-09 | 29.42, 83.65 | 5.6 | 34.0 | 47.1 ± 1.5 |
| 2006-02-15 | 33.64, 81.38 | 4.9 | 30.5 | 51.3 ± 3.4 |
| 2004-02-10 | 32.74, 83.30 | 4.9 | 28.8 | 59.0 ± 9.2 |
| 2014-01-16 | 31.87, 90.28 | 5.1 | 26.9 | 46.5 ± 4.5 |
| 2009-11-26 | 35.26, 81.54 | 5.0 | 25.8 | 49.0 ± 8.6 |
| 2013-07-09 | 32.76, 78.20 | 5.0 | 25.2 | 49.9 ± 2.9 |
| 2013-10-21 | 35.34, 77.08 | 5.6 | 16.5 | 48.7 ± 4.6 |
| 1996-07-31 | 30.17, 88.18 | 5.5 | 15.0 | 46.1 ± 3.2 |
| 2017-08-23 | 35.41, 74.58 | 4.7 | 12.0 | 49.6 ± 8.8 |

- **16 of 26** (62%) have a CMT depth of at least 40 km; 10 do not.
- The median difference (catalog − CMT) is 1.7 km, but the median **size** of the difference is 20 km, and the largest is
  48 km. This is far more than most quoted catalog errors.
- The quoted errors can therefore understate the real depth uncertainty. The sample is small, contains only larger
  events, and CMT centroid depths have their own uncertainty.

Across the box, the 562 mechanisms are: 193 strike-slip, 189 normal, 111 thrust, 42 oblique/unknown, 24 normal with
strike-slip and 3 thrust with strike-slip. Among the matched ones, 481 belong to shallow events, 26 to
intermediate, 54 to uncertain and 0 to deep events, so the regional totals do not describe intermediate-depth
faulting.

---

## 7. Discussion

**Space.** The larger region gives far more intermediate-depth events (518 combined) than a single segment would, and
DBSCAN finds repeatable concentrations. Cluster 1 covers the area where the paper studied its main cluster. However,
cluster limits depend on a weakly determined radius, three clusters touch the box edge and the depth threshold changes
the picture strongly.

**Time.** Within single periods, intermediate events look random in time at these magnitudes. Differences between
periods exist in the catalogs, but changes in reporting and in the share of solved depths are plausible causes. We
cannot claim a physical change in activity.

**Sequences.** The paper reports sequences and migration from a dense local dataset with much smaller events. With global
catalogs, detection is limited to larger events and there are too few close pairs. **Our failure to find migration is not
evidence that it does not occur.**

**Depth.** A 40 km threshold does not by itself mean the earthquake is in the mantle. The crust under much of the study
area, Tibet in particular, is thicker than 40 km. *(For the final report, add a published crustal-thickness reference;
this pipeline contains no crustal model.)* The catalogs cannot separate lower-crustal from mantle events.

**Physics.** Mechanisms such as dehydration or eclogitisation, discussed by the paper, cannot be tested with these data.

---

## 8. Limitations

1. Global-catalog depths; quoted errors may understate the true uncertainty (Section 6.10).
2. Mixed magnitude scales, mostly mb among intermediate events; no conversion.
3. Completeness and the share of solved depths change with time. USGS is not complete at 4.4 in all windows.
4. Small samples: only three clusters allow even a rough b-value.
5. The settings were derived from the analysed data. The DBSCAN radius was set by the rule's upper limit.
6. Three clusters may continue beyond the box.
7. Many statistical tests without multiple-test correction.
8. No earthquake relocation.
9. DBSCAN ignores depth in the main run and can chain groups together.
10. Some columns of `clustering/dbscan_2d_vs_3d_summary.csv` (`band_share_*`, `jaccard_outline_*`) were designed for a
    single outline and are not meaningful here.
11. No active-fault traces are included for this region.

---

## 9. Conclusions

1. A reproducible pipeline now runs from public catalogs to results for a whole-Himalaya box, with settings and
   clusters derived by stated rules.
2. DBSCAN gives seven intermediate-depth clusters (107 to 10 events). The larger ones survive location-error tests, but
   all results depend on the DBSCAN settings and especially on the lower depth limit.
3. Within individual periods, intermediate-depth timing is consistent with a Poisson process. The long-term departure
   reflects rate differences that may come from the catalogs themselves.
4. The data do not allow a test of migration.
5. Intermediate-depth b-values change with the cutoff and should not be interpreted as a physical property.
6. Depth reliability is a main limitation. Better answers need local-network data, relocation and consistent magnitudes.

---

## 10. Reproducing the analysis

Python 3.12 with the packages in `requirements.txt` (numpy, pandas, scipy, matplotlib, scikit-learn, shapely, obspy,
pytest).

```bash
# downloads (only if data/himalaya/ is not already present; these take a few hours)
HIM_REGION=himalaya .venv/bin/python -m fetch.fetch_usgs_catalog
HIM_REGION=himalaya .venv/bin/python -m fetch.fetch_isc_bulletin
HIM_REGION=himalaya .venv/bin/python -m fetch.fetch_depth_type
HIM_REGION=himalaya .venv/bin/python -m catalog.build_combined_catalog

# everything else (the migration search alone takes about 10 minutes)
HIM_REGION=himalaya .venv/bin/python run_all.py
```

Global CMT solutions are downloaded by `fetch.fetch_focal_mechanisms` if the saved file is missing. Catalogs change as
agencies revise them, so a new download may not match these numbers. File checksums and package versions are in
`MANIFEST.json`; random seeds are fixed. `data/himalaya/` is not tracked by git, so it has to be downloaded or copied before rerunning.

| Output folder (under `results/himalaya/`) | Contents |
|---|---|
| `clusters/` | clusters, outlines, per-cluster statistics and b-values, paper check |
| `excluding_fixed/`, `including_fixed/` | regional figures, USGS |
| `combined_usgs_isc*/` | the same for the combined catalog, with and without flagged duplicates |
| `temporal/`, `migration/`, `clustering/` | rates, sequence search, clustering checks |
| `robustness/` | completeness, b-value, Monte Carlo, depth-threshold tests |
| `qc/`, `geology/` | catalog quality control, focal mechanisms |

---

## 11. References

*Check each entry against the original publication before submitting.*

- Michailos, K., Carpenter, N. S. & Hetényi, G. (2021). Spatio-temporal evolution of intermediate-depth seismicity
  beneath the Himalayas. *Front. Earth Sci.* 9:742700.
- Aki (1965); Utsu (1965): maximum-likelihood b-value.
- Shi & Bolt (1982): b-value uncertainty.
- Wiemer & Wyss (2000); Woessner & Wiemer (2005); Cao & Gao (2002): completeness magnitude.
- Ester, Kriegel, Sander & Xu (1996): DBSCAN.
- Garwood (1936): Poisson confidence interval.
- Zoback (1992): faulting-style classification.
- Shapiro et al. (1997): diffusion-type migration.
- Dziewonski et al. (1981); Ekström et al. (2012): Global CMT.
- Chamberlain et al. (2018): EQcorrscan.
- International Seismological Centre, *ISC Bulletin*; U.S. Geological Survey, *ANSS Comprehensive Earthquake Catalog*.
