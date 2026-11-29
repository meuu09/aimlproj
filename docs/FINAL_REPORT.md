# Temporal evolution of intermediate-depth seismicity: the Himalaya and Northeast Japan

**IIT Roorkee group assignment, topic 4**

*Add group member names, roll numbers, course code and instructor here before submitting.*

---

## Abstract

We rebuilt the earthquake-catalog analysis of Michailos, Carpenter & Hetényi (2021) as a reproducible pipeline and
applied it to two much larger areas using public data from the USGS ComCat and the ISC Bulletin: the whole Himalaya
(26–36° N, 73–96° E) and Northeast Japan (35–45° N, 138–146° E). In the Himalaya we find 518 intermediate-depth
(40–150 km) events with solved depths and seven spatial clusters. Within individual periods their timing is consistent
with a random (Poisson) process at magnitude 4.4 and above; the catalogs do not allow a physical interpretation of the
differences between periods, or a test of migration. Northeast Japan has far more data. There, the rate at 40–150 km is
clearly higher after March 2011 under every magnitude treatment we tested. At 70–300 km the data do not resolve whether
the rate changed. Spatial clusters in Japan are mostly unstable, and neither depth range gives convincing evidence of
migration. A main lesson is that catalog changes, such as a change of magnitude source or of the share of computed
depths, can look like changes in the Earth.

---

## 1. Background and objective

Most earthquakes are shallow. In some places they also occur much deeper, where rock would be expected to deform
slowly rather than break. Beneath the Himalaya, Michailos et al. (2021) studied how such intermediate-depth earthquakes
are arranged in space and time, using a local dataset. Japan, where one plate sinks beneath another, has abundant
earthquakes at these depths.

**Objective.** Using public catalogs, ask for each region:

1. Do intermediate-depth earthquakes cluster in space?
2. Does their rate change through time, and is their timing random?
3. Do they occur in sequences, and do sequences migrate?
4. What do their magnitude statistics (b-value) look like?
5. **How much do the catalogs limit each answer?**

**This is not a reproduction of the paper's numbers.** Our data, area, period and detection level differ. We apply the
paper's methods and add checks on how reliable each result is.

---

## 2. Data

| | Himalaya | Northeast Japan |
|---|---|---|
| Area | 26–36° N, 73–96° E, without the Indo-Burman corner | 35–45° N, 138–146° E |
| Approximate box area | 2.4 million km² (before removing the corner) | 0.76 million km² |
| USGS events (M ≥ 3) | 6,924 | 21,945 |
| ISC Bulletin events | 21,834 (all magnitudes) | 120,927 (M ≥ 3 request) |
| Combined catalog | 20,631 | 119,554 |
| Main magnitudes | mb, ML, Mw, MD; USGS value kept for matched events | JMA first (94.6 %) |
| Period downloaded | 1970 – Nov 2026 | 1970 – Nov 2026 |
| Period compared over time | from 1995 to Nov 2026 | 1990 – 31 Dec 2024 |

Matching: one USGS event to one ISC event within 20 s and 100 km. Global CMT solutions are used only to check depths
and describe faulting.

---

## 3. Method

```
download → combine USGS + ISC → derive settings from the data → define clusters
        → space, time, sequences, b-values → robustness tests → automatic checks
```

| Step | What we do |
|---|---|
| Depth class | An event is intermediate only if its depth **and error bar** lie inside the range. By default only depths that were computed (not fixed by an analyst) are used |
| Completeness (Mc) | Smallest magnitude the catalog records reliably: the authors' maximum-curvature method plus 0.4 |
| Clusters | **Himalaya: DBSCAN. Japan: HDBSCAN**, because DBSCAN put 96–97 % of clustered Japanese events in one group |
| Time | Rates with 95 % intervals; the spread of waiting times compared with a random (Poisson) process |
| Sequences | The paper's rule: within 20 days and 20 km, at least 3 events; test for outward movement |
| b-value | Maximum-likelihood estimate with bootstrap intervals, at several cutoffs |
| Robustness | Shift locations within errors; change cluster settings, depth limits, cutoffs, catalog variants and, for Japan, magnitude sources |

Settings and their rules are saved in each region's `params.json`.

| Setting | Himalaya | Japan |
|---|---|---|
| Intermediate depth | 40–150 km | 70–300 km (main), 40–150 km (comparison) |
| Mc cutoff | 4.4 | 3.9 |
| Start year | 1995 | 1990 (stated exception to the rule, which gave 2015 because of 2011) |
| Cluster setting | radius 60 km, minimum 4 events (the radius hit the rule's upper limit) | minimum size 3 % / 2 % of events |

---

## 4. Results: Himalaya

Full detail: [`results/himalaya/HIMALAYA_REPORT.md`](../results/himalaya/HIMALAYA_REPORT.md).

![Himalaya clusters](../results/himalaya/clusters/clusters_map.png)

*Figure 1. Seven DBSCAN clusters of intermediate-depth events.*

- **Space.** 518 intermediate events; 379 fall in seven clusters (107 down to 10 events). Three clusters reach the box
  edge. The larger ones are more stable to changed settings than the smaller ones. The location-error test is lenient
  (it does not penalise merging).
- **Depth sensitivity.** Raising the lower limit from 40 to 50 km removes about half of the events (518 → 266).
- **Time.** At M ≥ 4.4, no single decade departs from Poisson timing, but 1995–2026 as a whole does (p = 0.02), which
  reflects rate differences between periods. The low rate after 2020 should **not** be read as real: the share of events
  with computed depths also falls.
- **Sequences.** Only two three-event candidates; too small to test migration.
- **b-value.** It rises from 1.19 to 1.76 as the cutoff rises (pooled clusters), so no single value is justified.
- **Depth check.** Global CMT depths are also 40 km or more for **16 of 26** intermediate events; the median size of the
  difference is about 20 km.

---

## 5. Results: Northeast Japan

Full detail: [`results/japan/JAPAN_REPORT.md`](../results/japan/JAPAN_REPORT.md).

![Japan clusters](../results/japan/clusters/clusters_map.png)

*Figure 2. HDBSCAN groups, 70–300 km (exploratory).*

- **Space.** 6,887 intermediate events at 70–300 km and 28,661 at 40–150 km, forming nearly continuous bands. HDBSCAN
  gives 7 and 10 groups. In the location-error test only the deep north-western group (median depth 238 km) is stable at
  70–300 km; at 40–150 km three groups do reasonably well. All per-cluster results are exploratory.
- **A data problem we found.** The combined catalog has no JMA magnitude after 2024, and the count of events above the
  cutoff jumps in 2025. Comparisons over time therefore end on 31 December 2024.

![Japan yearly counts, 40-150 km](../results/japan_40_150/temporal/annual_counts.png)

*Figure 3. Yearly counts at 40–150 km, M ≥ 3.9.*

![Japan yearly counts, 70-300 km](../results/japan/temporal/annual_counts.png)

*Figure 4. Yearly counts at 70–300 km, M ≥ 3.9.*

Events per year at M ≥ 3.9, before → from 11 March 2011:

| Magnitude treatment | 70–300 km | 40–150 km |
|---|---|---|
| All magnitudes, to 2024 (main) | 46.6 → 35.8 | 112.8 → 200.2 |
| JMA only | 35.4 → 34.7 | 106.1 → 196.9 |
| Other agencies' mb − 0.2 | 43.7 → 35.7 | 110.8 → 200.1 |

- **40–150 km:** the increase holds in every version, and also for 2012–2024 alone. It is concentrated in some places.
  Effects of the 2011 Tohoku earthquake are a plausible explanation, **but we did not test the cause**.
- **70–300 km:** **unresolved.** The apparent fall almost disappears with JMA magnitudes only.
- **Timing.** Poisson timing is rejected at 40–150 km before and after. At 70–300 km the answer depends on the period,
  cutoff and magnitude treatment. No declustering was applied.
- **Sequences.** Many overlapping candidates; 10 % (70–300) and 6.5 % (40–150) of testable ones have a distance–time
  trend at p < 0.05. They share events and we have no chance estimate: **no convincing evidence of migration**.
- **b-value.** 0.82–0.99 (70–300) and 0.82–0.91 (40–150) across cutoffs 3.7–4.3; quote with the cutoff.
- **Depth check.** CMT depths also reach the lower limit for 90 % (181 of 200) and 86 % (710 of 828).

---

## 6. Comparing the two regions

**Raw counts and rates from the main runs must not be compared.** Area, completeness, magnitude scales, years and
clustering methods differ. The table below matches what can be matched: depth 40–150 km, solved depths, M ≥ 4.4,
1995–2024.

| | Himalaya | Northeast Japan |
|---|---|---|
| Events | 150 | 1,780 |
| Per year (95 %) | 5.0 (4.2–5.9) | 59.3 (56.6–62.2) |
| Poisson timing p | 0.061 | < 0.001 |
| b at M ≥ 4.4 (± σ) | 1.39 ± 0.11 | 0.95 ± 0.02 |
| Magnitude types in this sample | 91 % mb, 9 % Mw | about 98 % JMA-type labels |
| Median depth error (all intermediate events, km) | 7.1 | 2.5 |

How to read it:

- **Abundance.** Japan has many more qualifying events in a box about one third the size. This is a robust qualitative
  difference. **Do not quote an exact ratio:** "M 4.4" in mb and in JMA magnitudes are not the same size of earthquake.
- **Timing.** With 150 events, the Himalaya has much less power to detect departures from random timing. Japan's sample
  includes the 2011 period, without declustering. The two p-values therefore do not show that the physics differs.
- **b-values.** The difference may largely reflect magnitude scales (the Himalayan values come mostly from mb and change
  strongly with the cutoff). **It is not evidence of a physical difference.**
- **Depth quality.** Quoted depth errors are smaller in Japan, and CMT checks support more of its classifications. The
  checks use different samples and agencies.

| What was possible | Himalaya | Japan |
|---|---|---|
| Rate trend | Not reliable (changing catalog) | Resolved at 40–150 km only |
| Stable spatial groups | Partly (settings matter) | Few |
| Migration test | Too few events | Many events, but no valid chance estimate |

---

## 7. What we learned about the data

1. **A change in magnitude source can create a false change in rate** (Japan, 2025–2026).
2. **A change in the share of computed depths can do the same** (Himalaya after 2020; USGS-only data in Japan).
3. **A successful run is not a correct result.** The focal-mechanism download ran without errors but kept only the
   first page of results, in both regions. Reviewing the outputs caught it; the code now fails if the file is incomplete.
4. **A clustering method must suit the data.** The same DBSCAN rule that gave seven Himalayan clusters merged Japan into
   one.
5. **A robustness score can flatter a result.** "Half of a cluster stays together" also passes when clusters merge; the
   Jaccard overlap score does not.

---

## 8. Limitations

- Global catalogs and bulletins; no waveform picking, no relocation.
- Mixed magnitude scales with no conversion; unlabelled JMA magnitudes; ISC limited to M ≥ 3 for Japan.
- Changing completeness and depth quality through time.
- Clusters depend on settings, depth limits and box edges.
- No declustering; no chance model for sequences; no correction for many statistical tests.
- Analysis settings come from the data they are applied to.
- 40 km is not by itself "in the mantle", especially beneath the thick Himalayan and Tibetan crust. *(Add a published
  crustal-thickness reference; the pipeline has no crustal model.)*
- The physical mechanisms discussed in the literature are not tested here.

---

## 9. Conclusions

1. A single configurable pipeline produces results for both regions from public catalogs, with automatic checks.
2. **Himalaya:** seven spatial concentrations; timing within single periods is consistent with randomness; rate changes
   and migration cannot be established.
3. **Japan:** a robust higher rate at 40–150 km after March 2011; no resolved change at 70–300 km; mostly unstable
   clusters; no convincing migration.
4. The regions differ clearly in the amount and quality of catalog data. These catalogs do not support claims about
   physical differences in rates or b-values.
5. **Next steps:** local-network catalogs with consistent magnitudes, earthquake relocation, declustering, a space–time
   chance model for sequences, and clustering that uses depth along the slab.

---

## 10. Reproducibility

Code is in this repository. Region settings are in `regions/`. Each results folder holds a run log, `params.json` and a
`MANIFEST.json` with file checksums and package versions. Downloaded Himalaya and Japan data (`data/himalaya/`,
`data/japan/`) are not in git; share them separately or download again. A new download may differ, because agencies
revise their catalogs.

```bash
HIM_REGION=himalaya     .venv/bin/python run_all.py
HIM_REGION=japan        .venv/bin/python run_all.py
HIM_REGION=japan_40_150 .venv/bin/python run_all.py
```

## References

*Check each against the original publication before submitting.*

1. Michailos, K., Carpenter, N. S. & Hetényi, G. (2021). Spatio-temporal evolution of intermediate-depth seismicity
   beneath the Himalayas. *Front. Earth Sci.* 9:742700.
2. Authors' code: https://github.com/kemichai/Him_ides (commit `33acd38`).
3. Ester et al. (1996), DBSCAN; Campello, Moulavi & Sander (2013), HDBSCAN.
4. Aki (1965) and Utsu (1965), b-value; Wiemer & Wyss (2000), completeness.
5. Garwood (1936), Poisson interval; Hubert & Arabie (1985), adjusted Rand index.
6. Dziewonski et al. (1981) and Ekström et al. (2012), Global CMT.
7. International Seismological Centre, *ISC Bulletin*; U.S. Geological Survey, *ANSS Comprehensive Earthquake Catalog*.
