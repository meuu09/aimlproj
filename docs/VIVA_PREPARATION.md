# Viva preparation: plain-language guide

Read `FINAL_REPORT.md` first. Every group member should be able to explain Sections 1–3.

## The project in 30 seconds

"We took the method of a 2021 study of deeper earthquakes beneath the Himalaya, built it into a pipeline that runs on
public earthquake catalogs, and applied it to the whole Himalaya and to Northeast Japan. We asked where these
earthquakes cluster, whether their rate changes, and whether sequences move. We also tested how far the data can be
trusted. The clearest result is a higher rate at 40–150 km in Japan after March 2011. Several other apparent patterns
turned out to depend on data quality or settings."

## Words you must know

| Term | Plain meaning |
|---|---|
| Catalog | A list of earthquakes with time, location, depth and magnitude |
| USGS ComCat / ISC Bulletin | Two public catalogs. ISC collects solutions from many agencies |
| JMA | Japan Meteorological Agency |
| Intermediate depth | Usually 70–300 km. The Himalayan study uses 40–150 km |
| Solved depth / fixed depth | Computed from the recordings / set to a chosen value |
| Magnitude types (mb, ML, Mw, MD) | Different ways of measuring size; they do not give identical numbers |
| Mc (completeness magnitude) | Size above which the catalog records essentially all events |
| b-value | How the number of earthquakes falls as magnitude rises. Higher b = relatively more small ones |
| Poisson process | Events happening independently at a steady average rate |
| CV | Spread of waiting times divided by their average. About 1 is consistent with Poisson; above 1 suggests bunching |
| p-value | How unusual the data would be if the tested idea (here, Poisson timing) were true. A large value does **not** prove the idea |
| Declustering | Removing aftershocks and similar dependent events |
| DBSCAN / HDBSCAN | Methods that group nearby points and leave isolated ones out |
| Jaccard score | Overlap of two groups: 1 identical, 0 nothing shared |
| Focal mechanism / CMT | How the fault moved; the Global CMT also gives an independent type of depth estimate |
| Subduction zone | Where one tectonic plate sinks beneath another |

## Likely questions

### Data

**Why two catalogs?** USGS alone has few events with computed depths. ISC adds many solutions from other agencies,
including JMA for Japan.

**How did you avoid counting an earthquake twice?** One-to-one matching within 20 s and 100 km. Remaining suspected
duplicates are flagged, and we repeat the analysis without them.

**Why only M ≥ 3 from ISC for Japan?** The full download was too large for the project. It means we do not use the very
small events a local network records.

**Why JMA magnitudes first?** They cover most of the Japanese events (94.6 %), which gives the most consistent choice
available. Many have no type label, so we do not claim which scale they are.

**Why do your Japan comparisons stop in 2024?** Our data has no JMA magnitude afterwards. Other agencies' magnitudes
were usually higher on matched events, and the yearly count above the cutoff jumps in 2025.

**Why require the whole error bar inside the depth range?** So that an event is not called intermediate when its error
allows it to be shallow. It also excludes some real intermediate events.

**Does 40 km mean the mantle?** No. The crust is thicker than 40 km under much of the Himalayan region and Tibet.

### Methods

**Why did the start year differ from your rule in Japan?** The rule gave 2015 only because of the incomplete period after
the 2011 earthquake. We started in 1990, kept all events, flagged March–December 2011 and recorded the exception.

**Why did you use HDBSCAN for Japan but DBSCAN for the Himalaya?** With the same radius rule, DBSCAN put 96–97 % of
Japan's clustered events in one group, because activity along the sinking plate is nearly continuous.

**Did you tune HDBSCAN to get good results?** No. One stated rule chose the size setting for both depth ranges. We did not
change it after the robustness tests came out poorly.

**Why not decluster?** We did not. So rates and timing include aftershocks. This is a main limitation, especially around
2011.

### Results

**What is your strongest result?** At 40–150 km in Japan the rate is higher after March 2011: about 113 → 200 events per
year at M ≥ 3.9, and similar under three magnitude treatments.

**Did the Tohoku earthquake cause it?** It is a plausible explanation, but we did not test cause. We would need
declustering and to separate plate-interface events from those inside the sinking plate.

**Did the rate fall at 70–300 km?** We cannot say. The fall is about 23 % with all magnitudes to 2024 and about 2 % with
JMA magnitudes only.

**Did you find migration?** No convincing evidence in either region. That is **not** proof that there is none. The
Himalaya has too few events; Japan has overlapping candidates and no estimate of how many appear by chance.

**Why are your Japanese clusters "exploratory"?** Most change a lot when locations are shifted within their errors.
Part of that comes from how our test counts events, which we report.

**Is the b-value different between the regions?** The numbers differ (1.39 and 0.95 at M ≥ 4.4), but the magnitude scales
differ too. We make no physical claim.

**Why do your results differ from the paper?** Different data, area, years and smallest detectable earthquake. The paper
used a denser local dataset. Ours cannot reproduce its numbers and was not expected to.

### Honesty and checking

**How do you know the code is right?** Automatic tests on fixed examples and data-consistency checks, saved settings and
file checksums, and review of the outputs. Tests do not prove every scientific choice is right.

**Did you find mistakes?** Yes. The focal-mechanism download kept only the first page of results. We fixed it, made it
fail if incomplete, and corrected the Himalaya numbers (from 6 of 9 to 16 of 26 depth agreements).

**What would you do next?** Local catalogs with consistent magnitudes, relocation, declustering, a chance model for
sequences, and clustering that follows the slab in three dimensions.

## Do not say

| Avoid | Say instead |
|---|---|
| "We proved Tohoku triggered the deep earthquakes." | "The 40–150 km rate is higher afterwards; we did not test the cause." |
| "The 70–300 km rate decreased." | "The change is unresolved." |
| "There is no migration." | "We found no convincing evidence with this method." |
| "p > 0.05, so the earthquakes are random." | "The data are consistent with random timing; that is not proof." |
| "Japan has 12 times more earthquakes." | "Japan has many more qualifying events, but the magnitude scales differ." |
| "Our clusters are geological structures." | "They are groupings of catalog locations, mostly exploratory." |
| "We reproduced the paper's results." | "We applied its methods to different public data." |
| "We used machine learning to detect earthquakes." | "We used clustering algorithms on existing catalogs." Check before the viva what your course expects: this pipeline does no waveform-based detection |

## Who explains what (suggested for seven members; edit as needed)

| Member | Part |
|---|---|
| 1 | Background, objective, the reference paper |
| 2 | Data sources, matching, magnitudes |
| 3 | Depth classes, completeness, settings |
| 4 | Himalaya results |
| 5 | Japan: clustering and stability |
| 6 | Japan: time, magnitude sensitivity, sequences |
| 7 | Comparison, limitations, conclusions |
