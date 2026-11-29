"""Does the choice of magnitudes change the comparisons over time? (results/<region>/temporal/magnitude_sensitivity.csv)

For regions with a preferred magnitude agency (Japan: JMA). Intermediate-depth events with solved depths, combined
catalog. Versions: every event to the end of the catalog; every event to the analysis end; only events whose magnitude
comes from the preferred agency; and every event with the other agencies' mb lowered by MB_OFFSET. The offset is a
rough value from the median difference on matched events (it differs between JMA magnitude types), so the last two
versions are sensitivity checks, not corrections: one removes events, the other shifts a mixed set by one constant.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from analysis.temporal_summary import summarise
from region import DEEP_MAX, DEEP_MIN, PREFERRED_MAG_AGENCY, RESULTS
from seis_utils import (ANALYSIS_END, CATALOG_END, PARAMS, SOLVED_DEPTH, load_catalog, overlaps_incomplete,
                        split_windows)

MB_OFFSET = 0.2
OUT = os.path.join(RESULTS, "temporal")


def annual_figure(df, preferred):
    """Yearly counts above the cutoff: every magnitude and the preferred agency's only. Years from the analysis end on
    are shaded; the last year of the catalog is incomplete."""
    first, mc = PARAMS["start_year"], PARAMS["mc_cut"]
    years = range(first, CATALOG_END.year + 1)
    big = df.mag >= mc - 1e-9
    fig, ax = plt.subplots(figsize=(11, 4.2))
    ax.axvspan(ANALYSIS_END.year - 0.5, CATALOG_END.year + 0.5, color="0.93", zorder=0)
    for label, mask, color in (("all magnitudes", big, "#2a78d6"),
                               (f"{PREFERRED_MAG_AGENCY} magnitudes only", big & preferred, "#eb6834")):
        n = df[mask].time.dt.year.value_counts().reindex(years, fill_value=0)
        ax.plot(n.index, n.values, color=color, lw=2, marker="o", ms=4, label=label)
    ax.axvline(2011.19, color="0.35", ls="--", lw=1)
    top = ax.get_ylim()[1] * 1.22                       # headroom for the two notes
    ax.text(2011.35, top * 0.97, "11 March 2011", fontsize=8, va="top", color="0.25")
    ax.text(ANALYSIS_END.year - 0.35, top * 0.97, "not compared:\nno JMA magnitudes\n(2026 is a part year)",
            fontsize=8, va="top", color="0.25")
    ax.set_xlim(first - 0.7, CATALOG_END.year + 2.6); ax.set_ylim(0, top)
    ax.set_ylabel(f"Events per year, M ≥ {mc}"); ax.set_xlabel("Year"); ax.grid(alpha=0.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Intermediate depth {DEEP_MIN:g}–{DEEP_MAX:g} km, solved depths, USGS + ISC", fontsize=11, loc="left")
    ax.legend(fontsize=9, frameon=False, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "annual_counts.png"), dpi=180); plt.close(fig)


def main():
    """One row per cutoff, version and time window."""
    df, _ = load_catalog("combined", False, None, False, verbose=False)
    df = df[df.depth_type.isin(SOLVED_DEPTH) & (df.depth_class == "intermediate")]
    preferred = df.mag_source.astype(str).str.contains(PREFERRED_MAG_AGENCY)
    os.makedirs(OUT, exist_ok=True)
    annual_figure(df, preferred)
    shifted = df.copy()
    other_mb = ~preferred & (shifted.magType.astype(str).str.lower() == "mb")
    shifted.loc[other_mb, "mag"] = (shifted.loc[other_mb, "mag"] - MB_OFFSET).round(1)
    versions = [("all magnitudes, to catalog end", df, CATALOG_END),
                ("all magnitudes, to analysis end", df, ANALYSIS_END),
                (f"{PREFERRED_MAG_AGENCY} magnitudes only", df[preferred], ANALYSIS_END),
                (f"other agencies' mb lowered by {MB_OFFSET}", shifted, ANALYSIS_END)]
    start = pd.Timestamp(f"{PARAMS['start_year']}-01-01")
    split = split_windows(PARAMS["start_year"])[0][2]
    rows = []
    for thr in (PARAMS["mc_cut"], round(PARAMS["mc_cut"] + 0.5, 1)):
        for version, d, end in versions:
            windows = [("start to split", start, split), ("split to end", split, end),
                       ("2012 to end", pd.Timestamp("2012-01-01"), end), ("start to end", start, end)]
            for label, a, b in windows:
                part = d[(d.mag >= thr - 1e-9) & (d.time >= a) & (d.time < b)]
                rows.append(dict(threshold=thr, version=version, window=label, window_start=a, window_end=b,
                                 share_preferred_agency=part.mag_source.astype(str).str.contains(PREFERRED_MAG_AGENCY).mean(),
                                 includes_incomplete_period=overlaps_incomplete(a, b), **summarise(part, a, b, thr)))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "magnitude_sensitivity.csv"), index=False)
    pd.set_option("display.width", 220)
    print(t[["threshold", "version", "window", "N", "rate_per_yr", "cv_p_two_sided", "b_mle",
             "share_preferred_agency"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
