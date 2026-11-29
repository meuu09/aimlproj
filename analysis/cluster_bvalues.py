"""b-value against magnitude cutoff for each cluster, all clusters pooled and the whole region.

Intermediate-depth events with solved depths from the region's start year. A b-value is reported only with at least
20 events above the cutoff. A Gutenberg-Richter catalog gives a flat curve above its completeness magnitude.
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path

from region import NAME, RESULTS
from seis_utils import ANALYSIS_END, CLUSTER_POLYS, PARAMS, b_bootstrap, b_mle, load_catalog

OUT = os.path.join(RESULTS, "clusters")
CUTOFFS = np.round(PARAMS["cutoff_grid"], 1)
START, MC, MIN_N = PARAMS["start_year"], PARAMS["mc_cut"], 20
if not CLUSTER_POLYS:
    raise SystemExit("no cluster outlines: run `python -m analysis.define_clusters` first")

rows = []
for cat, label in (("usgs", "USGS"), ("combined", "USGS + ISC")):
    df, _ = load_catalog(cat, include_fixed=False, start_year=START, verbose=False)
    df = df[df.time < ANALYSIS_END]
    inter = df[df.depth_class == "intermediate"]
    xy = inter[["longitude", "latitude"]].values
    masks = [Path(p).contains_points(xy) for p in CLUSTER_POLYS]
    groups = [(f"cluster {i}", inter[m]) for i, m in enumerate(masks, 1)]
    groups += [("all clusters pooled", inter[np.logical_or.reduce(masks)]),   # union: no event counted twice
               ("all intermediate", inter),
               ("whole region, all depths", df)]
    for name, g in groups:
        for c in CUTOFFS:
            b, _, n = b_mle(g.mag.values, c)
            lo = hi = np.nan
            if n >= MIN_N:
                _, lo, hi = b_bootstrap(g.mag.values, c)
            else:
                b = np.nan
            rows.append(dict(catalog=label, group=name, cutoff=c, N=n, b_mle=b, boot95_low=lo, boot95_high=hi,
                             share_mb=(g.magType_norm[g.mag >= c] == "mb").mean() if n else np.nan))
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "cluster_bvalue_vs_cutoff.csv"), index=False)

names = list(dict.fromkeys(tab.group))
ncol = 5
fig, axs = plt.subplots(int(np.ceil(len(names) / ncol)), ncol, figsize=(16, 7), sharex=True, sharey=True)
for ax, name in zip(axs.flat, names):
    for label, color, off in (("USGS", "#c0392b", -0.012), ("USGS + ISC", "#1f3b73", 0.012)):
        d = tab[(tab.catalog == label) & (tab.group == name) & tab.b_mle.notna()]
        ax.errorbar(d.cutoff + off, d.b_mle, yerr=[d.b_mle - d.boot95_low, d.boot95_high - d.b_mle], fmt="o-",
                    ms=4, lw=1.2, capsize=2, elinewidth=0.8, color=color, label=label)
    full = tab[(tab.catalog == "USGS + ISC") & (tab.group == name)]
    ax.set_title(f"{name}\nUSGS + ISC: N = {int(full[full.cutoff == MC].N.iloc[0])} at M ≥ {MC}", fontsize=9)
    if not tab[(tab.group == name)].b_mle.notna().any():
        ax.text(0.5, 0.5, f"fewer than {MIN_N} events\nat every cutoff", transform=ax.transAxes, ha="center", fontsize=9)
    ax.axhline(1, color="0.6", ls=":", lw=0.8); ax.axvline(MC, color="0.8", lw=0.8, zorder=0); ax.grid(alpha=0.2)
for ax in axs.flat[len(names):]:
    ax.set_visible(False)
axs[0, 0].set_ylim(0.5, 4.0); axs[0, 0].legend(fontsize=8)
for ax in axs[-1]:
    ax.set_xlabel("magnitude cutoff")
for ax in axs[:, 0]:
    ax.set_ylabel("b-value (MLE)")
fig.suptitle(f"{NAME}: b-value against cutoff, solved depths from {START} (bootstrap 95 % interval; shown only with "
             f"N ≥ {MIN_N}; y-axis cut at 4)", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "cluster_bvalue_vs_cutoff.png"), dpi=170)
print(tab[tab.catalog == "USGS + ISC"].round(2).to_string(index=False))
