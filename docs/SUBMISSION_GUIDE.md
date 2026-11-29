# Submission guide

## What is in the package

| File in `docs/submission/` | Use |
|---|---|
| `Final_Report.pdf` | **Main report** (7 pages): both regions and the comparison |
| `Final_Report.docx` | Editable copy, for names or a course template. Check the layout after editing |
| `Himalaya_Detailed_Report.pdf` | Appendix: all Himalaya methods and results |
| `Japan_Detailed_Report.pdf` | Appendix: all Japan methods and results |
| `Presentation.pptx` | 15 slides with speaker notes |
| `Viva_Preparation.pdf` | For the group only. **Not part of the submission** |

Text sources: `docs/FINAL_REPORT.md`, `docs/VIVA_PREPARATION.md`, `results/himalaya/HIMALAYA_REPORT.md`,
`results/japan/JAPAN_REPORT.md`. The PDFs, Word file and slides are separate copies: **editing a text source does not
update them.** The older Himachal–Kashmir work is described in the repository `README.md` and is not part of this report.

## What we can and cannot claim

| Strength | Statement |
|---|---|
| **Solid within these catalogs** | Japan at 40–150 km has a higher rate after March 2011, under three magnitude treatments |
| **Solid** | Japan has far more qualifying intermediate-depth events than the Himalaya |
| **Solid** | Changes in the catalogs can create false changes through time |
| **Depends on choices** | Cluster numbers and boundaries, especially in Japan and when depth limits change |
| **Unresolved** | Whether the 70–300 km rate in Japan changed; any rate change in the Himalaya; physical meaning of b-values |
| **Not established** | The cause of the Japanese increase; presence or absence of migration |

## To do before submitting

- [ ] Add names, roll numbers, course code and instructor: report title area **and** the first slide.
- [ ] Read the assignment sheet: format, page limit, template, deadline, and whether the course expects a machine
      learning part. This pipeline uses clustering (DBSCAN, HDBSCAN) but no waveform-based detection such as
      EQTransformer.
- [ ] Check every reference against the original publication.
- [ ] Add a published crustal-thickness reference for the statement that 40 km may still be crust.
- [ ] Check the Japan cross-section line direction (azimuth 200°, an approximate choice), or leave the figure out.
- [ ] Have each member read the final report and prepare their part (`Viva_Preparation.pdf`).
- [ ] Follow your course's rules on declaring the use of AI tools.
- [ ] Open the slides in the software you will present with, and rehearse the timing.

## Data and files that are not in git

| Not in git | Why | What to do |
|---|---|---|
| `data/himalaya/` (about 40 MB), `data/japan/` (about 200 MB) | Large downloads | Share a copy within the group if someone needs to rerun. A new download may differ |
| Japan per-event tables (`sequence_candidates_20d_20km.csv`, `events_with_clusters.csv`, `catalog_M*.csv`) | Up to 314 MB each; the pipeline recreates them | Rerun the pipeline with the data |

## Rerunning

```bash
HIM_REGION=himalaya     .venv/bin/python run_all.py
HIM_REGION=japan        .venv/bin/python run_all.py   # about 2 hours
HIM_REGION=japan_40_150 .venv/bin/python run_all.py   # about 6.5 hours; needs several GB of free memory
```

Close memory-heavy applications first and run long jobs in a normal terminal.
