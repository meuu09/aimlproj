"""Study-region settings. Choose a region with the environment variable HIM_REGION (default: himachal).

A region is one JSON file in regions/<name>.json, so a new study area (for example Japan) needs no code change:

  lat, lon                 [min, max] of the download rectangle (degrees)
  exclude                  rectangles cut after download, {"lat": [min|null, max|null], "lon": [...]}
  min_mag                  smallest magnitude downloaded
  isc_min_mag              if set, ISC magnitude filter on the request, and smallest magnitude of an ISC-only event
  catalog_start/_end       first day and (exclusive) last day of the catalogs, "YYYY-MM-DD"
  deep_min, deep_max       depth bounds (km) of the "intermediate" class
  solved_depth_types       USGS depth-type flags that count as a determined (not analyst-fixed) depth
  trusted_depth_agencies   ISC agencies whose free-depth solutions are trusted, best first
  magnitude_priority       [[type, agency|null], ...] preferred magnitude of an ISC event, best first
  preferred_magnitude_agency  if set, this ISC agency's magnitude also replaces the USGS one on matched events
  cluster_method           "dbscan" (default) or "hdbscan" (for a continuous slab, where DBSCAN chains everything)
  start_year               if set, replaces the derived first year of the complete catalog (give start_year_reason)
  split_date               if set, temporal results are also reported before and from this time
  incomplete_period        [first, end) known to be incomplete at the cutoff; periods overlapping it are flagged
  towns                    {name: [lon, lat]} drawn on maps for orientation
  profile_azimuth          strike of the arc (degrees) for the along-arc depth section
  data_dir, results_dir    folders (default data/<name>, results/<name>)
  usgs_file                USGS CSV name (default usgs_<name>_M<min_mag>plus_<start>-<end>.csv)
  description              free text

Everything not listed falls back to the defaults below. Nothing of another region is overwritten.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = os.environ.get("HIM_REGION", "himachal")
_FILE = os.path.join(HERE, "regions", f"{NAME}.json")
if not os.path.exists(_FILE):
    _known = sorted(f[:-5] for f in os.listdir(os.path.join(HERE, "regions")) if f.endswith(".json"))
    raise SystemExit(f"HIM_REGION={NAME!r} has no regions/{NAME}.json; available: {_known}")
with open(_FILE, encoding="utf-8") as _f:
    _R = json.load(_f)

_DEFAULTS = dict(exclude=[], min_mag=3.0, catalog_start="1970-01-01", catalog_end="2026-11-15", deep_min=40.0,
                 deep_max=150.0, trusted_depth_agencies=["ISC-EHB", "ISC", "NEIC"],
                 solved_depth_types=["from location", "constrained by depth phases"],
                 magnitude_priority=[["Mw", None], ["MW", None], ["mb", "ISC"], ["mb", "NEIC"], ["mb", None],
                                     ["ML", None], ["MS", None], ["Ms", None]], towns={})
for _k, _v in _DEFAULTS.items():
    _R.setdefault(_k, _v)
for _k in ("lat", "lon"):
    if _k not in _R:
        raise SystemExit(f"{_FILE} must define {_k}")

BOX = dict(lat=tuple(_R["lat"]), lon=tuple(_R["lon"]))
EXCLUDE = _R["exclude"]
MIN_MAG = float(_R["min_mag"])
ISC_MIN_MAG = float(_R["isc_min_mag"]) if _R.get("isc_min_mag") is not None else None
CATALOG_START, CATALOG_END = _R["catalog_start"], _R["catalog_end"]
DEEP_MIN, DEEP_MAX = float(_R["deep_min"]), float(_R["deep_max"])
SOLVED_DEPTH_TYPES = tuple(_R["solved_depth_types"])
TRUSTED_DEPTH_AGENCIES = list(_R["trusted_depth_agencies"])
MAGNITUDE_PRIORITY = [tuple(x) for x in _R["magnitude_priority"]]
PREFERRED_MAG_AGENCY = _R.get("preferred_magnitude_agency")
CLUSTER_METHOD = _R.get("cluster_method", "dbscan")
START_YEAR_OVERRIDE, START_YEAR_REASON = _R.get("start_year"), _R.get("start_year_reason")
SPLIT_DATE, INCOMPLETE_PERIOD = _R.get("split_date"), _R.get("incomplete_period")
# last day (exclusive) used for comparisons over time: rates, Poisson tests, b-values. Maps and clusters use all years.
ANALYSIS_END = _R.get("analysis_end", _R["catalog_end"])
TOWNS = {k: tuple(v) for k, v in _R["towns"].items()}
PROFILE_AZ = float(_R.get("profile_azimuth", 127.0))      # default: NW-SE strike of the Himalaya
DESCRIPTION = _R.get("description", "")
DATA = os.path.join(HERE, _R.get("data_dir", os.path.join("data", NAME)))
RESULTS = os.path.join(HERE, _R.get("results_dir", os.path.join("results", NAME)))
USGS_FILE = os.path.join(DATA, _R.get(
    "usgs_file", f"usgs_{NAME}_M{MIN_MAG:g}plus_{CATALOG_START[:4]}-{CATALOG_END[:4]}.csv"))


def excluded(lat, lon):
    """Boolean array: True where a point lies inside one of the EXCLUDE rectangles."""
    import numpy as np
    lat, lon = np.asarray(lat, dtype=float), np.asarray(lon, dtype=float)
    out = np.zeros(lat.shape, dtype=bool)
    for r in EXCLUDE:
        m = np.ones(lat.shape, dtype=bool)
        for arr, (lo, hi) in ((lat, r["lat"]), (lon, r["lon"])):
            if lo is not None:
                m &= arr >= lo
            if hi is not None:
                m &= arr <= hi
        out |= m
    return out
