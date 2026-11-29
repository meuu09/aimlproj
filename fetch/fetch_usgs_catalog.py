"""Download a USGS ComCat CSV for the selected region (HIM_REGION, see region.py) to a new file.

Defaults (rectangle, magnitude, dates) come from regions/<name>.json. The output never overwrites an existing file
unless --force is given; if the region's standard file already exists, the default output is a ``_snapshot_v2`` copy.
The exact query is written next to the file as JSON. ComCat returns at most 20,000 events per query, so a query that
exceeds the limit is split into one query per year (a year over the limit needs a higher --minmagnitude).
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import os
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone

from region import BOX, CATALOG_END, CATALOG_START, HERE, MIN_MAG, NAME, USGS_FILE

API = "https://earthquake.usgs.gov/fdsnws/event/1/query"
DEFAULT_OUTPUT = USGS_FILE if not os.path.exists(USGS_FILE) else USGS_FILE.replace(".csv", "_snapshot_v2.csv")
_END_DAY = (datetime.fromisoformat(CATALOG_END) - timedelta(days=1)).date().isoformat()
DEFAULT_QUERY = {
    "format": "csv",
    "starttime": f"{CATALOG_START}T00:00:00",
    "endtime": f"{_END_DAY}T23:59:59",
    "minlatitude": str(BOX["lat"][0]),
    "maxlatitude": str(BOX["lat"][1]),
    "minlongitude": str(BOX["lon"][0]),
    "maxlongitude": str(BOX["lon"][1]),
    "minmagnitude": f"{MIN_MAG:g}",
    "orderby": "time",
}
EXPECTED = {"id", "time", "latitude", "longitude", "depth", "mag", "magType"}


def query_url(parameters: dict[str, str]) -> str:
    return API + "?" + urllib.parse.urlencode(parameters)


def _get(parameters: dict[str, str]) -> bytes:
    request = urllib.request.Request(query_url(parameters), headers={"User-Agent": "seismicity-research/1.0"})
    with urllib.request.urlopen(request, timeout=300) as response:
        return response.read()


def _year_chunks(start: str, end: str) -> list[tuple[str, str]]:
    """(start, end) timestamps of one query per calendar year between two ISO timestamps."""
    s, e = datetime.fromisoformat(start), datetime.fromisoformat(end)
    chunks = []
    for year in range(s.year, e.year + 1):
        a = max(s, datetime(year, 1, 1))
        b = min(e, datetime(year, 12, 31, 23, 59, 59))
        chunks.append((a.isoformat(), b.isoformat()))
    return chunks


def get_catalog(parameters: dict[str, str]) -> bytes:
    """CSV bytes for the query; split by year if USGS reports more events than one query may return."""
    try:
        return _get(parameters)
    except urllib.error.HTTPError as error:
        if error.code != 400 or "limit" not in error.read().decode("utf-8", "replace").lower():
            raise
    print("query exceeds the 20,000-event limit; downloading one year at a time")
    parts: list[bytes] = []
    for a, b in _year_chunks(parameters["starttime"], parameters["endtime"]):
        chunk = _get({**parameters, "starttime": a, "endtime": b})
        lines = chunk.splitlines(keepends=True)
        parts.append(b"".join(lines if not parts else lines[1:]))
        print(f"  {a[:4]}: {max(len(lines) - 1, 0)} events", flush=True)
    return b"".join(parts)


def fetch(output_path: str, parameters: dict[str, str], *, force: bool = False) -> int:
    if os.path.exists(output_path) and not force:
        raise FileExistsError(f"Refusing to overwrite existing file: {output_path}; pass --force to replace it")
    content = get_catalog(parameters)
    reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig")))
    if not reader.fieldnames or not EXPECTED.issubset(reader.fieldnames):
        raise ValueError("USGS response did not contain the expected ComCat CSV columns")
    count = sum(1 for _ in reader)
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "wb") as output:
        output.write(content)
    metadata = {
        "source": "USGS FDSN Event Web Service / ComCat",
        "region": NAME,
        "url": query_url(parameters),
        "parameters": parameters,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "rows": count,
    }
    with open(output_path + ".query.json", "w", encoding="utf-8") as sidecar:
        json.dump(metadata, sidecar, indent=2)
        sidecar.write("\n")
    print(f"Downloaded {count} ComCat rows to {output_path}")
    print(f"Query metadata: {output_path}.query.json")
    return count


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
    for key in ("starttime", "endtime", "minmagnitude", "minlatitude", "maxlatitude", "minlongitude", "maxlongitude"):
        parser.add_argument(f"--{key}", default=DEFAULT_QUERY[key])
    parser.add_argument("--force", action="store_true", help="allow replacing the specified output file")
    args = parser.parse_args(argv)
    parameters = {"format": "csv", "orderby": "time",
                  **{k: getattr(args, k) for k in ("starttime", "endtime", "minlatitude", "maxlatitude",
                                                   "minlongitude", "maxlongitude", "minmagnitude")}}
    fetch(args.output, parameters, force=args.force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
