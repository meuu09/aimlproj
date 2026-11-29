"""The region files in regions/ load, are consistent, and select separate data and result folders."""
import glob
import json
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAMES = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(ROOT, "regions", "*.json")))


def load(name, code):
    """Run `code` in a fresh interpreter with HIM_REGION=name (region.py reads it once, at import)."""
    env = dict(os.environ, HIM_REGION=name)
    r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True)
    return r.returncode, r.stdout.strip(), r.stderr.strip()


def test_regions_exist():
    assert {"himachal", "himalaya"} <= set(NAMES)


@pytest.mark.parametrize("name", NAMES)
def test_region_file_is_consistent(name):
    spec = json.load(open(os.path.join(ROOT, "regions", f"{name}.json"), encoding="utf-8"))
    (la0, la1), (lo0, lo1) = spec["lat"], spec["lon"]
    assert -90 <= la0 < la1 <= 90 and -180 <= lo0 < lo1 <= 180
    assert spec.get("deep_min", 40) < spec.get("deep_max", 150)
    for r in spec.get("exclude", []):
        assert set(r) == {"lat", "lon"} and len(r["lat"]) == 2 and len(r["lon"]) == 2
    for lon, lat in spec.get("towns", {}).values():
        assert lo0 <= lon <= lo1 and la0 <= lat <= la1, "a town outside the region box"
    code, out, err = load(name, "import region, seis_utils; print(region.NAME, seis_utils.DEEP_MIN, seis_utils.DEEP_MAX)")
    assert code == 0, err
    assert out.split()[0] == name


def test_himachal_keeps_the_original_paths_and_values():
    code, out, err = load("himachal", "import region as r; print(r.DATA.endswith('/data'), r.RESULTS.endswith('/results'),"
                          " r.BOX, r.DEEP_MIN, r.DEEP_MAX, r.MIN_MAG)")
    assert code == 0, err
    assert out == "True True {'lat': (31.0, 35.0), 'lon': (74.0, 79.5)} 40.0 150.0 3.0"


def test_other_regions_write_to_their_own_folders():
    code, out, err = load("himalaya", "import region as r; print(r.DATA, r.RESULTS)")
    assert code == 0, err
    data, results = out.split()
    assert data.endswith(os.path.join("data", "himalaya")) and results.endswith(os.path.join("results", "himalaya"))


def test_exclusion_rectangles():
    code, out, err = load("himalaya", "import region as r; print(r.excluded([26.5, 28.0, 26.5, 30.0], "
                          "[95.0, 95.0, 90.0, 94.5]).tolist())")
    assert code == 0, err
    assert out == "[True, False, False, False]"     # only south of 27.5N and east of 93.5E is cut


def test_unknown_region_stops_with_a_clear_message():
    code, out, err = load("atlantis", "import region")
    assert code != 0 and "atlantis" in err and "available" in err
