"""Write the region's MANIFEST.json (results/ or results/<region>/): input checksums, software versions, seeds, git commit and output checksums."""
import hashlib
import json
import os
import platform
import subprocess
import time
from importlib import metadata

from region import DATA, NAME, RESULTS

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEEDS = {"seis_utils.b_bootstrap": 0, "seis_utils.mc_sliding": 0, "seis_utils.cv_poisson_test": 0,
         "seis_utils.migration_fit permutation": 0, "cluster_robustness Monte Carlo": 0}
PACKAGES = ["numpy", "pandas", "scipy", "matplotlib", "scikit-learn", "shapely", "obspy", "pytest"]


def sha(path):
    """SHA-256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def other_regions():
    """Sub-folder names that belong to another region and are left out of this region's manifest."""
    return {f[:-5] for f in os.listdir(os.path.join(HERE, "regions")) if f.endswith(".json") and f[:-5] != NAME}


def tree(root, exts):
    """Checksums of every file under root with one of the extensions, keyed by relative path."""
    out = {}
    for d, dirs, files in os.walk(os.path.join(HERE, root)):
        dirs[:] = [x for x in dirs if x not in other_regions()]
        for f in sorted(files):
            if f.endswith(exts):
                p = os.path.join(d, f)
                out[os.path.relpath(p, HERE)] = sha(p)
    return dict(sorted(out.items()))


def main():
    """Collect and write the manifest."""
    git = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True).stdout.strip()
    versions = {}
    for p in PACKAGES:
        try:
            versions[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            versions[p] = None
    m = dict(date=time.strftime("%Y-%m-%dT%H:%M:%S%z"), git_commit=git("rev-parse", "HEAD"),
             git_dirty=bool(git("status", "--porcelain", "--", "*.py")), python=platform.python_version(),
             platform=platform.platform(), packages=versions, seeds=SEEDS,
             inputs=tree(DATA, (".csv", ".txt", ".geojson")),
             outputs=tree(RESULTS, (".csv",)) | (tree("results_baseline", (".csv",)) if NAME == "himachal" else {}))
    out = os.path.join(RESULTS, "MANIFEST.json")
    json.dump(m, open(out, "w"), indent=1)
    print(f"{len(m['inputs'])} inputs, {len(m['outputs'])} outputs -> {os.path.relpath(out, HERE)}")


if __name__ == "__main__":
    main()
