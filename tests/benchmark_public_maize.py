"""Rebuild pinned public maize data and independently check group-adjusted HC1 fits."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time
import urllib.error
import urllib.request

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from maize_example import prepare
from stress import fit

COMMIT = "ddf839ada45b668d821a8e324d477f7fc54a6e71"
FILES = {
    "mdp_traits.txt": "644ead8d53f237d2576e30cf686c434c04cb3687c3379fb7468074a16d2b8ebd",
    "mdp_genotype_test.hmp.txt": "871f756621f97cf0a7d6d98969c9b261785458ca401de7f74bf601444c03476a",
}


def download(url):
    """Retry transient HTTP failures only, before any checks on the source data."""
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                return response.read()
        except urllib.error.HTTPError as error:
            error.close()
            if error.code not in (502, 503, 504) or attempt == 3:
                raise
            delay = 2 ** (attempt + 1)
            print(f"HTTP {error.code} fetching {url}, retrying in {delay}s", file=sys.stderr)
            time.sleep(delay)


def benchmark(source_dir=None):
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for name, digest in FILES.items():
            if source_dir:
                data = (source_dir/name).read_bytes()
            else:
                url = f"https://raw.githubusercontent.com/jiabowang/GAPIT/{COMMIT}/Documents/{name}"
                data = download(url)
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Source checksum mismatch: " + name)
            (work/name).write_bytes(data)
        rebuilt = work/"maize.csv"
        prepare(work/"mdp_traits.txt", work/"mdp_genotype_test.hmp.txt", rebuilt)
        with rebuilt.open() as stream:
            rows = list(csv.DictReader(stream))
        with (ROOT/"maize.csv").open() as stream:
            expected = list(csv.DictReader(stream))
        if len(rows) != 279 or rows != expected:
            raise ValueError("Rebuilt maize samples, groups, phenotypes or genotypes changed")
        groups = np.array([r["group"] for r in rows])
        y = np.array([float(r["trait"]) for r in rows])
        results = {}
        for marker, expected_n in zip(list(rows[0])[3:], (273, 268, 274)):
            dosage = np.array([float(r[marker]) for r in rows])
            keep = np.isfinite(dosage) & np.isfinite(y)
            g, x, outcome = groups[keep], dosage[keep], y[keep]
            result = fit(g, x, outcome)
            # Independent full dummy-variable OLS and sandwich covariance oracle.
            design = np.column_stack([*(g == level for level in np.unique(g)), x]).astype(float)
            beta = np.linalg.lstsq(design, outcome, rcond=None)[0]
            residual = outcome-design@beta
            bread = np.linalg.inv(design.T@design)
            scores = design*residual[:, None]
            covariance = bread@(scores.T@scores)@bread*len(x)/(len(x)-design.shape[1])
            se = np.sqrt(covariance[-1, -1])
            if result["status"] != "ok" or result["n"] != expected_n:
                raise ValueError("Unexpected fit status or sample count: " + marker)
            np.testing.assert_allclose([result["beta"], result["se"]], [beta[-1], se], rtol=1e-9, atol=1e-10)
            results[marker] = dict(n=len(x), beta=result["beta"], se=result["se"])
        return dict(source_commit=COMMIT, sha256=FILES, samples=len(rows), results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Use checksum-verified local GAPIT files")
    args = parser.parse_args()
    print(json.dumps(benchmark(args.source_dir), indent=2))
