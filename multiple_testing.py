"""Disk-backed exact-P corrections with atomic, non-overwriting publication."""
import csv
import json
import os
import sqlite3
import tempfile
from decimal import Decimal, MIN_EMIN, Underflow, localcontext
from pathlib import Path
from io_utils import association_header, additive_records


class _Seen:
    def __init__(self, db):
        self.db = db
        db.execute("CREATE TABLE seen (key TEXT PRIMARY KEY, line INTEGER)")

    def __contains__(self, key):
        return self.db.execute("SELECT 1 FROM seen WHERE key=?", (json.dumps(key),)).fetchone() is not None

    def __getitem__(self, key):
        return self.db.execute("SELECT line FROM seen WHERE key=?", (json.dumps(key),)).fetchone()[0]

    def __setitem__(self, key, value):
        self.db.execute("INSERT INTO seen VALUES (?, ?)", (json.dumps(key), value))


def adjust(
    source: str | Path, output: str | Path, alpha: float | Decimal = .05
) -> dict[str, int | str]:
    """Publish Bonferroni and BH adjustments without overwriting an existing output."""
    alpha = Decimal(str(alpha))
    if not alpha.is_finite() or not 0 < alpha < 1:
        raise ValueError("Alpha must be between 0 and 1")
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise ValueError("Adjusted output already exists")
    added = ["P_BONFERRONI", "P_BH"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".correction-", dir=output.parent) as directory:
        temporary = Path(directory)
        db = sqlite3.connect(temporary / "sort.sqlite")
        try:
            db.execute("PRAGMA temp_store=FILE")
            db.execute("PRAGMA cache_size=-2048")
            db.create_collation("DECIMAL", lambda a, b: (Decimal(a) > Decimal(b)) - (Decimal(a) < Decimal(b)))
            db.execute("CREATE TABLE tests (id INTEGER PRIMARY KEY, row TEXT, p TEXT, bonf TEXT, bh TEXT)")
            seen = _Seen(db)
            total = count = 0
            with Path(source).open(encoding="utf-8-sig") as stream:
                header = association_header(stream)
                if set(added).intersection(header):
                    raise ValueError("Input already contains correction columns")
                for index, (row, p) in enumerate(additive_records(stream, header, exact=True, seen=seen)):
                    db.execute("INSERT INTO tests VALUES (?, ?, ?, NULL, NULL)",
                               (index, json.dumps([row[field] for field in header]), None if p is None else str(p)))
                    total += 1
                    count += p is not None
            if not count:
                raise ValueError("No valid ADD tests for multiple testing")
            db.execute("CREATE INDEX sorted_p ON tests(p COLLATE DECIMAL DESC)")
            bonf_hits = bh_hits = 0
            with localcontext() as context:
                context.prec = 50
                context.Emin = MIN_EMIN
                context.traps[Underflow] = True
                previous = Decimal(1)
                rank = count
                for index, token in db.execute("SELECT id, p FROM tests WHERE p IS NOT NULL ORDER BY p COLLATE DECIMAL DESC"):
                    p = Decimal(token)
                    previous = min(previous, p * count / rank)
                    bonf = min(Decimal(1), p * count)
                    db.execute("UPDATE tests SET bonf=?, bh=? WHERE id=?", (str(bonf), str(previous), index))
                    bonf_hits += bonf <= alpha
                    bh_hits += previous <= alpha
                    rank -= 1
                cutoff = str(alpha / count)
            staged = temporary / "result.tsv"
            with staged.open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow([*header, *added])
                for row, bonf, bh in db.execute("SELECT row, bonf, bh FROM tests ORDER BY id"):
                    writer.writerow([*json.loads(row), bonf or "NA", bh or "NA"])
                stream.flush()
                os.fsync(stream.fileno())
            # Same-filesystem hard link publishes only a complete file and never overwrites.
            os.link(staged, output)
        except Underflow as exc:
            raise ValueError("P value exceeds supported adjustment range") from exc
        finally:
            db.close()
    return dict(valid_tests=count, missing_tests=total-count, alpha=str(alpha),
                bonferroni_raw_threshold=cutoff, bonferroni_hits=bonf_hits, bh_hits=bh_hits,
                family="Valid ADD tests in this analysis; excludes missing P values",
                output=str(output.resolve()))
