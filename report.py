"""Collect existing structured GWAS and plotting records without rerunning analysis."""
import argparse
import json
from pathlib import Path
import platform


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, nargs="+")
    parser.add_argument("--data-kind", required=True, choices=["simulated", "public-teaching", "user"])
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        records = []
        for source in args.records:
            value = json.loads(source.read_text(encoding="utf-8-sig"))
            if not isinstance(value, dict):
                raise ValueError(f"{source}: expected a JSON object")
            records.append({"source": str(source), "record": value})
        args.out.mkdir(parents=True)
        data = dict(data_kind=args.data_kind, python=platform.python_version(), stages=records)
        (args.out/"report.json").write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False),
                                           encoding="utf-8")
        lines = ["# GWAS analysis record", "", f"Data kind: {args.data_kind}", ""]
        for row in records:
            record = row["record"]
            lines.extend([f"## {row['source']}", "", f"Recorded status: {record.get('status', 'unspecified')}", ""])
            for key in ("model", "threshold", "genome_wide_sig_hits", "lambda_gc", "valid", "excluded",
                        "failed_step", "error", "error_detail", "counts", "top_hit"):
                if record.get(key) is not None:
                    lines.append(f"- {key}: {record[key]}")
            lines.append("")
        (args.out/"report.md").write_text("\n".join(lines), encoding="utf-8")
    except (ValueError, OSError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
