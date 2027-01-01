"""Single-trait additive autopolyploid GWAS with leave-one-chromosome-out kinship."""
import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

from dosage_preflight import PolyploidOptions, Study, prepare
from gwaspoly_backend import ADAPTER, VERSION, run_backend
from io_utils import file_sha256
from polyploid_results import publish


def _inputs(options: PolyploidOptions) -> dict[str, str]:
    return {name: hashlib.sha256(Path(path).read_bytes()).hexdigest()
            for name, path in (("genotypes", options.genotypes), ("pheno", options.pheno),
                               ("covar", options.covar)) if path}


def _checked(options: PolyploidOptions) -> tuple[Study, dict[str, Any]]:
    try:
        hashes = _inputs(options)
        study = prepare(options)
        if _inputs(options) != hashes:
            raise ValueError("Inputs changed during preflight")
    except OSError as exc:
        raise ValueError(str(exc)) from exc
    return study, dict(status="success", published=False, input_sha256=hashes,
                       ploidy=options.ploidy, inheritance=options.inheritance,
                       input_format=options.input_format, allow_intersection=options.allow_intersection,
                       dosage_kind=options.dosage_kind, trait=options.trait,
                       covariates=list(options.covar_cols), model="additive ALT copies, LOCO",
                       warnings=["Relatedness, extreme dosage frequencies, population confounding "
                                 "and LD among hits may affect inference."], **study.qc)


def preflight(options: PolyploidOptions) -> dict[str, Any]:
    """Validate inputs in memory without invoking R or creating output."""
    return _checked(options)[1]


def _directory(options: PolyploidOptions) -> Path:
    out = Path(options.out)
    try:
        out.mkdir(parents=True)
    except OSError as exc:
        raise ValueError(f"New output directory required: {exc}") from exc
    return out


def _save(out: Path, report: dict[str, Any]) -> None:
    with (out/"report.json").open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)


def execute(options: PolyploidOptions) -> dict[str, Any]:
    """Run the pinned backend in an exclusive directory and validate its output."""
    study, report = _checked(options)
    out = _directory(options)
    stage = "backend"
    try:
        report.update(GWASpoly=VERSION, adapter_sha256=hashlib.sha256(ADAPTER.read_bytes()).hexdigest())
        run_backend(options, study, report)
        stage = "results"
        publish(out, study, report)
        report["result_sha256"] = file_sha256(out/"association.tsv")
        report["published"] = True
    except (OSError, RuntimeError, ValueError, ArithmeticError) as exc:
        report.update(status="error", failed_stage=stage, error=str(exc))
        _save(out, report)
        raise RuntimeError(f"{stage}: {exc}") from exc
    _save(out, report)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["preflight", "run"])
    for name in ("genotypes", "pheno", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--ploidy", type=int, required=True)
    parser.add_argument("--inheritance", choices=["autopolyploid"], required=True)
    parser.add_argument("--input-format", choices=["dosage-tsv"], default="dosage-tsv")
    parser.add_argument("--dosage-kind", choices=["hard", "expected"], required=True)
    parser.add_argument("--covar", type=Path)
    parser.add_argument("--covar-cols", nargs="+", default=[])
    parser.add_argument("--min-minor-copies", type=float, default=0.0)
    parser.add_argument("--allow-intersection", action="store_true")
    parser.add_argument("--rscript", default="Rscript")
    args = vars(parser.parse_args())
    action = args.pop("action")
    args["covar_cols"] = tuple(args["covar_cols"])
    options = PolyploidOptions(**args)
    try:
        if action == "run":
            report = execute(options)
        else:
            report = preflight(options)
            _save(_directory(options), report)
        print(json.dumps(report, allow_nan=False))
    except (ValueError, RuntimeError, OSError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
