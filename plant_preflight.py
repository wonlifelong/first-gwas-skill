"""Read-only preflight for plant GWAS inputs (Python 3.8+).

Exit 0 when input checks pass, including runs with warnings or unverified
information. Exit 1 for input errors and 2 for command-line usage errors.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
from collections.abc import Sequence
from typing import Any

from audit import inputs as audit_inputs
from io_utils import inspect


POPULATION_WARNINGS = {
    "selfing": "Selfing causes heterozygote deficits. Avoid pooled HWE filtering; "
               "choose an LD window suited to the panel.",
    "inbred": "Inbred lines can have genuine low heterozygosity and long LD. "
              "Review HWE and LD pruning settings and inspect minor allele counts.",
    "clonal": "Clonal replicates share a genotype. Check the independent sampling "
              "unit and account for repeated observations before association.",
    "family": "Family segregation can depart from pooled HWE. Use a model that "
              "accounts for family structure and check the founder subset used for QC.",
    "related": "Fixed PCs alone may leave residual kinship. Review a kinship-aware "
               "model and the effect of any sample exclusions on germplasm representation.",
}


class UsageError(ValueError):
    """An invalid command-line argument or option combination."""


class Parser(argparse.ArgumentParser):
    """Raise structured usage errors for the preflight report."""

    def error(self, message: str) -> None:
        """Raise a usage error while leaving reporting to the caller."""
        raise UsageError(message)


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Parse plant preflight options and validate dependent flags."""
    parser = Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--bfile", required=True, help="PLINK BED/BIM/FAM prefix")
    parser.add_argument("--species", help="Declared species name")
    parser.add_argument("--reference", help="Declared reference assembly name and version")
    parser.add_argument("--representation", choices=["diploid", "diploid-subgenome", "unsplit", "autopolyploid"])
    parser.add_argument("--subgenome-info", type=Path, help="JSON evidence for diploid-subgenome calls")
    parser.add_argument("--ploidy", type=int, help="Declared number of chromosome sets")
    parser.add_argument("--chr-count", type=int, help="Expected number of nuclear chromosomes "
                        "in the reference assembly")
    parser.add_argument("--chr-labels", nargs="+", help="Exact expected BIM labels "
                        "(default: 1 through --chr-count when a count is supplied)")
    parser.add_argument("--population", action="append", choices=POPULATION_WARNINGS,
                        help="Declared population characteristic (repeatable)")
    parser.add_argument("--pheno", help="Optional external phenotype table")
    parser.add_argument("--trait", help="Phenotype column name")
    parser.add_argument("--model", choices=("linear", "logistic"), default="linear")
    parser.add_argument("--covar", help="Optional covariate table for the phenotype audit")
    parser.add_argument("--covar-cols", nargs="+", help="Selected covariate columns")
    parser.add_argument("--json", action="store_true", help="Emit a JSON report")
    args = parser.parse_args(argv)
    if bool(args.pheno) != bool(args.trait):
        parser.error("--pheno and --trait must be supplied together")
    if bool(args.covar) != bool(args.covar_cols) or (args.covar and not args.pheno):
        parser.error("--covar and --covar-cols require each other and --pheno")
    return args


def preflight(args: argparse.Namespace, report: dict[str, Any]) -> None:
    """Add genotype observations, sample audit results and warnings to the report."""
    errors = report["input_errors"]
    warnings = report["method_warnings"]
    unverified = report["unverified"]
    population = list(dict.fromkeys(args.population or []))
    report["declared"] = declared = {
        "species": args.species,
        "reference": args.reference,
        "ploidy": args.ploidy,
        "chr_count": args.chr_count,
        "chr_labels": args.chr_labels,
        "population": population,
    }
    for key in ("species", "reference"):
        if declared[key] is not None and not declared[key].strip():
            errors.append("{} must not be blank.".format(key))
        unverified.append("{} {}.".format(key.capitalize(), "was not supplied"
                          if declared[key] is None else "is user-declared"))
    if args.ploidy is not None and args.ploidy < 1:
        errors.append("--ploidy must be a positive integer.")
    elif args.ploidy is not None and args.ploidy != 2:
        warnings.append("Declared ploidy is {}. The current GWAS workflow expects "
                        "diploid hard calls; verify a suitable representation and model "
                        "before running association.".format(args.ploidy))
    unverified.append("Original genotype ploidy and dosage cannot be verified from BED/BIM/FAM.")
    unverified.append("Environmental effects, repeated observations and phenotype design were not assessed.")
    unverified.append("BIM labels and coordinates do not establish the reference assembly.")
    if population:
        unverified.append("Population characteristics are user-declared.")
        warnings.extend(POPULATION_WARNINGS[group] for group in population)
    else:
        unverified.append("Population design and relatedness were not supplied or assessed.")

    declared.update(representation=args.representation, input_ploidy=2)
    if args.representation == "diploid-subgenome":
        if not args.ploidy or args.ploidy <= 2 or not args.subgenome_info:
            raise ValueError("diploid-subgenome requires material ploidy > 2 and --subgenome-info")
        info = json.loads(args.subgenome_info.read_text(encoding="utf-8-sig"))
        required = ("subgenome", "reference", "calling_basis", "ambiguity_exclusions")
        if not isinstance(info, dict) or any(not isinstance(info.get(k), str) or not info[k].strip()
                                             for k in required):
            raise ValueError("Expected nonempty evidence fields: " + ", ".join(required))
        if args.reference and info["reference"] != args.reference:
            raise ValueError("Conflicting subgenome reference")
        declared["subgenome_info"] = info
        unverified.append("Subgenome specificity is user-declared. Define a study-wide testing family.")
    elif args.representation in ("unsplit", "autopolyploid") or args.ploidy not in (None, 2):
        raise ValueError("Unsplit polyploid BED is unsupported. Use polyploid.py for autopolyploid dosage.")
    elif args.subgenome_info:
        raise ValueError("--subgenome-info requires --representation diploid-subgenome")
    expected = check_expectations(args, errors, warnings)
    if args.pheno:
        audit = audit_inputs(args)
        report["sample_audit"] = audit
        if audit.get("status") == "error":
            errors.append(audit["error"])
        elif audit["missing_in_pheno"] or audit["extra_in_pheno"]:
            warnings.append("Genotype and phenotype IDs differ. Review matched and unmatched counts.")
        if audit["complete_samples"] < audit["matched"]:
            warnings.append("Incomplete phenotype or covariate values reduce the analysis sample; "
                            "review complete_samples and missing_trait before analysis.")
        samples, variants = audit["samples"], audit["variants"]
    else:
        samples, variants = inspect(args.bfile)
        unverified.append("Phenotype and covariate suitability were not assessed.")
    with Path(args.bfile + ".bim").open(encoding="utf-8-sig") as stream:
        counts = Counter(fields[0] for fields in map(str.split, stream) if fields)
    report["observed"] = dict(samples=samples, variants=variants, chr_count=len(counts),
                              variants_per_chromosome=dict(counts))
    if expected is None:
        unverified.append("Chromosome labels were not compared against a valid expected set.")
    else:
        unexpected = sorted(counts.keys() - expected)
        absent = sorted(expected - counts.keys())
        report["chromosome_check"] = dict(expected_labels=sorted(expected),
                                          unexpected_labels=unexpected, absent_labels=absent)
        if unexpected:
            errors.append("Unexpected BIM chromosome labels: " + ", ".join(unexpected))
        if absent:
            warnings.append("No BIM variants on expected chromosomes: " + ", ".join(absent))


def check_expectations(
    args: argparse.Namespace, errors: list[str], warnings: list[str]
) -> set[str] | None:
    """Validate declared chromosome expectations and produce the expected BIM labels."""
    count, labels = args.chr_count, args.chr_labels
    if count is not None and count < 1:
        errors.append("--chr-count must be a positive integer.")
        return None
    if labels is not None:
        if any(not label or any(char.isspace() for char in label) for label in labels):
            errors.append("--chr-labels must contain single, nonempty BIM labels.")
            return None
        if len(labels) != len(set(labels)):
            errors.append("--chr-labels contains duplicates.")
            return None
        if count is not None and len(labels) != count:
            errors.append("--chr-count differs from the number of --chr-labels.")
            return None
    if (count or len(labels or [])) > 95:
        warnings.append("The declared chromosome count exceeds the standard PLINK 1.9 "
                        "diploid --chr-set limit of 95. Check tool compatibility.")
    if count is not None and count > 95 and labels is None:
        errors.append("Counts above 95 require explicit --chr-labels for this preflight; "
                      "check the downstream chromosome representation separately.")
        return None
    if labels is not None:
        return set(labels)
    if count is not None:
        return {str(number) for number in range(1, count + 1)}
    return None


def main(argv: Sequence[str] | None = None) -> int:
    """Print the plant preflight report and return its exit status."""
    argv = sys.argv[1:] if argv is None else argv
    report = dict(status="success", exit_code=0, input_errors=[], method_warnings=[],
                  unverified=[])
    try:
        args = parse_args(argv)
        preflight(args, report)
    except UsageError as error:
        report.update(status="error", exit_code=2)
        report["input_errors"].append(str(error))
    except (ValueError, OSError) as error:
        report["input_errors"].append(str(error))
    if report["input_errors"] and not report["exit_code"]:
        report.update(status="error", exit_code=1)
    if "--json" in argv:
        print(json.dumps(report, ensure_ascii=True, allow_nan=False))
    else:
        if "observed" in report:
            observed = report["observed"]
            print("{samples} samples, {variants} variants, {chr_count} BIM labels".format(**observed))
        for field, title in (("input_errors", "ERROR"), ("method_warnings", "WARNING"),
                             ("unverified", "UNVERIFIED")):
            for message in report[field]:
                print("{}: {}".format(title, message))
    return report["exit_code"]


if __name__ == "__main__":
    sys.exit(main())
