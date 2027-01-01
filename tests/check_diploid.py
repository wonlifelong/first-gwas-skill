"""Independently check real diploid association coefficients and Wald statistics."""
from pathlib import Path
import subprocess

import numpy as np


def rows(path):
    return [line.split() for line in Path(path).read_text().splitlines() if line.strip()]


def association_rows(path):
    header, *records = rows(path)
    return [dict(zip(header, row)) for row in records]


def read_dosage(prefix, sample_count, variant_index):
    width = (sample_count + 3) // 4
    with prefix.with_suffix(".bed").open("rb") as stream:
        assert stream.read(3) == b"\x6c\x1b\x01"
        stream.seek(3 + variant_index * width)
        packed = np.frombuffer(stream.read(width), dtype=np.uint8)
    codes = ((packed[:, None] >> np.array([0, 2, 4, 6])) & 3).ravel()[:sample_count]
    return np.array([2., np.nan, 1., 0.])[codes]


def fit(design, outcome):
    beta, _, rank, _ = np.linalg.lstsq(design, outcome, rcond=None)
    assert rank == design.shape[1]
    residual = outcome - design @ beta
    df = len(outcome) - rank
    covariance = np.linalg.inv(design.T @ design) * (residual @ residual) / df
    return beta[-1], np.sqrt(covariance[-1, -1]), int(df)


def check_p_values(comparisons):
    # Base R evaluates the exact two-sided Student t tail, independently of both backends.
    args = [str(value) for _, statistic, df in comparisons for value in (abs(statistic), df)]
    expression = ('a <- matrix(as.numeric(commandArgs(TRUE)), nrow=2); '
                  'cat(2 * pt(-abs(a[1,]), a[2,]), sep="\\n")')
    result = subprocess.run(["Rscript", "--vanilla", "-e", expression, *args],
                            check=True, capture_output=True, text=True)
    expected = np.array([p for p, _, _ in comparisons])
    np.testing.assert_allclose(expected, np.fromstring(result.stdout, sep=" "), rtol=.003, atol=1e-7)


def check_plink(prefix, covariates, association):
    """OLS from SNP-major BED, FAM and keyed covariates, with allele orientation."""
    fam = rows(prefix.with_suffix(".fam"))
    bim = rows(prefix.with_suffix(".bim"))
    markers = {row[1]: (i, row) for i, row in enumerate(bim)}
    cov = rows(covariates)
    if cov[0][:2] == ["FID", "IID"]:
        cov = cov[1:]
    cov_by_id = {tuple(row[:2]): row[2:] for row in cov}
    assert len(cov_by_id) == len(fam)
    x = np.array([cov_by_id[tuple(row[:2])] for row in fam], dtype=float)
    y = np.array([row[5] for row in fam], dtype=float)
    comparisons = []
    for row in association_rows(association):
        if row["TEST"] != "ADD" or row["P"] == "NA" or not 1e-5 < float(row["P"]) < .95:
            continue
        index, marker = markers[row["SNP"]]
        g = read_dosage(prefix, len(fam), index)
        if row["A1"] == marker[5]:
            g = 2 - g
        else:
            assert row["A1"] == marker[4]
        keep = np.isfinite(g) & np.isfinite(y) & (y != -9) & np.isfinite(x).all(axis=1)
        assert int(row["NMISS"]) == keep.sum()
        design = np.column_stack([np.ones(keep.sum()), x[keep], g[keep]])
        beta, se, df = fit(design, y[keep])
        np.testing.assert_allclose(float(row["BETA"]), beta, rtol=.002, atol=1e-6)
        np.testing.assert_allclose(float(row["STAT"]), beta / se, rtol=.002, atol=1e-6)
        comparisons.append((float(row["P"]), beta / se, df))
        if len(comparisons) == 5:
            break
    assert len(comparisons) == 5, "Insufficient estimable PLINK markers for independent check"
    check_p_values(comparisons)
    print("Independent PLINK OLS verified for five markers")


def check_gemma(prefix, covariates, kinship, association):
    """GLS at GEMMA's fitted REML variance ratio, independent of GEMMA's estimator."""
    fam = rows(prefix.with_suffix(".fam"))
    bim = rows(prefix.with_suffix(".bim"))
    markers = {row[1]: (i, row) for i, row in enumerate(bim)}
    x = np.loadtxt(covariates)
    y = np.array([row[5] for row in fam], dtype=float)
    keep = np.isfinite(y) & (y != -9) & np.isfinite(x).all(axis=1)
    eigenvalues, eigenvectors = np.linalg.eigh(kinship[np.ix_(keep, keep)])
    comparisons = []
    for row in association_rows(association):
        if row["p_wald"] == "NA" or not 1e-5 < float(row["p_wald"]) < .95:
            continue
        if not 0 <= float(row["l_remle"]) <= 100:
            continue
        index, marker = markers[row["rs"]]
        g = read_dosage(prefix, len(fam), index)[keep]
        assert row["allele1"] == marker[4] and row["allele0"] == marker[5]
        assert int(row["n_miss"]) == np.isnan(g).sum()
        g[np.isnan(g)] = np.nanmean(g)
        design = np.column_stack([x[keep], g])
        scale = np.sqrt(1 + float(row["l_remle"]) * eigenvalues)
        beta, se, df = fit((eigenvectors.T @ design) / scale[:, None], (eigenvectors.T @ y[keep]) / scale)
        np.testing.assert_allclose([float(row["beta"]), float(row["se"])], [beta, se], rtol=.002, atol=1e-6)
        comparisons.append((float(row["p_wald"]), beta / se, df))
        if len(comparisons) == 5:
            break
    assert len(comparisons) == 5, "Insufficient estimable GEMMA markers for independent check"
    check_p_values(comparisons)
    print("Independent GEMMA GLS and Wald test verified for five markers")
