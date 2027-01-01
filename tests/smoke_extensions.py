"""Linux CI integration: real PLINK INT, required real GEMMA, annotation and Slurm."""
import json
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys

from check_diploid import check_gemma, check_plink


def main():
    if not shutil.which('gemma'):
        raise SystemExit('Real GEMMA integration requires gemma on PATH')
    root = Path(sys.argv[1]).resolve()
    demo = root/'gwas-linear'/'demo'
    source = root/'extension-input'
    # PLINK --dummy starts at BP=0. These synthetic-only coordinates are shifted
    # to 1-based positions for the annotation integration fixture.
    for extension in ('.bed', '.fam'):
        source.with_suffix(extension).write_bytes(demo.with_suffix(extension).read_bytes())
    bim = []
    for line in demo.with_suffix('.bim').read_text().splitlines():
        fields = line.split()
        fields[3] = str(int(fields[3]) + 1)
        bim.append(' '.join(fields))
    source.with_suffix('.bim').write_text('\n'.join(bim)+'\n')
    repo = Path(__file__).resolve().parents[1]
    def run(*args):
        result = subprocess.run([sys.executable, *map(str, args)], cwd=repo,
                                capture_output=True, text=True, check=False)
        print(result.stdout)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        result.check_returncode()
        return result.stdout
    # Exercise plant chromosome settings beyond the human autosome range.
    plant = root / "plant-input"
    for extension in (".bed", ".fam"):
        plant.with_suffix(extension).write_bytes(source.with_suffix(extension).read_bytes())
    plant_bim = []
    for line in source.with_suffix(".bim").read_text().splitlines():
        fields = line.split()
        fields[0] = "25"
        plant_bim.append(" ".join(fields))
    plant.with_suffix(".bim").write_text("\n".join(plant_bim) + "\n")
    phenotypes = root / "plant-traits.tsv"
    fam = [line.split() for line in plant.with_suffix(".fam").read_text().splitlines()]
    phenotypes.write_text("FID\tIID\tyield\n" + "".join(
        "\t".join([row[0], row[1], row[5]]) + "\n" for row in reversed(fam)))
    covariates = root / "plant-covariates.tsv"
    covariates.write_text("FID\tIID\tbatch\n" + "".join(
        "\t".join([row[0], row[1], "NA" if i == 0 else str(i % 2)]) + "\n"
        for i, row in reversed(list(enumerate(fam)))))
    # An ignored external table must fail: all FAM phenotypes are missing.
    for row in fam:
        row[5] = "-9"
    plant.with_suffix(".fam").write_text("\n".join(" ".join(row) for row in fam) + "\n")
    plant_report = json.loads(run(
        "gwas.py", "--plink", "plink1.9", "run", "--bfile", plant,
        "--profile", "agriculture", "--chr-set", "25", "--pheno", phenotypes,
        "--trait", "yield", "--covar", covariates, "--covar-cols", "batch", "--pcs", "3", "--ld-window", "40", "--ld-step", "4",
        "--ld-r2", ".3", "--out", root/"plant-plink", "--json"))
    assert plant_report["status"] == "success"
    assert "retained" in plant_report["counts"] and "unrelated" not in plant_report["counts"]
    assert plant_report["analysis_settings"]["relatedness"] == "keep"
    for name in ("bed", "bim", "fam"):
        assert plant_report["input_sha256"][name] == hashlib.sha256(plant.with_suffix("."+name).read_bytes()).hexdigest()
    assert plant_report["result_sha256"] == hashlib.sha256(Path(plant_report["artifacts"]["association"]).read_bytes()).hexdigest()
    plant_log = (root/"plant-plink"/"loose.log").read_text()
    assert "--chr-set 25" in plant_log and "--autosome" not in plant_log
    assert not (root/"plant-plink"/"removed.tsv").exists()
    assert plant_report["covariate_samples"]["excluded"] == 1
    assert Path(plant_report["artifacts"]["corrected"]).is_file()
    assert "batch" in Path(plant_report["artifacts"]["covariates"]).read_text().splitlines()[0]
    check_plink(root/"plant-plink"/"retained", plant_report["artifacts"]["covariates"],
                plant_report["artifacts"]["association"])
    original = source.with_suffix('.fam').read_bytes()
    transformed = json.loads(run('gwas.py', '--plink', 'plink1.9', 'run', '--bfile', source,
                                 '--out', root/'int-demo', '--model', 'linear', '--pcs', 3,
                                 '--transform', 'int', '--json'))
    assert transformed['status'] == 'success' and transformed['transform']['enabled']
    assert transformed['transform']['valid_n'] > 3
    assert source.with_suffix('.fam').read_bytes() == original
    # Check that PLINK actually consumed the named INT phenotype.
    association_log = (root/'int-demo'/'association.log').read_text()
    assert '--pheno phenotype.int.tsv' in association_log and '--pheno-name INT' in association_log
    input_audit = json.loads(run('audit.py', 'inputs', '--bfile', root/'int-demo'/'unrelated',
                                '--pheno', root/'int-demo'/'phenotype.int.tsv', '--trait', 'INT',
                                '--model', 'linear'))
    assert input_audit['status'] == 'success'
    assert input_audit['phenotype_distribution']['n'] == transformed['transform']['valid_n']
    report = json.loads(run('gwas.py', '--plink', 'plink1.9', 'run', '--bfile', plant, '--profile', 'agriculture', '--chr-set', '25',
                            '--pheno', phenotypes, '--trait', 'yield', '--covar', covariates, '--covar-cols', 'batch',
                            '--out', root/'gemma-demo', '--model', 'linear', '--pcs', 3,
                            '--backend', 'gemma', '--transform', 'int', '--json'))
    assert report['status'] == 'success' and report['backend'] == 'gemma'
    assert report["input_sha256"] == plant_report["input_sha256"]
    for name, digest in report["artifact_sha256"].items():
        assert digest == hashlib.sha256(Path(report["artifacts"][name]).read_bytes()).hexdigest()
    import numpy as np
    kinship = np.loadtxt(report['artifacts']['kinship'])
    n = report['counts']['qc']['samples']
    assert kinship.shape == (n, n)
    assert np.isfinite(kinship).all()
    np.testing.assert_allclose(kinship, kinship.T, atol=1e-6)
    assert np.linalg.eigvalsh(kinship).min() >= -1e-5
    association = Path(report['artifacts']['association'])
    check_gemma(root/'gemma-demo'/'qc', report['artifacts']['covariates'], kinship, association)
    audited = json.loads(run('audit.py', 'results', association, '--threshold', '.5'))
    assert audited['source_format'] == 'gemma_wald' and audited['valid_tests'] > 0
    run('stress.py', '--association', association, '--out', root/'gemma-evidence.json')
    for kind in ('manhattan', 'qq'):
        flags = ['--threshold', '.5'] if kind == 'manhattan' else []
        run('plot.py', kind, '--input', association, '--out', root/(kind+'-gemma.png'), *flags)
    print('Real GEMMA -gk 1 / -lmm 1 passed')
    annotation = root/'synthetic.gff3'
    annotation.write_text(''.join(f'{i}\tsim\tgene\t1\t1000000000\t.\t+\t.\tID=g{i}\n'
                                  for i in range(1, 26)))
    run('annotate.py', '--input', association, '--annotation', annotation, '--threshold', '.5',
        '--build', 'synthetic-only', '--out', root/'annotation-demo')
    assert json.loads((root/'annotation-demo'/'annotation.json').read_text())['region_count'] > 0
    lead = plant_report["top_hit"]["SNP"]
    subprocess.run(["plink1.9", "--bfile", str(root/"plant-plink"/"retained"),
                    "--chr-set", "25", "no-x", "no-y", "no-xy", "no-mt",
                    "--r2", "--ld-snp", lead, "--ld-window", "999999",
                    "--ld-window-kb", "250", "--ld-window-r2", "0",
                    "--out", str(root/"region")], check=True)
    run("plot.py", "regional", "--input", plant_report["artifacts"]["association"],
        "--ld", root/"region.ld", "--lead", lead, "--build", "synthetic-only",
        "--annotation", annotation, "--threshold", ".05", "--out", root/"regional.png")
    assert json.loads((root/"regional.png.json").read_text())["sources"]["ld"]["sha256"]
    run('gwas.py', 'slurm', '--bfile', '/cluster/cohort', '--workdir', '/cluster/toolkit',
        '--run-out', '/cluster/results/new', '--samples', '240', '--snps', '1200',
        '--out', root/'job.sbatch', '--json')
    subprocess.run(['bash', '-n', str(root/'job.sbatch')], check=True)


if __name__ == '__main__':
    main()
