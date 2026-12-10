# 用自己的 VCF 和 Excel 表做第一次 GWAS

这条路线从二倍体、双等位 SNP 的 VCF 和一张 Excel 表出发，用 PLINK 1.9 做基础质控、PCA 和关联回归。命令在 Linux 终端运行，需要 Python 3.8+ 和 PLINK 1.9。把本仓库脚本、VCF 和导出的表放到工作目录。以下文件名和性状名可以换成你自己的。

植物项目先按 [全流程路线表](WORKFLOW.md) 确认倍性、染色体、繁殖方式、群体结构、亲缘、环境和表型观测单位。缺少这些关键信息时先补齐；可进行只读预检，暂缓转换、QC 和关联。植物的完整命令使用 [二倍体植物指南](docs/PLANT_GWAS.md) 与 `examples/plant_diploid.sh`，其中每次 PLINK 调用统一带物种参数，并在关联前等待人工模型审查。下面的通用命令采用 PLINK 默认染色体规则。

## 1. 整理 Excel 表

把样本编号列设为文本，保留前导零。新增两列 FID 和 IID，两列都填 VCF 里的样本编号。每个分析单位只占一行。克隆、植株重复或多环境数据先保留原始观测表，并确定材料级表型汇总或重复测量模型，再生成分析表。表头用简短英文，数值用小数点。保存成制表符分隔的文本，示例文件名为 traits.tsv。可用 head -n 4 traits.tsv 确认导出结果。

~~~text
FID	IID	height
S001	S001	171.2
S002	S002	165.4
S003	S003	-9
~~~

身高、种子重量等连续性状保留原始数值，使用线性回归。病例对照用 1 表示对照、2 表示病例，使用逻辑回归。示例统一用 -9 表示缺失，若 -9 本身是有效测量值，先确定另一套编码和相应 PLINK 参数。上面三行只演示表格格式。

## 2. 转换 VCF，检查编号

~~~bash
plink --version
python3 --version
plink --vcf cohort.vcf.gz --double-id --biallelic-only strict --snps-only just-acgt --make-bed --out raw01
python3 audit.py inputs --bfile raw01 --pheno traits.tsv --trait height --model linear
~~~

没有压缩的 VCF 可直接把文件名换成 cohort.vcf。--double-id 把 VCF 样本编号同时写入 FID 和 IID。打开 raw01.fam 看前两列。如果 matched 为 0 或 missing_in_pheno 比预期多，先核对大小写、前导零和样本命名。complete_samples 是当前表型可用人数。病例对照把命令改成相应列名和 --model logistic，并确认报告里的 cases 和 controls 都大于零。

PLINK 默认按人类染色体规则识别编号。做植物 GWAS 时，先核对染色体命名和数目，按物种调整 --chr-set，标签不匹配时先确认参考清单并记录映射，再另存转换结果。多倍体、家系或严重不平衡的设计需要另选合适的方法。

如果没有匹配或完整的样本、连续表型没有变化，或病例对照只剩一类，预检会返回 `status: error` 和非零退出码。JSON 仍会保留样本计数，便于定位原因。

预检会把 TSV 中空白的表型或协变量单元格计为缺失，也会识别 `-9.0` 等与 `-9` 数值相同的写法。交给下面的 PLINK 命令前，按示例把缺失表型统一填为 `-9`。

## 3. 做基础质控和 PCA

~~~bash
plink --bfile raw01 --missing --out missing01
plink --bfile raw01 --geno 0.02 --mind 0.02 --maf 0.05 --make-bed --out qc01
plink --bfile qc01 --indep-pairwise 50 5 0.2 --out ld01
plink --bfile qc01 --extract ld01.prune.in --pca 3 header tabs --out pcs01
python3 audit.py inputs --bfile qc01 --pheno traits.tsv --trait height --model linear --covar pcs01.eigenvec --covar-cols PC1 PC2 PC3
~~~

先看 missing01.imiss 和 missing01.lmiss 的缺失率，再看 qc01.log 里剩下多少样本和位点。这里的缺失率、MAF 阈值及三个主成分是演示参数。根据样本量、祖源、分型方式和研究设计调整。正式分析前按项目需要检查批次、亲缘和群体结构，详见 [全流程指南](WORKFLOW.md)。

## 4. 跑关联，看结果

先确认 WORKFLOW.md 中的模型条件、环境和亲缘处理，并确定项目阈值。以下示例适用于已完成审查的连续性状：

~~~bash
plink --bfile qc01 --pheno traits.tsv --pheno-name height --covar pcs01.eigenvec --allow-no-sex --linear hide-covar --out height01
python3 audit.py results height01.assoc.linear --threshold "${GWAS_THRESHOLD:?请先设置已确定的项目阈值}" > height01.json
~~~

如果性状表有一列叫 case_status 的病例对照数据，则改跑：

~~~bash
plink --bfile qc01 --pheno traits.tsv --pheno-name case_status --covar pcs01.eigenvec --allow-no-sex --logistic hide-covar --out case01
python3 audit.py results case01.assoc.logistic --threshold "${GWAS_THRESHOLD:?请先设置已确定的项目阈值}" > case01.json
~~~

VCF 导入后如果没有另填性别，PLINK 会将其记为未知。这里用 --allow-no-sex 保留这些样本的表型。打开 .log 核对实际分析人数，再打开 JSON 看 valid_tests、missing_tests 和 top_hit。在线性结果中，BETA 表示每增加一份效应等位基因 A1 所对应的性状变化量；病例对照结果看 OR。显著位点数依赖阈值，植物项目可用 --threshold 指定按研究设计确定的阈值。遇到报错，可以把对应的 PLINK 日志和实际命令交给本地 AI：

~~~bash
python3 audit.py logs height01.log > error01.json
~~~

如果结果审查显示 `No valid additive tests`，先查看对应的 PLINK 日志并核对参与分析的人数。只有 `valid_tests` 大于零时，`significant_rows` 为零才表示有效检验里没有低于阈值的结果。

参考 [PLINK 1.9 文档](https://www.cog-genomics.org/plink/1.9/) · [Marees GWAS 教程](https://github.com/MareesAT/GWA_tutorial)
