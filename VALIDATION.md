# 开发分支验收记录

本次升级基于 `69a90159374b9725f3bfd2a414718e8e358ad6f1`，在 `codex/gwas-workflow-upgrade` 分支开发。示例属于模拟或公开教学数据，不含用户真实分析数据。

## 已在本机确认

| 案例 | 环境 | 实际结果 |
|---|---|---|
| 固定种子模拟线性回归 | Windows PLINK 1.9，WSL PLINK v1.90b7.2 | 两个平台均完成回归。原始与质控后均为 240 个样本、1,200 个位点。 |
| 固定种子模拟逻辑回归 | Windows PLINK 1.9，WSL PLINK v1.90b7.2 | 两个平台均完成回归。原始与质控后均为 240 个样本、1,200 个位点。 |
| GAPIT 玉米穗位高 | WSL，PLINK v1.90b7.2 | 原始数据导入 279 个材料、3,093 个位点，质控后 257 个材料和 2,425 个位点，PCA 剪枝面板 1,692 个位点。模型使用 3 个 PC，不输出人体默认阈值下的位点数。 |
| 公开玉米候选位点复查 | Windows，NumPy | 对仓库既有 `examples/maize.csv` 中三个标记运行 HC1 与删样，并用完整设计矩阵验证 β 和 SE。 |
| 图件与统计量 | Windows、WSL，无界面 Agg | 检查 Manhattan 染色体偏移和 Bonferroni 线、QQ 分位和 λGC、PCA 分母及 ID 匹配、森林图不可估计行、整家系删样保留人数及 LD 指标。PDF 示例进行了渲染检查，自动测试解码 SVG、PNG 和 TIFF。 |

自动测试命令为 `python -m unittest discover -s tests -v`。模拟及可选模块端到端命令见 `examples/smoke.sh`。本次运行绘图库为 Matplotlib 3.11.2、SciPy 1.18.1、NumPy 2.5.5。Windows 使用 Python 3.14，WSL 使用 Python 3.12。GitHub Actions 配置使用 Ubuntu 和 Python 3.10/3.12。本地 WSL 验证与 GitHub Actions 的执行记录分开核对。

## 重现公开玉米路径

从 [GAPIT 教学数据目录](https://zzlab.net/GAPIT/data/) 获取 `mdp_traits.txt` 和 `mdp_genotype_test.hmp.txt`。转换沿用 HapMap 中等位基因的列出顺序用于编码，参考等位基因未经参考 FASTA 核验。此文件仅用于教学流程实测，位点位置和效应方向用于后续研究时需另行核对。

~~~bash
mkdir -p runs
python examples/maize_to_vcf.py mdp_traits.txt mdp_genotype_test.hmp.txt runs/maize-input
plink --vcf runs/maize-input/maize.vcf --double-id --chr-set 10 no-x no-y no-xy no-mt \
  --pheno runs/maize-input/traits.tsv --pheno-name EarHT --allow-no-sex \
  --make-bed --out runs/maize-input/cohort
python audit.py inputs --bfile runs/maize-input/cohort --pheno runs/maize-input/traits.tsv --trait EarHT --model linear
python gwas.py run --bfile runs/maize-input/cohort --species nonhuman --chr-set 10 \
  --geno .1 --mind .1 --maf .05 --pcs 3 --model linear --out runs/maize-gwas --json
python plot.py manhattan runs/maize-gwas/association.assoc.linear --bonferroni .05 --out runs/maize-plot
~~~

这里的数值仅复现本次教学演练。实际模型和阈值要根据材料、批次、表型和亲缘设计确定。QQ 用关联 P 反推 1 df χ²，因此其 λGC 与 PLINK 日志的估计可因实现和输入统计量不同而出现小幅差异。

## 变更清单

- 核心与诊断：`gwas.py`、`audit.py`、`diagnose.py`、`stress.py`、`validate.py`。
- 分析与交付：`plot.py`、`plot_data.py`、`plot_extra.py`、`annotate.py`、`report.py`。
- 入口与方法：`README.md`、`SKILL.md`、`QUICKSTART.md`、`WORKFLOW.md`、`PLOTTING.md`、`VALIDATION.md`、`SOURCES.md`、`LICENSE`。
- 工程与示例：依赖文件、`.gitignore`、GitHub Actions、`tests/` 和 `examples/`。

## 限制和后续

- 核心回归依赖 PLINK 1.9。自动非人类流程以数字编码的二倍体常染色体为范围，非标准染色体可在作图保留原名。多倍体、近亲校正混合模型及 Slurm 调度验证留待扩展。
- 候选复查的 Holm 检验使用 HC1 渐近 Wald 近似。整家系删样只对筛后大小相同且目标群体由完整家系组成的材料提供参考，仍需为真实亲缘设计选择适当推断方法。
- 可选注释和差异表达模块已配模拟最小示例。尚未用具体物种数据库发布版或真实 RNA-seq 输出做外部对照。百万位点未做资源基准测试。后续可以增加独立数据对照、PLINK 2 入口、配置化混合模型和不等家系的可复现删样规则。
