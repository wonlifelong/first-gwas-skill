# 绘图及可选分析

先复用已经生成的关联表、PCA 文件和日志。绘图需要 Python 3.11+，运行 `pip install -r requirements-plot.txt`。基础 PLINK 驱动和审计只需 Python 标准库，候选复查可单独安装 `requirements.txt`。当前入口以 Python 为主，无需安装 R。已有 DESeq2、edgeR 或 limma 结果时，从原环境导出带表头的表格即可。

每次指定新的 `--out` 目录。绘图保存图片、用于绘制的 TSV 和记录参数及版本的 `run.json`。可用 `--format pdf svg png tiff` 同时输出多种格式。位图默认 600 DPI。常用样式选项有 `--figsize 宽 高`（英寸）、`--font`、`--colors`、`--size`、`--alpha`、`--linewidth`、`--title`、`--xlabel` 和 `--ylabel`。中文标签需系统有中文字形，例如 Noto Sans CJK SC。依次尝试指定字体、已安装的中文字体和 DejaVu Sans。密集散点自动栅格化散点图层，PDF 和 SVG 的坐标轴与文字仍为矢量。

## 从已有分析出图

~~~bash
python plot.py manhattan assoc.assoc.linear --bonferroni .05 --fdr .05 --top 3 --out runs/manhattan
python plot.py qq assoc.assoc.linear --band --lambda-gc --out runs/qq
python plot.py pca structure.eigenvec --eigenval structure.eigenval --pc 1 3 --out runs/pca
python plot.py qc counts.tsv --metric samples --out runs/sample-count
python plot.py forest stress.json --locus SNP_ID --out runs/forest
python plot.py sensitivity stress.json --locus SNP_ID --group GROUP --style box --out runs/sensitivity
python plot.py combine examples/panels.json --figsize 14 5 --out runs/combined
~~~

- **关联表**支持 PLINK 1 的 CHR/SNP/BP/P 和 PLINK 2 的 #CHROM/ID/POS/P。默认只取 ADD 行。自定义列用 `--chrom`、`--snp`、`--pos`、`--p` 指定。可用 `--chrom-order` 给出完整染色体顺序。图上零 P 为上游输出后精度不足的记录，数据表保留原值并标明显示位置。非法或缺失记录进入 excluded.tsv。审计、关联摘要和绘图按十进制原值比较 P 并做多重校正，极小的正 P 会在 TSV 中保留。审计的 top_hit 同时报告 P_raw，正 P 若小到无法用 JSON 浮点数表达会以字符串输出。上游输出为零的行单独计数，无法从零恢复精确 P。若检验家族包含表外结果，应使用项目预定的 `--threshold`，内置校正只覆盖表内有效检验。
- **PCA**的组别表需要 IID、group，并在 eigenvec 含 FID 时提供 FID。报告双方未匹配的数量。若知道完整谱的总方差，用 `--total-variance` 提供。只有前几项特征值时保留 PC 编号。可选椭圆描述拟合二元正态分布中 95% 的数据范围。
- **质控图**的 `--metric` 可取 samples、variants、sample-missing、variant-missing、maf、scree、phenotype。缺失率取 PLINK 的 F_MISS，MAF 取 MAF 列，碎石图读取 eigenval。表型列用 `--column` 选择。PLINK 的 -9 等项目缺失编码应在准备绘图用表时转换为 NA。PCA 阶段的 SNP 数指剪枝面板。
- **LD**先用 PLINK 1.9 导出区域内的配对表。按物种添加同一套染色体参数。例子中的区域和编号需要替换，运行前确认坐标与参考组装版本。省略阈值的上游输出可能删去低 LD 配对，绘图会把未提供的配对留白。r² 是相关强度，D′ 是归一化的连锁不平衡系数。
- **森林图和删样图**读取 stress.py 的 JSON。组内 β 来自组内剂量回归，全样本 β 用组固定效应。入图的 95% CI 来自 HC1 标准误和正态近似。随机删样的 2.5% 与 97.5% 分位数是经验参考范围。超出范围提示复核，不等同于交互检验。病例对照除外，此处的候选复查针对连续性状。
- **家系删样**可传入 `stress.py --families families.csv`，表头为 sample_id,family。每个位点按缺失筛选后，只有家系大小相等且被剔除群体可由完整家系组成时，才额外计算整家系参考。模型仍为普通固定效应回归，HC1 区间是名义区间。若传入家系表且当前位点有同家系材料，交互检验标为 family_dependence_unmodeled，保留效应和删样结果。某个群体只有一份材料携带某一等位基因时，交互检验标为 sparse_allele_support。

~~~bash
plink --bfile qc --chr 1 --from-bp 1000 --to-bp 100000 --r2 dprime --ld-window 100000 --ld-window-kb 100 --ld-window-r2 0 --out runs/region
python plot.py ld runs/region.ld --chromosome 1 --metric R2 --center 50000 --window 49000 --out runs/ld
~~~

## 自定义注释与富集

把待复查的位点整理成 CHR、SNP、BP 表。注释需同物种、同组装、同染色体命名，含 GFF3/GTF 的 gene 行。距离为 SNP 到闭区间最近端点的距离，基因内为 0。邻近基因可用作复查候选。

~~~bash
python annotate.py map --variants examples/variants.tsv --annotation examples/genes.gff3 --species demo --build demo --window 10 --out runs/mapped
python annotate.py enrich --genes examples/query.txt --background examples/background.txt --terms examples/terms.tsv --namespace GO --species demo --build demo --out runs/go
python plot.py enrichment runs/go/results.tsv --style bubble --out runs/go-plot
~~~

基因列表和背景各一行一个 ID。term 表含 namespace、gene、term，命名空间可为 GO 或 KEGG。背景应体现进入候选筛选的机会，ID 需与注释一致。背景或映射缺失时停止。输出含零重叠的已检验条目。气泡面积表示重叠基因数。示例条目为模拟标签。

## 已计算的差异表达结果

~~~bash
python plot.py volcano examples/de.tsv --p-column padj --cutoff .05 --fold 1 --label g1 --out runs/volcano
python plot.py ma examples/de.tsv --mean baseMean --out runs/ma
python plot.py de-count examples/de.tsv --out runs/de-count
python plot.py expression examples/expression.tsv --zscore --out runs/expression
~~~

DESeq2 示例使用 log2FoldChange、padj、baseMean。edgeR 可用 `--effect logFC --p-column FDR --mean logCPM`，limma 可用 `--effect logFC --p-column adj.P.Val --mean AveExpr`。导出时用独立一列保存基因 ID。MA 横轴使用原表中指定的平均表达统计量。表达热图使用独立的基因×样本矩阵，建议按实验设计提供已经归一化或变换的表达值。

## 判断图表支持什么

QQ 的期望 P 使用 i/(n+1)，逐点带用 Beta(i,n+1−i) 的 2.5% 和 97.5% 分位数。关联 LD 会使相邻检验相关，该带只作为独立均匀零假设参考。显式启用 λGC 时需确认一自由度检验参考适用，λGC 为 χ²(1) 统计量中位数除以理论中位数。QQ 偏离可以来自群体结构、亲缘、批次或真实多基因信号，需结合模型和数据复查。

Bonferroni 以 α/有效检验数画参考线，BH 对排序的 P 计算从尾部开始的累积最小调整值。候选交互的 Holm 校正覆盖本次可估计的候选检验。富集按超几何右尾 P(X≥重叠数) 计算，并在所选库内做 BH 校正。校正的检验家族与数据来源都应写入报告。

参考 [PLINK 分层](https://www.cog-genomics.org/plink/1.9/strat) · [PLINK LD](https://www.cog-genomics.org/plink/1.9/ld) · [Benjamini 与 Hochberg 1995](https://academic.oup.com/jrsssb/article/57/1/289/7035855) · [Holm 1979](https://www.jstor.org/stable/4615733) · [SciPy 超几何分布](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html)

用 `python report.py association.json runs/manhattan/run.json --data-kind user --out runs/report` 汇集实际记录。复用输出时核对版本、分析模型、效应等位基因、参考基因组和样本范围。在解释中把模拟、公开教学和真实项目分开。
