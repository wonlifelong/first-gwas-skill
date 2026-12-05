# GWAS 全流程参考

第一次用自己的 VCF 和 Excel 表时，从 [快速入门](QUICKSTART.md) 开始。完成基本关联后，回到本页核对研究设计、质控及后续分析。

| 阶段 | 输入 → 产物 | 执行方式与核对 |
|---|---|---|
| 研究设计 | 样本来源、表型和批次 → 样本纳入及模型方案 | 明确主要表型、物种、倍性、基因组版本、家系或区组、病例比例和重复测量。多环境试验先决定表型汇总方法及环境如何入模。 |
| 基因型准备 | VCF 或既有基因型 → 可分析基因型 | 用对应版本的 PLINK 转换。核查位点 ID、坐标、等位基因、倍性和染色体。填补按物种和队列选参考面板及专用工具，检查填补质量后再关联。 |
| 表型和协变量 | FAM、表型表、协变量表 → 可用样本数 | audit.py inputs 按 FID/IID 检查样本对齐、缺失及病例对照数量。检查批次混杂、分类变量编码、协变量共线性。 |
| 质控 | 基因型 → 样本与位点保留记录 | gwas.py 实现基础缺失率、MAF 和 HWE。另按研究需要用 PLINK 检查杂合度、性别一致性或差异缺失；逐步记录删除数和理由。 |
| 群体结构与亲缘 | 质控基因型 → PCs 或亲缘矩阵 | gwas.py 演示 LD 剪枝、亲缘筛查和 PCA。参考面板 MDS 见 Marees 教程。保留亲缘样本时考虑混合模型，核对矩阵样本顺序。 |
| 关联 | 基因型、表型、协变量 → 逐位点效应和 P 值 | gwas.py 演示线性或逻辑回归。自定义表型及协变量可用 PLINK 直接运行。复杂亲缘、二分类失衡或植物多环境性状按设计选专用模型。 |
| 结果复核 | 关联表、日志 → 质检与报告 | audit.py results 检查 ADD 行数、缺失、阈值及最小 P。用既有绘图工具生成 Manhattan 和 QQ 图，核查实际样本数、λGC、等位基因及多重检验方法。 |
| 信号归并与独立验证 | 关联表、LD 及独立队列 → 候选区域与复现证据 | 先对齐参考版本与效应等位基因。可用 PLINK clumping 做初步归并，结合独立分析、效应方向和区间解释结果。 |
| 解释和预测 | 区域统计量、LD、注释或训练与验证队列 → 后续分析 | 精细定位用匹配的 LD 与专用软件。功能注释需同版本坐标。跨队列汇总先检查效应方向及重叠样本。PRS 使用独立验证数据并报告预测与校准指标。 |

## 直接使用已有分析

~~~bash
python3 audit.py logs association.log slurm-123.err submit.sh > logs.json
python3 audit.py inputs --bfile cohort --pheno traits.tsv --trait BMI --model linear --covar covariates.tsv --covar-cols AGE PC1 PC2 > inputs.json
python3 audit.py results association.assoc.linear > results.json
~~~

输入表必须有 FID 和 IID 表头。病例对照按 1/2，0 视为缺失。默认 -9、NA、NaN 和点号视为缺失。核对实验中的真实缺失值定义。病例对照缺少任意一组或数量性状无变异时，先处理输入。results 读取含 TEST、P 的空白分隔表，默认阈值用于人类 GWAS 示例，可用 --threshold 设置项目阈值。

用 PLINK 1.9 将已匹配的独立表交给回归。例如：

~~~bash
plink --bfile qc --pheno traits.tsv --pheno-name BMI --covar covariates.tsv --covar-name AGE,PC1,PC2 --linear hide-covar --out bmi_run01
~~~

关联模型还需由研究设计决定。对于病例对照使用匹配编码及逻辑回归。手工命令的输出前缀应为新路径。提交 Slurm 前在小数据上试跑，失败后可同时收集调度器退出与资源信息。日志证据按文件行号报告，跨文件时间顺序须核对时间戳，无法确定时给出待检查项。分享 JSON 前检查其中的路径和日志内容。

来源 [Marees GWAS 教程](https://github.com/MareesAT/GWA_tutorial) · [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/)

## 图表与交付

用 [绘图指南](PLOTTING.md) 生成 QC、关联、群体结构和候选复查图。每张图保留所用数据、参数和运行记录。只有在数据及注释条件满足时做可选富集。用 report.py 汇总 JSON，然后写明真实观察、解释适用范围和未完成的检查。
