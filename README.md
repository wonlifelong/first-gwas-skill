# 新手 GWAS Skill

**手里有一份 VCF 和一张 Excel 表型表，第一次做 GWAS 从哪一步开始？**

把仓库地址和文件路径发给能运行终端的 AI 智能体。它可以按步骤核对样本编号和表型编码，检查质控前后剩了多少材料，再带你读关联结果、出图和排错。已经有 PLINK 结果的话，可以从出图或候选位点复查开始。

[用自己的数据开始](QUICKSTART.md) · [绘图命令](PLOTTING.md) · [分析流程](WORKFLOW.md) · [测试与复现](VALIDATION.md)

![公开 GAPIT 玉米穗位高的曼哈顿图，横轴为染色体，虚线为 Bonferroni 阈值](examples/figures/teaching-maize-manhattan.png)

*公开 GAPIT 玉米穗位高教学数据。279 个材料、3,093 个位点进入流程，质控后保留 257 个材料、2,425 个位点。图用于展示流程和阈值解读。* [PDF](examples/figures/teaching-maize-manhattan.pdf)

## 按你手头的文件开始

| 你手里有 | 可以先做什么 |
| --- | --- |
| VCF 和 Excel 表型表 | 核对 FID/IID、缺失值与表型编码，跑质控、PCA 和关联。 [快速入门](QUICKSTART.md) |
| PLINK 关联表或 eigenvec/eigenval | 直接出曼哈顿图、QQ 图或 PCA 图。 [绘图指南](PLOTTING.md) |
| 候选 SNP 的剂量、性状和群体信息 | 比较全样本与各群体的效应，看看整组剔除后效应变化有多大。 [候选复查](#候选位点少了一个群体效应会变多少) |
| 作业失败的日志 | 用 audit.py 或 diagnose.py 找到原始报错，核对失败阶段和输入。 [排错说明](SKILL.md#服务器报错处理) |
| 想先练习，没有自己的数据 | 跑固定种子模拟，再按验收记录复现公开玉米案例。 [运行示例](#跑一遍看看输出) |

## 候选位点少了一个群体，效应会变多少？

`stress.py` 会把**剔除整个群体**和**随机剔除同样多的材料**放在一张图里。图上同时标出全样本效应、剔除目标群体后的效应和随机删样的经验参考范围。整组剔除后的估计落在范围外时，可以回查该群体的样本量、携带人数和效应方向。正式判断交互作用应看交互检验和 Holm 校正结果。

![模拟敏感性图，展示整组剔除后的效应、全样本效应和等量随机删样的效应分布](examples/figures/simulated-sensitivity.png)

*固定种子的模拟案例，有意设置群体效应差异来演示读图。* [敏感性图 PDF](examples/figures/simulated-sensitivity.pdf) · [群体效应森林图 PDF](examples/figures/simulated-forest.pdf)

候选复查输入为 CSV，包括 `sample_id`、`group`、连续性状 `trait` 和各候选 SNP 的 0/1/2 剂量。输出包含样本数、携带人数、等位基因计数、β、HC1 标准误和 95% 置信区间。整家系删样的适用条件见 [绘图指南](PLOTTING.md)。

## 交给 AI 智能体

> 请读取 https://github.com/wonlifelong/first-gwas-skill/tree/codex/gwas-workflow-upgrade 的 SKILL.md。我有一份基因型文件和一张表型表，请先检查物种、文件格式、样本编号、表型类型和 PLINK 版本。每走一步，告诉我实际生成了哪个文件，以及怎么判断能否继续。

也可以先克隆仓库，然后让智能体读取本地的 `SKILL.md`。服务器和本地 AI 分开时，可把服务器生成的 JSON 和相关日志交给本地 AI 逐项解读。

## 跑一遍看看输出

基础审计只需 Python 3.8+。运行以下完整示例需要 Python 3.11+ 和 PATH 中的 PLINK 1.9。服务器通过 module 提供 PLINK 时，先加载对应模块。[PLINK 1.9 下载](https://www.cog-genomics.org/plink/1.9/)

~~~bash
git clone -b codex/gwas-workflow-upgrade https://github.com/wonlifelong/first-gwas-skill.git
cd first-gwas-skill
python -m pip install -r requirements-plot.txt
mkdir -p runs
bash examples/smoke.sh runs/smoke
~~~

打开 `runs/smoke/manhattan/figure.pdf` 看曼哈顿图，再看同目录的 `data.tsv` 和 `run.json`。汇总结果在 `runs/smoke/report/`。已有输出目录时，给下一次运行换个目录名。测试命令为 `python -m unittest discover -s tests -v`。

科研图支持 PDF、SVG、PNG 和 TIFF，位图默认 600 DPI。可选模块还能用自有注释做候选基因映射和 GO/KEGG 富集，或用独立的差异表达结果画火山图、MA 图和热图。[格式与参数](PLOTTING.md)

## 适用范围

核心关联流程调用 PLINK 1.9 的线性或逻辑回归。植物案例先核对倍性、染色体编码和亲缘结构。数字常染色体可用 `--species nonhuman --chr-set` 配置，缺失率、MAF、HWE 和显著性阈值按项目设计选择。有家系、近亲或重复测量时，模型要与设计匹配。已在 WSL 验证模拟线性和逻辑回归，以及公开玉米案例。Slurm 调度尚未实测。[验收记录](VALIDATION.md)

教学框架参考 Marees 的 GWAS 教程，技能组织参考 Book Distiller。第三方数据及许可范围见来源说明。[Marees 教程](https://github.com/MareesAT/GWA_tutorial) · [配套论文](https://doi.org/10.1002/mpr.1608) · [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller) · [来源说明](SOURCES.md)
