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

在仓库根目录运行以下命令。只做候选复查，安装 NumPy 即可。

~~~bash
python -m pip install -r requirements.txt
python stress.py --input examples/maize.csv --draws 100 --out maize-results.json
python validate.py --input examples/maize.csv --repeats 100 --draws 100 --out calibration.csv
~~~

validate.py 用完整设计矩阵复核 β 和 HC1 标准误，并在模拟案例中比较整家系删样与逐材料删样的超界频率。对自有数据使用整家系删样时，需提供家系表，并符合绘图指南列出的条件。

### 复现玉米候选位点案例

仓库里的 `examples/maize.csv` 候选位点示例使用 GAPIT 的 mdp_traits.txt 与 mdp_genotype_test.hmp.txt（https://zzlab.net/GAPIT/data/）。选择有穗位高记录的材料，按文件顺序取 1 号染色体上前三个通过缺失率与变异度筛选的双等位标记，用其他染色体的标记计算 PC1 并按三分位数分组。这是人为定义的遗传梯度分组。第二个列出等位基因为计数等位基因。重建输入可运行：

    python examples/maize_example.py mdp_traits.txt mdp_genotype_test.hmp.txt maize-rebuilt.csv

这一小节复现的是三个候选标记的复查。首页曼哈顿图来自单独运行的全基因组教学流程，原始数据转换和命令见 [玉米全流程验收记录](VALIDATION.md)。候选基线使用群体固定效应。来源 GWAS 含有额外协变量或亲缘矩阵时，比较效应前需要对齐模型。

## 交给 AI 智能体

> 请读取 https://github.com/wonlifelong/first-gwas-skill/tree/codex/gwas-workflow-upgrade 的 SKILL.md。我有一份基因型文件和一张表型表，请先检查物种、文件格式、样本编号、表型类型和 PLINK 版本。每走一步，告诉我实际生成了哪个文件，以及怎么判断能否继续。

也可以先克隆仓库，然后让智能体读取本地的 `SKILL.md`。服务器和本地 AI 分开时，可把服务器生成的 JSON 和相关日志交给本地 AI 逐项解读。

## 从仓库安装

在服务器运行以下 Bash 命令，将提示中的地址换成发布者提供的 Git 克隆地址。默认安装到当前用户的个人技能目录：

~~~bash
read -r -p 'Skill 仓库 Git 地址: ' repo
dest="$HOME/.agents/skills/marees-gwas"
mkdir -p "$(dirname "$dest")"
git clone -b codex/gwas-workflow-upgrade "$repo" "$dest"
python3 "$dest/gwas.py" --help
python3 "$dest/diagnose.py" --help
python3 "$dest/audit.py" --help
~~~

重新开启智能体会话。也可以克隆到任意工作目录，直接告诉智能体：“读取这个目录的 SKILL.md，按里面的方法帮我排查。”这种用法只需要智能体能够读取该目录并执行本机命令。

## 服务器作业失败时怎么查

“我的 Slurm 作业 12345 失败了。工作目录是 /data/project/run1，日志是 /data/project/run1/assoc.log。请使用 marees-gwas 读取日志，找出最早导致失败的错误，检查输入，并给我一条能在当前服务器运行的修正命令。”

### 在服务器跑命令，把 JSON 带回本地

如果已按上一步装到个人技能目录，可用以下命令检查日志或试跑模拟数据。

~~~bash
dest="$HOME/.agents/skills/marees-gwas"
python3 "$dest/diagnose.py" /path/to/assoc.log
python3 "$dest/gwas.py" demo --out first-demo
~~~

将日志路径替换成真实文件；demo 输出目录必须尚未存在。工具与数据在本机运行。完整分析范围、数据要求、上游教程和结果说明见 [SKILL.md](SKILL.md)。

服务器没有智能体时，在 Linux 终端运行以下命令，把生成的 report.json 交给本地 AI。出错时同样会生成报告，其中包含失败阶段、日志摘要和相关路径。已有输出目录会触发检查错误，请使用新的目录名。

~~~bash
python3 "$dest/gwas.py" --plink /path/to/plink demo --out demo01 --json > report.json
~~~

PLINK 1.9 可从 [官方下载页](https://www.cog-genomics.org/plink/1.9/) 选择与服务器系统匹配的版本，解压后运行 ./plink --version 验证。真实队列可用 run --bfile PREFIX --model linear 或 logistic，另可用 --pcs 设置主成分数。每阶段的计数保存在 counts.tsv。

本地 AI 使用示例：“附件是服务器生成的 report.json。请先确认运行状态；失败时引用原始错误并给出下一条检查命令，成功时说明筛掉多少样本和位点、显著位点数及最强关联。需要服务器上的其他文件时告诉我具体文件名。”

[GWAS 全流程参考](WORKFLOW.md)列出各阶段的输入、产物与工具。audit.py，可直接审查已有作业的多份日志、表型和协变量匹配、关联表，无需安装 PLINK 或重跑 GWAS。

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

## 绘图、注释和报告

科研图支持 PDF、SVG、PNG 和 TIFF，位图默认 600 DPI。可选模块还能用自有注释做候选基因映射和 GO/KEGG 富集，或用独立的差异表达结果画火山图、MA 图和热图。[格式与参数](PLOTTING.md)

## 目录与测试

- `scripts/` 存放 GWAS、日志诊断和审计实现。可运行 `python scripts/audit.py --help`，根目录的 `python audit.py --help` 也可继续使用。
- `examples/` 存放教学数据、转换脚本和示例产物。
- `tests/` 存放单元测试与 `stress.py`、`validate.py`。从仓库根目录运行 `python -S -m unittest discover -s tests -p test_core_audit.py -v` 可单独验证标准库核心。

## 适用范围

核心关联流程调用 PLINK 1.9 的线性或逻辑回归。植物案例先核对倍性、染色体编码和亲缘结构。例如玉米可用 `gwas.py run --species nonhuman --chr-set 10` 配置数字常染色体。按项目设计选择 `--geno`、`--mind`、`--maf`、`--hwe` 及 `--threshold`。这种模式跳过人体教学的亲缘剔除和默认显著性阈值。有家系、近亲或重复测量时，模型要与设计匹配。已在 WSL 验证模拟线性和逻辑回归，以及公开玉米案例。Slurm 调度尚未实测。[验收记录](VALIDATION.md)

## 参考与致谢

- Andries T. Marees 等人的 GWAS 教程提供了基础质控、群体分层、关联检验和 PRS 的教学框架。本项目参考了前三部分的操作顺序，并将 PRS 保留在后续分析指南中。 [教程仓库](https://github.com/MareesAT/GWA_tutorial) · [配套论文](https://doi.org/10.1002/mpr.1608)
- PLINK 1.9 提供基因型转换、质控、PCA 和回归计算。本项目的 Python 脚本调用用户自行安装的 PLINK，并整理输入、日志和结果。 [PLINK 1.9 文档](https://www.cog-genomics.org/plink/1.9/)
- firstsun-dev 的 Book Distiller 提供了把教程提炼成可复用 Skill 的方法。 [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)

第三方数据及许可范围见 [来源说明](SOURCES.md)。
