# 新手 GWAS Skill

手里已有 VCF 和 Excel 表型表时，先走 [自己的数据快速入门](QUICKSTART.md)。

给 Linux 服务器上的 AI 智能体使用的中文 GWAS 教学与排错 Skill。请克隆完整仓库，脚本和参考文档使用相对位置。

## 从仓库安装

在服务器运行以下 Bash 命令，将提示中的地址换成发布者提供的 Git 克隆地址。默认安装到当前用户的个人技能目录：

~~~bash
read -r -p 'Skill 仓库 Git 地址: ' repo
dest="$HOME/.agents/skills/marees-gwas"
mkdir -p "$(dirname "$dest")"
git clone "$repo" "$dest"
python3 "$dest/gwas.py" --help
python3 "$dest/diagnose.py" --help
python3 "$dest/audit.py" --help
~~~

重新开启智能体会话。也可以克隆到任意工作目录，直接告诉智能体：“读取这个目录的 SKILL.md，按里面的方法帮我排查。”这种用法只需要智能体能够读取该目录并执行本机命令。

## 对智能体说什么

“我的 Slurm 作业 12345 失败了。工作目录是 /data/project/run1，日志是 /data/project/run1/assoc.log。请使用 marees-gwas 读取日志，找出最早导致失败的错误，检查输入，并给我一条能在当前服务器运行的修正命令。”

## 命令行验证

日志检查只需 Python 3.8+。模拟演练另需 Linux 版 PLINK 1.9，命令名为 plink。服务器通过 module 提供时，先加载本机对应模块。

~~~bash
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

[GWAS 全流程参考](WORKFLOW.md)列出各阶段的输入、产物与工具。新增 audit.py，可直接审查已有作业的多份日志、表型和协变量匹配、关联表，无需安装 PLINK 或重跑 GWAS。

## 参考与致谢

- Andries T. Marees 等人的 GWAS 教程提供了基础质控、群体分层、关联检验和 PRS 的教学框架。本项目参考了前三部分的操作顺序，并将 PRS 保留在后续分析指南中。 [教程仓库](https://github.com/MareesAT/GWA_tutorial) · [配套论文](https://doi.org/10.1002/mpr.1608)
- PLINK 1.9 提供基因型转换、质控、PCA 和回归计算。本项目的 Python 脚本调用用户自行安装的 PLINK，并整理输入、日志和结果。 [PLINK 1.9 文档](https://www.cog-genomics.org/plink/1.9/)
- firstsun-dev 的 Book Distiller 提供了把教程提炼成可复用 Skill 的方法。 [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)

已在 WSL Linux 使用 PLINK 1.9 验证固定种子的线性及逻辑模拟流程，并用 GAPIT 玉米教学数据验证非人类路径。Slurm 调度未实测。

## 候选位点群体敏感性复查

在仓库根目录运行以下命令，需要 Python 3 和 NumPy。

    python stress.py --input maize.csv --draws 100 --out maize-results.json
    python validate.py --input maize.csv --repeats 100 --draws 100 --out calibration.csv

输入 CSV 包含 sample_id、group、trait 和每个候选标记的 0/1/2 剂量。每行一个独立材料，性状为连续数值。每次分析按位点筛选非缺失材料。结果含各组样本数、携带人数、等位基因数、组固定效应模型的效应与 HC1 标准误，以及等量随机剔除的效应分布。validate.py 用完整设计矩阵核对相同模型的基线，并比较有无预设组别效应差异时，整家系与逐材料删样的超界频率。整家系参照目前仅用于模拟基准。

玉米案例使用 GAPIT 的 mdp_traits.txt 与 mdp_genotype_test.hmp.txt（https://zzlab.net/GAPIT/data/）。选择有穗位高记录的材料，按文件顺序取 1 号染色体上前三个通过缺失率与变异度筛选的双等位标记，用其他染色体的标记计算 PC1 并按三分位数分组。这是人为定义的遗传梯度分组。第二个列出等位基因为计数等位基因。重建输入可运行：

    python maize_example.py mdp_traits.txt mdp_genotype_test.hmp.txt maize.csv

当前基线仅涵盖群体固定效应模型。输入 GWAS 如果另含协变量或亲缘矩阵，需要另行对齐模型。示例不作显著位点发现或独立复现声明。

## 绘图、注释和报告

安装 `requirements-plot.txt` 后，参照 [科研绘图和可选分析](PLOTTING.md)。`examples/` 含模拟数据和可运行命令。只做基础 GWAS 或日志审计时，无需安装绘图库。

植物案例应先确认二倍体、染色体编号和亲缘结构。`gwas.py run --species nonhuman --chr-set 10` 可配置数字常染色体编码，按设计另设 `--geno`、`--mind`、`--maf`、`--hwe` 及 `--threshold`。该模式跳过人体教学亲缘剔除和人体显著性默认阈值，仍用普通回归。近亲、重复测量和群体不平衡需选择适合设计的模型。

## 运行示例和测试

~~~bash
python -m pip install -r requirements-plot.txt
python -m unittest discover -s tests -v
mkdir -p runs
bash examples/smoke.sh runs/smoke
~~~

PLINK 须在 PATH，脚本输出到新路径。图表和结果全部来自实际运行。玉米输入准备与执行、软件版本和限制见 [开发分支验收记录](VALIDATION.md)。数据授权范围见 [来源说明](SOURCES.md)。
