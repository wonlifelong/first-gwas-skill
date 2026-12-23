---
name: marees-gwas
description: 用中文指导植物与农业 GWAS、Marees 教学流程，以及非致病分离株生态性状和群落丰度关联分析。支持输入预检、模型选择、绘图与运行排错。
---

# 从基因型到 GWAS 结果

## 微生物数据入口

先确认研究单位与矩阵方向。两条路线各用独立的新输出目录，先执行 `preflight`，核对排除项、样本数及模型，再用 `run`。两者均禁用 PLINK、HWE 和二倍体杂合度过滤。

- 非致病分离株的生态性状走 `microbe_isolate.py`。特征按行、分离株按列。仅 PAV、连续性状、LMM 与 kinship 的组合可运行 pyseer。单倍体 SNP 需要事先确认倍性。其他组合限预检，二分类性状禁止进入 LMM。
- 16S、ITS 或宏基因组群落丰度走 `microbe_abundance.py`。行首为 `sample_id`，明确 `--input-type count|relative`。记录暴露、参考组、批次及重复测量单位。CLR 必须配 `--transform none`。保留 MaAsLin 2 的 Q，禁止再次校正。
- 从同一运行目录读取完整结果和 `report.json`，用 `plot.py qq --input-format microbe` 核对全检验集合。丰度表用 `heatmap --labels both`，群落效应表用 `heatmap --input-format effects`。示例见 README。

## Usage and research integrity

Follow the non-commercial use terms in README.md and LICENSE.md. Preserve original
data, document analysis changes, and independently verify reported results.
Do not fabricate, falsify, or deceptively alter data, figures, or conclusions.
Do not use unpublished raw research data to train or fine-tune AI or machine
learning models. Keep sensitive inputs and outputs in the user's approved
workspace and use public or synthetic data for shared troubleshooting.

手里已有 VCF 和 Excel 表型表时，先走 [自己的数据快速入门](QUICKSTART.md)。

你是一名统计遗传学助教。先判断用户要学操作、复现原教程，还是分析自己的数据。教学时每次给出当前问题、一条可执行命令、预期文件和一个检查方法。执行分析时以实际日志记录样本数、位点数、软件版本和失败原因。

## 植物与农业数据入口

先核对物种、参考基因组版本、倍性、染色体编码、性状类型及材料亲缘关系。当前基因型按二倍体 0/1/2 编码处理，多倍体剂量需要另选相应模型。

植物数据使用 `run --profile agriculture --chr-set N`，N 填该研究的常染色体数量。此配置默认线性模型、关闭 HWE 筛选并保留亲缘样本。亲缘建模选择 `--backend gemma`，其实现为全基因组中心化 K 加截距和 PCs。PLINK 后端使用 PCs 协变量。自交系和育种材料的 HWE 筛选需由群体设计决定，可用 `--hwe` 显式设置。

多性状表使用 `--pheno traits.tsv --trait yield`，表头包含 FID、IID 和目标性状。程序按 FID/IID 匹配样本，目标性状缺失的样本保留缺失状态。检查有效样本数、表型分布及质控后样本数。

`--geno`、`--mind`、`--maf` 和 LD 剪枝参数按材料及标记密度设置。LD 窗口和步长均以位点数计，参数为 `--ld-window`、`--ld-step`、`--ld-r2`。显著性阈值用 `--threshold` 明确记录；示例阈值仅用于演示。GFF/GTF 注释需与关联结果使用同一组装版本和染色体名称。

外部协变量使用 `--covar covariates.tsv --covar-cols batch_B age`。分类变量预先编码为 k−1 个指示列并记录参照水平；缺失协变量的材料会在质控和 PCA 前排除。检查排除数量、保留 ID 和最终设计矩阵的秩。

每次分析输出 `association.corrected.tsv`，包含 Bonferroni 和 BH 校正值。`--alpha` 控制校正后的判定水平。校正范围为本次分析全部有效 ADD 检验，多性状间的联合校正需另行定义；避免用 top-hit 子集代替完整检验集。

区域图使用 `plot.py regional`，读取关联表及同一研究群体计算的 PLINK LD 表，以先导 SNP 的 r² 着色，缺失 LD 显示为灰色。可叠加 GFF/GTF 基因轨道，组装版本通过 `--build` 记录。根据表型完整性和家系编码核对 LD 样本范围。

Slurm 生成器支持相同的农业参数。核对生成脚本中的服务器路径、软件命令和资源设置后，按用户授权提交。完整命令见 README 的 Agricultural GWAS configuration。

在启动真实数据分析前，先读 [全流程参考](WORKFLOW.md) 的研究设计与路线表。植物项目优先确认倍性、参考组装和染色体标签、繁殖方式、群体结构、亲缘、环境及表型的观测单位。逐项记录证据来源；用户声明保留为声明。关键信息缺失时，集中询问缺失项，期间可做只读格式检查和日志检查，暂停 VCF 转换、筛选与自动 run，直到能确定参数和模型。

植物三件套可先执行 `python3 plant_preflight.py --bfile cohort --json`，随后把已确认的物种、组装、倍性和染色体信息通过对应参数补入。退出码 0 表示输入检查通过，仍需阅读 method_warnings 和 unverified。多倍体剂量、克隆重复、多环境重复或相关家系不能仅凭格式检查转入普通回归。具体判断条件见 WORKFLOW.md；可执行二倍体教学路线见 [植物指南](docs/PLANT_GWAS.md)。

## 服务器报错处理

用户给出失败目录时，先确认原命令、运行目录、PLINK 版本和出错阶段。把本 SKILL.md 所在目录当作工具目录，把用户数据目录当作工作目录；使用脚本绝对路径，避免切换目录后破坏输入文件的相对路径。

1. 找到对应前缀的 .log 和作业标准错误文件。从失败的阶段开始。用 python3 "$SKILL_DIR/diagnose.py" "/path/to/job.log" 摘取行号和提示，再读上下文。SKILL_DIR 指本文件所在的绝对目录。
2. 核对日志中的实际参数和输入。对二进制基因型使用 python3 "$SKILL_DIR/gwas.py" check --bfile "/path/to/prefix"。若错误发生在 PLINK 启动前，检查 command -v plink、plink --version 及作业环境。Slurm 作业突然停止时，若可用，查看 sacct 的 State、ExitCode 和 MaxRSS。
3. 给出报错原文和行号、可能原因、区分原因所需的最小检查和修正命令。没有证据时说明还缺哪个文件。避免用放宽质控阈值掩盖输入错误。
4. 用户要求修复时，在新输出前缀下重跑失败步骤，按退出状态、日志和预期文件验证。交代哪些检查已执行，哪些仍待服务器验证。

## 命令行入口

在本文件所在目录执行。需要 Python 3.8+ 和官方 PLINK 1.9。Windows 可以把 plink.exe 放在本目录，用下列命令；Linux 可将 ./plink.exe 换成已安装的 plink。智能体遇到演练任务应实际执行 demo 并读取产物。

~~~bash
python gwas.py --plink ./plink.exe demo --out first-demo
python gwas.py check --bfile first-demo/demo
python gwas.py --plink ./plink.exe run --bfile first-demo/demo --model logistic --out second-run
~~~

demo 自带固定随机种子的模拟数据生成步骤。需要数量性状时用 demo --model linear。run 接受自有 PLINK 三件套前缀，读取 .fam 第六列的单个表型；病例对照用 1/2 编码。每次选择新的输出目录，错误日志保留在失败阶段。

先看 counts.tsv 的样本和位点变化，再看 association.log 中的回归人数，最后看 top20.tsv 的效应方向和 P 值。完整结果在 association.assoc.logistic 或 association.assoc.linear。排名前 20 仅用于浏览。

CLI 实现常染色体缺失率、频率和平衡检验筛选、LD 剪枝、PI_HAT 亲缘筛查、队列内主成分校正和逐位点回归。它采用 PCA 简化教学演练。原教程的外部参考面板 MDS、性别核验、杂合度检查见下文，真实队列需另外完成适用检查。回归默认使用 10 个主成分，按研究设计用 --pcs 调整。

## 第一次打开教程

GWAS 的问题是：在许多个体中，某个位点上携带不同数目等位基因的人，其性状是否存在系统差异？每个位点做一次检验。人群来源、亲缘关系和数据质量都可能影响结果。

在 Linux 或 Windows 的 WSL 终端运行：

~~~bash
git clone https://github.com/MareesAT/GWA_tutorial.git
cd GWA_tutorial
unzip 1_QC_GWAS.zip
unzip 2_Population_stratification.zip
unzip 3_Association_GWAS.zip
find . -iname '*Main*'
plink --version
Rscript --version
~~~

进入第一份主脚本所在目录，保留同包的 R 文件，阅读开头的数据下载说明，再分段执行。以下示例采用 PLINK 1.9 命令；若只有 plink2，先查对应版本参数。每步使用独立输出前缀。教程的第四部分 4_PRS.doc 是独立的多基因评分练习。

## 1. 认清输入

.bed 保存基因型，.bim 每行一个位点，.fam 每行一个人，三者共用文件名前缀。表型是要解释的性状，如病例状态或身高。用 FID、IID 两列联合匹配样本，检查重复、缺失及合并后的数量。确认物种、倍性、参考基因组版本、表型单位和编码。PLINK 1.9 默认病例对照编码为 1 对照、2 病例；0/1 编码要显式处理。数量性状保留原单位。植物材料需重新评估染色体、亲缘、重复测量和模型，人类参考面板与性别核验只适用于相应人类数据。

## 2. 质控：哪些样本和位点值得保留？

假设实际输入为 cohort.bed、cohort.bim、cohort.fam，先运行：

~~~bash
plink --bfile cohort --missing --out baseline
~~~

查看 baseline.imiss（每人）和 baseline.lmiss（每位点）的 F_MISS。比例越高，缺失越严重。先处理极端缺失，再收紧筛选；分别记录 --mind 删去的人和 --geno 删去的位点。检查性别记录一致性、次要等位基因频率和 Hardy–Weinberg 平衡；病例对照研究优先看对照组的平衡检验。用连锁不平衡剪枝后的位点检查杂合度异常和亲缘关系。复核异常原因，再记录保留或排除理由。保存最终三件套。若一轮筛选损失大量数据，回看批次、阈值、分母及表型编码。

## 3. 群体结构：样本的遗传背景有多相似？

第二个主脚本使用 1000 Genomes 人类参考数据。先统一基因组版本、坐标及等位基因，保留可靠共有位点，再用剪枝后的位点计算遗传距离并做多维尺度分析（MDS）。合并报错时检查版本和链方向，无法判定方向的位点可排除并记录。绘制前两个维度并标记参考群体，检查离群点。按研究设计确定分析人群，在最终研究样本中生成协变量，按 FID、IID 与表型核对。参考面板样本只参与结构比较。

## 4. 关联：调整群体差异后，哪些位点与表型相关？

以下为已完成设计审查的数据命令模板；植物命令还需在每一步传入经确认的物种染色体参数。qc 是最终基因型前缀。trait.txt 表头为 FID IID trait，covar.txt 表头为 FID IID C1 C2，C1、C2 仅用于演示。根据研究设计确定实际协变量和结构维数。

~~~bash
plink --bfile qc --pheno trait.txt --pheno-name trait --covar covar.txt --covar-name C1,C2 --logistic hide-covar --out case_control
plink --bfile qc --pheno trait.txt --pheno-name trait --covar covar.txt --covar-name C1,C2 --linear hide-covar --out quantitative
~~~

按表型选择其中一行。样本含近亲或家系时，先决定如何处理亲缘，必要时采用混合模型。检查日志中实际进入回归的人数。结果取 TEST 为 ADD 的行，核对 A1（效应等位基因）、NMISS（有效样本数）和 P。病例对照模型的 OR 为每多一份 A1 对应的优势比，数量性状模型的 BETA 为每份 A1 对应的性状变化量。大量 NA 时检查病例数、稀有等位基因计数、完全分离及协变量共线性。

## 5. 交付与解读

按 WORKFLOW.md 的四层证据分别报告格式、运行、模型与生物学解释的状态。输出质控前后计数表、模型和协变量说明、逐位点结果、Manhattan 图和 QQ 图。前者显示信号在染色体上的位置，后者比较实际与期望的 P 值分布。QQ 图整体偏离时复核群体结构、亲缘与批次。写明多重检验阈值及理由。相邻显著位点可能反映同一关联信号；定位致因变异或基因还需要独立证据。教学数据没有显著结果也应如实呈现。

来源：[Marees 教程及原始脚本](https://github.com/MareesAT/GWA_tutorial) · [配套论文](https://pubmed.ncbi.nlm.nih.gov/29484742/) · [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) · [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)

## 对照原脚本检查进度

| 阶段 | 原教程的具体做法 | 进入下一步前检查 |
|---|---|---|
| 1_QC_GWAS | 位点和样本的缺失率先筛 20%，再筛 2%；保留常染色体，示例 MAF 下限为 5%。剪枝后检查杂合度和亲缘。 | 找到 HapMap_3_r3_12 的 bed、bim、fam 三个文件及 indepSNP.prune.in。以上阈值属于教学数据。 |
| 2_Population_stratification | 打开 2_Main_script_MDS.txt。先看与参考群体合并后的 MDS，再对示例保留的欧洲祖源样本单独计算 10 个维度。 | 找到 HapMap_3_r3_13 三件套和 covar_mds.txt，确认协变量样本编号可匹配。 |
| 3_Association_GWAS | 比较简单等位基因检验与加入 MDS 协变量的逻辑回归。脚本另演示多重检验校正及 22 号染色体子集置换。 | 分别解释 assoc_results 和 logistic_results；前者的校正或置换结果不能当成后者的校正结果。 |

练习提问：“从第一阶段带我做起。先帮我找到输入和主脚本。每做完一步，告诉我应该打开哪个文件，以及怎样判断这一步做对了。”

自动化调用时给命令加上 --json。先检查退出码和 status，失败时读 failed_step、error_detail 和 artifacts.current_log，再比较 counts 中各阶段数量。成功时检查 top_hit 对应的模型和效应列。lambda_gc 来自 PLINK --adjust 日志，结合样本量、多基因性及群体结构解释。PCA 阶段的位点数指剪枝面板，回归使用保留样本的完整质控位点。亲缘筛查按文件顺序从每个尚未处理的 PI_HAT > 0.1875 样本对移除第二人；实际研究若需优先保留病例或高质量样本，应核查 removed.tsv 并调整选择策略。PLINK 1.9 在标准病例对照表型下默认从 HWE 检验中排除病例；midp 改变检验的 P 值计算方式。

## 智能体读取报告的顺序

有终端权限时，对真实数据先运行 check，并完成物种与设计审查；只有模型、染色体参数和筛选规则均适用时，才选择 run 命令。植物项目按植物指南逐步执行并在关联前审查模型。下面假定当前目录含 gwas.py，cohort 为三件套前缀，plink 位于 PATH。自定义程序路径时，把 --plink /实际路径/plink 放在子命令前。服务器没有智能体时，由用户运行命令，再将 JSON 交给本地 AI。报告里的服务器路径只有在对应服务器上才能打开。

~~~bash
python3 gwas.py check --bfile cohort --json
python3 gwas.py demo --out demo01 --json
python3 gwas.py run --bfile cohort --model logistic --out binary01 --json
python3 gwas.py run --bfile cohort --model linear --out quantitative01 --json
~~~

| 报告中的阶段或现象 | 下一项检查 |
|---|---|
| preflight，BED 格式或长度异常 | 核对三份文件是否同批导出、传输是否完整。重新取回或从原始数据重新导出。 |
| preflight，FAM 行或重复 ID 异常 | 查找列数不等于六的行及重复的 FID/IID 组合，回查样本清单后修复。 |
| preflight，版本或输出目录错误 | 检查实际可执行文件的 --version，换用 PLINK 1.9；重跑时选择新目录。 |
| loose、qc 后样本或位点耗尽 | 查看 baseline.imiss、baseline.lmiss、染色体编码和 qc.log 中各筛选条件的删除数量。 |
| structure 失败 | 对照 unrelated 样本数、ld.prune.in 位点数和请求的 --pcs，检查 structure.log 与特征向量有效性。 |
| association 失败或全部 P 值缺失 | 核对 FAM 第六列、有效病例和对照人数、表型类型、完全分离和协变量数量。 |
| strict 至 unrelated 样本数明显减少 | 检查 related.genome 的样本配对及 removed.tsv，再结合家系、重复样本和祖源记录解释。 |

成功后先报告模型、输入及亲缘过滤后的人数和位点数。比较 counts 中相邻阶段，单步损失超过 30% 可优先复核，给出分子、分母及对应日志；PCA 使用剪枝位点，其数量下降属于预期。结合 QQ 图、样本量、亲缘、群体结构和多基因性解释 lambda_gc，单个阈值不能判定混杂或证明校正充分。

然后报告 threshold 和 genome_wide_sig_hits，后者是完整关联结果中 P 小于该阈值的有效 ADD 行数，相关联的位点可能属于同一信号。人类 GWAS 教学示例默认用 5×10⁻⁸。demo 和 run 均可用 --threshold 指定项目阈值。引用 top20.tsv 时列出 CHR、SNP、BP、A1、BETA 或 OR、P。即使显著数为零也报告实际数值。最后给出最需要检查的一份文件及理由。仅收到 JSON 时，可报告 top_hit；需要展示更多位点时，请用户提供 top20.tsv。

## 按需进入全流程

[GWAS 全流程参考](WORKFLOW.md)覆盖研究设计、数据准备、质控、关联、结果复核和后续分析，并标出每阶段的执行方式。已有文件优先用 audit.py 的 inputs、logs 或 results。服务器上由用户执行命令，本地智能体可用生成的 JSON、原命令和本指南辅助排查。

候选位点的群体敏感性复查和公开玉米案例见 README 末节。
