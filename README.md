# first-gwas-skill

**面向二倍体植物、同源多倍体与微生物的防御式 GWAS / 关联分析 Agent Skill 工具集**

![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-35698f) [![Offline tests, 149 run, 144 passed, 6 skips](https://img.shields.io/badge/Offline-149_run_%C2%B7_144_passed_%C2%B7_6_skips-11766e)](#validation) [![Non-commercial license](https://img.shields.io/badge/License-Non--commercial-65558f)](LICENSE.md)

**防静默算错，防覆盖写入，生成带 SHA-256 溯源的出版级图表。** 支持 Codex / Claude Code 工作流，也可直接使用命令行。

[English](README_EN.md) · [护栏](#guards) · [安装](#start) · [二倍体](#plant) · [多倍体](#poly) · [微生物](#microbe) · [绘图](#plots) · [验证范围](#validation)

<table>
<tr>
<td width="50%" align="center"><a href="docs/figures/manhattan.png"><img src="docs/figures/manhattan.png" width="100%" alt="曼哈顿图 · 10 条染色体"></a><br><b>曼哈顿图 · 10 条染色体</b></td>
<td width="50%" align="center"><a href="docs/figures/regional.png"><img src="docs/figures/regional.png" width="100%" alt="区域关联 · 多行基因轨"></a><br><b>区域关联 · 多行基因轨</b></td>
</tr>
<tr>
<td align="center"><a href="docs/figures/heatmap.png"><img src="docs/figures/heatmap.png" width="75%" alt="LD 热图 · 24 个位点"></a><br><b>LD 热图 · 24 个位点</b></td>
<td align="center"><a href="docs/figures/chord.png"><img src="docs/figures/chord.png" width="66%" alt="弦图 · 组织间共享特征"></a><br><b>弦图 · 组织间共享特征</b></td>
</tr>
</table>

四图均由仓库的 [plot.py](plot.py) 和 [plot_theme.py](plot_theme.py) 用合成数据实跑生成，点击查看 300 DPI 原图。

<a id="guards"></a>
## 哪些错误能在出结果前发现？

| 环节 | 常见的隐蔽错误 | 工具如何处理 |
|---|---|---|
| 协变量 | 把 −9 °C 当作缺失，样本无声减少 | 外部协变量保留 `-9`，仅在 PLINK 表型解析时启用该缺失码 |
| 多重检验 | `1e-500` 转为浮点数后变成 0，排序失真 | `multiple_testing.py` 用 SQLite 落盘、Decimal 精确比较和校正 |
| 重跑分析 | 同名文件被覆盖，或中途留下半张校正表 | 图和 JSON 独占创建（`x` / `xb`），校正表写完后用硬链接原子发布 |
| 同源多倍体 | 四倍体的五档剂量被压成二倍体编码 | 剂量入口拒绝普通 BED 和 `--hwe`，包括 0。植物预检拦截声明为未拆分的多倍体 BED |
| 微生物 | 混淆分离株与群落的分析单位，或对 CLR 再取对数 | 两个入口独立校验矩阵和模型，CLR 强制搭配 `--transform none` |
| 出图 | 只剩图片，找不到输入文件、参数或代码版本 | 同名 `.json` 保存输入、脚本和输出 SHA-256，以及命令、主题版本和 DPI |

PLINK 1.9 会把协变量中的数值 `-9` 也当作缺失。线性和逻辑关联在导出时仅将冲突列乘以可逆的 2 的整数次幂，报告中的 `plink_covariate_multipliers` 记录乘数。原表和表型缺失规则保持不变。请检查历史运行的 association.log 和 NMISS。FAM 必须使用无 BOM 的 UTF-8，非有限协变量会被拒绝。

QQ、Manhattan 和区域图将报告为零的 P 值用上三角标在正 P 值范围上方，实际大小未知。QQ 排序使用原始十进制 P 值。组内精确拟合仅保留描述性斜率。HC1 使用渐近正态推断，小样本结果应作为探索性证据。

<a id="start"></a>
## 快速上手

在仓库根目录的 Bash 中执行。每次使用新输出名。用 Codex 或 Claude Code 时，可先让 Agent 阅读 [SKILL.md](SKILL.md)，再要求它按样本类型做预检，列出排除对象和原因，等你确认模型后再分析。

### 1. 安装与离线测试

在 Python 3.10+ 环境中安装 NumPy 和 Matplotlib 等依赖。安装可能需要联网，测试使用本地数据。想画弦图时，把安装选项 `.[plots]` 换成 `.[chord]`。

```bash
python3 -m pip install '.[plots]'
python3 -m unittest discover -s tests -v
```

<a id="plant"></a>
### 2. 二倍体植物 · 从合成数据到株高关联

首行使用 PLINK 1.9 生成 120 个样本、10 条染色体的教学数据。按提示查看预检报告和 PCA，确认后输入 `RUN_LINEAR`。第 2、3 行分别检查 BED 与性状表的样本对应关系、表型记录质量。最后两行是两种模型示例，最后一行另需 GEMMA。

```bash
PLINK=plink1.9 bash examples/plant_diploid.sh crop
python3 plant_preflight.py --bfile crop/raw --ploidy 2 --chr-count 10 --pheno crop/traits.tsv --trait height --json
python3 noise_preflight.py --pheno crop/traits.tsv --trait height --out crop/noise.json
python3 gwas.py --plink plink1.9 run --bfile crop/raw --profile agriculture --chr-set 10 --pcs 3 --pheno crop/traits.tsv --trait height --backend plink --out crop-linear
python3 gwas.py --plink plink1.9 run --bfile crop/raw --profile agriculture --chr-set 10 --pcs 3 --pheno crop/traits.tsv --trait height --backend gemma --out crop-lmm
```

换成自己的材料时，同步修改染色体数、性状列和文件前缀。林木家系或近亲样本需要评估亲缘结构。技术重复、批次与种源混杂可先看[噪声预检](docs/NOISE_PREFLIGHT.md)。[植物流程](docs/PLANT_GWAS.md) · [从 VCF 和 Excel 开始](QUICKSTART.md)

<a id="poly"></a>
### 3. 同源多倍体 · 四倍体剂量

每行一个二等位位点，前五列为 `CHR BP SNP REF ALT`，后接唯一的样本 ID。硬调用用 `hard`，ALT 期望拷贝数用 `expected`，仅 `NA` 表示缺失。预检无需 R。最后一行需要 Rscript 和 **GWASpoly 2.14**。

```bash
p=tests/fixtures/polyploid
python3 polyploid.py preflight --genotypes "$p/hard.tsv" --input-format dosage-tsv --dosage-kind hard --ploidy 4 --inheritance autopolyploid --pheno "$p/pheno.tsv" --trait y --out tetra-check
python3 polyploid.py run --genotypes "$p/hard.tsv" --input-format dosage-tsv --dosage-kind hard --ploidy 4 --inheritance autopolyploid --pheno "$p/pheno.tsv" --trait y --out tetra-run
```

当前支持连续性状、加性模型、固定协变量与按染色体留一法（LOCO）亲缘矩阵。默认排除含缺失剂量的位点。先核对 `report.json` 的过滤数，再看 `association.tsv` 中的效应方向和失败检验。异源多倍体使用二倍体入口时，需提供亚基因组特异调用依据，见[设计契约](docs/EXTENSION_DESIGN.md)。

独立 CI 任务 `Real GWASpoly (2.14)` 使用固定的上游提交，在四倍体样例中核对样本、协变量、整数和期望剂量。测试按染色体重建 LOCO 亲缘矩阵，共用 rrBLUP 方差估计，用白化回归复核效应和 P 值。缺少 R、版本错误或跳过均使该任务失败。安装依赖后，设置 `REQUIRE_GWASPOLY=1` 并运行 `python -m unittest discover -s tests -p test_polyploid.py -k test_real_backend -v` 可复测。

<a id="microbe"></a>
### 4. 微生物 · 先看一行代表什么

| 分析对象 | 输入方向与约束 | 执行依赖 |
|---|---|---|
| 非致病分离株生态性状 | 每行一个特征，列为分离株。PAV 用 0、1 或 NA。当前可运行连续性状 PAV + LMM + kinship | **pyseer 1.4.2** |
| 16S、ITS 或宏基因组群落 | 每行一个样本，首列 `sample_id`。声明 `count` 或 `relative`。默认 TSS + LOG | Rscript 和 **MaAsLin 2（Maaslin2 1.15.1）** |

```bash
m=tests/fixtures/microbe
python3 microbe_isolate.py preflight --features "$m/pav.tsv" --feature-format pav --phenotypes "$m/traits.tsv" --trait height --trait-type quantitative --model lmm --structure "$m/kinship.tsv" --structure-format kinship --out isolate-check
python3 microbe_abundance.py preflight --abundance "$m/asv.tsv" --input-type count --metadata "$m/metadata.tsv" --exposure temp --covariates batch --random-effects site --out community-check
```

两条预检均可离线执行。确认样本、暴露、参考组及批次后，在对应环境把 `preflight` 改成 `run`，另选新目录。分离株结果为 `isolate.tsv`，需留意克隆结构和长距离 LD。群落结果为 `abundance.tsv`，保留后端 Q 值，禁止再次 BH 校正。相对丰度关联不能推断绝对菌量。

群落分析默认识别 `batch` 或 `sequencing_batch`。`--batch batch` 仅指定要检查混杂的列。用 `--covariates batch` 将批次作为固定效应纳入模型，适合按批次分组的重复观测也可用 `--random-effects batch`。有效样本中有多个批次且未调整时，标准错误和报告均会警告。查看 `batch_checked`（检查列名）、`batch_adjusted`（是否入模）和 `encoding`（设计列映射）。

有效样本仅有一个批次时，批次间差异无需估计，`batch_status` 为 `single_level_no_adjustment_needed`。其余状态为 `not_checked`、`unadjusted`、`fixed` 或 `random`。用 `batch_level_count` 核对水平数，按 `fixed_effects`、`random_effects` 和 `encoding` 对照 `design.tsv`。数值型批次作为固定效应时仍按连续变量编码。

随机效应模型保留原始拟合对象 `maaslin/fits/models.rds`，会增加内存和磁盘用量。逐特征使用 `lme4::isSingular(tol=1e-4)` 检查并写入 `singularity.tsv`。stderr 和 JSON 对每个异常特征分别告警，完整名单见 `singular_features`（奇异拟合）与 `singular_unassessed`（无法判断）。`singular_fit_status` 表示检查进度，`complete` 仅表示全部检查完毕。出现奇异拟合时请复核随机效应方差和分组信息。程序保留原始结果，不剔除特征或切换模型。

查看 `convergence.tsv` 和 JSON 的 `fit_diagnostics`，按特征核对优化器返回码、lme4 检查信息及奇异性。仅有奇异边界提示不会判为未收敛。非零返回码或其他 lme4 收敛提示记入 `nonconverged_features`。后端明确返回失败的特征记入 `failed_fit_features`，证据不足的记入 `convergence_unassessed`。未收敛的估计仍保留，`abundance.tsv` 的 `ok` 仅表示该项有可用数值。

读 `abundance.tsv` 时，先看原有的 `STATUS`。它只描述单个对比是否有数值结果。原八列顺序不变，末尾追加三列，同一特征的各个对比共享模型诊断。

| 新列 | 含义 |
|---|---|
| `FIT_STATUS` | `fitted` 表示有估计值或模型诊断证明已拟合，`fit_failed` 表示后端明确报告失败，`unassessed` 表示证据不足。 |
| `CONVERGENCE_STATUS` | 随机效应模型可为 `converged`、`nonconverged` 或 `unassessed`。仅固定效应或拟合失败时为 `not_applicable`。 |
| `SINGULAR` | `TRUE` 表示奇异，`FALSE` 表示未检测到奇异，`NA` 表示不适用或无法判断。 |

例如 `ok / fitted / converged / TRUE` 表示有数值结果且已收敛，但拟合奇异。按列名读取，避免依赖固定列数。

绘制丰度热图时使用 `heatmap --input-format effects`，绘制 QQ 图时使用 `qq --input-format microbe`。QQ 图仍需同目录中与结果表匹配的 `report.json`。热图右侧四列 S、N、F、U 分别表示奇异拟合、未收敛、拟合失败和诊断不全，多个标记可同时出现。QQ 图用红圈标出带提示的有效检验。图下注明各类涉及的特征数，同一特征的多个对比只计一次。stderr 和图旁的 `.json` 文件列出特征名。

带提示的数值仍按原规则绘制。缺失效应显示为灰色，缺少有效 P 值的检验没有 QQ 点，相关诊断仍纳入汇总。旧版八列表会注明诊断不可用。三列诊断不齐、取值无效或同一特征跨对比的诊断不一致时停止绘图。

每个色块对应同一行的一个诊断，灰度打印时按列位置和列头识别。图中优先标注异常特征，最多显示 40 个行名。行名省略时，图上数字为从上到下的行号（从 1 开始），完整对照表保存在图片路径后加 `.rows.tsv` 的文件中，例如 `effects.png.rows.tsv`（ROW、FEATURE、FLAGS）。旧八列表没有诊断栏，空标记表示无可用诊断。PNG、PDF、SVG 使用相同规则。

绘图前会核对同目录的 `report.json`。新版报告（`fit_diagnostics_version=3`）按特征保存 `fit_status`、`convergence` 和 `singular`。绘图时核对结果表哈希、特征集合、三项诊断和报告中已有的异常名单。报告中的 `convergence=fit_failed` 对应表中的 `FIT_STATUS=fit_failed` 和 `CONVERGENCE_STATUS=not_applicable`。发现冲突会停止出图。固定效应模型的 `singular=null` 对应表中 `NA`。

绘图 JSON 的 `model_diagnostics.report_check` 记录核对方式。直接核对为 `matched`。旧报告缺少独立拟合状态时，按原有模型诊断和有效估计推导，记为 `derived`。旧八列表没有诊断列，记为 `legacy_table`，无法逐项核对。独立的新版热图输入若缺少报告，会发出警告并记为 `no_report`。QQ 图始终要求匹配的发布报告。

版本 3 的随机效应结果需要将 `abundance.tsv`、`report.json`、`singularity.tsv` 和 `convergence.tsv` 保存在同一目录。按 `retained` 的顺序将后端编号 `f0`、`f1` 等映射回特征名。热图和 QQ 图会检查两份后端文件的 SHA-256、特征覆盖、奇异性、收敛状态、优化器返回码及诊断信息。缺失文件、重复编号或诊断冲突会阻止出图。校验不会重新拟合模型，也不能证明四份文件没有被同时改写。

绘图 JSON 的 `model_diagnostics.backend_check` 记录后端核对范围。完整核对为 `matched`，旧格式只能核对部分信息时为 `partial`，缺少可核对证据为 `unavailable`，仅固定效应为 `not_applicable`。旧版随机效应结果缺少后端文件时会警告。

GitHub Actions 的独立任务 `Real MaAsLin 2 (1.15.1)` 安装固定提交的真实后端，检查三种批次配置、随机效应拟合诊断及两种图的溯源校验。缺少 R、包版本不符或测试跳过都会使该任务失败。在已安装依赖的环境中，设置 `REQUIRE_MAASLIN2=1` 后运行 `python -m unittest discover -s tests -p test_microbe_abundance.py -k test_real_maaslin -v` 可复测。

独立 CI 任务 `Real pyseer (1.4.2)` 在独立的 Python 3.10 环境中从固定的上游提交安装真实后端。用打乱样本顺序的合成数据核对表型、特征和亲缘矩阵，比较亲缘矩阵与单位矩阵下的效应和 P 值。缺少后端、版本不符或跳过都会使该任务失败。将 pyseer 1.4.2 加入 PATH，设置 `REQUIRE_PYSEER=1` 后运行 `python -m unittest discover -s tests -p test_microbe_isolate.py -k test_real_pyseer -v` 可复测。

<a id="plots"></a>
### 5. 出图 · PNG、PDF 或 SVG

前两行可直接运行，后两行读取第 2 节教学结果。示例阈值为 0.05 除以 1,000 个模拟位点，实际研究按预定义检验家族设定。

```bash
python3 plot.py heatmap --input tests/fixtures/microbe/asv.tsv --labels both --dpi 300 --out asv.png
python3 plot.py genotype --input maize.csv --marker PZB00859.1 --trait-label "Ear height" --dpi 300 --out maize.png
python3 plot.py manhattan --input crop/height.assoc.linear --threshold 5e-5 --dpi 300 --out height.png
python3 plot.py qq --input crop/height.assoc.linear --dpi 300 --out height-qq.png
```

群落效应热图用 `heatmap --input-format effects`。微生物 QQ 用 `qq --input-format microbe`，完整结果表和原始 `report.json` 须同目录。LD 表按染色体和位置排序，灰格表示未报告的配对，真实零值保留。

<a id="validation"></a>
## 验证范围

- **精简 Linux 环境** · Python 3.12，无 R、PLINK、pyseer 和 pyCirclize。unittest 运行 149 项，144 项通过、5 项跳过，另有 1 个 PLINK 测试类在初始化时跳过。因此汇总为 6 次跳过、0 失败。
- **GitHub Actions** · Python 3.10、3.12 均通过回归、PLINK 示例、出图、GEMMA 扩展流程和植物教学流程。公开玉米数据校验另需联网。[主分支运行记录](https://github.com/wonlifelong/first-gwas-skill/actions/runs/51335125316)
- **验证范围** · CI 使用合成样例运行 GWASpoly、pyseer 和 MaAsLin 2 真实后端。实际研究仍需检查群体结构、模型适用性和统计校准。

跨平台 CI 在 Windows Server 2025 和 Intel macOS 15 上使用 Python 3.12、PLINK 1.9（2024-10-22）、基础 R 与绘图依赖，运行完整回归测试。真实 PLINK 示例覆盖含空格的路径和 PNG 输出。Windows 跳过两个 POSIX Bash/符号链接运行测试，它们由 Linux 和 macOS 验证；Slurm 路径检查使用已配置的 Python 解析符号链接和未创建的目录，兼容 Linux 和 macOS。GEMMA 真实运行及三个固定版本真实后端由 Linux 流程覆盖。Slurm 仅验证脚本生成和运行前路径检查，不提交调度任务。Apple Silicon 独立 CI 使用 macOS 15 原生 ARM64 Python 3.12、R 4.4.3 和 官方通用 PLINK 1.9.0-b.7.7（2024-10-22）的 ARM64 切片执行完整回归。另在同一 ARM64 Python 环境通过 Rosetta 调用同一归档的 x86_64 切片，复测含空格路径、真实线性/逻辑回归、结果核对及 Manhattan、QQ 图输出。CI 校验运行器、解释器、R 和 PLINK 的架构，Rosetta 不可用或测试跳过均使对应任务失败。三个真实后端和真实 GEMMA 仍仅在 Linux 验证。Rosetta 覆盖 Intel PLINK 子进程，不覆盖整个 Python/R 译码环境。

## 研究使用与致谢

限个人及团队非商业学习和研究，禁止商业服务与产品集成。原始贡献按[非商业源码许可](LICENSE.md)提供，第三方工具和数据各自适用原有条款。软件按现状提供。禁止伪造、篡改、误导性图像处理和抄袭。保留原始数据与排除记录，发表前独立复核方法和结论。请勿将未公开原始研究数据用于模型训练，或上传到可能将其用于训练的服务。分享 JSON、日志和图片前检查样本标识及路径。

[完整工作流](WORKFLOW.md) · [原版进阶指南：INT、GEMMA、敏感性分析、注释与 Slurm](https://github.com/wonlifelong/first-gwas-skill/blob/bc39369ea150da501afa833794842059425f5891/README_EN.md#defensive-input-and-result-audits)

教学流程参考 [Marees 等](https://doi.org/10.1002/mpr.1608)及其[教程仓库](https://github.com/MareesAT/GWA_tutorial)，分析依赖 [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) 等工具。Skill 的组织方式参考 firstsun-dev 的 [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)。`maize.csv` 源自 [GAPIT 公开玉米教学数据](https://github.com/jiabowang/GAPIT/tree/ddf839ada45b668d821a8e324d477f7fc54a6e71/Documents)。请引用实际使用的代码提交、软件与数据来源。
