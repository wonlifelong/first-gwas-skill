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
- **仍需目标环境验证** · GWASpoly、pyseer、Maaslin2 已覆盖输入预检和模拟后端结果解析。真实效应估计、P 值及校准仍需在指定版本下独立核对。

## 研究使用与致谢

限个人及团队非商业学习和研究，禁止商业服务与产品集成。原始贡献按[非商业源码许可](LICENSE.md)提供，第三方工具和数据各自适用原有条款。软件按现状提供。禁止伪造、篡改、误导性图像处理和抄袭。保留原始数据与排除记录，发表前独立复核方法和结论。请勿将未公开原始研究数据用于模型训练，或上传到可能将其用于训练的服务。分享 JSON、日志和图片前检查样本标识及路径。

[完整工作流](WORKFLOW.md) · [原版进阶指南：INT、GEMMA、敏感性分析、注释与 Slurm](https://github.com/wonlifelong/first-gwas-skill/blob/bc39369ea150da501afa833794842059425f5891/README_EN.md#defensive-input-and-result-audits)

教学流程参考 [Marees 等](https://doi.org/10.1002/mpr.1608)及其[教程仓库](https://github.com/MareesAT/GWA_tutorial)，分析依赖 [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) 等工具。Skill 的组织方式参考 firstsun-dev 的 [Book Distiller](https://github.com/firstsun-dev/skills/tree/main/custom/basic/book-distiller)。`maize.csv` 源自 [GAPIT 公开玉米教学数据](https://github.com/jiabowang/GAPIT/tree/ddf839ada45b668d821a8e324d477f7fc54a6e71/Documents)。请引用实际使用的代码提交、软件与数据来源。
