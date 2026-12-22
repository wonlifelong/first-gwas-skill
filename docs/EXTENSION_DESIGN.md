# first-gwas-skill 多倍体与微生物分析架构设计

第一阶段交付，供实施前审阅。审查对象为本地 `main` 工作区，包含前序模块重构和绘图扩展。本阶段只形成设计文档。

## 1. 仓库审查

| 入口 | 当前行为 | 设计结论 |
|---|---|---|
| `plant_preflight.py` | 已接受整数 `--ploidy`。小于 1 记入错误，其他非 2 值仅产生警告，后续继续检查 BED/BIM/FAM。报告也声明 BED/BIM/FAM 无法验证原始倍性与剂量 | 将材料倍性与输入表示分别声明。未来在确定是未拆分多倍体后，于现有 BED 检查之前拒绝这一路由 |
| `agricultural.py` | 传统 PLINK 配置在用户未指定时将 HWE 默认设为 `1e-6`。农业 profile 和 GEMMA 配置没有这个默认值 | 剂量路线从入口隔离，拒绝 `--hwe`，包括显式传入的 0。独立路由可以防止仅关闭 HWE 后仍误跑二倍体模型 |
| `gwas.py` 与 `gemma_backend.py` | 现有基因型输入和预检按 PLINK BED/BIM/FAM 组织 | 继续服务有效的二倍体表示。多倍体剂量调用独立后端 |
| `io_utils.py`、`audit.py`、`multiple_testing.py`、`plot.py` | 下游按 ADD 行消费关联结果，解析器支持缺失 P。校正家族以有效 ADD 检验为单位 | 一个性状与一个主模型输出一张完整测试表。无坐标或非加性模型走独立结果表 |

PLINK 1.9 BED 的四种编码对应两种纯合、杂合和缺失，无法保存四倍体的五个剂量等级。剂量文件不经过 BED 转换。[PLINK 1.9 文件格式](https://www.cog-genomics.org/plink/1.9/formats#bed)

## 2. 植物多倍体

### 2.1 分类与路由

- **异源多倍体**只有在参考组装、位点归属和调用方法支持亚基因组特异的二倍体调用时，才可将对应位点交给现有二倍体管线。保存原始材料倍性、亚基因组命名、参考版本、调用依据和跨同源拷贝的歧义排除记录。异源身份本身不能证明二体遗传。亚基因组分开输出时，跨亚基因组联合筛查需预先定义全研究检验家族，单独校正各表不能作为全研究校正。
- **同源多倍体**独立使用剂量入口，要求 `--ploidy` 和 `--inheritance autopolyploid`。普通 BED、混合倍性、倍性未知和亚基因组归属无法验证的数据在受支持的入口处给出明确原因。未来为原有预检提供显式 `diploid-subgenome` 表示及说明文件入口，分别记录材料倍性与输入倍性。项目可保留现有未声明倍性的二倍体用法。

### 2.2 输入契约

| 格式 | 拟议支持 |
|---|---|
| 剂量 TSV，MVP | UTF-8、带表头、位点为行。元数据列 `CHR BP SNP REF ALT`，之后每列一个 `sample_id`。二等位，一个位点一行。整数剂量和期望剂量分别显式声明为 `hard` 与 `expected`。TSV 仅接受 `NA` 作为缺失 |
| VCF DS，第二步 | 只读二等位记录的样本级 `FORMAT/DS`。要求调用器文档和入库元数据明确 DS 计量为 ALT 拷贝期望值、尺度为 `0..ploidy`，不能仅凭观察值猜测尺度。保留小数。点号为缺失。多 ALT、向量 DS、未声明或与约定不符的 DS、部分 GT 和不兼容的 GT 倍性均报告原因。GT 存在时用来交叉验证倍性，缺失时按声明的调用来源处理。压缩 VCF 用可选的 HTSlib Python 绑定，固定其经测试的版本 |
| 表型与协变量 | 每个样本一行，统一用唯一 `sample_id`。外部表可由 FID/IID 显式映射，禁止拼接后猜测身份。按键对齐并使用基因型原始顺序。默认拒绝 ID 集合不一致，显式允许交集时记录各表排除样本及分析 N |

所有剂量须有限且在闭区间内，`hard` 必须为整数。空格、NaN、Inf 不等同于缺失。唯一位点 ID、正整数 BP、有效 ALT/REF 和参考一致性在导入阶段检查。报告记录样本与位点缺失率、剂量分布、低信息位点、单态位点、亲缘矩阵构建前后 N 和各过滤原因。QC 阈值以显式选项声明。硬调用可报告少数等位拷贝数，期望剂量只能报告期望拷贝数。来源文档与实测校验共同确定 VCF DS 的语义。[VCF 规范](https://samtools.github.io/hts-specs/) · [GWASpoly 手册](https://polyploids.r-universe.dev/GWASpoly/doc/manual.pdf)

### 2.3 模型和依赖

| 路线 | 能力与实施成本 | 建议 |
|---|---|---|
| R GWASpoly | 现成多倍体剂量与亲缘 K 模型。可为每条染色体构建 LOCO 亲缘矩阵。文档明确小数剂量用于加性模型，其他模型会舍入。需 Rscript、固定 GWASpoly 版本及 R 包依赖，独立环境维护 | **MVP 后端**。仅支持单次测量的连续性状、加性效应、固定协变量和 LOCO。用定版 R 适配器及直接 R 对照验证 |
| Python 剂量 LMM | 连续剂量可作为固定效应，模型为 `y = Xβ + dγ + u + ε`，其中 `u` 的协方差由剂量亲缘 K 给出。NumPy/SciPy 可实现线代与受限似然优化，但仍需验证边界方差、秩亏、检验校准、LOCO、缺失策略和跨平台数值误差。通用按组随机截距不能替代任意 K | 后续独立里程碑。先验证小矩阵参考值、样本置换不变性和空模型校准，再与统一 K、协变量和检验定义的 R 参考结果比较 |

GWASpoly 手册说明纯整数和含小数输入可能采用不同的缺失插补规则。MVP 默认先排除含缺失剂量的位点，避免隐式插补，同时报告样本及位点缺失信息。支持缺失插补前须确定规则和时点，记录插补量，并在测试中独立核对 K 与扫描是否使用预定数据。单染色体、LOCO 无足够位点、秩不足、表型无变化或残差自由度不足时中止。二分类、非加性、重复测量和混合倍性分别评估。报告注明近亲、极端剂量频率、表型与群体高度重合和显著位点之间的 LD 可能影响推断。[GWASpoly 操作文档](https://jendelman.github.io/GWASpoly/GWASpoly.html) · [GWASpoly 手册](https://polyploids.r-universe.dev/GWASpoly/doc/manual.pdf)

### 2.4 模块、接口与下游契约

```text
polyploid.py CLI / execute(options) -> dict
  -> dosage_io.py          剂量矩阵与 VCF 导入
  -> dosage_preflight.py   倍性、样本对齐、QC、模型可估性
  -> gwaspoly_backend.py   调用定版 R 适配器并验证后端产物
  -> polyploid_results.py  标准表、QC 状态、日志和溯源
```

提议 CLI 为 `python polyploid.py preflight|run --genotypes FILE --input-format dosage-tsv|vcf-ds --dosage-kind hard|expected --ploidy 4 --inheritance autopolyploid --pheno FILE --trait NAME [--covar FILE --covar-cols ...] --out DIR`。Python API 接收有类型的选项并返回报告，数据问题抛 `ValueError`，后端失败抛 `RuntimeError`。预检不需要 R，运行时才检查外部程序。后端用参数数组调用，写入新输出目录，报告版本、输入哈希、命令、失败阶段和发布状态。

- 主表为 `CHR BP SNP P TEST`，`TEST=ADD`。可附 `REF ALT BETA N` 等已验证字段，效应方向为每增加一份 ALT 拷贝。预检过滤及后端估计失败分别统计保留。在预定义测试家族内失败的位点输出 `P=NA` 并记录原因。
- GWASpoly 暴露的显著性分数是 `-log10(P)`。从完整分数结果导出并校验 `P`；极小 P 用十进制科学计数法避免回算下溢。精确性限于后端分数精度，非有限分数需检查后端状态，禁止直接作为有效 P。显著位点摘要单独保存。
- 端到端验收用同一份完整 `association.tsv` 运行 `audit.py results`、`multiple_testing.py`、Manhattan 和 QQ。分别报告预定位点、有效 P 和失败位点。当前校正工具按有效 P 计数，若研究方案要求包含失败位点的保守分母，须另在报告中明确。跨表型和多模型校正需先定义家族。[GWASpoly 结果格式](https://polyploids.r-universe.dev/GWASpoly/doc/manual.pdf)

### 2.5 独立测试夹具

放在 `tests/fixtures/polyploid/`。手工夹具覆盖 0–4 全剂量、合法小数、DS/TSV 等价、输入尺度歧义、混合倍性、非法值、非法坐标、重复样本、打乱样本顺序、缺失和误交 BED。LOCO 统计夹具用多个合成染色体与相关家系，包含已知 ALT 加性信号和受家系影响的无效位点。多随机种子评估空模型错误率，比较有无 K 的结果，检查效应方向与校正分母。小夹具只保证流程和数值对齐，不能单独验证功效或错误率。

## 3. 微生物统计模块

分离株模块的实施与验证范围为非致病分离株的常规生态性状及合成数据。群落模块面向内生菌、根际等群落丰度与环境变量。两套模块各自管理输入、后端和结果家族。

### 3.1 分离株关联 `microbe_isolate.py`

| 接口 | 提议 |
|---|---|
| CLI | `python microbe_isolate.py preflight|run --features FILE --feature-format pav|unitig|snp --phenotypes FILE --trait NAME --trait-type quantitative|binary --model lmm|fixed --structure FILE --structure-format kinship|distance [--covariates FILE] --out DIR` |
| Python API | `preflight(options: IsolateOptions) -> dict` 与 `execute(options: IsolateOptions) -> dict`。报告区分排列差异、排除、估计失败和有效检验 |
| 外部依赖 | 独立、锁版本的 pyseer 环境，通过可执行程序调用。特征由用户提供，MVP 不生成 unitig/k-mer。先用合成 PAV 和连续表型打通 LMM，随后验证其他输入与二分类模型 |

**校验。** 每个分离株只出现一次，核对特征矩阵、表型、协变量和结构矩阵 ID。结构矩阵需方阵、对称、有限且行列 ID 一致。LMM 输入检查 K 的半正定性；距离输入检查非负与近零对角线。PAV 使用显式 0/1，缺失须显式标记，导入时按记录规则排除含缺失的特征，空格不能补作缺失。单倍体 SNP 入口拒绝混合倍性、杂合 GT 和混样表示。真菌仅考虑已确认单倍体且样本定义清楚的分离株。禁止 HWE 和二倍体杂合度 QC。

**方法警告。** 报告有效 N、少数类别数、携带与不携带样本数、单态与低频过滤、表型和谱系重合、缺失差异、结构矩阵与分析样本不匹配、收敛与可分离性。克隆结构和长 LD 下，很多特征可能携带同一个统计信号。二分类固定效应模型单独验证并保留后端的分离与拟合诊断；pyseer 的 LMM 将表型视为连续，因此它不是二项 GLMM。测试家族记录特征数和唯一模式数，在预定义的有效家族上计算校正，以全结果而非显著子集作 QQ。无真实坐标的 PAV/unitig 输出 `FEATURE_ID P BETA N STATUS` 等字段，无需虚构 `CHR/BP`。可映射 SNP 的坐标图另建适配器，保留单倍体效应含义。[pyseer 使用文档](https://pyseer.readthedocs.io/en/master/usage.html)

### 3.2 群落丰度关联 `microbe_abundance.py`

| 接口 | 提议 |
|---|---|
| CLI | `python microbe_abundance.py preflight|run --abundance FILE --metadata FILE --exposure NAME [--covariates ...] [--random-effects ...] --normalization tss|clr --transform log|none --out DIR` |
| Python API | `preflight(options: AbundanceOptions) -> dict` 与 `execute(options: AbundanceOptions) -> dict`。输出每一特征及预定对比的效应、P、q、N、拟合状态和模型信息 |
| 外部依赖 | Rscript、定版 Bioconductor MaAsLin 2 和其 R 包依赖。默认方案候选为 TSS 加包内 log 转换并固定版本。CLR 方案要求记录零值处理与伪计数，且采用 `--transform none`，避免在 CLR 后再做 log。纯 Python 回归或混合模型方案需要单独验证变换、随机效应和多重检验，留到后续评估 |

**校验。** TSV 固定为样本行、特征列，第一列为唯一 `sample_id`。元数据按键重排并记录缺失引起的排除。计数为非负整数，丰度为非负有限值，输入类型显式声明。全零样本失败或按预设策略排除，全零或低流行率特征按预注册阈值报告。随机效应分组需有可估的重复与独立层级，检查协变量共线、暴露变化、参考组、测序批次和处理是否完全重合。

**方法警告。** 相对丰度与 CLR 结果解释为组成上的关联，绝对丰度变化需要额外测量。记录测序深度、稀疏性、伪计数、过滤和批次，检查不平衡和随机效应奇异拟合。预先定义主暴露、对比和检验家族。保留后端 q 值及其家族，禁止对已校正结果做第二次 BH。探索性比较单独标注。群落结果用关联热图和效应图，表中保留 `FEATURE EXPOSURE CONTRAST BETA P Q N STATUS`，与植物关联表分开。[MaAsLin 2 官方文档](https://bioconductor.org/packages/release/bioc/vignettes/Maaslin2/inst/doc/maaslin2.html) · [MaAsLin 2 论文](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1009442)

### 3.3 模块隔离与验证顺序

1. **先做三个独立预检。** 实现各自的输入、报告和拒绝规则，植物多倍体、分离株、群落分别使用测试夹具目录。可共用底层 UTF-8 读写、文件哈希、报告发布及样本键对齐工具，独立定义模型、标记状态和校正家族。
2. **再做三条最短可验证的端到端路线。** 剂量 TSV + GWASpoly 加性 LOCO，合成 PAV + pyseer 连续性状 LMM，丰度 TSV + MaAsLin 2 单主暴露。将包装器的完整输出与固定版本后端的直接运行比较，核对有效 N、效应方向、P、排除原因和输出不覆盖。
3. **扩展输入和模型。** 多倍体添加 VCF DS，分离株添加预计算的合成 unitig、单倍体 SNP 与经过验证的二分类模型，群落添加 CLR 与重复测量随机效应。逐一测试缺依赖、后端失败和标记不可估的报告。
4. **模拟检验校准。** 分离株夹具用合成 0/1 PAV/unitig 和非致病生态性状，包含重复模式、单谱系特征、样本错序、结构不匹配和无效位点；用多个合成谱系、空模型重复及已知信号验证。群落夹具用模拟 OTU/ASV 计数和环境元数据，覆盖测序深度差异、批次混杂、全零、稀疏、重复测量和潜在闭合效应。记录多随机种子的零假设误报与效应恢复，报告哪些结论受模型设定限定。
5. **回归门槛。** 基础 CI 无需 R 或 pyseer，执行解析、拒绝、模拟后端和现有 `python3 -m unittest discover -s tests -v`。独立固定环境执行真实外部后端对照。复核现有二倍体 CLI、JSON 和文件防覆盖行为，记录可复现的环境与版本。

本阶段已审查仓库和后端文档，未安装或运行候选后端。以上接口、数据契约和校准方案均为待验证的实施设计。
