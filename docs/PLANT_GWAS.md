# 二倍体植物 GWAS 教学示例

运行 `bash examples/plant_diploid.sh 新输出目录`。脚本要求 Bash、Python 3.8+、PLINK 1.9，以及现有 plot.py 使用的 NumPy 和 Matplotlib。可用环境变量 PLINK 和 PYTHON 指定可执行程序。输出目录必须尚未存在，每次重跑使用新目录。

仓库 maize.csv 保存三个候选 SNP，适用于现有 stress.py 和基因型图教学。它缺少完整的全基因组标记面板，无法支持这里的剪枝和 PCA 示例。因此脚本生成明确标记的合成 VCF，固定随机种子 251，包含 120 个样本、10 条核染色体、1000 个独立双等位位点和一个独立随机连续表型。染色体数量借用玉米的教学设置，坐标和参考名称均为 synthetic-only。数据不模拟真实玉米 LD、家系或性状遗传力。

脚本所有 PLINK 调用统一经过 run_plink，携带 `--chr-set 10 no-x no-y no-xy no-mt --allow-no-sex --threads 1`。真实物种需核对参考组装版本、核染色体数和标签，再调整统一参数及预检声明。`--allow-extra-chr` 只能放宽标签读取，仍需检查各分析实际使用的染色体。倍性必须追溯原始基因型来源。

流程依次完成 VCF 转 BED、plant_preflight.py 样本匹配、质控前后缺失率报告、基础 QC、LD pruning、三主成分 PCA、audit.py 完整样本和协变量秩审计，再进入人工审查。表型故意按相反顺序写出，FID/IID 用于匹配。QC 示例采用 geno/mind 0.02 和 MAF 0.05，LD 窗口为 50 个位点、步长 5、r² 0.2。真实项目需依据样本量、分型质量和 LD 结构确定这些值。流程保留完整 QC 位点用于关联，剪枝面板用于 PCA。

人工节点会在终端等待输入 RUN_LINEAR。先检查各阶段日志、缺失率、有效表型数、PC 图和 covariate_audit.json，再决定模型。自交或近交材料的 HWE 偏离可以来自繁殖系统，家系和相关种质的残余亲缘也可能超出固定 PC 的校正范围。连续性状相关面板应考虑现有 GEMMA 后端的 K 加协变量模型，或经验证的 GAPIT 混合模型配置。克隆重复、多环境重复、空间设计和二分类不平衡需要与设计相适应的模型。选择其他模型时在此停止，并为该模型安排独立输出目录。

本示例的独立合成样本和连续随机表型用于演示 PC 调整线性回归。HWE 筛选及亲缘删除均未启用。用户确认后，脚本运行关联并调用现有 audit.py、plot.py 生成结果审计、Manhattan 和 QQ 图。显著性阈值使用 0.05 / QC 位点数，检验家族限定为这一个表型的预定 QC 面板，包括最终检验失败的位点。它可能比按有效检验数计算更保守。图中阈值与结果审计一致，显著行数不能直接当作独立位点数量。多个表型、环境或模型需要重新确定检验家族。

主要输出包括 versions.txt、preflight.json、missing.*、qc_missing.*、ld.prune.in、pcs.eigenvec、covariate_audit.json、height.assoc.linear、threshold.txt、results.json 及三张图。预检中的生物学元数据均为声明。输入错误中止流程，人工拒绝退出码为 3。

2026-12-10 核验记录：已对照现有 audit.py、plot.py 参数和 PLINK 1.9 官方输入、转换文档检查命令。已在获准的本机环境确认 PLINK 1.9.0-b.7.7（22 Oct 2024），染色体 25 测试和 linear/logistic demo 通过。完整合成教学流程已在本机 GNU Bash 5.3.15 与该 PLINK 版本运行通过，得到 1000 个有效检验及 PCA、Manhattan、QQ 图；Linux CI 状态需另行核对。脚本会在运行时检查 PLINK 1.9 版本并记录 Python 和绘图依赖版本。产物存在和检验数已核对，图像的科学解释仍需人工审阅。

参考 [PLINK 输入](https://www.cog-genomics.org/plink/1.9/input)、[数据转换](https://www.cog-genomics.org/plink/1.9/data)、[LD pruning](https://www.cog-genomics.org/plink/1.9/ld)。

预检 JSON 包含用户声明和错误中的文件路径，分享前检查这些字段。Manhattan 图按数字编号排序，再按其他标签的字典序排序；Chr10 会先于 Chr2，应核查图轴与参考清单。
