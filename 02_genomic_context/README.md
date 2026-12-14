# 人源 ERV 基因组位置与 chr20 同类比较

先看 [中文分析报告](analysis_report.md) 和 [chr20 结构图](figures/G_chr20_genomic_structure.pdf)。主结果来自全部表达靶 ID、完整的原始双端预测和项目现有参考注释。所有主表均为 UTF-8 TSV，压缩 TSV 可直接由 R 或 pandas 读取。

## 数据表

| 文件 | 一行代表什么 | 读法 |
|---|---|---|
| [input_manifest.tsv](input_manifest.tsv) | 一个输入或核对用输入 | 路径、版本或作用、字节数、SHA-256。项目内为根目录相对路径，服务器下机文件为原本地绝对路径 |
| [human_erv_genomic_context.tsv](human_erv_genomic_context.tsv) | 一个原始位点 × 一个转录本视图 | 共 15,172 行，以 locus_id + view 识别。查互斥分类、全部标签、同反链覆盖和功能区 bp |
| [human_ltr_genomic_context.tsv](human_ltr_genomic_context.tsv) | 一侧末端 × 一个视图 | 共 30,344 行。region 给出基因组左右，biological_region 给出方向，分列各功能区的并集长度和占本端的比例 |
| [erv_structure_evidence.tsv](erv_structure_evidence.tsv) | 一个原始位点 | 7,586 行，含原 BLAST 标签、双端命中来源与模型、全长序列方向、比对分子分母、TSD、gag/pol/env 的原表状态 |
| [structural_candidate_counts.tsv](structural_candidate_counts.tsv) | 一个比较集合 × 注释视图 × 末端证据口径 | 主口径筛选 view=all、definition=supported_ends。前四列计数覆盖全目录，of_previous 列仅计上一步已通过者 |
| [utr_overlapping_candidates.tsv](utr_overlapping_candidates.tsv) | 至少一端预测 LTR 与 3′ UTR 相交的位点 | 65 行，含 S1 证据不足或冲突者，以 S2=pass 可获得 36 条主口径 UTR 候选 |
| [chr20_structural_comparators.tsv](chr20_structural_comparators.tsv) | 一个可比较的 UTR 交叠位点 | 全名单、宿主、同类层级、全基因与非重叠配对、能否排在 chr20 前。shown_F 为图 F 所绘的目标和四条严格同类 |
| [structural_cis_comparison.tsv](structural_cis_comparison.tsv) | 一个结构或位置集合 | 各指标独立给出有数据的位点数、中位数、四分位数 |
| [audit/locus_cis_metrics.tsv](audit/locus_cis_metrics.tsv) | 原始目录中的一个位点 | 关联基因数、非重叠基因数、可评估器官、距离、最佳配对 ID 与排名、检测率及组别 |
| [audit/candidate_membership.tsv.gz](audit/candidate_membership.tsv.gz) | 一个位点 × 转录本视图 × 末端定义 | 每一集合都有 pass / fail / unknown。全部通过 ID 另见 [通过名单长表](audit/passing_candidate_ids.tsv.gz) |
| [audit/terminal_utr_hosts.tsv](audit/terminal_utr_hosts.tsv) | 一个端 × 一个具体 UTR 宿主 × 视图 | 相交坐标、转录本、宿主内外长度、是否跨同一宿主的 3′ 边界 |
| [audit/internal_and_domain_genomic_context.tsv.gz](audit/internal_and_domain_genomic_context.tsv.gz) | 两端之间的区间或一条预测域片段 × 视图 | internal 为整段内部，domain 为一个 LTRdigest 蛋白模型命中，两者不相加。同一模型可有多段命中 |
| [audit/chr20_chr11_context_ranks.tsv](audit/chr20_chr11_context_ranks.tsv) | 目标或历史备选 × 背景 × 关联范围 | belongs 表示是否属于该集合。被排除的集合不产生排名 |
| [audit/transcript_view_rank_sensitivity.tsv](audit/transcript_view_rank_sensitivity.tsv) | 专题集合 × 视图 × 关联范围 × 末端定义 | chr20 的名次及排在它之前的所有 ID。shared_by_both 为两个视图均满足 |
| [audit/structure_enrichment.tsv](audit/structure_enrichment.tsv) | 一个探索性比较 | 2×2 单元数、Fisher OR、P、BH 校正、调整 OR 和 95% CI |
| [audit/chr20_transcript_check.tsv](audit/chr20_transcript_check.tsv) | 一个 CSNK2A1 转录本 | Ensembl 112 所有转录本及相交的 RefSeq 转录本，含零重叠的 Ensembl 记录 |
| [audit/quant_reference_match.tsv](audit/quant_reference_match.tsv) | 一个本地候选 GTF | 真实 quant.sf 中 ENST ID、版本和剪接长度的一致数 |
| [audit/verification.json](audit/verification.json) | 本次复核摘要 | 分母、闭区间、五类旧结果一致性、排名及图件完整性 |

## 位置定义

GRCh38/hg38 的文本表使用 1-based closed 区间 [s,e]，长度为 e−s+1。转换到 BED 或 UCSC genePred 时使用 [s−1,e)，反向转换把 start 加 1，end 保持原值。负链只交换生物学 5′/3′ 的称呼，基因组起点始终小于终点。GFF 的 seq 序号按原 FASTA 记录顺序对应 RefSeq accession，核查源 GFF 的序列长度、父子关系与左右坐标。FASTA 逐条与表达靶的正向或反向互补序列核对。Ensembl 染色体名使用 GRCh38.p14 assembly report 和 Prompt 01 等价序列别名。

全部转录本视图使用 Ensembl gene 跨度及基因全部转录本特征。主要转录本视图依 MANE Select、Ensembl canonical、最长剪接长度、ID 顺序从每个基因选择一条。启动子邻近区沿用项目转录本 TSS ±2,000 bp（含 TSS，共 4,001 bp，染色体起点外不计）。所有功能区覆盖在各自类别内按区间并集取长度。内含子先在每个转录本中由相邻外显子推导，再取并集，同一碱基可以在不同转录本中分别落入内含子和外显子。

互斥显示顺序为 CDS、跨任一基因边界、3′ UTR、5′ UTR、其他外显子、内含子、启动子邻近、基因间区。这一顺序仅决定图 A 的颜色。multilabel、各类别 bp 和对特定宿主的判断均单独保留。整段与一个基因相交且部分超出其跨度即记跨界，包括包住整个基因的区间。专题 S3 还要求同一末端与同一宿主的 3′ UTR 相交，并向该宿主的 3′ 一侧伸出。相对链向以原 ERV 方向与各宿主基因方向计算，两条链分别求并集。独立的基因间区集合允许与基因外的启动子邻近区相交。严格内含子集合要求整段被内含子覆盖且任何转录本外显子交叠为零。S4 要求合格端在所有 Ensembl 转录本和 RefSeq 可核对的 CDS 中均为零，主要转录本视图同样采用这项全转录本保护。RefSeq 使用 genePred 编码区与各外显子的交集。Ensembl 单独标注的 stop_codon 长度另列。

## 结构证据和未知

- supported_ends 采用两端分开比对的 RepeatMasker/Dfam 结果，注释主类为 LTR、无明确非 LTR 命中且每端至少有一个模型名称未显式标记为内部。沿用原末端命中，不增加最小覆盖阈值。同一端仅明确非 LTR 则双端支持不通过，混合、证据缺失与仅显式内部模型记未知。两端都仅有 LTR 类命中的位点有 2,068 条，其中 43 条因至少一端只有显式内部模型而未计入 2,025 条。原始预测口径 predicted_ends 用于敏感性比较。所有原位点均保留。
- structure_evidence 的 confirmed 指本数据内的操作性判定，要求双端获支持、存在确切 TSD 及亲本序列与参考吻合。supported 允许有一致的双端注释但序列或 TSD 核对不足，本次为 0；ambiguous 包括末端发生冲突、仅有单端或其他不确定证据；unknown 指两端均无 RepeatMasker 命中。confirmed 有 2,025 条、ambiguous 有 5,477 条、unknown 有 84 条。实际局部覆盖长度及非 LTR 命中始终单列。结构域标记取自原始六列表，not_annotated 表示原表未标注。域的基因组坐标另来自原始 GFF 的 protein_match。
- 双端序列相似性为全局成对比对（match +2，mismatch −1，gap open −5，gap extend −1），相同列数除以含缺口的全部列数。harvest_similarity_pct 保留原调用器数值，其算法不同。每一长度的 TSD 仅比较紧邻整条 ERV 外侧的两个同长正链片段，无移动边界、错配或 N 通配。tsd_lengths 输出所有完全匹配的长度，tsd_max_bp 为最大者。caller 字段核验原报告自身的长度和双链方向。每条位点的 5–20 bp 均可评估。
- 既有整段 RepeatMasker 查询覆盖 6,468 条，另外 1,118 条的整段模型和整段 Alu 状态留为 NA。两端注释覆盖所有 7,586 条，末端与整条序列查询是否共享模型另列。比对使用的 Dfam 模型与 RepeatMasker 属于同一条证据链，不能作为两票独立支持。UCSC 局部表仅用于 chr20 的补充核验，其他位点的 UCSC 字段为 NA。全目录未重跑 RepeatMasker。
- 末端位置未知、染色体未被某注释覆盖或没有可估计检验时，不以零值代替。数值 0 表示该定义下实际可计数的零，NA 表示不可估或不适用。对原始输出中没有符号的基因使用 Ensembl gene ID。S1 的 non-LTR 不通过是针对双端注释支持的判定；内部仍可包含 ERV 来源片段。S1–S5 的三值逻辑见[计算规则](analysis_rules.md)。

## cis 定义

沿用 Prompt 01 对人源七器官的结果，以整条 ERV 到附近基因基因跨度 TSS 的最短距离 ≤100 kb 建立窗口。表达 TPM 和发育年龄 days 取秩，控制 days 后估计偏 Spearman 相关。沿用每器官全部可评估配对 BH 校正的 FDR <0.05 且 |ρ| >0.3。甲基化、细胞类型组成等因素未纳入该模型。nonoverlap 要求目标基因跨度与整条 ERV 的交集为 0。在已估计检验中没有出现阳性时，显著基因“观察数”可为 0，但 S5 门槛另外检查可评估性。邻域未知时计数为 NA。

median_abs_rho_all_tests 先对一个位点所有可评估配对×器官取绝对偏相关的中位数。best_support 是最佳单一配对的同向显著器官数，绝不跨基因拼接器官。best_median_abs_rho 是该最佳配对所有可评估器官绝对偏相关的中位数。排名第三指标 best_concordant_strength 采用 Prompt 01 与主方向一致的偏相关绝对值的中位数。nearest_significant_tss_bp 为实际观察到阳性的基因中 TSS 到全区间的最小距离，各种距离不混用。

Fisher 比较中，结构未知和没有可估计非重叠配对的位点不进入该项分母。结局为观察到至少一个非重叠显著基因。调整模型为二项 logistic，控制 log(ERV 长度)、TPM > 0 的实际样本比例、log(1+邻近基因数量) 和 log(1+可估计非重叠基因数量)，HC1 标准误构建 Wald 区间。当 2×2 表任一单元格小于 5 时保留粗比较，不估计调整 OR。粗检验和调整检验分别对全部可算的组别检验作 BH 校正。

## 图件

PDF 为可缩放矢量版，同名 PNG 可直接插入文档。图的数值底稿在 [figures/source_data](figures/source_data/)。

| 图 | 内容 |
|---|---|
| [A 全目录位置组成](figures/A_genomic_positions.pdf) | 两种转录本视图的互斥分类及实际数量 |
| [B 区域重叠热图](figures/B_functional_overlap.pdf) | 整段、5′ LTR、3′ LTR 的功能区重叠率，分母为可评估区间 |
| [C 专题集合数量](figures/C_nested_candidates.pdf) | 左图为通过数的对数轴，右图展示全分母通过、未知和不通过 |
| [D 末端与 3′ UTR 的重叠比例](figures/D_UTR_fraction.pdf) | 阳性末端的重叠比例分布，标出 chr20 的 86.54% |
| [E 位置与偏相关](figures/E_position_cis.pdf) | 全部与非重叠配对的位点级偏相关强度和跨器官支持；箱线图显示中位数、四分位数与 1.5 倍四分位距范围内的须 |
| [F 严格同类的结构](figures/F_comparator_structures.pdf) | chr20 与另外 4 条严格同类，行内按本位点长度缩放，保留方向、长度及宿主 |
| [G chr20 三个尺度的结构图](figures/G_chr20_genomic_structure.pdf) | 邻基因、双 LTR 及域、TSD、实验片段和 405/63 bp 边界 |

## 复现

在本项目目录保留相同的输入层级，从本目录运行：

```bash
bash scripts/run.sh
```

脚本按顺序检查定量参考、恢复结构、注释宿主、汇总候选与偏相关、绘图、核对源结果并生成报告。macOS 的默认解释器路径写在 run.sh，可用 BIO_PY（Biopython）、STAT_PY（pandas、NumPy、SciPy、statsmodels、Matplotlib）指定其他解释器。主解析脚本使用 Python 3.9+ 标准库。若移动原始服务器目录，可用 ERV_RAW_HUMAN 指向包含 GCF_000001405.40_GRCh38.p14_genomic.fna.gz 和 sjie/ 的文件夹。可另行读取 input_manifest.tsv 验证输入字节。报告内针对本次数据的文字总结与本次输入指纹配套。
