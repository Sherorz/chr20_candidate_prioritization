# 人源 ERV–gene cis 网络

分析日期为 2026 年 12 月 14 日，使用 12 月 11 日的候选优先级项目输入。

先读 [中文分析报告](analysis_report.md) 或打开 [独立图文版](chr20_cis_network.html)。图文版内嵌七张图，无需联网。报告、图和注释对应本次冻结的数据版本。

## 输入与版本

本次只读取已有 TPM 和统计结果。原始输入位置、文件大小与 SHA-256 见 [input_manifest.tsv](input_manifest.tsv)。[版本核对](audit/version_check.tsv) 使用相同的严格双门槛。

| 来源 | 空间配对 | 有记录的配对 | 有效器官检验 | 过线记录 | 去重边 |
|---|---:|---:|---:|---:|---:|
| 旧 S7 | 32,163 | 2,082 | 13,754 | 725 | 490 |
| 11 月 19 日冻结 | 30,940 | 30,940 | 99,169 | 9,936 | 5,086 |
| Prompt 01 主窗口 | 30,960 | 30,960 | 99,197 | 9,959 | 5,092 |

旧 S7 的转录本前缀映射遗漏大量基因，2,082 是进入旧模型的配对数。原始偏相关系数和校正值与 Prompt 01 的历史审计表逐项对照。11 月版使用真实 ENST–ENSG 映射。Prompt 01 补齐等价染色体序列别名后新增 20 个空间配对，沿用修正后的模型，器官内按全窗口重新 BH。已核对原 30,940 个配对的 TSS、距离、重叠、偏相关、P 和冻结 FDR。未重新定量，未用另一次 RepeatMasker 重筛改变原输入位点全集。

基因坐标为 Ensembl 112，GRCh38，1-based 闭区间。以全长 ERV 两端至基因 TSS 的最短距离 ≤100,000 bp 确定空间窗口，TSS 在区间内时为 0。重叠按整段 ERV 与配对基因跨度的交集 bp 判断，包含内含子和反向重叠。Prompt 02 提供全部转录本的位点属性。Prompt 03 提供逐宿主外显子/UTR 并集和条件分析，宿主可以在 TSS 窗口之外。

## 网络规则

所有网络无向、二部。节点 ID 区分原 ERV 坐标标识符与 Ensembl 基因稳定 ID。基因符号缺失时显示稳定 ID。每个器官内的门槛为 BH FDR < 0.05 且绝对偏 Spearman ρ > 0.30。没有合并 P 值。多器官取并集的边不具有全网统一 5% FDR 保证。器官支持数只作描述。

| 标识 | 规则 |
|---|---|
| A_器官 | 七个器官分别以全部文库、年龄校正的有效配对建网 |
| B | A 的并集。同一 ERV 与同一基因在不同器官只记一条边 |
| C | 同一方向显著 ≥3 器官。只在 ≥3 器官可测的配对上定义机会分母。满足支持数且有反向显著者照实标混合 |
| D | B 去掉所有与配对基因跨度相交的配对，分子与分母同步限制。保留原全窗口 FDR。允许 ERV 与另一个宿主重叠 |
| E | 已知供体，实际通过 M2 质量检查的非重叠配对。M1 控制发育年龄秩，M2 另控制全部外显子或 UTR 重叠宿主的 TPM 秩。二者在同器官相同 M2 可估集合中分别做 BH，均过线且同向 |
| E_D | 沿用全部文库，原 D 的年龄模型与 M2 在同器官同时过线且同向。分母为 M2 可估非重叠配对，未按 M1 显著性预选分母 |
| E_all | 把 E 换成原项目全部文库，M1 仍在与 M2 相同的配对集合校正 |
| E_M2 | 已知供体，单独看 M2 过线，不要求校正前显著 |
| E_wide | 已知供体，保持 E 的 M1 门槛，M2 改用全体非重叠配对自适应 BH。具共享宿主且 M2 可估的配对贡献 M2，其他无此类宿主的配对贡献 M1。图中主 E 使用同类 BH |
| B_dense、B_7、C_strict | 分别剔除任一侧仅 ≤1 个文库检出的器官检验、限七器官均可估配对、排除方向冲突的 C 边。均保留已有 FDR，作为敏感性描述 |

E 使用来源表中 M2_status 为 ok 的实际检验。仅与基因跨度相交而未接触外显子或 UTR 的位点不适用此模型。缺失 TPM、宿主恒定、秩不稳定等情况不作阴性。参见 [可用性](audit/E_possible.tsv)、[检验覆盖](audit/E_coverage.tsv)、[不可估原因](audit/E_status.tsv) 和 [逐条检验](audit/E_evaluable_tests.tsv)。覆盖表的 after、retained、direct、wide 是对应器官内的 M2 显著、匹配集合保留、全窗口 M1 保留、宽范围校正保留数。

## 读表

| 文件 | 内容 |
|---|---|
| [network_summary.tsv](network_summary.tsv) | 每个网络的评估分母、边数、方向、连通分量 |
| [network_nodes.tsv](network_nodes.tsv)、[network_edges.tsv](network_edges.tsv)、[network_global.graphml](network_global.graphml) | B 的节点、边和无向图。含有评估机会的孤立节点，图 A 展示全部有边节点 |
| network_by_organ/ | 每器官一目录，含该器官的节点、独立边、全部 7,586 个位点指标和排名 |
| networks/ | C、D、E 主网络及各敏感性版本，均保存边和全位点指标，主网络另存节点 |
| [all_erv_network_metrics.tsv](all_erv_network_metrics.tsv) | 7,586 位点 × 18 个网络，按 network 和 locus_id 唯一 |
| [network_centrality_ranking.tsv](network_centrality_ranking.tsv)、[nonoverlapping_network_ranking.tsv](nonoverlapping_network_ranking.tsv) | B 和 D 全位点排名；另见 [连接数分布](degree_distribution.tsv)、[固定分母的变化](rank_change_B_D.tsv) |
| [stratified_ranking.tsv](stratified_ranking.tsv)、[target_matched_ranks.tsv](target_matched_ranks.tsv) | A–E 同类分层内的竞争名次和并列末位，分别为全体及两条目标 |
| [connectivity_factors.tsv](connectivity_factors.tsv)、[重叠分组](audit/by_overlap.tsv) | 五种因素的描述相关，partial_rank_other_four 控制其余四项的秩。恒定因素记 NA |
| [chr20_ego_network.tsv](chr20_ego_network.tsv)、[chr11_ego_network.tsv](chr11_ego_network.tsv) | B 的全部一阶边。完整分量、逐器官未通过及不可估记录在 audit/ |
| [target_all_network_ranks.tsv](target_all_network_ranks.tsv)、[target_ranks_long.tsv](target_ranks_long.tsv) | 两目标的全网宽表与逐指标名次、并列数及分母 |
| [top20_all_lists.tsv](top20_all_lists.tsv)、[network_candidate_comparison.tsv](network_candidate_comparison.tsv) | 四套各 20 行的榜单及去重并加入两个目标后的 51 条候选。各榜单另存为 top20_ 开头的独立文件 |
| [含截点全部并列者](audit/top20_including_cutoff_ties.tsv)、[B 超过目标](higher_than_chr20_B.tsv)、[D 超过目标](higher_than_chr20_D.tsv) | 前 20 名边界并列者全保留。超过目标按任一主指标严格更高取并集，各列可单独筛选 |
| figures/ | A–G 的矢量 PDF 和 300 dpi PNG。source_data/ 含绘图坐标和统计表。图 A 的边使用主边表，图 F 的边取自 chr20_ego_network.tsv |

### 字段与并列

- eligible 表示有至少一个符合该层要求的可评估邻基因。没有机会时保留可评估数 0，连接度和名次为 NA。可评估但无显著边时连接度为 0，分量大小为 1。
- degree 是独立基因数。positive_degree、negative_degree、mixed_degree 按显著器官方向互斥，三者之和等于 degree。nonoverlapping_degree 只计其中与相应基因无交集的边。在 B 中此指标仍用 B 的排名分母，单独评价非重叠连接性请用 D。
- n_window_genes 为窗口内全部注释基因数。evaluable_nearby_genes 按当前层可检验的独立基因计。normalized_degree = degree / evaluable_nearby_genes。小于 5 时 small_denominator 为真。normalized_rank_min5 单独对至少 5 个基因者排名。
- 每条边 weight = 当前层过线器官的绝对偏相关之和 / 该配对在当前层可评估器官数。可估但未过线的器官贡献 0，未评估器官不入分母。C 通过同向门槛后保留所有显著方向的贡献。E 系列使用 M2 偏相关。weighted_degree 为当前节点相连的独立边权之和。
- n_support 是该边的支持器官数，cross_organ_edge_support 为该 ERV 所有边的支持器官数之和。distinct_support_organs 为器官并集大小。component_size 计两类节点。detection_rate 用当前样本口径下 TPM >0 的比例。
- 名次按每个指标单独降序，保留至 12 位小数后比较，rank 和 rank_end 记录并列首末名次。每张榜单只展示 20 行时，主指标相同按加权值、连接数、支持总数降序及原 ID 升序确定先后，跳过重复键。第 20 行同分者在完整并列表中可查。没有合成总分。
- tested 为可评估基因数相同，window 为窗口内基因数相同。joint 在 tested 上再匹配检出率分档和是否与任一基因跨度相交，exact_plus_rate 进一步要求窗口基因数也相同。检出率分界为 25%、50%、75%，临界值归较低一档。分层只作描述，没有据名次优化阈值。
- 图 A 按分量节点数降序、最小节点 ID 升序依次放入当前最短列，双层布局在固定初始顺序上做 8 轮重心排序，种子 20261211。F、G 为固定半径的一阶邻域，基因稳定 ID 升序，从正上方向顺时针等角排列，无随机扰动。节点面积随网络 B 的真实连接数线性增加，线宽随边权线性增加。橙色描边只标记 chr20。

## 复现

在解压后的目录运行以下命令可用包内冻结统计表重新建立全部网络，无需读取原 TPM。

```bash
bash scripts/run.sh portable
```

在原项目的 04_cis_network 目录运行以下命令会先核对原始文件、矩阵既有检出、旧结果和 Prompt 01–03，再执行相同的网络分析。脚本只刷新本轮派生文件。结果文字和核验断言对应本次冻结输入。

```bash
bash scripts/run.sh project
```

默认使用原项目 singlecell 环境，若不存在则用 python3。可通过 STAT_PY 指定已有 Python 解释器。依赖见 [requirements.txt](scripts/requirements.txt)。[核验摘要](audit/verification.json) 与 [逐网络核验](audit/validation.tsv) 覆盖独立重构边、机会分母、名次、权重、连通分量、GraphML 回读和图文件。仅需复核现有结果时运行对应环境的 Python 执行 scripts/06_verify.py。

复现所需的 M1 全窗口记录和 M2 合格记录保存在 audit/ 下两个压缩 TSV 中，另有位点属性、空间配对和目标详细记录。压缩包不重复包含原始 TPM、完整上游项目或逐样本表达矩阵。
