# chr20 ERV 候选位点的图与数据

五个模块共 37 张图。PNG 适合在线查看，PDF 适合放大核对。下表按原始图号列出每张图及其数据来源。坐标采用 GRCh38，1-based 闭区间。

**建议先看** [12 个代表位点的对照表](05_developmental_dynamics/final_candidate_comparison.tsv)、[chr20 实际名次和分母](05_developmental_dynamics/chr20_actual_rankings.tsv) 和 [五项证据摘要](05_developmental_dynamics/chr20_evidence_summary.tsv)。若需追溯选点过程，可查 [18 个候选的并集](05_developmental_dynamics/candidate_union.tsv)。

完整区间为 `chr20:467862–472902`。右侧 5′ LTR 为 `chr20:472435–472902`，其中 405 bp 与 CSNK2A1 的 3′ UTR 重叠。阅读时请区分共享读段、独立 ERV 转录与邻基因关联。各指标的比较对象和分母有差异，未通过表达预筛也应与检验后不显著分开。

## 01 跨器官关联

[分析报告](01_cross_organ_cis/analysis_report.md) · [绘图数据目录](01_cross_organ_cis/figures/source_data/) · [跨器官重点配对](01_cross_organ_cis/chr20_chr11_pair_review.tsv) · [前 20 名](01_cross_organ_cis/top20_cross_organ_candidates.tsv)

| 图号 | 内容 | 图件 | 主要数据表 |
| --- | --- | --- | --- |
| A | 显著关联的器官数 | [PNG](01_cross_organ_cis/figures/A_significant_organs.png) · [PDF](01_cross_organ_cis/figures/A_significant_organs.pdf) | [A_significant_organs](01_cross_organ_cis/figures/source_data/A_significant_organs.tsv) |
| B | 按配对基因重叠情况分层 | [PNG](01_cross_organ_cis/figures/B_overlap.png) · [PDF](01_cross_organ_cis/figures/B_overlap.pdf) | [B_overlap](01_cross_organ_cis/figures/source_data/B_overlap.tsv) |
| C | 前 20 名配对的器官热图 | [PNG](01_cross_organ_cis/figures/C_top20_heatmap.png) · [PDF](01_cross_organ_cis/figures/C_top20_heatmap.pdf) | [C_top20_heatmap](01_cross_organ_cis/figures/source_data/C_top20_heatmap.tsv) |
| D | 重点配对的七器官关联 | [PNG](01_cross_organ_cis/figures/D_target_forest.png) · [PDF](01_cross_organ_cis/figures/D_target_forest.pdf) | [D_target_forest](01_cross_organ_cis/figures/source_data/D_target_forest.tsv) |
| E | 全局排名 | [PNG](01_cross_organ_cis/figures/E_global_rank.png) · [PDF](01_cross_organ_cis/figures/E_global_rank.pdf) | [E_global_rank](01_cross_organ_cis/figures/source_data/E_global_rank.tsv) |
| F | 器官支持数与关联强度 | [PNG](01_cross_organ_cis/figures/F_support_strength.png) · [PDF](01_cross_organ_cis/figures/F_support_strength.pdf) | [F_support_strength](01_cross_organ_cis/figures/source_data/F_support_strength.tsv) |

## 02 基因组位置

[分析报告](02_genomic_context/analysis_report.md) · [绘图数据目录](02_genomic_context/figures/source_data/) · [结构对照](02_genomic_context/chr20_structural_comparators.tsv) · [结构与关联](02_genomic_context/structural_cis_comparison.tsv)

| 图号 | 内容 | 图件 | 主要数据表 |
| --- | --- | --- | --- |
| A | ERV 的基因组位置分布 | [PNG](02_genomic_context/figures/A_genomic_positions.png) · [PDF](02_genomic_context/figures/A_genomic_positions.pdf) | [A_position_counts](02_genomic_context/figures/source_data/A_position_counts.tsv) |
| B | 与基因功能区的重叠 | [PNG](02_genomic_context/figures/B_functional_overlap.png) · [PDF](02_genomic_context/figures/B_functional_overlap.pdf) | [B_feature_overlap](02_genomic_context/figures/source_data/B_feature_overlap.tsv) |
| C | 逐项筛选后的候选数 | [PNG](02_genomic_context/figures/C_nested_candidates.png) · [PDF](02_genomic_context/figures/C_nested_candidates.pdf) | [C_nested_sets](02_genomic_context/figures/source_data/C_nested_sets.tsv) |
| D | LTR 与 3′ UTR 的重叠比例 | [PNG](02_genomic_context/figures/D_UTR_fraction.png) · [PDF](02_genomic_context/figures/D_UTR_fraction.pdf) | [D_positive_ends](02_genomic_context/figures/source_data/D_positive_ends.tsv) |
| E | 基因组位置与顺式关联 | [PNG](02_genomic_context/figures/E_position_cis.png) · [PDF](02_genomic_context/figures/E_position_cis.pdf) | [E_position_cis](02_genomic_context/figures/source_data/E_position_cis.tsv) |
| F | 同类候选的结构比较 | [PNG](02_genomic_context/figures/F_comparator_structures.png) · [PDF](02_genomic_context/figures/F_comparator_structures.pdf) | [F_feature_intervals](02_genomic_context/figures/source_data/F_feature_intervals.tsv) · [F_selected_loci](02_genomic_context/figures/source_data/F_selected_loci.tsv) |
| G | chr20 位点结构及转录本 | [PNG](02_genomic_context/figures/G_chr20_genomic_structure.png) · [PDF](02_genomic_context/figures/G_chr20_genomic_structure.pdf) | [G_locus_features](02_genomic_context/figures/source_data/G_locus_features.tsv) · [G_original_domains](02_genomic_context/figures/source_data/G_original_domains.tsv) · [G_primary_transcript_tracks](02_genomic_context/figures/source_data/G_primary_transcript_tracks.tsv) |

## 03 非重叠邻基因

[分析报告](03_nonoverlapping_cis/analysis_report.md) · [绘图数据目录](03_nonoverlapping_cis/figures/source_data/) · [重点配对](03_nonoverlapping_cis/chr20_three_variable_associations.tsv) · [候选读段来源](05_developmental_dynamics/source_data/candidate_origin.tsv)

| 图号 | 内容 | 图件 | 主要数据表 |
| --- | --- | --- | --- |
| A | 三变量关联热图 | [PNG](03_nonoverlapping_cis/figures/A_three_variable_heatmap.png) · [PDF](03_nonoverlapping_cis/figures/A_three_variable_heatmap.pdf) | [A_trio](03_nonoverlapping_cis/figures/source_data/A_trio.tsv) |
| B | 肾脏逐样本表达 | [PNG](03_nonoverlapping_cis/figures/B_kidney_expression.png) · [PDF](03_nonoverlapping_cis/figures/B_kidney_expression.pdf) | [B_sample_TPM](03_nonoverlapping_cis/figures/source_data/B_sample_TPM.tsv) |
| C | 各器官的模型比较 | [PNG](03_nonoverlapping_cis/figures/C_models_by_organ.png) · [PDF](03_nonoverlapping_cis/figures/C_models_by_organ.pdf) | [C_models](03_nonoverlapping_cis/figures/source_data/C_models.tsv) |
| D | 共同可评估配对的模型对比 | [PNG](03_nonoverlapping_cis/figures/D_shared_pairs.png) · [PDF](03_nonoverlapping_cis/figures/D_shared_pairs.pdf) | [D_M1_vs_M2](03_nonoverlapping_cis/figures/source_data/D_M1_vs_M2.tsv.gz) |
| E | 关联强度的变化 | [PNG](03_nonoverlapping_cis/figures/E_effect_change.png) · [PDF](03_nonoverlapping_cis/figures/E_effect_change.pdf) | [E_effect_distribution](03_nonoverlapping_cis/figures/source_data/E_effect_distribution.tsv) |
| F | 肾脏候选排名 | [PNG](03_nonoverlapping_cis/figures/F_kidney_rank.png) · [PDF](03_nonoverlapping_cis/figures/F_kidney_rank.pdf) | [F_kidney_rank](03_nonoverlapping_cis/figures/source_data/F_kidney_rank.tsv.gz) |
| G | 肾脏候选的效应量 | [PNG](03_nonoverlapping_cis/figures/G_kidney_forest.png) · [PDF](03_nonoverlapping_cis/figures/G_kidney_forest.pdf) | [G_kidney_examples](03_nonoverlapping_cis/figures/source_data/G_kidney_examples.tsv) |

## 04 关联网络

[分析报告](04_cis_network/analysis_report.md) · [绘图数据目录](04_cis_network/figures/source_data/) · [候选网络对照](04_cis_network/network_candidate_comparison.tsv) · [全局边表](04_cis_network/network_edges.tsv)

| 图号 | 内容 | 图件 | 主要数据表 |
| --- | --- | --- | --- |
| A | 全局网络 | [PNG](04_cis_network/figures/A_global_network.png) · [PDF](04_cis_network/figures/A_global_network.pdf) | [A_coordinates](04_cis_network/figures/source_data/A_coordinates.tsv) · [network_edges](04_cis_network/network_edges.tsv) |
| B | 网络指标分布 | [PNG](04_cis_network/figures/B_distributions.png) · [PDF](04_cis_network/figures/B_distributions.pdf) | [B_bins](04_cis_network/figures/source_data/B_bins.tsv) · [B_distributions](04_cis_network/figures/source_data/B_distributions.tsv) |
| C | 可评估基因数与连接数 | [PNG](04_cis_network/figures/C_evaluable_genes.png) · [PDF](04_cis_network/figures/C_evaluable_genes.pdf) | [C_opportunity](04_cis_network/figures/source_data/C_opportunity.tsv) |
| D | 网络排名前 20 名 | [PNG](04_cis_network/figures/D_top20.png) · [PDF](04_cis_network/figures/D_top20.pdf) | [D_rankings](04_cis_network/figures/source_data/D_rankings.tsv) |
| E | 排除重叠关联后的名次变化 | [PNG](04_cis_network/figures/E_rank_changes.png) · [PDF](04_cis_network/figures/E_rank_changes.pdf) | [E_fixed_ranks](04_cis_network/figures/source_data/E_fixed_ranks.tsv) |
| F | chr20 的一阶邻域及器官证据 | [PNG](04_cis_network/figures/F_chr20_ego.png) · [PDF](04_cis_network/figures/F_chr20_ego.pdf) | [F_organ_evidence](04_cis_network/figures/source_data/F_organ_evidence.tsv) · [chr20_ego_network](04_cis_network/chr20_ego_network.tsv) |
| G | 不同候选的一阶邻域比较 | [PNG](04_cis_network/figures/G_ego_comparison.png) · [PDF](04_cis_network/figures/G_ego_comparison.pdf) | [G_ego_edges](04_cis_network/figures/source_data/G_ego_edges.tsv) |

## 05 发育动态与证据整合

[分析报告](05_developmental_dynamics/analysis_report.md) · [绘图数据目录](05_developmental_dynamics/source_data/) · [逐年龄剔除结果](05_developmental_dynamics/leave_one_age_summary.tsv) · [逐器官复核](05_developmental_dynamics/chr20_developmental_review.tsv)

| 图号 | 内容 | 图件 | 主要数据表 |
| --- | --- | --- | --- |
| A | 各器官的发育变化幅度 | [PNG](05_developmental_dynamics/figures/A_amplitude.png) · [PDF](05_developmental_dynamics/figures/A_amplitude.pdf) | [AB_eligible_GAM](05_developmental_dynamics/source_data/AB_eligible_GAM.tsv) · [organ_summary](05_developmental_dynamics/audit/organ_summary.tsv) |
| B | 年龄关联和效应量 | [PNG](05_developmental_dynamics/figures/B_GAM.png) · [PDF](05_developmental_dynamics/figures/B_GAM.pdf) | [AB_eligible_GAM](05_developmental_dynamics/source_data/AB_eligible_GAM.tsv) · [organ_summary](05_developmental_dynamics/audit/organ_summary.tsv) |
| C | chr20 表达轨迹（对数年龄） | [PNG](05_developmental_dynamics/figures/C_chr20_log_age.png) · [PDF](05_developmental_dynamics/figures/C_chr20_log_age.pdf) | [CD_S1_stage_summary](05_developmental_dynamics/source_data/CD_S1_stage_summary.tsv) · [plot_curves](05_developmental_dynamics/source_data/plot_curves.tsv) |
| C | chr20 表达轨迹（原始年龄） | [PNG](05_developmental_dynamics/figures/C_chr20_native_age.png) · [PDF](05_developmental_dynamics/figures/C_chr20_native_age.pdf) | [CD_S1_stage_summary](05_developmental_dynamics/source_data/CD_S1_stage_summary.tsv) · [plot_curves](05_developmental_dynamics/source_data/plot_curves.tsv) |
| D | 肾脏中的表达轨迹 | [PNG](05_developmental_dynamics/figures/D_kidney.png) · [PDF](05_developmental_dynamics/figures/D_kidney.pdf) | [CD_S1_stage_summary](05_developmental_dynamics/source_data/CD_S1_stage_summary.tsv) · [plot_curves](05_developmental_dynamics/source_data/plot_curves.tsv) |
| E | 代表位点的变化幅度百分位 | [PNG](05_developmental_dynamics/figures/E_amplitude_ranks.png) · [PDF](05_developmental_dynamics/figures/E_amplitude_ranks.pdf) | [E_representative_amplitudes](05_developmental_dynamics/source_data/E_representative_amplitudes.tsv) |
| F | 12 个候选的五项证据 | [PNG](05_developmental_dynamics/figures/F_candidate_evidence.png) · [PDF](05_developmental_dynamics/figures/F_candidate_evidence.pdf) | [final_candidate_comparison](05_developmental_dynamics/final_candidate_comparison.tsv) |
| G | chr20 的百分位与并列范围 | [PNG](05_developmental_dynamics/figures/G_chr20_percentiles.png) · [PDF](05_developmental_dynamics/figures/G_chr20_percentiles.pdf) | [chr20_actual_rankings](05_developmental_dynamics/chr20_actual_rankings.tsv) |
| H | 从候选并集到代表位点 | [PNG](05_developmental_dynamics/figures/H_selection.png) · [PDF](05_developmental_dynamics/figures/H_selection.pdf) | [candidate_union](05_developmental_dynamics/candidate_union.tsv) · [final_candidate_comparison](05_developmental_dynamics/final_candidate_comparison.tsv) |
| S1 | chr11 表达轨迹（原始年龄） | [PNG](05_developmental_dynamics/figures/S1_chr11_native_age.png) · [PDF](05_developmental_dynamics/figures/S1_chr11_native_age.pdf) | [CD_S1_stage_summary](05_developmental_dynamics/source_data/CD_S1_stage_summary.tsv) · [plot_curves](05_developmental_dynamics/source_data/plot_curves.tsv) |

## 数据范围

- 本页收录图件、作图源表和解释候选排名所需的结果。各模块旧报告或原始清单还提到本次未上传的完整矩阵、模型诊断和归档文件。复核图件时请以上方链接为准。
- 模块 05 的 AB_eligible_GAM.tsv 取自 all_erv_developmental_metrics.tsv 中通过 GAM 筛选的 10,107 条位点与器官记录，保留位点、器官、变化幅度、FDR 和判定字段。E_representative_amplitudes.tsv 取自 organ_specific_dynamic_ranking.tsv，按图中 12 个位点和 7 个器官保留 84 行幅度、名次和分母。两张表均沿用原始数值和缺失值。
- 模块 05 的 C、D 和 S1 图用 plot_curves.tsv 中的 A 模型曲线。CD_S1_stage_summary.tsv 按器官、表达对象和发育阶段汇总了该模型纳入的样本，列出样本数及 TPM 中位数。样本数小于 3 时中位数记作 NA。该表用于了解阶段差异，不能还原图中每个散点。
- TSV 为制表符分隔表。扩展名为 .tsv.gz 的源表使用 gzip 压缩。
