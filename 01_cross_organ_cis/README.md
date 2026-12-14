# 人源 ERV 跨器官 cis 一致性分析

[中文结论与技术报告](analysis_report.md)汇总了人源候选的实际名次、不同分母、敏感性和共享转录解释边界。坐标为 GRCh38 1-based 闭区间，基因跨度采用 Ensembl release 112。2026 年 12 月 11 日。

## 结果文件

| 文件 | 一行代表什么 | 阅读要点 |
|---|---|---|
| [input_manifest.tsv](input_manifest.tsv) | 一个输入文件 | 项目相对路径、作用、版本、字节数、SHA-256 |
| [all_pair_organ_statistics.tsv](all_pair_organ_statistics.tsv) | 一个空间配对在一个器官中的检验 | 包括无基因TPM和无变异的行，保留旧版可对账的统计量 |
| [all_pair_cross_organ_ranking.tsv](all_pair_cross_organ_ranking.tsv) | 一个ERV–基因配对 | 主排名、重叠/非重叠/七器官层排名、候选标记和11月冻结名次 |
| [all_erv_cross_organ_ranking.tsv](all_erv_cross_organ_ranking.tsv) | 一个原始ERV ID | 覆盖全部7,586个位点，列出全部并列最佳基因、关联基因数及不可排名原因 |
| [top20_cross_organ_candidates.tsv](top20_cross_organ_candidates.tsv) | 一个名次≤20的配对 | 边界同分全部保留，本次实际20行 |
| [chr20_chr11_pair_review.tsv](chr20_chr11_pair_review.tsv) | 一个重点配对在一个器官 | 全部28行，含区间、分层名次、器官内名次及逐年龄删除摘要 |
| [sensitivity_analysis.tsv](sensitivity_analysis.tsv) | 一个重点配对在一个器官去掉一个days后 | 752行，含被删时点/样本量、重拟合及全器官BH |
| [audit/support_distribution.tsv](audit/support_distribution.tsv) | 0–7个显著器官中的一档 | 同时列任意方向、同一方向、≥5个可评估三种计数 |
| [audit/organ_counts.tsv](audit/organ_counts.tsv) | 一个器官 | 真实样本、时间点、分状态计数、新旧BH差异 |
| [audit/legacy_S7_counts.tsv](audit/legacy_S7_counts.tsv) | 一套历史检验口径 | 原始空间配对、通过旧ID交集的配对、配对×器官及显著记录 |
| [audit/legacy_S7_organ_statistics.tsv](audit/legacy_S7_organ_statistics.tsv) · [历史排名](audit/legacy_S7_ranking.tsv) | 一个旧版记录或配对 | 前缀映射存在缺陷，仅作审计；含不在112窗口内的旧配对 |
| [audit/gtf_pair_intervals.tsv](audit/gtf_pair_intervals.tsv) · [位点坐标](audit/locus_coordinates.tsv) | 一个空间配对或一个ERV | 从原始GTF直接重建，含补回的等价序列及与任意基因的重叠 |
| [audit/pairs_with_more_organ_support_than_chr20.tsv](audit/pairs_with_more_organ_support_than_chr20.tsv) · [所有名次更高者](audit/pairs_ranked_above_chr20_CSNK2A1.tsv) | 一个超过chr20–CSNK2A1的配对 | 分别按支持器官数及完整三项排名比较 |

所有TSV为UTF-8，首行为字段名。报告中的“独立配对”指按两个ID去重后的统计单位。不同配对可共享位点或基因。

## 主要字段与NA

| 字段 | 定义 |
|---|---|
| n_organ_samples / n_unique_ages_organ | 该器官的真实文库数及不同days数 |
| n_complete_samples / n_unique_ages / n_tested | 配对两侧及年龄都有数据的文库数、其中不同days数，以及实际用于可估偏相关的n。无映射基因的前两项为0，n_tested为NA |
| rho_raw / p_raw / raw_fdr | 原始Spearman、双侧P及该器官全部有效原始检验的BH |
| partial_rho / p_partial / partial_fdr | 控制days中秩后的Spearman偏相关、双侧近似P、该器官全部有效偏相关检验的BH |
| pass_expression_filter / test_evaluable | 两侧表达SD达到原阈值；是否得到有效偏ρ和FDR。基因数据缺失时前者NA |
| test_status / test_reason | 分别标记基因TPM缺失、表达无变异、相关无法估计、已检验未显著、已检验显著，并指出具体原因 |
| partial_significant / raw_significant | 前者为偏FDR<0.05且绝对偏ρ>0.30；后者为原始FDR<0.05。不可估记NA |
| S7_* / nov19_* | 各自冻结版本的值。未进入该版集合及进入后不可评估的情况由对应status区分 |
| n_evaluable_organs / n_significant_organs | 偏相关可评估器官数；其中达到双门槛的器官数（正负合计） |
| n_positive_significant_organs / n_negative_significant_organs / n_same_direction_significant_organs | 正向显著、负向显著及两者较大值。支持数表示观测到的次数，必须与可评估器官数同时读 |
| significance_support_rate / direction_consistency | 任意方向显著数/可评估数；所有可评估器官中与主方向相符的比例，未定主方向时为NA |
| median_partial_rho / median_abs_partial_rho / minimum_abs_partial_rho | 所有可评估器官的有符号中位数、绝对值中位数、最小绝对值 |
| median_concordant_strength / median_direction_aligned_all | 主方向一致的全部可评估器官的绝对强度中位数；将所有器官统一按主方向校正符号后的中位数。前者用于第三排序键 |
| median_gene_distance / overlap_bp | TSS至全长ERV边界的无符号距离中位数（bp）；配对基因跨度与ERV的重叠碱基数。TSS距离可大于0且基因跨度仍有交集 |
| global_rank / overlap_rank / nonoverlap_rank / seven_evaluable_rank | 完整集合及相应子集内相同规则的竞赛名次。未进入该子集的名次为NA |
| n_any_overlapping_genes / host_free_locus_pair_rank | 整个位点与所有GTF基因跨度的相交基因数；仅全位点不与任一基因相交时计算后者 |
| organ_strength_rank / organ_FDR_rank | 该器官可评估配对中按绝对偏ρ降序、按偏FDR升序的竞赛名次 |
| best_gene_ids / best_gene_symbols / best_n_same_direction | 位点的所有最优并列基因及最佳单一配对的器官支持数。各基因之间不累加 |
| n_associated_genes / n_evaluable_genes / n_genes_with_significance | ±100 kb窗口内基因总数、至少一个器官可检验的基因数、至少一次显著的基因数 |
| original_blast_group / gene_symbol | 对应原始目录家族、GTF基因符号。NA分别表示原目录无分类或该GTF记录无符号；配对键始终使用稳定ID |
| coordinate_status / locus_status | 无对应GTF注释的序列、无窗口内TSS、窗口内基因均不可评估、有可排名配对分别记录。未知邻基因数为NA |
| sparse_warning | 已检验但至少一侧在该器官仅≤1个非零样本。用于解释，主排名保留全部记录 |

## 复现

从本目录执行以下命令。只在本目录写入派生结果。运行需要相对位置保持一致的原项目数据，尤其是11月19日完整冻结检验和表达缓存。图由已有R工作流绘制，Python要求3.11或以上。

```sh
sh scripts/run.sh
```

| 脚本 | 工作内容 |
|---|---|
| [01_intervals.py](scripts/01_intervals.py) | 从Ensembl112 GTF、GRCh38组装报告重建区间，核对冻结窗口并恢复别名 |
| [02_statistics.R](scripts/02_statistics.R) · [common.R](scripts/common.R) | 原TPM、真实基因映射、家族逐值核对；复算全部相关系数验证冻结值，扩展全量BH；配对和位点分层排名 |
| [03_sensitivity.R](scripts/03_sensitivity.R) | 删去每个days后重新检验和重做完整BH，生成逐器官配对bootstrap区间 |
| [04_figures.R](scripts/04_figures.R) | 生成A–F的矢量PDF、320 dpi PNG及独立绘图源数据 |
| [05_report.py](scripts/05_report.py) | 生成中文报告、输入指纹、严格优于chr20的表并独立核对四个配对的排名 |

R依赖 data.table、matrixStats、ggplot2、ggrepel、patchwork、ragg 及 scales，PDF使用Cairo。运行环境见 [R_session.txt](audit/R_session.txt)。随机种子20261211用于bootstrap和F图展示位置微调；微调不参与统计。主排名先用显著同向器官数，再用显著支持率和主方向一致的强度中位数，三键完全相同的配对共享名次。零支持中无可评估的组始终单列。

## 图与源数据

| 图 | PDF | PNG | 源数据 |
|---|---|---|---|
| A 显著器官数，不限方向 | [PDF](figures/A_significant_organs.pdf) | [PNG](figures/A_significant_organs.png) | [TSV](figures/source_data/A_significant_organs.tsv) |
| B 按配对基因跨度重叠分层 | [PDF](figures/B_overlap.pdf) | [PNG](figures/B_overlap.png) | [TSV](figures/source_data/B_overlap.tsv) |
| C 真实前20名热图 | [PDF](figures/C_top20_heatmap.pdf) | [PNG](figures/C_top20_heatmap.png) | [TSV](figures/source_data/C_top20_heatmap.tsv) |
| D 四对×七器官森林图 | [PDF](figures/D_target_forest.pdf) | [PNG](figures/D_target_forest.png) | [TSV](figures/source_data/D_target_forest.tsv) |
| E 全局排名，含不可评估末组 | [PDF](figures/E_global_rank.pdf) | [PNG](figures/E_global_rank.png) | [TSV](figures/source_data/E_global_rank.tsv) |
| F 同向显著器官数与全部可评估器官的绝对偏ρ中位数 | [PDF](figures/F_support_strength.pdf) | [PNG](figures/F_support_strength.png) | [TSV](figures/source_data/F_support_strength.tsv) |
