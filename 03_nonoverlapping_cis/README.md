# 非重叠邻基因条件关联分析

[中文分析报告](analysis_report.md)给出肾脏的主判断、七器官对照、五种比较分母、替代候选和读段来源。原始目标为 GRCh38 chr20:467862–472902，目标邻基因为 TBC1D20，外显子/UTR 重叠宿主为 CSNK2A1。报告中的主要推断使用已知供体，另列原项目全部文库。

## 文件索引

| 文件 | 一行代表什么 | 用途 |
|---|---|---|
| [nonoverlapping_cis_pairs.tsv](nonoverlapping_cis_pairs.tsv) | 一个非重叠的 ERV–目标基因空间配对 | 提供 hg38 1-based 闭区间、TSS 距离、宿主 ID、链向结构集合、原 BLAST 分类 |
| [overlapping_host_gene_map.tsv](overlapping_host_gene_map.tsv) | 一个 ERV 与一个基因跨度相交 | 包含跨度、外显子和两类 UTR 并集 bp、链向及是否需控制，与目标 TSS 窗口独立 |
| [chr20_three_variable_associations.tsv](chr20_three_variable_associations.tsv) | 一个目标关系 × 器官 × 队列 × 模型 | 三对关系均有 M0/M1；ERV–TBC1D20 加 M2。含 P、分类校正范围、CI、前一模型效应差 |
| [all_adjusted_nonoverlapping_pairs.tsv](all_adjusted_nonoverlapping_pairs.tsv) | 一个非重叠配对 × 器官 × 队列 | 27,696 × 7 × 2 行，含 M0/M1/M2、前后变化、诊断、校正值和所有不可估记录 |
| [adjusted_pair_ranking.tsv](adjusted_pair_ranking.tsv) | 一个在指定器官、队列、分层中可估的配对 | 所有组及完整对照；同一配对可出现在多个分母 |
| [erv_residual_association_summary.tsv](erv_residual_association_summary.tsv) | 一个有非重叠配对的 ERV × 器官 × 队列 | 空间配对数、M1/M2 可估数、M2 过线数、绝对效应强度差的中位数和分类数 |
| [model_diagnostics.tsv](model_diagnostics.tsv) | 一个非重叠配对 × 器官 × 队列 | 每个模型的完整样本数、有效检验样本数、自由度、残差变异及 M2 共线性诊断 |
| [expression_origin_evidence.tsv](expression_origin_evidence.tsv) | 一个 ERV；有来源资料时细分到实际器官或文库 | 区域 BAM、Salmon 索引兼容性和来源未知；完整目录中的每个 ERV 均有状态 |
| [audit/locus_inventory.tsv](audit/locus_inventory.tsv) | 一个原始表达位点 | 全部 7,586 行，包括没有可用注释、没有邻基因或无法排名的位点 |
| [audit/denominators.tsv](audit/denominators.tsv) · [chr20 专项名次](audit/chr20_ranks.tsv) | 一个器官/队列/比较集合 | 分开记录空间分母、可估数、通过数、目标在该分母中的竞争名次与百分位 |
| [audit/cross_organ_pair_ranks.tsv](audit/cross_organ_pair_ranks.tsv) | 一个至少四器官可估的共享宿主配对 × 跨器官分层 | 同向过线器官数和跨器官名次 |
| [audit/chr20_sensitivity.tsv](audit/chr20_sensitivity.tsv) · [全部敏感性模型](audit/shared_host_sensitivity.tsv.gz) | 一个器官/队列/配对/敏感性模型 | 年龄样条、性别、真实测序批次三种敏感性；含同样本基线、全同类 BH 和不可估原因 |
| [audit/sample_map.tsv](audit/sample_map.tsv) · [设计所用样本](audit/sensitivity_design.tsv) | 文库或敏感性模型 | 真实年龄标签与 days、个体编号、公共 run 和样本号、组织来源、性别、提取方案与测序批次 |
| [audit/kidney_stronger_comparators.tsv](audit/kidney_stronger_comparators.tsv) | 一个效应强于目标的配对，另含目标参照 | 所有 28 个较强配对；meets_filter 为预设复核结论，shown_G 为制图选择 |
| [audit/analysis_rules.md](audit/analysis_rules.md) · [模型核验](audit/verification.json) · [输入指纹](audit/input_manifest.tsv) | 方法、核验指标或实际输入 | 阈值、排名和类别规则、环境版本和 SHA-256 |

## 字段读法

- `cohort=known_donors` 使用器官内能核实身份的供体，均为产前样本。`all_libraries` 使用原 297 个文库按器官划分的样本；在卵巢中两者为同一批样本。其余器官两套样本重叠，不能视为独立复现。
- `n_cohort` 是器官/队列的文库数。`Mn_n` 是已映射变量的完整样本数，缺目标或必需宿主矩阵时为 0。`Mn_n_tested` 是通过模型条件实际产生统计量的样本数；0 为不可检验。`Mn_df` 为 n−k−2。在部分诊断失败的拟合中仍可提供名义残差自由度。`n_ages` 是当前队列的独立年龄点数。`M2_n_ages` 是该模型完整样本中的年龄点数。
- `M0/M1_fdr` 使用同器官全部有效非重叠配对。`M0/M1_window_fdr` 使用含重叠基因的完整 cis 窗口。`M1_matched_fdr` 在所有 M2 可估配对上重做 M1 BH，供前后比较。`M2_fdr` 为全部可估外显子/UTR 宿主 M2 的 BH。`adaptive_fdr` 是全体非重叠配对按各自宿主结构使用 M1/M2 后共同做 BH。`trio_fdr` 只针对三对目标关系，是描述性小集合结果。目标三者长表的 `fdr_family` 标出该行 `fdr` 的实际集合。
- `rho` 为有符号系数。`delta_rho` 是后一模型减前一模型，`delta_abs_rho` 是绝对值的差。目标主表以每个配对系列前一模型为参照。主要全量表用 M2 对 M1；敏感性表用同样本 M2 基线。绝对效应变弱时后者小于零。
- `residual_fraction_erv/gene` 为分别保留的秩变异比例，分母为各自未残差化的秩平方和。`residual_sd_erv/gene` 是残差秩样本 SD。`design_condition`、`design_max_vif` 基于中心化、单位长度归一后的协变量。`min_host_nonmodal` 是多个宿主中最小的非众数观测数。
- `M1_matched_pass` 与 `M2_pass` 分别记录两模型是否达到 FDR<0.05 且 |ρ|>0.3。`change` 采用互斥优先级，反号优先。`unstable_ties` 表示表达几乎全相同，`unstable_residual` 表示剩余变异不足。`non_identifiable` 相关标签表示秩亏、恒定或残差无法识别。不可估的 P、效应、FDR 用 NA，空间配对仍保留。
- `terminal_UTR`、`strict_structure` 沿用 Prompt 02 的全部转录本、双端支持视图，用 pass/fail/unknown 表示。宿主控制采用全部外显子/UTR 接触基因，覆盖同向、反向及未知方向。`host_free` 和 `span_only` 两组分别保留无宿主和只重叠基因跨度的基线，均不生成额外的宿主 M2。
- 主要全量表的 CI 为满足样本量和秩分散度条件时的 Fisher 近似；三者专项表及图 C 的 CI 使用重新取秩的配对重采样。小样本或大量并列秩时两种 CI 可有差异。图 G 比较所有入图配对时统一使用近似区间。所有 CI 均为逐项区间。没有可用分区证据的其他位点在来源表中标 unknown。

## 七张图

各图均有矢量 PDF、300 dpi PNG，数据见 [figures/source_data](figures/source_data/)。图中主队列为已知供体；图 B 额外标出生后文库。器官分面图中的 n 标注为配对数时，标题注明所比较的统计对象。

| 图 | 问题 |
|---|---|
| [A 七器官热图](figures/A_three_variable_heatmap.pdf) | 三者两两相关在调整年龄后如何变化 |
| [B 肾脏表达散点](figures/B_kidney_expression.pdf) | 每个真实文库的三对原始表达如何分布 |
| [C 模型效应比较](figures/C_models_by_organ.pdf) | 哪些器官的 M2 仍有额外关联 |
| [D 同类 M1 与 M2](figures/D_shared_pairs.pdf) | 目标位于所有同类可估配对的什么位置 |
| [E 关联强度的变化分布](figures/E_effect_change.pdf) | 调整宿主后各器官的绝对效应变化有多大；高度为各器官同宽区间内配对占比，使用统一比例尺 |
| [F 肾脏排名](figures/F_kidney_rank.pdf) | 从全部非重叠到严格同类，chr20 的名次如何变化 |
| [G 候选效应森林图](figures/G_kidney_forest.pdf) | 同一批供体中较强配对的 M1/M2 效应及区间 |

## 复现

保持本目录与原项目、Prompt 01、Prompt 02 的相对路径，从本目录执行。

```bash
bash scripts/run.sh
```

R 需 data.table 与 ppcor。Python 需 NumPy、pandas、SciPy、statsmodels、patsy、Matplotlib、Pillow。默认使用本项目已有 singlecell 环境，可用 STAT_PY 指定同等依赖的 Python 3.10 或以上解释器。矩阵转换只在临时目录进行。脚本不会重新估计 RNA 丰度。重跑会刷新本轮派生表、图与报告。核验范围包括原矩阵与缓存、全量复现、BH、关键区间、供体与排名，以及独立 R 实现的配对抽查。

`00_expression.R` 校验原始矩阵和真实转录本映射；`01_catalog.py` 建立宿主、配对与样本目录；`02_models.py` 计算两队列全部模型、诊断、敏感性与区间；`03_rank_report.py` 生成分层排名、来源补注和候选汇总；`04_figures.py` 绘图；`05_verify.py` 与 `05_check_ppcor.R` 作独立核验；`06_report.py` 生成与本次固定输入配套的中文报告。

