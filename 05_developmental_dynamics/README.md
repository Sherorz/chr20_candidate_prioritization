# 人源 ERV 发育动态与五项证据整合

先读 [分析报告](analysis_report.md)，或双击同目录下的 chr20_developmental_review.html 离线查看全部图和结果。项目坐标为 GRCh38，1-based 闭区间。数据版本沿用 2026 年 12 月 11 日目录，整合于 12 月 14 日。没有改动上游文件。

## 文件导航

| 文件 | 行粒度与用途 |
|---|---|
| all_erv_developmental_metrics.tsv | 53,102 个位点与器官组合。含真实样本统计、两个模型、原来及本轮判定、出生前后结果 |
| organ_specific_dynamic_ranking.tsv | 同样的 53,102 行。每个指标有值、首末名、分母与百分位上下界 |
| chr20_developmental_review.tsv、chr11_developmental_review.tsv | 每个器官一行，合并上述表、重点基因关联及逐年龄删减 |
| all_human_erv_master_table.tsv | 7,586 行，以原始 erv_id 唯一标识，含分器官键值串。可计算数据优先用上述长表 |
| candidate_union.tsv、final_candidate_comparison.tsv | 完整 18 条和正文 12 条。reason 保留多重理由，# 后数字为榜单席位。肾脏单样本支持见 kidney_singleton_warning |
| chr20_actual_rankings.tsv | 按 unit 区分位点与配对。scope、source 联合定义器官、队列或结构范围。strictly_better 为全体严格领先数，better_in_union 为 18 条中的严格领先数 |
| chr20_evidence_summary.tsv | 重要指标、分母、缺失、覆盖及解释边界 |
| leave_one_age_summary.tsv | 每个位点、器官及模型的删除检查。完整记录在 source_data/leave_one_age.tsv.gz |
| figures | A 至 H 的 PNG 及 PDF，另附 C 的对数年龄显示和 S1 历史位点轨迹 |
| source_data | samples.tsv、curves.tsv 和 plot_* 含六个对象逐样本、拟合和 z 值。candidate_* 提供并集在原任务的关联、网络和覆盖记录 |
| audit | field_sources.tsv 对照指标与文件，organ_summary.tsv 汇总分母，selection.tsv 记录各榜单，higher_on_three_axes.tsv 给出三项都领先的 10 条，kidney_sparsity.tsv 记录非零样本数，verification.log 为复核状态 |
| input_manifest.tsv | 从项目根目录解析的相对路径、SHA-256、字节数及 TSV 表头、非空数据行数。01–04 子目录对应前四轮 |
| scripts | 00_rules.md 说明选取顺序。run.sh 为脚本入口。分析脚本读取原项目，压缩包不含大体积上游矩阵 |

## 读表约定

- TSV 使用 UTF-8。NA 可能表示未达到预筛、缺少对应观测或不适用。按 prefit_reason、A_model_status、birth_status、network_status、locus_status 及 evidence_missing_reason 逐项判断。可评估且未过线保留为 0 或 False。
- 主结果用 gam_eligible、gam_fdr、dynamic_primary。prefit_eligible_10 仅在敏感性分析通过时也可能保留拟合值和 nominal P，不进入主排名。original_Fig5_* 为原 6,468 条目录的历史值。动态判定使用 robust_amplitude，p90 为补充。A_ 前缀始终指 11 月 Track A，出生分析中的 A 仅指原位点视图。
- 排名第 1 最靠前。rank、end、N、pct、pct_low 分别表示竞争首名、末名、有效分母、百分位上界、百分位下界。百分位用 100 × (N − 名次)/(N − 1)。归一化比例或器官数并列多时，应一起看上下界。N 小于 2 时百分位不定义。数字写出时有四舍五入，排序在输出前完成。
- 旁列 A_node_tau 使用 A 线原有对应节点的有效预测，未对缺失节点补值。A_timing_status 提示阶段解释限制。A_organ_tau 使用可拟合器官预测峰值，属于补充描述。V10 的 temporal_tau_source 区分复用和补算。T50 分期与端点趋势含义不同。
- source_data/plot_curves.tsv 的拟合尺度为 A 的 log₂(TPM+1) 或 V10 的 log₂(TPM+0.1)。图 D 和 plot_* 的 z 使用各器官 A 样本的原始 TPM 均值和样本标准差。日龄网格上的拟合峰与最近采样标签分开，不能将两者视为同一实测峰。
- 主表 BLAST_family 沿用旧分类。补充模型来自既有 RepeatMasker/Dfam，左右端名称另列。paired_LTR_status 为 S1，fail 仍保留原表达靶身份。S2 为有支持的末端与 3′ UTR 相交，S3 还要求跨同一基因 3′ 边界，S4 排除该端 CDS 重叠，S5 再要求非重叠邻基因关联。严格同类另限负链 5′ LTR 跨同向宿主末端。
- 01 以全样本年龄偏相关为基础，按同向显著器官数、显著支持率、主方向一致器官的绝对偏相关中位数依次降序。主表 median_partial_rho 是所有可估器官有符号中位数。02 另在非重叠配对中重排。03 的 M1 控制年龄，M2 另控制全部外显子或 UTR 重叠宿主。adjusted_nonoverlapping_FDR 按肾脏全策略校正，M2_fdr 按共享宿主集合校正。各项 FDR 沿用原配对检验族，取最佳基因后不解释为位点层 FDR。04 的 degree 统计独立基因，weighted_degree 使用原网络 B 的边权之和。各列不合成总分。

## 复现

保留原项目层级，在本目录运行下列命令。入口只刷新本轮生成表、图、报告和校验，运行前请保留需要独立比较的旧版本。默认 5 个 R 工作进程，可用 ERV05_CORES 调低。需要 R 的 data.table、matrixStats、mgcv、R.utils，以及 Python 的 pandas、numpy、matplotlib、openpyxl 和 mistune。版本见 audit。STAT_PY 可指定 Python 解释器。

```bash
bash scripts/run.sh
```

已有全量表时可单独执行 `bash scripts/run.sh figures` 重绘图和离线报告。主分析需项目原有 R 脚本、表达矩阵、检查点和前四项结果，原始路径见 input_manifest.tsv。脚本读取旧模型函数，仅追加解释偏差输出。历史结果复核最大误差见 audit/check_*.tsv。候选名单与 HTML 内数字属于本次输入快照，换数据时需重审文字和图注。
