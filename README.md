# chr20 ERV 候选位点的五项证据

本仓库保存 2026 年 12 月 11 日至 14 日的人源 ERV 候选比较结果。目标区间为 GRCh38 的 `chr20:467862–472902`，采用 1-based 闭区间。完整区间和右侧 468 bp 的 5′ LTR（`chr20:472435–472902`）是两个不同的分析单位。

> **当前为部分上传的阅读版。** 共 407 个原始项目文件，已收录 231 个，待补 176 个。五份报告、候选对照表和实际排名可查。部分大表、图片及归档尚未上传，各模块文内可能有暂不可用的链接。仅凭现有材料不能复算全部结果。

## 先看整合结果

1. [综合报告](05_developmental_dynamics/analysis_report.md) 解释候选选择、证据强弱和局限。[五项证据摘要](05_developmental_dynamics/chr20_evidence_summary.tsv) 可快速查阅。
2. [候选对照表](05_developmental_dynamics/final_candidate_comparison.tsv) 用于比较 chr20 和其他位点。[实际名次](05_developmental_dynamics/chr20_actual_rankings.tsv) 给出各项指标的排名和分母。
3. 回到下表的原始报告和结果表，核对样本、筛选条件、统计单位及敏感性分析。各模块的 README 提供文件索引和复现说明。

| 模块 | 要核对的问题 | 报告与表格 |
| --- | --- | --- |
| [01 跨器官关联](01_cross_organ_cis/) | 哪些器官支持同方向关联？按位点和按配对排名有何区别？ | [报告](01_cross_organ_cis/analysis_report.md) · [chr20 与 chr11](01_cross_organ_cis/chr20_chr11_pair_review.tsv) |
| [02 基因组位置](02_genomic_context/) | LTR 与宿主基因如何重叠？哪些位点有类似结构？ | [报告](02_genomic_context/analysis_report.md) · [同类位点](02_genomic_context/chr20_structural_comparators.tsv) |
| [03 非重叠邻基因](03_nonoverlapping_cis/) | 控制年龄和 CSNK2A1 后，与 TBC1D20 的关联如何变化？ | [报告](03_nonoverlapping_cis/analysis_report.md) · [三变量结果](03_nonoverlapping_cis/chr20_three_variable_associations.tsv) |
| [04 关联网络](04_cis_network/) | 排除重叠配对后，网络位置是否稳定？ | [报告](04_cis_network/analysis_report.md) · [候选比较](04_cis_network/network_candidate_comparison.tsv) |
| [05 发育动态与整合](05_developmental_dynamics/) | 发育变化是否通过表达预筛？各项证据支持哪些结论？ | [报告](05_developmental_dynamics/analysis_report.md) · [发育复核](05_developmental_dynamics/chr20_developmental_review.tsv) |

## 解读时需区分的证据

右侧 LTR 有 405 bp 与 CSNK2A1 的 3′ UTR 重叠。解读时应区分宿主共享读段、独立 ERV 转录和非重叠邻基因关联。相关性或网络中心性不能单独证明调控因果。比较名次时应同时报告分子、分母、分析单位及筛选条件。未通过表达预筛的记录应与检验后未达显著的记录分开。

## 图文版与文件范围

- [04 网络图集](04_cis_network/figures/) 和 [05 发育动态图集](05_developmental_dynamics/figures/) 可直接查看。下载 [网络图文版](04_cis_network/chr20_cis_network.html) 或 [发育图文版](05_developmental_dynamics/chr20_developmental_review.html) 后，可在本地浏览器离线阅读。
- [原文件清单](SOURCE_SHA256.tsv) 记录全部 407 个文件的路径、大小及 SHA-256，其中也列有尚未上传的文件。清单不含 macOS 的 .DS_Store 和 Python 字节码缓存。
- 完整性校验脚本需要全部文件到齐后再运行。各模块的输入清单还涉及本次目录以外的上游数据。

| 模块 | 已收录原文件 | 原文件总数 |
| --- | ---: | ---: |
| 01 跨器官关联 | 26 | 49 |
| 02 基因组位置 | 33 | 58 |
| 03 非重叠邻基因 | 32 | 59 |
| 04 关联网络 | 70 | 131 |
| 05 发育动态与整合 | 70 | 110 |
