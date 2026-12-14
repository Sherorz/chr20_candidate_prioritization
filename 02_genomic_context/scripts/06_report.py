"""Read computed tables, construct the reader-facing report and the sensitivity comparison."""
from common import *
from collections import Counter
def data(p):return list(rows(OUT/p))
def table(cols,body):
    return '\n'.join(['| '+' | '.join(cols)+' |','| '+' | '.join(['---']*len(cols))+' |']+['| '+' | '.join(map(str,x))+' |' for x in body])
def pr(v):return f'{float(v):.3f}' if v not in ('NA','') else '未知'
def n(v):return str(int(float(v))) if v not in ('NA','') else '未知'
def coord(r):return f"chr{r['chrom']}:{int(r['erv_start']):,}–{int(r['erv_end']):,}"
M=data('audit/candidate_membership.tsv.gz');L={r['locus_id']:r for r in data('audit/locus_cis_metrics.tsv')}
C=data('structural_candidate_counts.tsv');comp=data('chr20_structural_comparators.tsv')
levels=['S1','S2','S3','S4','S5','same_minus_5prime_boundary']
rr=[]
for definition in ('supported_ends','predicted_ends'):
    for level in levels:
        vsets={v:{r['locus_id'] for r in M if r['definition']==definition and r['view']==v and r[level]=='pass'} for v in ('all','primary')}
        for view,ids in [*vsets.items(),('shared_by_both',vsets['all'] & vsets['primary'])]:
            for scope in ('any','nonoverlap'):
                ranks={k:int(float(L[k][scope+'_best_pair_rank'])) for k in ids if L[k][scope+'_best_pair_rank']!='NA'}
                v=ranks.get(TARGET)
                rr.append(dict(definition=definition,level=level,view=view,scope=scope,n_in_set=len(ids),n_rankable=len(ranks),
                          target_rank=1+sum(i<v for i in ranks.values()) if v is not None else None,
                          higher_ids=joined(k for k,i in ranks.items() if v is not None and i<v)))
write('audit/transcript_view_rank_sensitivity.tsv',rr)
strict='same_minus_5prime_boundary'
main=[r for r in C if r['definition']=='supported_ends' and r['view']=='all' and r['level'] in levels[:5]]
principal={r['level']:r for r in C if r['view']=='primary' and r['definition']=='supported_ends'}
t_counts=table(['专题条件','全目录通过','不通过','未知','上一级通过者中：通过 / 不通过 / 未知','主要转录本通过'],[
    [r['level']+' '+d,r['pass'],r['fail'],r['unknown'],' / '.join(r['of_previous_'+c] for c in ('pass','fail','unknown')),principal[r['level']]['pass']]
    for r,d in zip(main,['双端有注释支持','至少一端交叠 3′ UTR','同端跨出同一宿主 3′ 边界','该端无核验到的 CDS 重叠','有显著非重叠邻基因'])])
R=data('audit/chr20_chr11_context_ranks.tsv')
def rankin(group,scope):
    r=next(r for r in R if r['locus_id']==TARGET and r['group']==group and r['scope']==scope)
    return f"{n(r['rank'])} / {r['n_rankable']}" if r['belongs']=='True' else '不属于该集合'
t_rank=table(['位点背景（全部转录本）','所有基因：名次 / 可排名位点','仅非重叠基因：名次 / 可排名位点'],[
    [label,rankin(x,'any'),rankin(x,'nonoverlap')] for x,label in [('global','全人源目录'),('location_boundary','互斥分类为跨基因边界'),('S1','双端支持 S1'),('S2','3′ UTR 重叠 S2'),('S3','跨出 3′ 边界 S3'),('S4','跨界且无 CDS 的 S4'),('S5','有非重叠阳性基因的 S5'),(strict,'负链 5′ LTR 跨同向宿主 3′ 边界且无 CDS')]])
strong=[r for r in comp if r['S4']=='pass' and r['nonoverlap_above_chr20']=='yes']
strong.sort(key=lambda r:float(r['nonoverlap_best_pair_rank']))
t_strong=table(['位点','跨界宿主','最佳非重叠基因','同向显著 / 可评估器官','全部可评估器官的中位 |ρ|','排名第三指标'],[
    [coord(r),r['utr3_crossed_host_symbols'],r['nonoverlap_best_gene'] if r['nonoverlap_best_gene']!='NA' else r['nonoverlap_best_tied_gene_ids'],
     f"{n(r['nonoverlap_best_support'])} / {n(r['nonoverlap_best_evaluable_organs'])}",pr(r['nonoverlap_best_median_abs_rho']),pr(r['nonoverlap_best_concordant_strength'])] for r in strong])
t_sens=table(['严格同类视图','确认位点数','全部基因名次','仅非重叠名次'],[
    [label,*[next(r['n_in_set'] for r in rr if r['level']==strict and r['definition']=='supported_ends' and r['view']==v)],
     *[next(r['target_rank'] for r in rr if r['definition']=='supported_ends' and r['level']==strict and r['view']==v and r['scope']==s) for s in ('any','nonoverlap')]]
    for v,label in [('all','全部转录本'),('primary','每基因一个主要转录本'),('shared_by_both','两种视图均满足')]])
d=data('structural_cis_comparison.tsv')
cols=['any_significant_genes','nonoverlap_significant_genes','nonoverlap_best_support','nonoverlap_median_abs_rho_all_tests','nonoverlap_nearest_significant_tss_bp']
t_groups=table(['结构集合','位点数','显著基因数','非重叠显著基因数','非重叠最佳配对同向器官数','非重叠检验的中位 |ρ|','最近非重叠显著 TSS 距离（bp）'],[
    [name,r['n_loci'],*[pr(r[col+'_median']) if 'rho' in col else n(r[col+'_median']) for col in cols]]
    for key,name in [('global','全目录'),('double_intergenic','双端支持，整段基因间'),('double_intronic','双端支持，整段内含子'),('any_predicted_end_utr3','任一预测端重叠 3′ UTR'),('S4','S4'),(strict,'严格同类')]
    for r in d if r['group']==key])
text=f'''# chr20 的右侧 LTR 位于 CSNK2A1 转录本末端

**7,586 条人源原始表达区间中，13 条可确认有一端 LTR 跨出同一宿主基因的 3′ UTR 边界，且该端与核验到的 CDS 无重叠。** 其中 5 条与 chr20 的方向和端别相同，除了 chr20 还有 4 条。按全部转录本，严格同类另有 53 条未知。5/7,586（0.066%）是本目录的已确认比例。以 2,025 条双端获支持的位点作分母，已确认比例为 0.247%。原目录经过 LTRharvest、结构注释和表达参考目录的预选，这些比例只描述本项目目录。

**在这 5 条严格同类中，chr20 的最佳关联排名取决于是否纳入重叠宿主。** 纳入时为第 1，最佳配对是 CSNK2A1，7 个器官中有 5 个同向显著。只看非重叠基因时为第 3，最佳配对是 TBC1D20，肾、肝两个器官显著。只用每个基因的主要转录本时，同类名单和排名还会改变。可将其作为一个坐标清楚、能够区分宿主末端与邻基因效应的实验案例。

## 人源目录中的专题比较

本轮以原混合表达索引的 7,586 个 ID 为分母。6,468 条在家族分类表中有记录，另外 1,118 条同样参与统计。主分析使用全转录本，S1 采用原双端边界与末端 RepeatMasker 注释共同支持的口径。S2 到 S5 是知道目标结构以后预定义的 3′ UTR 专题比较，不能追溯表述为最初选择 chr20 的全局发现过程。

{t_counts}

“不通过”含前面已明确不满足必要条件的位点。全目录未知数可随级别增减。S4 的 13 条中有 11 条观察到非重叠阳性邻基因，另 2 条在已估计检验中未见阳性，同时仍有未能估计的基因或器官。S5 的“不通过”与“未知”均不能用于断言没有生物学作用。

若将原始双端预测本身视为 S1，全部转录本的 S1–S5 依次为 **7,586、65、17、14、12** 条。65 条共有 73 个预测末端碰到 3′ UTR，其中 36 条位点的 42 个末端来自双端获支持的目录。全目录有 278 条所在参考序列未被当前 Ensembl GTF 覆盖，保留位置未知。整段 3,314 条与任何基因跨度均无重叠，其中 157 条在 TSS 邻近区，在互斥图中单列。全部可定位的 7,308 条分别与旧版整段交集逐位点复核，基因跨度、外显子、内含子、CDS 和启动子邻近的覆盖碱基数全部一致。

## 原始结构与坐标复核

原始 GFF3、LTRdigest 末端表、参考 FASTA 和原表达靶序列共同定位了 **chr20:467,862–472,902（GRCh38，负链，5,041 bp）**。原 BLAST 标签为 HERV.K。既有整段 RepeatMasker 查询另含 HERVK22-int 与 hakoERV-int 模型，均保留为补充注释。左侧 3′ LTR 长 469 bp（467,862–468,330），右侧 5′ LTR 长 468 bp（472,435–472,902）。两个末端各自的 RepeatMasker/Dfam 命中均为 LTR22E，覆盖 469/469 和 468/468 bp，既有整段 RepeatMasker 与局部 UCSC rmsk 也标为 LTR22E。原始 GFF 在内部 468,331–472,434 中标有 gag、pol 相关域，原表未标 env。域坐标是片段级计算证据。完整开放阅读框、蛋白表达和病毒活性均未在本轮检验。

全长双端序列比对有 415/470 个相同列（88.30%，含缺口列），原 LTRharvest 输出为 88.27%。紧贴左右边界的坐标为 467,856–467,861 和 472,903–472,908。同一序列按基因组正链读作 **AAGGCT**，按 ERV 负链读作 **AGCCTT**。在统一的 5–20 bp 搜索中，chr20 仅在 6 bp 得到匹配。全目录 7,586 条均核验到原报告长度的外侧直接重复，477 条的最长匹配为 6 bp。36 条在原报告长度之外还存在更长匹配。这与上游要求 5–20 bp TSD、至少 80% LTR 相似度的筛选有关，不能把 TSD 当作该目录内独立的显著性证据。

右端 472,498–472,902 的 **405 bp（86.54%）** 落入 CSNK2A1 3′ UTR，472,435–472,497 的 **63 bp（13.46%）** 在该基因跨度外。Ensembl 112 的 48 条 CSNK2A1 转录本中，2 条与此端的 3′ UTR 重叠 405 bp（含 MANE Select），1 条重叠 395 bp，其余 45 条无此 UTR 重叠。对该位点有交集的 5 条 RefSeq 转录本均重叠 405 bp。TBC1D20 的 MANE TSS 为 462,533，距 ERV 左边界 5,329 bp。以全部转录本的基因跨度定义 TSS 为 462,566，Prompt 01 对应距离为 5,296 bp。

历史备选 chr11:77,885,529–77,899,042 在原预测两端均检测到 AluSx，整段有 CDS 重叠，因此未进入 S1。其非重叠邻基因 RSF1 有 3 个器官同向显著，非重叠位点排名 604/4,853。原预测末端的判定不能直接替代区间内部 LTR87 片段的独立注释。

## chr20 在不同背景中的位置

{t_rank}

分母为该集合中存在至少一个可估计配对的位点。每个位点按 Prompt 01 的最佳配对分别排名，依次比较同一方向显著器官数、该数占可评估器官的比例、与主方向一致的偏相关强度中位数。完全并列取相同名次。全目录最佳配对的位点名次为 136，chr20–CSNK2A1 单独作为配对的全局名次为 159。具有显著关联的非重叠基因另有 RBCK1，在睾丸为负相关（ρ = −0.463）。TBC1D20 在肾、肝的偏相关分别为 0.656 和 0.708，器官内 BH 校正值分别为 0.000749 和 0.00000268。

{t_sens}

两种注释视图均得到 5 条严格同类，其中 4 条 ID 相同。全部转录本视图包括 chr2:210,424,490–210,427,496，而主要转录本视图包括 chr11:3,352,177–3,358,096。一个基因的最长跨度和主要转录本的末端可能在不同位置，故两套边界名单并非总为子集。各视图的完整名单和 chr20 之前的位点均已导出。

### 哪些同类具有更强的非重叠 cis 关联

在 S4 的 13 条中，下列 6 条的非重叠最佳配对排在 chr20–TBC1D20 之前。最严格同类中的两条分别是 chr1–CCNL2 和 chr19–TRIP10。

{t_strong}

chr1–CCNL2 有 3 个器官同向显著，优于 TBC1D20 的 2 个。TRIP10 和 TBC1D20 都是 2/7，按同方向强度中位数分别为 0.457 和 0.318。若改看七器官全部绝对偏相关的中位数，分别为 0.254 和 0.318。因此 TRIP10 的排序优势有明确的指标限定。

## 结构与关联的全局比较

{t_groups}

上表先按位点汇总，再取组内中位数。基因计数表示观察到的阳性数。强度仅用实际估计的检验，距离仅用存在显著配对的位点，各指标的实际分母及四分位数见 [完整比较表](structural_cis_comparison.tsv)。不同集合可重叠，不能相加。

以“观察到至少一个非重叠显著邻基因”为结局，在有可估计非重叠配对且能判断组别的位点中，S2 为 27/34。粗 Fisher OR = 4.01，BH 校正后 P = 0.00111。纳入 ERV 长度、297 份样本中 TPM > 0 的比例、窗口基因数量及可估计的非重叠基因数量后，OR = 1.85（95% CI 0.68–5.05），BH 校正后 P = 0.347。S4 粗 OR = 5.68，校正后 P = 0.0208，组内只有 2 条未观察到阳性，按稀疏单元格规则没有估计调整模型。S5 的定义已经使用关联结局，未对它做同一结局的富集检验。这些检验为探索性描述，共享邻基因、重叠区间及相邻位点之间的相关性仍可能影响精度。

## 可以检验什么，如何解释实验

**首要问题是删除这段 468 bp 后，CSNK2A1 使用该 3′ 末端的转录本和不与片段重叠的 TBC1D20，是否出现可区分的表达变化。** 如果只有包含重叠末端的 CSNK2A1 转录本改变，而其他 CSNK2A1 转录本及 TBC1D20 较稳定，结果更支持局部末端使用或 RNA 加工的解释。如果 TBC1D20 也改变，可支持该区间与邻基因表达有关，仍需区分直接作用与通过 CSNK2A1 或细胞状态产生的间接效应。单一细胞条件下未观察到变化只能说明该条件下的效应有限。

现有肾样本 ERR2598112 和卵巢样本 ERR2598145 的历史 BAM 分段核查中，MAPQ ≥10 且 NH=1 的读段在重叠 405 bp 内分别有 12、5 条，内部 4,104 bp 及右端基因外 63 bp 均为 0 条。该结果仅涉及这两个样本，使用项目既有 hg19 比对和区间对应。宿主转录本可以覆盖同一段序列，因此 ERV 的整段 TPM 及其与 CSNK2A1 的相关性都可能包含共享读段。不能由此估计所有样本的独立 ERV 转录量，也不能推断独立转录量为零。

468 bp 实验片段同时包含整段 5′ LTR 与宿主 3′ UTR 的一部分。若用完全位于删除区内的读出，信号消失可能仅由测量序列被删除造成。解释上应分别观察删除区外共有外显子的总表达、含不同 3′ 末端的宿主转录本及非重叠邻基因。项目当前证据能够定位一个共享边界片段，尚不能区分 DNA 顺式调控、宿主 RNA 末端加工、稳定性及独立 LTR 启动。全目录的末端重复证据也未用于评判复制能力。

## 数据版本与证据范围

主宿主注释采用原项目可定位且与 Prompt 01 一致的 Ensembl 112，辅以 RefSeq RS_2025_08 的双链 CDS 核对。实际 Salmon 样本 quant.sf 含 193,724 个 ENST 靶，112 中有 179,491 个版本和剪接长度同时吻合（92.65%），114 中有 178,683 个。原 Salmon 记录仅给出 whole2_index 路径，未找到与所有靶完全匹配的建库 GTF，故基因组位置和次数均注明具体注释版本。项目的既有启动子邻近定义为各转录本 TSS 上下游各 2 kb，作位置描述。基因组 FASTA、区间交集和结构分级的具体定义见 [README](README.md)。图 A–G 可在 [图目录说明](README.md#图件) 中打开。

方法背景可参照 2024 年人源 HERV 转录组研究中对宿主转录本与链方向的核查。本文所有位点计数与排名来自本项目。 [Nature Communications 原文](https://doi.org/10.1038/s41467-024-48153-z)
'''
(OUT/'analysis_report.md').write_text(text)
