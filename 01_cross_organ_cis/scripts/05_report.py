"""Summarize the completed tables, publish provenance and validate statistical units."""
import csv
import hashlib
import struct
from collections import Counter,defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[2]
NOV = '2026.11.19/ERV_cell_candidate_screen/cis/'
BASE = '归档/data/02_processed/'
HIST = '归档/results/所有物种/'
ORGS = ('brain','cerebellum','heart','kidney','liver','ovary','testis')
CN = dict(zip(ORGS,('脑','小脑','心脏','肾脏','肝脏','卵巢','睾丸')))
ORDER = ('CSNK2A1','TBC1D20','RSF1','INTS4')

def read(path):
    with (OUT/path).open() as f:
        yield from csv.DictReader(f,delimiter='\t')

def write(path,records):
    records=list(records)
    with (OUT/path).open('w') as f:
        w=csv.DictWriter(f,records[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(records)

def md(cols, rows):
    def line(values):return '| '+' | '.join(str(x) for x in values)+' |'
    return '\n'.join([line(cols),line(['---']*len(cols)),*(line(v) for v in rows)])

def manifest():
    sources=[
        (BASE+'gene_TPM/human_gene_TPM.csv','Salmon 混合TPM原矩阵，完整坐标行和转录本行','原归档；版本见字节指纹'),
        (BASE+'erv_expr/human_TPM_classification.csv','有原BLAST归类的位点表达；逐值核对','原归档；6,468行'),
        (BASE+'转录本_gene/human_mart_export.csv','ENST到ENSG的真实映射','BioMart导出，未记录release'),
        ('归档/data/03_metadata/meta_with_stage_groups_v2.csv','真实样本与建模days','项目v2'),
        (BASE+'gtf112/Homo_sapiens.GRCh38.112.gtf','重建基因跨度、TSS、重叠和序列覆盖','Ensembl 112，GRCh38.p14'),
        ('2026.11.15/birth_ERV_pairs_20261116/annotation/public_boundary_sources/GRCh38.p14_assembly_report.txt','RefSeq/GenBank等价序列别名','GRCh38.p14'),
        ('归档/data/chrom_alias/human.tsv','11月冻结染色体别名','项目旧版'),
        ('2026.11.15/birth_ERV_pairs_20261116/annotation/parent_locus.tsv','原BLAST家族及参考序列源','2026-11-16'),
        (BASE+'erv_bed/a.csv','S7旧空间配对BED','原归档；0-based BED'),
        (BASE+'gtf/bed/human_gene_tss.bed','S7旧TSS窗口分母','归档Ensembl114关联BED'),
        (BASE+'gtf/GTF_bed.R','旧TSS指向及坐标约定','旧代码'),
        ('归档/scripts/S7_cis_100kb_pos_neg_v2.R','历史S7建模代码','旧映射'),
        (HIST+'_meta/scripts/run_species_cis_driver.R','历史独立导出驱动与阈值','旧映射'),
        (HIST+'human/logs/parameters.tsv','原参数','100kb S7'),
        (BASE+'cis_cov/human_layered_cis_cov_100kb_pcorr.csv','旧版完整每器官检验','S7'),
        (HIST+'human/cis/human_significant_cis_pairs_100kb_pcorr.tsv','旧版阳性键集对照','S7'),
        (NOV+'prepare_inputs.py','修正历史配置及GTF提取代码','2026-11-19'),
        (NOV+'recompute_cis.R','修正版全量检验生成代码','2026-11-19'),
        (NOV+'parameters_addendum.json','先于排名冻结的方法参数','2026-11-19'),
        (NOV+'expression_locus_universe.tsv','原坐标ID全集和BLAST身份','2026-11-19'),
        (NOV+'complete_human_cis_window.tsv','原冻结邻近窗口','2026-11-19'),
        (NOV+'cis_target_evidence.tsv','冻结全部原始与偏相关检验','2026-11-19'),
        (NOV+'mapped_expression_cache.rds','位点与正确聚合的基因TPM、已核对样本','2026-11-19'),
        (NOV+'sample_metadata_and_independence.tsv','样本身份与发育年龄核查','2026-11-19'),
        (NOV+'TBC1D20_CSNK2A1_host_control.tsv','历史宿主表达条件分析','2026-11-19'),
        ('2026.11.19/ERV_cell_candidate_screen/UTR_avoidance_feasibility_v3/annotation/UTR_union_intervals.tsv','宿主UTR重叠并集','Ensembl112、RefSeq'),
        ('2026.11.19/chr11_INTS4_RSF1/annotation/region_lengths.tsv','INTS4外显子与CDS交集','Ensembl112/114'),
        ('2026.11.23/chr20_BAM_coverage/chr20_coverage_counts.tsv','两例真实组织的分段覆盖证据','2026-11-23；已有hg19比对及项目内坐标转换'),
    ]
    output=[]
    for path,role,version in sources:
        p=ROOT/path
        with p.open('rb') as f: h=hashlib.file_digest(f,'sha256').hexdigest()
        output.append(dict(role=role,project_relative_path=path,version_or_build=version,bytes=p.stat().st_size,sha256=h))
    write('input_manifest.tsv',output)

r=list(read('all_pair_cross_organ_ranking.tsv'))
l=list(read('all_erv_cross_organ_ranking.tsv'))
t=list(read('chr20_chr11_pair_review.tsv'))
sens=list(read('sensitivity_analysis.tsv'))
org={a['organ']:a for a in read('audit/organ_counts.tsv')}
ids={s:next(a for a in t if a['gene_symbol']==s)['locus_id'] for s in ORDER}
keys={(a['locus_id'],a['gene_id']):a for a in r}
K='n_same_direction_significant_organs'
def highlight(sym):
    return [a for a in t if a['gene_symbol']==sym]

target_ranks={}
for sym in ORDER:
    rows=highlight(sym)
    assert len(rows)==7
    target_ranks[sym]=keys[(rows[0]['locus_id'],rows[0]['gene_id'])]
threshold=target_ranks['CSNK2A1']
write('audit/pairs_ranked_above_chr20_CSNK2A1.tsv',(a for a in r if int(a['global_rank'])<int(threshold['global_rank'])))
write('audit/pairs_with_more_organ_support_than_chr20.tsv',(a for a in r if int(a[K])>int(threshold[K])))
write('audit/chr20_all_neighbors.tsv',(a for a in r if a['locus_id']==ids['CSNK2A1']))
nonsig=[a for a in r if a['n_evaluable_organs']=='0']
both_counts=Counter(int(a[K]) for a in r)
any_counts=Counter(int(a['n_significant_organs']) for a in r)
dist=[dict(organs=i,either_direction=any_counts[i],same_direction=both_counts[i],
           same_direction_with_at_least_five_evaluable=sum(int(a[K])==i and int(a['n_evaluable_organs'])>=5 for a in r))
      for i in range(8)]
write('audit/support_distribution.tsv',dist)
total_tested=sum(int(a['n_evaluable']) for a in org.values())
total_sig=sum(int(a['n_significant']) for a in org.values())
stage_hits=Counter()
for row in sens:
    stage_hits[(row['gene_symbol'],row['organ'])]+=1
assert len(r)==len(keys) and all(stage_hits[(s,o)]==int(org[o]['n_ages']) for s in ORDER for o in ORGS)
assert sum(int(a['n_evaluable_organs']) for a in r)==total_tested
assert sum(int(a['n_significant_organs']) for a in r)==total_sig
assert len(sens)==4*sum(int(a['n_ages']) for a in org.values())
assert all(a['status']=='tested' and int(a['n_global_tests'])>10000 for a in sens)

summary=[]
for sym in ORDER:
    f=target_ranks[sym]; tt=highlight(sym)
    summary.append([f"chr{f['chrom']}–{sym}",sum(float(z['rho_raw'])>0 for z in tt),
                    sum(float(z['p_raw'])<.05 for z in tt),f['n_raw_significant_organs'],
                    f['n_positive_partial_organs'],f[K],f"{float(f['median_partial_rho']):.3f}",
                    f['global_rank'],f['overlap_rank'] if f['overlap_class']=='overlap' else f['nonoverlap_rank'],f['seven_evaluable_rank']])
target_table=md(['配对','原始ρ>0','原始P<0.05','原始BH<0.05','偏ρ>0','偏相关过双门槛','偏ρ中位数','全局名次','所属重叠层名次','七器官可评估层名次'],summary)
organ_table=md(['器官','样本','不同days','可检验','基因TPM缺失','表达变异不足','原始BH显著','偏相关过双门槛'],
 [[CN[o],*(f"{int(org[o][k]):,}" for k in ('n_samples','n_ages','n_evaluable','missing_gene','failed_expression','n_raw_significant','n_significant'))] for o in ORGS])
distribution=md(['器官数','任一方向显著的配对','同一方向显著的配对','同一方向显著且≥5器官可评估'],(v.values() for v in dist))
def num(x):
    f=float(x)
    return f'{f:.2e}' if 0<abs(f)<.001 else f'{f:.4f}'
per_org=[]
for sym in ORDER:
    for o in ORGS:
        a=next(v for v in highlight(sym) if v['organ']==o)
        per_org.append([sym,CN[o],f"{a['n_organ_samples']}/{a['n_unique_ages']}",f"{float(a['rho_raw']):.3f}",num(a['raw_fdr']),
                        f"{float(a['partial_rho']):.3f}",num(a['partial_fdr']),f"[{float(a['ci_low']):.2f}, {float(a['ci_high']):.2f}]",
                        '显著' if a['partial_significant']=='TRUE' else '未显著',
                        f"{a['n_significant_deletions']}/{a['n_age_deletions']}"])
details=md(['基因','器官','样本/时间点','原始ρ','原始BH','偏ρ','偏BH','偏ρ 95% CI','判定','删阶段后显著/次数'],per_org)
def example(i):
    a=next(x for x in r if x['global_rank']==str(i))
    return [i,f"chr{a['chrom']}:{a['erv_start']}–{a['erv_end']}",a['gene_symbol'] if a['gene_symbol']!='NA' else a['gene_id'],
            a[K],f"{float(a['median_partial_rho']):.3f}",a['overlap_bp'],a['n_any_overlapping_genes']]
other=md(['全局名次','ERV坐标（hg38）','配对基因','同向显著器官','偏ρ中位数','与配对基因重叠bp','位点重叠的全部基因数'],
         [example(i) for i in [1,2,7,15]])
strata=[]
for label,pred in [('全部',lambda a:True),('与配对基因重叠',lambda a:a['overlap_class']=='overlap'),('与配对基因非重叠',lambda a:a['overlap_class']=='nonoverlap'),('七器官全可评估',lambda a:a['n_evaluable_organs']=='7')]:
    group=[a for a in r if pred(a)]
    strata.append([label,f'{len(group):,}',f"{sum(int(a['n_evaluable_organs'])>0 for a in group):,}",
                   *(sum(a[k]=='TRUE' for a in group) for k in ['initial_candidate','high_priority','seven_organ_candidate'])])
stratum_table=md(['排序集合','空间配对数','≥1器官可评估','初级候选','高优先级','七器官候选'],strata)
report=f"""# 人源 ERV–gene 跨器官 cis 关联核验

2026 年 12 月 11 日 · 人源 GRCh38 · 七个发育器官

## 通俗总结

**chr20 位点最稳定地跟随 CSNK2A1 表达。** 两者在七个器官控制年龄后都呈正相关，脑、小脑、心脏、肝脏、睾丸通过预设门槛，全局第 **159**。肾脏和卵巢的校正值分别为 0.0649 和 0.0757。五个显著器官合计 152 次逐时间点剔除，152 次均保持显著。CSNK2A1 的 3′UTR 与拟删除的 468 bp LTR 共享 405 bp，因而这条关联可以支持优先研究该区域，单凭它无法确定由哪一段序列产生转录信号。

**chr20 与 TBC1D20 的关系集中在肾、肝。** 全局第 **1,820**，在 27,696 个与配对基因不重叠的组合中第 **1,446**。肾脏偏ρ为 0.656，肝脏为 0.708，两处都经得住逐阶段剔除。其余五个器官均未通过校正。因此，排除与配对基因重叠的组合后，chr20 没有达到至少三个器官支持的候选标准。

**另有 133 个 ERV 的 155 个配对获得六至七个器官支持，超过 chr20 最强配对的五个。** 其中 21 个配对、20 个不同位点达到七器官同向显著。结果表保留全部更高名次。chr11–RSF1 在三个器官显著，全局第 1,021；chr11–INTS4 在两个器官显著，全局第 1,879。

## 分母与原始资料

| 统计单位 | 数量 | 含义 |
|---|---:|---|
| 原始人源 ERV ID | 7,586 | 来自原始混合TPM矩阵，坐标ID唯一；6,468个保留原BLAST分类，1,118个无该目录分类 |
| 坐标窗口内有基因的 ERV | 6,434 | 至少一个 Ensembl 112 基因TSS落在窗口内 |
| 至少一个配对可检验的 ERV | 5,096 | 至少一个器官可计算年龄偏相关及FDR；2,696个位点至少一次过门槛 |
| 独立空间配对 | 30,960 | 涉及21,809个不同基因，按原位点ID和基因稳定ID去重 |
| 至少一个器官可检验的配对 | 17,078 | 其中11,342个配对七器官全部可评估；涉及11,754个基因 |
| 配对×器官记录 | 216,720 | 每个空间配对保留七行 |
| 可检验的配对×器官记录 | 99,197 | 原始计入BH的检验与偏相关可检验数在本数据中相同 |
| 过偏相关双门槛的记录 | 9,959 | 来自5,092个不同配对；其他可检验记录为已检验未显著 |

原始混合矩阵有 201,310 行、297 个真实样本列。其中 193,724 个转录本有 192,626 个匹配真实 BioMart ENST→ENSG 表，聚合为 38,665 个基因。其余 1,098 个转录本缺少映射，不能当作零表达。已按稳定ID从原始矩阵逐值复核全部ERV及聚合基因TPM，并核对全部6,468个已分类位点的原家族。BioMart导出文件未注明release。原始文件、SHA-256、配置、脚本及注释版本列在 [输入清单](input_manifest.tsv)。

**旧版与修正版。** 历史 S7 的 BED 原标“human”有 6,349 行，其中 6,338 个 ID 与实际人源表达矩阵相符。按原代码重建得到 **32,163** 个±100 kb空间配对。旧ENST前缀替换及表达ID交集后只剩 **2,082** 个唯一配对，产生 **14,574** 个配对×器官记录，13,754 个有可用偏相关FDR，725 个过门槛，涉及490个配对。四个重点配对均不在这批2,082个内。其完整检验及旧名次单独保存。S7和11月修正版的主阈值与本轮一致。历史驱动脚本另有位点支持汇总使用 ≥0.30，其主配对导出使用 >0.30，本轮采用后者。

2026-11-19 修正版采用真实转录本–基因映射及 Ensembl 112 TSS，冻结了 30,940 个空间配对、216,580 行、99,169 项可检验记录、9,936 项显著记录。其配对和每器官原始/偏相关系数、P、全量BH均已复核。本轮查对 GRCh38.p14 同一序列的 RefSeq/GenBank 别名，补查原先缺别名的 289 个位点。11 个落在 GTF 的序列上，其中10个位点补得20个配对和28项可检验记录。另278个位点所在序列不在该GTF的注释记录中，邻基因判定保留未知。全部位点中，另有874个在可查序列上但窗口内无TSS，1,338个有邻基因但无可评估配对。

扩展后用每器官完整有效P值重新BH。冻结范围内12条原边界记录进入显著集，补入配对贡献11条显著记录。四个目标配对在未补充的11月冻结集合中分别为 CSNK2A1 第157、TBC1D20 第1,817、RSF1 第1,019、INTS4 第1,875。同向显著器官数均未改变。原冻结FDR和名次保留在明细表中，便于与既有图表引用对照。

## 统计口径与缺失状态

窗口为全长ERV两端向外各100 kb。按基因正负链确定TSS，计算TSS到ERV最近边界的无符号距离，TSS在ERV内时距离为零。区间使用1-based闭区间。重叠判定依据同序列上ERV和**配对基因完整跨度**的交集，另计算该位点与任意基因的跨度交集，包含TSS在窗口外的长基因。该版为基础GTF核对，供 Prompt 02 的转录本级注释对账。

逐器官使用真实文库，分别对ERV TPM、基因TPM及原metadata的days取并列中秩。原始相关为Spearman；偏相关为前两者分别回归days的秩后所得残差间的Pearson相关。原始P用df=n−2，偏相关P用df=n−3的双侧t近似。原始P和偏相关P在各自器官内对所有有限值分别做BH。判定为偏相关FDR < 0.05且 |偏ρ| > 0.30。原始相关显著单列BH < 0.05，另报告未校正P。这些FDR的适用单位是一个器官内的一次配对检验；跨器官支持次数是复现描述。

沿用n≥5、ERV/基因/年龄SD≥1×10⁻⁸、偏相关秩残差存在变异的条件。未另外设定TPM或检出频率门槛。85,379条缺少所配基因TPM，32,144条未通过表达变异条件，另有0条通过表达条件但无法求出相关。所有不可评估的相关、P、FDR及显著标记按 NA 处理。每行同时列器官文库数及真正配对的完整样本数，缺失基因的行后者为0。共有40条显著记录至少一侧只有一个非零样本，保留原判定并加稀疏性标记。

{organ_table}

不同时间点指每个器官内不同的数值days，同一时点的多个文库合并为一次剔除单位。已知身份的207个文库来自91个已知供体，同器官内已知供体均无重复，90个文库缺少供体ID。不同器官可来自同一供体，七器官支持次数不能解释为七个独立队列。

## 全局候选分布与排名

{distribution}

恰好3、5、7个同向显著器官的配对分别为 **579、208、21**。按累积门槛，至少3、至少5、全部7个分别为 **1,296、363、21**。至少3个同向显著再要求至少5个器官可评估，初级候选为 **1,295** 个。高优先级363个均为正向。0个同向显著的25,868个配对中，11,986个至少检验过一个器官，13,882个在七个器官都不可评估。

{stratum_table}

排序依次比较同向显著器官数、全部显著器官数/可评估器官数、主方向一致器官的 |偏ρ| 中位数，均降序。第三项纳入所有与主方向一致的可评估器官，包括未显著器官。另列全部可评估器官的有符号中位数、绝对值中位数、最小绝对值和统一按主方向翻转符号的中位数。主方向先由正负显著器官多数决定；并列时用所有可评估器官的符号多数；仍并列则主方向及第三项为NA，排在相同前两项有值者之后。52个配对同时有正、负向显著器官，其中40个正负支持数并列。方向一致率为主方向匹配的器官数/全体可评估器官数。三个排序键相同时共享竞赛名次（1, 2, 2, 4），强度保留12位小数判并列。无可评估器官者为末组并列，保留缺失原因。位点表按该ERV最佳单一配对排序，并列最佳基因全部列出。

## 四个重点配对

chr20 的原始位点 ID 为 `{ids['CSNK2A1']}`，chr11 为 `{ids['RSF1']}`。二者在原BLAST目录均为 **HERV.K**。所有统计采用原始全长ERV的TPM，chr20的关联单位为5,041 bp整段，不能将其TPM直接赋给468 bp的右侧LTR22E。

{target_table}

四个配对的七个器官偏ρ均为正。chr20–CSNK2A1 七器官的原始P和偏相关P均小于0.05；原始BH过线6个，偏相关双门槛过线5个。卵巢虽有较大偏ρ（0.726），18个样本、13个不同days，偏相关P为0.000965，器官内BH为0.0757。chr20–TBC1D20在肾、肝通过偏相关门槛。chr11–RSF1在脑、心、睾丸通过，chr11–INTS4在肝、睾丸通过。完整原始P、偏相关P、FDR及每项的器官内强度名次、FDR名次均在 [重点配对明细](chr20_chr11_pair_review.tsv)。

{details}

## 去除发育时间点与置信区间

对每个器官依次删去一个days及该days的全部样本，每次重算所有窗口配对的秩、偏相关、P及该器官完整BH。共188个器官×剔除时点组合，四个重点配对共752条可评估删减结果。详见 [逐次剔除明细](sensitivity_analysis.tsv)。

- CSNK2A1 五个显著器官在152/152次相应删减中均显著。肾脏在4/23次删减后过线，卵巢为0/13。七器官合计188/188次保留正方向。
- TBC1D20 的肾脏偏ρ范围0.617–0.691，肝脏0.678–0.750，分别23/23、28/28次显著。卵巢在一次删减后改变符号，完整模型及该器官全部删减均未达显著。
- RSF1 在心、睾丸分别28/28、26/26次显著。脑的34次删减均为正，仅23次过门槛；小脑完整模型未过门槛，36次删减中10次过线。INTS4 在睾丸26/26次显著，在肝脏24/28次显著。由此可区分方向稳定与临界FDR敏感。
- 森林图的95%区间在每个器官内对样本（ERV、基因、days成组）有放回抽样4,000次，每次重取秩和拟合，同一器官四个配对共享抽样索引。报告点估计的百分位区间，保留条件为n≥15、两侧各≥5个取值、≥99%抽样可估；28项全部可估。区间为点态且未作多重比较校正。卵巢区间尤其受样本量和产前覆盖限制。

## 更稳定的对象与共享转录信号

155个配对的同向显著器官数严格多于 chr20–CSNK2A1，涉及133个其他ERV。包括三项排序键在内，共158个配对、135个位点名次在它之前。[全部更高名次配对](audit/pairs_ranked_above_chr20_CSNK2A1.tsv) · [按器官数严格胜出的配对](audit/pairs_with_more_organ_support_than_chr20.tsv)

{other}

第1名的ERV和注释基因ERV3-1共享9,228 bp。第2名与所配的ZNF440无重叠，但该ERV与另一个注释基因有重叠。七器官候选中14个与所配基因不重叠；若进一步要求ERV与任何Ensembl112基因跨度均无交集，只剩第7名和第15名，其中第7名无原BLAST家族注释。第15名chr22–HMGXB4保留原HERV.ADP分类。它们适合作为论文中说明不同重叠背景的统计对照。

chr20本身窗口内有4个邻基因。CSNK2A1重叠405 bp；TBC1D20、RBCK1、Y_RNA与该区间不重叠，分别有2、1、0个同向显著器官，Y_RNA无可评估器官。在非重叠组，TBC1D20名列1,446/27,696；以至少一器官可评估的15,344个非重叠配对为分母仍为第1,446。若排除一切与任意宿主基因跨度重叠的ERV，整个chr20目标位点因CSNK2A1重叠而退出该集合。按最佳单基因配对，chr20位点在5,096个可排名位点中第136，chr11第747。

**适合论文的结论。** 可报告全局分布、分母、真实名次、跨器官方向、逐阶段稳定性，以及chr20–TBC1D20在肾、肝的关联。邻近性、年龄调整、跨器官复现均为观察性证据，组织细胞组成、宿主共同转录及测序读段归属仍影响功能解释。以五器官显著给出统计优先级是合理的；“七器官显著”“468 bp LTR具有独立表达或增强子功能”均超出本轮证据。

**chr20。** 两套已有转录本注释显示，chr20:472498–472902 的405 bp属于CSNK2A1的3′UTR，占拟删除右侧LTR的86.5%。既有肾、卵巢各一例组织比对中，重叠段分别覆盖364/405、323/405 bp，4,104 bp内部区、左侧LTR和右侧63 bp非UTR段的覆盖均为0。这两例支持共享转录信号的解释，不能推算其余295个文库的读段分配。TBC1D20虽与ERV本身不重叠，其ERV端仍带有CSNK2A1来源的风险；历史模型进一步控制CSNK2A1表达后，肾、肝的描述性偏ρ分别为0.605、0.453。若后续删除468 bp观察到变化，结果仍需同时考虑对宿主3′UTR的直接影响。

**chr11。** 整个13,514 bp区间落在INTS4基因跨度内，其中1,885 bp是INTS4外显子并集，含364 bp CDS。RSF1与这个ERV不直接重叠，二者相关仍可能反映局部共同表达。上述碱基占比不能替代读段归属比例。

## 复核入口

[数据、脚本与字段说明](README.md) · [全局配对排名](all_pair_cross_organ_ranking.tsv) · [位点排名](all_erv_cross_organ_ranking.tsv) · [前20名](top20_cross_organ_candidates.tsv) · [全量逐器官统计](all_pair_organ_statistics.tsv)

- [A 显著器官数分布](figures/A_significant_organs.pdf) · [B 重叠分组](figures/B_overlap.pdf) · [C 前20名热图](figures/C_top20_heatmap.pdf)
- [D 重点配对森林图](figures/D_target_forest.pdf) · [E 全局名次](figures/E_global_rank.pdf) · [F 器官数与偏相关强度](figures/F_support_strength.pdf)

## 项目证据来源

1. 原始TPM、BioMart、样本及S7历史代码，对应 [输入清单](input_manifest.tsv)。
2. 2026-11-19 正确映射全量检验、冻结配置、宿主条件分析；2026-11-23 肾与卵巢分段覆盖。原始路径与指纹均见清单。
3. Ensembl release 112 GRCh38.p14 GTF 与 GRCh38.p14 assembly report，用于本轮基本区间核对。chr20 UTR及chr11外显子证据采用项目中已有的转录本级核查。
"""
(OUT/'analysis_report.md').write_text(report)
manifest()
# Verify structural coverage, all six figure pairs, and source-data inclusion.
for name in ('A_significant_organs','B_overlap','C_top20_heatmap','D_target_forest','E_global_rank','F_support_strength'):
    pdf=OUT/'figures'/f'{name}.pdf'; png=OUT/'figures'/f'{name}.png'
    assert pdf.read_bytes().startswith(b'%PDF') and pdf.stat().st_size>5000
    assert min(struct.unpack('>II',png.read_bytes()[16:24]))>=1200
    assert (OUT/'figures/source_data'/f'{name}.tsv').stat().st_size>100
assert len(list(read('top20_cross_organ_candidates.tsv')))==sum(int(z['global_rank'])<=20 for z in r)
def order_score(a):
    def value(k):
        return round(float(a[k]),12) if a[k] != 'NA' else -1
    return (int(a[K]),value('significance_support_rate'),value('median_concordant_strength'))
for a in target_ranks.values():
    subsets={'global_rank':r, 'seven_evaluable_rank':[v for v in r if v['n_evaluable_organs']=='7'],
             a['overlap_class']+'_rank':[v for v in r if v['overlap_class']==a['overlap_class']]}
    for key,subset in subsets.items():
        assert int(a[key])==1+sum(order_score(v)>order_score(a) for v in subset)
assert len(l)==7586 and len(list(read('audit/gtf_pair_intervals.tsv')))==len(r)==30960
print('Validated report, manifest, ranks, deletion families, figure files and source tables.')
