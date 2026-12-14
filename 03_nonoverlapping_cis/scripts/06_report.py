from common import *
import json
v=json.loads((OUT/'audit/verification.json').read_text())
t=read(OUT/'chr20_three_variable_associations.tsv')
target=t.query("relation=='ERV–TBC1D20'")
rank=read(OUT/'audit/chr20_ranks.tsv');sen=read(OUT/'audit/chr20_sensitivity.tsv')
samples=read(OUT/'audit/sample_map.tsv')
strong=read(OUT/'audit/kidney_stronger_comparators.tsv')
den=read(OUT/'audit/denominators.tsv')
cross=read(OUT/'audit/cross_organ_pair_ranks.tsv')
counts=read(OUT/'audit/change_counts.tsv')
co={'known_donors':'已知供体','all_libraries':'全部文库'}
comp={'all_M1':'全体非重叠，用同一 M1','all_adaptive':'全体非重叠，按结构用 M1 或 M2','shared':'外显子/UTR 宿主，M2','terminal_UTR':'有注释支持的 LTR 与 3′ UTR 重叠，M2','strict':'严格同向跨界结构，M2'}
def table(cols,rows):
    return '\n'.join(['| '+' | '.join(cols)+' |','|'+'|'.join(['---']*len(cols))+'|']+['| '+' | '.join(map(str,r))+' |' for r in rows])
def f(v):return '—' if pd.isna(v) else f'{v:.3f}'
def q(v):return '—' if pd.isna(v) else f'{v:.4g}'
def k(v):return f'{int(v):,}'
def write(name,text):(OUT/name).write_text(text.strip()+'\n')
organ=[]
for org in ORG:
    a=target.query('organ==@org and model=="M2"').set_index('cohort')
    b=a.loc['known_donors'];c=a.loc['all_libraries']
    organ.append([org,int(b.n),int(b.n_ages),f(b.rho),q(b.fdr),f'[{f(b.ci_low)}, {f(b.ci_high)}]',int(c.n),f(c.rho),q(c.fdr)])
main=[]
for r in target[target.organ=='kidney'].itertuples():
    main.append([co[r.cohort],r.model,int(r.n),int(r.df),f(r.rho),q(r.p),q(r.fdr),f'[{f(r.ci_low)}, {f(r.ci_high)}]',f(r.delta_abs_rho)])
ranks=[]
for key in comp:
    a=rank[(rank.comparison==key)&(rank.organ=='kidney')].set_index('cohort')
    row=[comp[key]]
    for cohort in co:
        z=a.loc[cohort];row.extend([f'{k(z["rank"])} / {k(z.N)}',f'{z.percentile:.2f}',q(z.fdr)])
    ranks.append(row)
sens=[]
for r in sen[sen.organ=='kidney'].itertuples():
    sens.append([co[r.cohort],{'sex':'性别','spline':'年龄样条','batch':'测序批次'}[r.model],int(r.n),int(r.df),f(r.baseline_same_samples_rho),f(r.rho),q(r.p),q(r.fdr)])
examples=[]
for r in strong[(strong.shown_G)&(strong.locus_id!=T)].itertuples():
    examples.append([f'chr{r.chrom}:{r.erv_start:,}–{r.erv_end:,}',r.gene_label,r.shared_host_symbols,'是' if r.strict_structure=='pass' else '否',f(r.M2_rho),q(r.M2_fdr),f(r.full_rho),f(r.batch_rho),q(r.batch_fdr)])
crossrows=[]
for r in cross[(cross.locus_id==T)&(cross.gene_id==G)].itertuples():
    crossrows.append([co[r.cohort],comp[r.comparison],int(r.evaluable),int(r.same_direction),f(r.median_abs_M2),f'{k(r.rank)} / {k(r.N)}',f'{r.percentile:.2f}'])
m=target.query("organ=='kidney' and model=='M2' and cohort=='known_donors'").iloc[0]
kidney_tpm=read(OUT/'figures/source_data/B_sample_TPM.tsv').query("organ=='kidney' and individual_known==True").ERV
n=sen.query("organ=='kidney' and model=='batch' and cohort=='known_donors'").iloc[0]
trirows=[]
for name in ['ERV–CSNK2A1','ERV–TBC1D20','CSNK2A1–TBC1D20']:
    val=[]
    for cohort in co:
        a=t[(t.organ=='kidney')&(t.relation==name)&(t.cohort==cohort)].set_index('model')
        val.extend([f(a.at[j,'rho']) for j in ['M0','M1']])
    trirows.append([name]+val)
msg=f"""# chr20 与非重叠邻近基因的条件关联

**结论。** 在 27 名有供体编号的产前肾脏样本中，chr20 位点 TPM 与 TBC1D20 的正相关在控制发育年龄和 CSNK2A1 全基因 TPM 后仍可估计（ρ={f(m.rho)}，95% CI {f(m.ci_low)}–{f(m.ci_high)}，同类 BH FDR={q(m.fdr)}）。宿主调整只使 |ρ| 减少 0.019。该配对在肾脏有共享转录可能的 1,192 个可估配对中排第 29，严格结构同类中排第 5/24。在覆盖全部非重叠配对的校正策略中，FDR 为 0.0533；批次敏感性分析也未达到 0.05。两份已有组织 BAM 的位点内读段均集中在 CSNK2A1 的 405 bp 共享区。综合证据适合提出“嵌入宿主 3′ UTR 的 ERV 来源序列可能参与局部表达变化”这一待检验假说，对该位点产生独立 RNA 的支持目前有限。

## 一、肾脏三者的关系

同一器官的每个模型使用相同的样本。左两列为 27 名已知供体，右两列为全部 36 个文库。M0 为原始 Spearman，M1 控制年龄秩。原始三者两两关系和逐样本表达见[图 A](figures/A_three_variable_heatmap.pdf)及[图 B](figures/B_kidney_expression.pdf)。

{table(['配对','已知供体 M0','已知供体 M1','全部文库 M0','全部文库 M1'],trirows)}

加入出生后文库时，CSNK2A1 与 TBC1D20 的原始相关从 0.255 变为 0.627。对年龄建模、在同一批样本中比较前后模型，能够区分部分共同发育趋势。M2 再将两侧表达秩中能由 CSNK2A1 秩解释的部分扣除，观察两侧剩余的变异是否仍同步。

{table(['样本口径','模型','n','有效 df','ρ','双侧 P','BH FDR','95% 重采样区间','较上一模型 Δ|ρ|'],main)}

M0/M1 的 FDR 分母是器官内所有可估非重叠配对，M2 的分母是完整的、可稳定估计的同类宿主调整配对。将 M1 限定到与 M2 完全相同的检验集合重做 BH，肾脏已知供体的 M1 FDR 为 0.0110，M2 为 0.0366，互斥分类为 **Retained**。所有 FDR 均可在全量表重算。[目标三者统计表](chr20_three_variable_associations.tsv)

**可识别性。** 在已知供体肾脏中，M2 保留了 ERV 表达秩总变异的 {m.residual_fraction_erv:.1%}、TBC1D20 的 {m.residual_fraction_gene:.1%}。两侧残差秩的 SD 分别为 {m.residual_sd_erv:.2f}、{m.residual_sd_gene:.2f}。设计条件数 {m.design_condition:.2f}，协变量最大 VIF {m.design_max_vif:.2f}，有效 df 为 {int(m.df)}。按本轮诊断可以估计额外关联。这 27 份样本的位点 TPM 中位数为 {kidney_tpm.median():.3f}，范围 {kidney_tpm.min():.3f}–{kidney_tpm.max():.3f}。相关强度反映样本间排序的一致性，绝对表达量较低。这里调整的是 CSNK2A1 的基因总表达，单个 3′ 末端转录本的使用量和 405 bp 局部覆盖均可能与总 TPM 不同。

## 二、发育年龄、性别与批次

{table(['样本口径','M2 敏感性','n','有效 df','同样本基线 ρ','敏感性 ρ','P','本模型全同类 FDR'],sens)}

在已知供体中，3 df 自然样条和额外控制性别均保留正相关，并达到同类 BH 门槛。确切测序批次可比较的 19 名供体中，同样本基线为 {f(n.baseline_same_samples_rho)}（FDR={q(n.baseline_same_samples_fdr)}），加入批次后为 {f(n.rho)}（FDR={q(n.fdr)}）。缩小样本范围后基线也未过线，不能把显著性变化单独归因于批次。卵巢和睾丸只有一个性别，模型可估性及每个批次子集见[敏感性设计](audit/sensitivity_design.tsv)。

## 三、七器官与实际排名

{table(['器官','已知供体 n','年龄点','M2 ρ','同类 FDR','95% 重采样区间','全文库 n','全文库 M2 ρ','全文库同类 FDR'],organ)}

在两个队列中，肾和肝均达到探索阈值，其余五个器官均未达到。肝在已知供体中的 M2 ρ 为 0.544，其点估计与肾同向。七器官得分表示相同配对在各器官中观察到的结果，跨器官可能有相同供体。[图 C](figures/C_models_by_organ.pdf)

### 肾脏的五个比较分母

{table(['比较范围','已知供体名次 / N','百分位','FDR','全部文库名次 / N','百分位','FDR'],ranks)}

“全体非重叠，按结构用 M1 或 M2”对有外显子/UTR 宿主的配对使用 M2，对无此类宿主的配对使用 M1，再一起做 BH。在 27 名已知供体的 9,402 项可估检验中，chr20 的 FDR 为 0.0533，略高于预设门槛。狭义结构分层里的 FDR 仍取自全部共享宿主 M2 家族，名次才在相应子集内重排。严格组中排在 chr20 前的四对全部来自同一 chr1 位点，其目标依次为 INTS11、TAS1R3、ATAD3A 和 ATAD3B。因此第 5/24 是配对名次。[图 F](figures/F_kidney_rank.pdf) · [各器官完整排名](adjusted_pair_ranking.tsv)

### 跨器官逐配对排名

以下仅纳入至少四个器官可估的配对，先按同向过线器官数，再按所有可估器官的 |M2 ρ| 中位数降序。分母与肾脏排名不同。

{table(['队列','比较范围','可估器官','同向过线器官','中位 |ρ|','名次 / N','百分位'],crossrows)}

## 四、哪些配对的额外关联更强

肾脏已知供体中，有 28 个配对的 |M2 ρ| 超过 chr20；其中 23 个配对、16 个不同位点通过预设的跨模型方向和效应复核。两队列使用了部分相同的供体。下列三个不同位点都有双端 LTR 注释支持，按已知供体的 |M2 ρ| 排列。替代候选的组织分区覆盖均为 unknown。这里能够比较的是统计证据；同类 RNA 的独立来源尚未核实。

{table(['ERV 区间（hg38）','非重叠目标','控制宿主','严格同类','主 M2 ρ','主 FDR','36 文库 M2 ρ','批次 ρ','批次 FDR'],examples)}

**最适合作同结构对照的是 chr1:1,412,236–1,418,776 与 INTS11。** 该位点的重叠宿主为 ANKRD65。使用相同 27 名供体并控制宿主后，ρ=0.767，FDR=0.0030，点估计高于 chr20；两条相关系数之间的差异未作正式检验。调整批次后仍有较强点估计，但该子集的全同类 FDR 为 0.104。多个邻基因同时靠前也允许共同区域表达等解释。表中另外两个无基因符号的目标保留 Ensembl 稳定 ID。[图 G](figures/G_kidney_forest.pdf) · [全部排在 chr20 前面的配对及敏感性结果](audit/kidney_stronger_comparators.tsv)

## 五、整批候选前后的变化

7,586 个原始表达位点中，1,588 个与外显子或 UTR 重叠（对应 1,928 条 ERV–宿主记录，其中 285 个位点有多个这样的宿主），2,406 个只有基因跨度交叠，3,314 个无宿主跨度交叠，278 个的序列缺相应注释。原 TSS 窗口共有 30,960 个配对，其中 27,696 个为非重叠目标，涉及 6,197 个 ERV。外显子/UTR 组有 1,441 个 ERV 带非重叠邻基因，形成 8,453 个空间配对。宿主清单包括 TSS 不在窗口内的长基因。

肾脏已知供体中，在 8,453 个中有 1,192 个可作完整 M1–M2 比较。另 7,261 个未能检验，其中 3,273 个缺目标基因 TPM、2,420 个缺至少一个必需宿主的 TPM、884 个宿主表达恒定、345 个表达秩过于稀疏、336 个一侧表达恒定、3 个残差不可识别。无外显子宿主的 19,243 个配对在主表中标作 M2 不适用。

在这 1,192 个可比较配对中，35 个两次均过线而保留，58 个失去原门槛，133 个改变方向；按互斥优先级划分剩余配对，542 个减弱，424 个增强。反号类别包含接近零时的符号变化，增强也可出现在低效应、未过线的配对中。M2 实际过线 37 个。“保留”和两次模型任意一次过线的标记分开保存。[图 D](figures/D_shared_pairs.pdf) · [图 E](figures/E_effect_change.pdf) · [所有配对的效应与状态](all_adjusted_nonoverlapping_pairs.tsv)

## 六、TPM 可能来自哪里

已核对的 hg38 右侧 5′ LTR 为 472435–472902，其中 472498–472902 为 CSNK2A1 的 3′ UTR（405 bp），另有 63 bp 在该基因边界外。已有区域 BAM 使用 hg19，沿用既有 hg19/hg38 窗口对应表。MAPQ≥10 且 NH=1 时：

| 器官及文库 | 405 bp 重叠区读段 | 重叠区被覆盖 | 左 LTR、内部区、右 LTR 外侧 63 bp |
|---|---:|---:|---|
| 肾，ERR2598112，13 周男性 | 12 | 364/405 bp | 三个区均为 0 条 |
| 卵巢，ERR2598145，18 周女性 | 5 | 323/405 bp | 三个区均为 0 条 |

这些读段与宿主 3′ UTR 转录相容。分区覆盖只涉及两份组织样本，不能据此推断所有样本的独立 ERV 转录水平。chr10、chr12 的既有 Salmon 读段核查仅能区分索引目标间的兼容性，未定位读段落在具体碱基。其余候选缺可核实的独立分区覆盖时统一标记 unknown。[表达来源证据](expression_origin_evidence.tsv) · [原分区及四套读段过滤计数](audit/chr20_regional_BAM_counts.tsv)

**对论文的解释。** 可以说，人类产前肾脏中，与 CSNK2A1 的 3′ UTR 重叠的 ERV 来源区间，其 TPM 与邻近非重叠基因 TBC1D20 存在年龄和宿主总表达调整后的正关联。直接调控、共同发育程序、细胞组成差异、宿主转录本末端使用差异仍需区分。当前数据更适合提出 ERV 来源非编码序列功能假说；功能是否存在、作用于哪个基因、是否通过 RNA 起作用，均未由这些结果确定。

## 数据与复核

以原始 Salmon 混合矩阵逐值核验 7,586 个 ERV 的 297 列 TPM；193,724 条转录本中有 192,626 条通过原 BioMart 映射，归并成 38,665 个基因，另 1,098 条未映射。每个文库按库 ID、公开样本号、器官、性别和既有发育 days 对齐；年龄按实际采样日建模，同一显示年龄可能有多个 days。297 个文库来自 E-MTAB-6814；207 个产前文库有已知供体，合计 91 名，在同一器官中未发现供体重复。全部 90 个出生后文库缺供体编号。已知供体分析同时是产前子集，两个队列的差别不能拆解为供体身份本身的影响。批次来自原文补充表中的测序仪、run 和 lane 字段。器官内的采样部位和提取方案可在样本表查看。

将全部文库逐器官重算，原项目的 M0/M1 系数、M1 的 P 值与 Prompt 01 全部 30,960 个空间配对逐项对账。另以 R cor.test 与 ppcor 直接复算 {v['checked_ppcor_pairs']} 条器官/队列记录（含目标与多宿主配对），与秩残差实现的最大系数差为 {v['ppcor_max_rho_difference']:.2g}。全部 M2、同口径 M1、整体策略及可估敏感性模型的 BH 已独立复算。[模型规则](audit/analysis_rules.md) · [样本及供体核验](audit/sample_map.tsv) · [核查结果](audit/verification.json) · [复现与文件索引](README.md)
"""
# Escape vertical bars inside Markdown cells used for effect notation.
msg=msg.replace('Δ|ρ|','Δ绝对ρ').replace('中位 |ρ|','中位绝对ρ')
write('analysis_report.md',msg)

