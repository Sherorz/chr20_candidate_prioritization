from common import *
m=read('all_human_erv_master_table.tsv').set_index('erv_id')
d=read('all_erv_developmental_metrics.tsv'); r=read('organ_specific_dynamic_ranking.tsv')
l=read('leave_one_age_summary.tsv')
s=read('audit/kidney_sparsity.tsv').set_index('erv_id')
for file in ['candidate_union.tsv','final_candidate_comparison.tsv']:
 x=read(file).set_index('erv_id')
 for key in ['n','erv_nonzero','gene_nonzero','both_nonzero','erv_distinct','gene_distinct']:
  x['kidney_'+key]=s[key]
 x['kidney_singleton_warning']=(x[['kidney_erv_nonzero','kidney_gene_nonzero']].min(axis=1)<=1).where(x.kidney_n.notna())
 save(x.reset_index(),file)
select=read('candidate_union.tsv').erv_id
joint=m[(m.cross_organ_rank<m.loc[T,'cross_organ_rank'])&(m.adjusted_association_rank<m.loc[T,'adjusted_association_rank'])&(m.degree>m.loc[T,'degree'])].sort_values('cross_organ_rank')
save(joint.reset_index(),'audit/higher_on_three_axes.tsv')
c=read('source_data/candidate_cis_by_organ.tsv.gz')
e=read('source_data/candidate_adjusted_by_organ.tsv.gz')
for lab,id,gs in [('chr20',T,['CSNK2A1','TBC1D20']),('chr11',H,['RSF1','INTS4'])]:
 z=d.loc[d.erv_id==id].merge(r.drop(columns=list(set(r)&set(d)-{'erv_id','organ'})),on=['erv_id','organ'],validate='1:1')
 for mdl in ['V10','A']:
  z=z.merge(l[(l.erv_id==id)&(l.model==mdl)].drop(columns=['erv_id','model']).set_index('organ').add_prefix(mdl+'_loo_'),on='organ',how='left',validate='1:1')
 for g in gs:
  t=c[(c.locus_id==id)&(c.gene_symbol==g)].set_index('organ')[['rho_raw','partial_rho','partial_fdr','partial_significant','overlap_bp']]
  z=z.merge(t.add_prefix(g+'_'),on='organ',how='left',validate='1:1')
 if id==T:
  for cohort in ['known_donors','all_libraries']:
   t=e[(e.locus_id==id)&(e.gene_symbol=='TBC1D20')&(e.cohort==cohort)].set_index('organ')[['M1_rho','M1_fdr','M2_rho','M2_fdr','M2_n','M2_ci_low','M2_ci_high','adaptive_fdr']]
   z=z.merge(t.add_prefix('TBC1D20_'+cohort+'_'),on='organ',how='left',validate='1:1')
 save(z,lab+'_developmental_review.tsv')
w=m.loc[T]; rows=[]
def add(key,scope,unit,val,rank,end,n,source,note='',ahead=np.nan):
 good=pd.notna(rank)
 rows.append([key,scope,unit,val,rank,end,n,rank-1 if good else None,end-rank+1 if good else None,100*(n-rank)/(n-1) if good and n>1 else None,100*(n-end)/(n-1) if good and n>1 else None,ahead,source,note])
for key,k,src,note in [
 ('cross_organ','n_same_direction_significant_organs','01','最佳配对三键排序，含重叠宿主'),
 ('adjusted_association','adjusted_nonoverlapping_rho','03 all_adaptive','已知供体肾脏，按每个位点最强绝对值'),
 ('network','degree','04 B','独立连接数，含重叠基因'),
 ('structural','LTR_UTR_overlap_fraction','02 S2','仅描述 3′ UTR 覆盖比例，大不等于好'),
 ('development','significant_dynamic_organ_count','05 V10','无合格器官，主分析无名次'),
 ('nonoverlap','nonoverlap_best_support','02','去掉重叠基因的跨器官最佳配对'),
 ('weighted','weighted_degree','04 B','加权连接度'),
 ('normalized','normalized_degree','04 B','3/3，分母小于 5'),
 ('network_D','nonoverlapping_degree','04 D','删除跨度重叠边'),
 ('M2_shared','adjusted_nonoverlapping_rho','03 shared','已知供体肾脏，相同模型 M2'),
 ('M2_terminal_UTR','adjusted_nonoverlapping_rho','03 terminal_UTR','已知供体肾脏，S2 子集'),
 ('M2_strict','adjusted_nonoverlapping_rho','03 strict','已知供体肾脏，严格结构组')]:
 a1=w[key+'_rank']
 add(key,'kidney' if key.startswith(('M2','adjusted')) else 'global','locus',w[k],a1,w[key+'_end'],w[key+'_N'],src,note,(m.loc[select,key+'_rank']<a1).sum() if pd.notna(a1) else None)
for key in ['cross_organ_rank','nonoverlap_rank']:
 q=m.loc[m.same_minus_5prime_boundary.eq('pass'),key]
 add('strict_'+key,'strict_S4','locus',q[T],q.rank(method='min')[T],q.rank(method='max')[T],q.count(),'02','5 个严格同类内的顺位，value 是全部位点中的名次')
cp=read(p1/'all_pair_cross_organ_ranking.tsv')
for gene in ['CSNK2A1','TBC1D20']:
 y=cp[(cp.locus_id==T)&(cp.gene_symbol==gene)].iloc[0]
 for c1,g1 in [('all',cp),('nonoverlap',cp[cp.overlap_bp.eq(0)])]:
  if c1=='nonoverlap' and y.overlap_bp>0:continue
  vec=g1.loc[g1.n_evaluable_organs.gt(0),'global_rank']
  add('cross_'+gene,c1,'pair',y.n_same_direction_significant_organs,1+sum(vec<y.global_rank),sum(vec<=y.global_rank),len(vec),'01','仅可估配对')
ar=read(p3/'adjusted_pair_ranking.tsv')
kt=read('source_data/chr20_ranks.tsv')
for z in kt.itertuples():
 if pd.isna(z.rank):continue
 gg=ar[(ar.comparison==z.comparison)&(ar.organ==z.organ)&(ar.cohort==z.cohort)]
 assert len(gg)==z.N
 add('TBC1D20_'+z.comparison,z.organ,'pair',z.rho,z.rank,(gg['rank']<=z.rank).sum(),z.N,'03 '+z.cohort,'FDR=%.6g'%z.fdr)
for _,z in r.loc[r.erv_id==T].iterrows():
 for name,k in [('amplitude','robust_amplitude'),('p90','log1p_p90_p10'),('gam','gam_fdr'),('deviance','dev_expl'),('tau','temporal_tau'),('stability','stability_passes'),('A_amplitude','A_log1p_p90_p10'),('A_gam','A_q_age_locus_allorgans'),('A_deviance','A_dev_expl'),('A_tau','A_node_tau')]:
  rr=z[name+'_rank']
  add(name,z.organ,'locus',z[k],rr,z[name+'_end'],z[name+'_N'],'05 A' if name.startswith('A_') else '05 V10',('无足够支持节点' if name.startswith('A_') else z.prefit_reason) if pd.isna(rr) else '',(r.loc[r.erv_id.isin(select)&r.organ.eq(z.organ),name+'_rank']<rr).sum() if pd.notna(rr) else None)
rank=pd.DataFrame(rows,columns='metric scope unit value rank tie_end N strictly_better n_tied percentile percentile_low better_in_union source note'.split())
save(rank,'chr20_actual_rankings.tsv')
ev=rank.iloc[:12].copy()
ev['meaning']=['最佳基因为 CSNK2A1，包含共享 UTR','TBC1D20，全策略 BH 未过 0.05','局部三个可检验基因均连边','405/468 bp，整合元件有结构支持','表达预筛不通过，不能判为零变化','跨器官复现强度降低至 2 个器官','网络 B 中的补充指标','631 个满分位点之一','删除重叠基因仍有两条边','M2 同类 BH 通过','3′ UTR 组内描述','严格同类位点内描述']
for key,scope,value,src,msg in [
 ('kidney_M2_FDR','kidney',w.M2_fdr,'03 shared','27 名已知供体，按 1192 对校正'),
 ('kidney_adaptive_FDR','kidney',w.adjusted_nonoverlapping_FDR,'03 all_adaptive','同一效应按 9402 对校正'),
 ('strict_structure_count','global',5,'02','另 53 条状态未知'),
 ('jointly_higher','global',len(joint),'01+03+04','跨器官、肾脏条件关联、独立连接数均更高'),
 ('UTR_only_samples','kidney+ovary',2,'03','两份 BAM 的区域证据无法推及所有样本'),
 ('experiment','HEK293T',np.nan,'user','已确定右侧 468 bp，未提供功能读出')]:
 ev.loc[len(ev)]=dict(metric=key,scope=scope,value=value,source=src,meaning=msg)
save(ev,'chr20_evidence_summary.tsv')
print(ev.iloc[:12][['metric','rank','N','better_in_union']]);print('jointly higher',len(joint),'jointly evaluable',len(m.dropna(subset=['cross_organ_rank','adjusted_association_rank','degree'])))
print('dynamic loci',(m.significant_dynamic_organ_count>0).sum(),'stable',(m.stable_organ_count>0).sum())
print('LOO',l.groupby('model')[['valid','attempted']].sum())
print(joint[['position','best_cross_organ_gene','adjusted_gene','cross_organ_rank','adjusted_association_rank','degree','paired_LTR_status']].head(8).to_string(index=False))
