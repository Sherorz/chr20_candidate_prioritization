from common import *
import openpyxl
V=read('audit/V10_metrics.tsv.gz'); A=read('audit/A_metrics.tsv.gz',quoting=3)
A=A.drop(columns=['species','original_locus_id','model_formula','model_warning']).rename(columns={'A_organ_tau':'organ_tau'})
d=V.merge(A.rename(columns={k:'A_'+k for k in A if k not in ['locus_id','organ']}),on=['locus_id','organ'],how='left',validate='1:1')
d['A_model_status']=d.A_model_status.fillna('outside_6468')
d['A_peak_nearest_stage']=np.nan
d['A_peak_nearest_stage']=d.A_peak_nearest_stage.astype('object')
ss=read('source_data/samples.tsv')
for o in orgs:
 md=ss[(ss.organ==o)&ss.A_sample&(ss.feature=='chr20')]
 ix=(d.organ==o)&d.A_peak_day.notna()
 look={day:join(md.loc[(md.age_dpc-day).abs()==(md.age_dpc-day).abs().min(),'age']) for day in d.loc[ix,'A_peak_day'].unique()}
 d.loc[ix,'A_peak_nearest_stage']=d.loc[ix,'A_peak_day'].map(look)
d['A_trend']=np.select([d.A_endpoint_delta_log2p1>0,d.A_endpoint_delta_log2p1<0],['up','down'],'unchanged')
d.loc[d.A_endpoint_delta_log2p1.isna(),'A_trend']=np.nan
# Birth comparison is restricted to reported A-view rows.
st=read(b/'tables/species_organ_status.tsv').query("species=='human'")
birth=pd.concat([read(f) for f in sorted((b/'tables').glob('human_*_A_effects.tsv.gz'))])
assert len(birth)==3*6468
birth=birth[['organ','object_id','pre_TPM','post_TPM','delta_TPM','status','evaluable','fraction_keep_direction','amplitude_direction']].rename(columns={'object_id':'locus_id'})
birth=birth.rename(columns={k:'birth_'+k for k in birth if k not in ('organ','locus_id')})
d=d.merge(st[['organ','pre_stage','post_stage','n_pre','n_post','status']].rename(columns={'status':'birth_coverage'}),on='organ',validate='m:1').merge(birth,on=['organ','locus_id'],how='left',validate='1:1')
d['birth_status']=d.birth_status.fillna(pd.Series(np.where(d.birth_coverage=='NO_SAMPLES','missing_window','outside_original_A_catalog'),index=d.index))
d['temporal_tau_source']=np.select([~d.gam_eligible,d.temporal_tau.isna(),d.original_Fig5_dynamic.eq(True)],['outside_main_filter','insufficient_supported_profile','original_dynamic_verified'],'extended_same_rule')
# No rank for fits limited to the 10% sensitivity screen.
metrics={'amplitude':'robust_amplitude','p90':'log1p_p90_p10','gam':'gam_fdr','deviance':'dev_expl','tau':'temporal_tau','stability':'stability_passes','A_amplitude':'A_log1p_p90_p10','A_gam':'A_q_age_locus_allorgans','A_deviance':'A_dev_expl','A_tau':'A_node_tau'}
r=[d[['locus_id','organ','gam_eligible','prefit_reason','A_model_status']].copy()]
for name,k in metrics.items():
 val=d[k].where(d.A_model_status.eq('FIT_OK') if name.startswith('A_') else d.gam_eligible)
 r.extend([val.rename(k),ranks(val,name,name.endswith('gam'),d.organ)])
r=pd.concat(r,axis=1)
save(r.rename(columns={'locus_id':'erv_id'}),'organ_specific_dynamic_ranking.tsv')
save(d.rename(columns={'locus_id':'erv_id'}),'all_erv_developmental_metrics.tsv')
g=d.assign(amp_pct=r.amplitude_pct.where(d.dynamic_primary.eq(True)),amp_rank=r.amplitude_rank).groupby('locus_id')
dyn=g.agg(n_eligible_organs=('n_eligible_organs','first'),organ_tau=('organ_tau','first'),significant_dynamic_organ_count=('dynamic_primary','sum'),stable_organ_count=('stable_across_thresholds','sum'),median_significant_amp_pct=('amp_pct','median'),A_organ_tau=('A_organ_tau','first'))
for field in ('significant_dynamic_organ_count','stable_organ_count'):dyn[field]=dyn[field].astype(float)
dyn.loc[dyn.n_eligible_organs==0,['significant_dynamic_organ_count','stable_organ_count']]=np.nan
dyn=dyn.join(ranks(dyn.significant_dynamic_organ_count,'development'))
summary=d.groupby('organ').agg(samples=('n_samples','first'),ages=('n_unique_ages','first'),eligible=('gam_eligible','sum'),dynamic=('dynamic_primary','sum'),stable=('stable_across_thresholds','sum'),original_eligible=('original_Fig5_FDR','count'),original_dynamic=('original_Fig5_dynamic','sum'),A_tested=('A_p_age','count'),A_significant=('A_q_age_locus_allorgans',lambda s:(s<=.05).sum()))
summary['changed_on_original']=d.assign(ch=d.original_Fig5_dynamic.notna() & d.original_Fig5_dynamic.ne(d.dynamic_primary)).groupby('organ').ch.sum()
save(summary.reset_index(),'audit/organ_summary.tsv')
for k,n in [('robust_amplitude','dynamic_amplitude_by_organ'),('amp_rank','dynamic_rank_by_organ'),('temporal_tau','temporal_tau_by_organ'),('pattern','developmental_pattern'),('gam_eligible','eligible_by_organ'),('prefit_reason','dynamic_status_by_organ')]:
 tab=(d.assign(amp_rank=r.amplitude_rank).pivot(index='locus_id',columns='organ',values=k)[orgs])
 if k in ['robust_amplitude','temporal_tau']:tab=tab.where(d.pivot(index='locus_id',columns='organ',values='gam_eligible')[orgs])
 dyn[n]=tab.apply(lambda row:'|'.join(o+'='+('NA' if pd.isna(z) else ('%.7g'%z if isinstance(z,(float,int)) else str(z))) for o,z in row.items()),axis=1)
dyn['dynamic_rank_N_by_organ']='|'.join(o+'='+str(summary.loc[o,'eligible']) for o in orgs)
# 01 Whole pair and locus universes, including unavailable tests.
c=idx(read(p1/'all_erv_cross_organ_ranking.tsv'))
cp=read(p1/'all_pair_cross_organ_ranking.tsv'); co=read(p1/'all_pair_organ_statistics.tsv')
assert len(co)==len(cp)*7==216720 and not co.duplicated(['locus_id','gene_id','organ']).any()
assert (co.partial_significant.sum(),co.test_evaluable.sum())==(9959,99197)
best=cp[cp.n_evaluable_organs.gt(0)].sort_values(['global_rank','gene_id']).drop_duplicates('locus_id').set_index('locus_id')
u=idx(read(p2/'audit/locus_cis_metrics.tsv')); ct=idx(read(p2/'human_erv_genomic_context.tsv').query("view=='all'"))
lt=read(p2/'human_ltr_genomic_context.tsv').query("view=='all'").copy()
lt['frac']=lt.UTR3_bp/lt.length_bp
side=idx(lt.sort_values(['frac','UTR3_bp','region'],ascending=[False,False,True]).drop_duplicates('locus_id'))
s=idx(read(p2/'erv_structure_evidence.tsv')); struct=read(p2/'chr20_structural_comparators.tsv')
assert all(set(df.index)==set(c.index) for df in [u,ct,side,s,dyn])
assert np.allclose(c.locus_rank,u.any_locus_rank.reindex(c.index),equal_nan=True)
f=s[['start','end','strand','length_bp','original_blast_group','whole_rm_models','left_model_names','right_model_names','S1','tsd_status','tsd_plus','tsd_max_bp','structure_evidence']].rename(columns={'length_bp':'length','original_blast_group':'BLAST_family','whole_rm_models':'supplementary_Dfam_annotation','S1':'paired_LTR_status','tsd_status':'TSD_status'})
f.insert(0,'chr',c.chrom)
f=f.join(ct[['exclusive_class','multilabel','CDS_bp','gene_ids','UTR3_bp','refseq_CDS_bp']].rename(columns={'exclusive_class':'genomic_context','gene_ids':'overlapping_host_genes','UTR3_bp':'whole_UTR3_bp'}))
f['CDS_overlap_status']=np.select([f.CDS_bp.isna(),f.CDS_bp>0],['unknown','yes'],'no')
f['LTR_UTR_overlap_bp']=side.UTR3_bp;f['LTR_UTR_overlap_fraction']=side.frac
f['LTR_side']=side.region.where(side.UTR3_bp.gt(0));f['LTR_length']=side.length_bp.where(side.UTR3_bp.gt(0))
f=f.join(u[['S2','S3','S4','S5','same_minus_5prime_boundary','utr3_host_symbols','nonoverlap_evaluated_genes','nonoverlap_significant_genes','nonoverlap_locus_rank','nonoverlap_best_gene','nonoverlap_best_support']].rename(columns={'nonoverlap_significant_genes':'nonoverlapping_associated_gene_count'}))
f.loc[~f.nonoverlap_evaluated_genes.gt(0),'nonoverlapping_associated_gene_count']=np.nan
f=f.join(ranks(f.LTR_UTR_overlap_fraction.where(f.S2=='pass'),'structural'))
f=f.join(c[['best_gene_symbols','best_gene_ids','locus_status','n_window_genes','best_pair_global_rank','coordinate_status','n_best_tied']].rename(columns={'best_gene_symbols':'best_cross_organ_gene'}))
f=f.join(best[['gene_id','n_evaluable_organs','n_same_direction_significant_organs','median_partial_rho','overlap_class']].rename(columns={'gene_id':'representative_gene_id'}))
f=f.join(ranks(c.locus_rank,'cross_organ',True)).join(ranks(f.nonoverlap_locus_rank,'nonoverlap',True))
assert np.allclose(c.locus_rank,f.cross_organ_rank.reindex(c.index),equal_nan=True)
# 03, adaptive FDR is kept distinct from M2-family FDR.
ae=read(p3/'all_adjusted_nonoverlapping_pairs.tsv')
ar=read(p3/'adjusted_pair_ranking.tsv')
assert len(ae)==27696*14 and not ae.duplicated(['cohort','organ','locus_id','gene_id']).any()
ad=ar[(ar.comparison=='all_adaptive') & (ar.cohort=='known_donors')].copy()
kd=ad[ad.organ=='kidney'].copy()
assert len(kd)==9402
kd=kd.sort_values(['rank','gene_id']); kk=idx(kd.drop_duplicates('locus_id'))
f=f.join(kk[['gene_symbol','gene_id','rho','fdr','rank','N','model']].rename(columns=dict(gene_symbol='adjusted_gene',gene_id='adjusted_gene_id',rho='adjusted_nonoverlapping_rho',fdr='adjusted_nonoverlapping_FDR',rank='adjusted_pair_rank',N='adjusted_pair_N',model='adjustment_model')))
f=f.join(ranks(f.adjusted_nonoverlapping_rho.abs().round(12),'adjusted_association'))
f['adjusted_gene']=f.adjusted_gene.fillna(f.adjusted_gene_id)
f['best_cross_organ_gene']=f.best_cross_organ_gene.fillna(f.best_gene_ids)
f['kidney_n_testable']=kd.groupby('locus_id').size()
h=ae.query("organ=='kidney' and cohort=='known_donors'").merge(kk.reset_index()[['locus_id','gene_id']],on=['locus_id','gene_id'],validate='1:1')
assert len(h)==len(kk) and np.allclose(idx(h).adaptive_fdr.reindex(kk.index),kk.fdr)
f=f.join(idx(h)[['M2_fdr','M2_status','M1_rho','M1_fdr','host_class','shared_host_ids','M2_n']])
for q in ['shared','terminal_UTR','strict']:
 sc=ar.query("cohort=='known_donors' and organ=='kidney' and comparison==@q").sort_values(['rank','gene_id'])
 sc=idx(sc.drop_duplicates('locus_id'))
 f=f.join(ranks(sc.rho.abs().round(12).reindex(f.index),'M2_'+q))
 f['M2_'+q+'_best_gene']=sc.gene_symbol
# 04
nw=read(p4/'all_erv_network_metrics.tsv')
ed=read(p4/'network_edges.tsv')
B=idx(nw[nw.network=='B']); D=idx(nw[nw.network=='D'])
assert (B.degree.sum(),D.degree.sum())==(5092,4222)
assert np.allclose(B.degree.fillna(0),ed.query("network=='B'").groupby('locus_id').size().reindex(B.index,fill_value=0))
f=f.join(B[['degree','weighted_degree','normalized_degree','evaluable_nearby_genes','small_denominator','status']].rename(columns={'status':'network_status'}))
f['nonoverlapping_degree']=D.degree
for k,n in [('degree','network'),('weighted_degree','weighted'),('normalized_degree','normalized'),('nonoverlapping_degree','network_D')]:
 f=f.join(ranks(f[k],n))
assert np.allclose(B.degree_rank.reindex(f.index),f.network_rank,equal_nan=True)
f=f.join(dyn)
# Read evidence and earlier public-cell checks.
origin=read(p3/'expression_origin_evidence.tsv')
f['expression_origin_status']=origin.groupby('locus_id').origin_status.agg('first')
f['read_coverage_evidence']=origin.groupby('locus_id').evidence_type.agg('first')
f.loc[T,'read_coverage_evidence']='|'.join(f'{z.sample}:UTR={int(z.UTR_overlap_reads)},internal={int(z.internal_reads)},left={int(z.left_LTR_reads)},extra={int(z.right_LTR_outside_UTR_reads)}' for z in origin[origin.locus_id==T].itertuples())
act=read(cell/'cell_line_activity_evidence.tsv')
screen=read(cell/'all_candidates_screen.tsv').set_index('original_locus_id')
f['cell_line_evidence']=screen.condition3.replace('未检查','unknown').reindex(f.index).fillna('unknown')
f['cell_followup']=screen.cell_line_for_followup
f['cell_lines_checked']=act.groupby('locus_id').cell_line.agg(join)
f['cell_evidence_detail']=screen.condition3_reason.where(screen.condition3!='未检查')
w=openpyxl.load_workbook(hek,read_only=True,data_only=True)
hef=pd.DataFrame(list(w['全部位点'].values)[1:]).set_index(0)
assert len(hef)==7586 and set(hef.index)==set(f.index)
f['HEK293T_prior_screen']=hef[4]
f['existing_experiment_feasibility']='unknown'
f['historical_candidate_status']='none'; f.loc[T,'historical_candidate_status']='Selected_experimental_locus'; f.loc[H,'historical_candidate_status']='Historical_candidate'
f['evidence_missing_reason']=['|'.join(s for s,no in [('outside_BLAST',pd.isna(z.BLAST_family)),('GTF_unknown',z.genomic_context=='unknown'),(z.locus_status,z.locus_status!='ranked'),('no_testable_kidney_adaptive',pd.isna(z.adjusted_association_rank)),('no_primary_GAM',not z.n_eligible_organs),('organ_tau_lt3',z.n_eligible_organs<3),('no_tissue_BAM',z.expression_origin_status=='unknown'),('cell_unchecked',z.cell_line_evidence=='unknown'),('KO_feasibility_not_uniformly_tested',True)] if no) for z in f.itertuples()]
f['origin_key']='01|02|03|04|V10|A|cells / audit/field_sources.tsv'
f.index.name='erv_id'
# stable tie handling by original ID, within the same structural comparator order as 02
f=f.sort_index()
groups={'cross':f.nsmallest(4,'cross_organ_rank').index.tolist(),'kidney':f.nsmallest(4,'adjusted_association_rank').index.tolist(),'network':f.nsmallest(3,'network_rank').index.tolist(),'structure':struct[(struct.same_minus_5prime_boundary=='pass')&(struct.locus_id!=T)].sort_values(['selection_order','nonoverlap_best_pair_rank','locus_id']).locus_id.tolist()[:3],'dynamics':f[f.significant_dynamic_organ_count.gt(0)].sort_values(['significant_dynamic_organ_count','stable_organ_count','median_significant_amp_pct','erv_id'],ascending=[False,False,False,True]).head(3).index.tolist()}
main=[T,H]
for name,ls in groups.items(): main.extend([x for x in ls if x not in main][:2])
union=list(dict.fromkeys([T,H]+sum(groups.values(),[])))
f['Objective_top_candidate']=f.index.isin(sum([ls for n,ls in groups.items() if n!='structure'],[]))
f['Structural_comparator']=f.index.isin(groups['structure'])
f['Historical_candidate']=f.index==H;f['Selected_experimental_locus']=f.index==T
f['reason']=['|'.join([name+'#'+str(ls.index(l)+1) for name,ls in groups.items() if l in ls]+([f.loc[l,'historical_candidate_status']] if l in (T,H) else [])) or np.nan for l in f.index]
f['in_main']=f.index.isin(main)
f['position']=['chr'+str(z.chr)+':'+str(z.start)+'-'+str(z.end) for z in f.itertuples()]
save(f.reset_index(),'all_human_erv_master_table.tsv');save(f.loc[union].reset_index(),'candidate_union.tsv')
cols='position BLAST_family reason Objective_top_candidate Structural_comparator Historical_candidate Selected_experimental_locus paired_LTR_status genomic_context CDS_overlap_status LTR_UTR_overlap_bp LTR_UTR_overlap_fraction utr3_host_symbols best_cross_organ_gene n_same_direction_significant_organs n_evaluable_organs median_partial_rho nonoverlapping_associated_gene_count nonoverlap_best_gene adjusted_gene adjusted_gene_id adjustment_model adjusted_nonoverlapping_rho adjusted_nonoverlapping_FDR M2_fdr degree weighted_degree normalized_degree nonoverlapping_degree n_eligible_organs significant_dynamic_organ_count stable_organ_count organ_tau expression_origin_status cell_line_evidence existing_experiment_feasibility'.split()
axes=['cross_organ','adjusted_association','network','structural','development']
for ax in axes:cols.extend([ax+'_'+j for j in ['rank','end','N','pct','pct_low']])
save(f.loc[main,cols].reset_index(),'final_candidate_comparison.tsv')
save(pd.DataFrame([(k,i+1,x,x in main) for k,L in groups.items() for i,x in enumerate(L)],columns=['axis','slot','erv_id','in_main']),'audit/selection.tsv')
save(co[co.locus_id.isin(union)],'source_data/candidate_cis_by_organ.tsv.gz')
save(ae[ae.locus_id.isin(union)],'source_data/candidate_adjusted_by_organ.tsv.gz')
save(nw[nw.locus_id.isin(union)],'source_data/candidate_all_networks.tsv.gz')
save(ed[ed.locus_id.isin(union)],'source_data/candidate_edges.tsv.gz')
save(origin[origin.locus_id.isin(union)],'source_data/candidate_origin.tsv')
save(act[act.locus_id.isin(union)],'source_data/candidate_cell_evidence.tsv')
save(struct[struct.same_minus_5prime_boundary=='pass'],'source_data/strict_comparators.tsv')
for file in ['chr20_three_variable_associations.tsv','audit/chr20_sensitivity.tsv','audit/chr20_ranks.tsv']:
 save(read(p3/file),'source_data/'+Path(file).name)
print(summary.to_string());print(f.loc[main,['reason','adjusted_gene','degree','development_rank']].to_string(),flush=True)
print(f.loc[T,[i for i in f if i.endswith(('_rank','_pct','_N','_end'))]].to_string())
