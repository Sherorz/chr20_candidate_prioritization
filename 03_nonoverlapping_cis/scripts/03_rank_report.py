from common import *
d=read(OUT/'all_adjusted_nonoverlapping_pairs.tsv')
t=read(OUT/'chr20_three_variable_associations.tsv')
s=read(OUT/'audit/shared_host_sensitivity.tsv.gz')
pair=read(OUT/'nonoverlapping_cis_pairs.tsv')
mem=read(P2/'audit/candidate_membership.tsv.gz').query("view=='all' and definition=='supported_ends'").set_index('locus_id')
ranks=[]; counts=[]
for (cohort,org),a in d.groupby(['cohort','organ'],sort=False):
    groups=[('all_M1',a,'M1'),('all_adaptive',a,'adaptive'),('shared',a[a.host_class=='exonic_or_UTR'],'M2'),
            ('terminal_UTR',a[a.terminal_UTR=='pass'],'M2'),('strict',a[a.strict_structure=='pass'],'M2'),
            ('host_free',a[a.host_class=='no_host'],'M1'),('span_only',a[a.host_class=='span_only'],'M1')]
    for name,sub,m in groups:
        cols=['cohort','organ','locus_id','gene_id','gene_symbol',m+'_rho',m+'_fdr']
        v=sub.loc[sub[m+'_rho'].notna(),cols].rename(columns={m+'_rho':'rho',m+'_fdr':'fdr'}).copy()
        v['model']=sub.loc[v.index,'adaptive_model'] if m=='adaptive' else m
        v['comparison']=name;v['rank']=v.rho.abs().round(12).rank(method='min',ascending=False).astype(int)
        v['N']=len(v);v['percentile']=100*(len(v)-v['rank'])/(len(v)-1) if len(v)>1 else np.nan
        ranks.append(v);counts.append((cohort,org,name,len(sub),len(v),((v.rho.abs()>.3)&(v.fdr<.05)).sum()))
rk=pd.concat(ranks)
save(rk,'adjusted_pair_ranking.tsv')
save(pd.DataFrame(counts,columns=['cohort','organ','comparison','spatial_pairs','evaluable','pass_criterion']),'audit/denominators.tsv')
tar=rk[(rk.locus_id==T)&(rk.gene_id==G)];save(tar,'audit/chr20_ranks.tsv')
# Aggregate only distinct organs for exactly the same ERV and same target.
shared=d[d.host_class=='exonic_or_UTR'].copy()
shared['positive']=((shared.M2_fdr<.05)&(shared.M2_rho>.3)).astype(int)
shared['negative']=((shared.M2_fdr<.05)&(shared.M2_rho<-.3)).astype(int)
shared['strength']=abs(shared.M2_rho)
ag=shared.groupby(['cohort','locus_id','gene_id']).agg(positive=('positive','sum'),negative=('negative','sum'),evaluable=('strength','count'),
        median_abs_M2=('strength','median'),strict_structure=('strict_structure','first'),terminal_UTR=('terminal_UTR','first')).reset_index()
ag['same_direction']=ag[['positive','negative']].max(axis=1)
cross=[]
for coh,a in ag.groupby('cohort'):
    for name,aa in [('shared',a),('terminal_UTR',a[a.terminal_UTR=='pass']),('strict',a[a.strict_structure=='pass'])]:
        v=aa[aa.evaluable>=4].copy()
        v['rank']=pd.Series(list(zip(v.same_direction,v.median_abs_M2.round(12))),index=v.index).rank(method='min',ascending=False).astype(int)
        v['N']=len(v);v['percentile']=100*(len(v)-v['rank'])/(len(v)-1) if len(v)>1 else np.nan;v['comparison']=name;cross.append(v)
save(pd.concat(cross),'audit/cross_organ_pair_ranks.tsv')
tars=s[(s.locus_id==T)&(s.gene_id==G)];save(tars,'audit/chr20_sensitivity.tsv')
# Keep the precise classifications at pair level plus denominators for each ERV.
grp=d.groupby(['cohort','organ','locus_id'],sort=False)
sm=grp.agg(n_spatial=('gene_id','size'),n_M1=('M1_rho','count'),n_M2=('M2_rho','count'),
           n_M2_pass=('M2_pass','sum'),median_abs_change=('delta_abs_rho','median')).reset_index()
cc=d.groupby(['cohort','organ','locus_id','change']).size().unstack(fill_value=0).reset_index()
save(sm.merge(cc,on=['cohort','organ','locus_id']),'erv_residual_association_summary.tsv')
save(d.groupby(['cohort','organ','change']).size().rename('pairs').reset_index(),'audit/change_counts.tsv')
# List every candidate that meets the prespecified robustness filters.
kid=shared.query("organ=='kidney' and cohort=='known_donors'").set_index(['locus_id','gene_id']).copy()
full=shared.query("organ=='kidney' and cohort=='all_libraries'").set_index(['locus_id','gene_id'])
kid['full_rho']=full.M2_rho;kid['full_fdr']=full.M2_fdr
for model in ('spline','sex','batch'):
    a=s[(s.organ=='kidney')&(s.cohort=='known_donors')&(s.model==model)].set_index(['locus_id','gene_id'])
    for k in ['rho','fdr','n','status']:kid[model+'_'+k]=a[k]
ref=kid.loc[(T,G),'M2_rho']
kid['above_target']=kid.M2_rho.abs()>abs(ref)
kid['meets_filter']=kid.above_target&(kid.M2_fdr<.05)&(np.sign(kid.M2_rho)*kid.full_rho>.3)&(np.sign(kid.M2_rho)*kid.spline_rho>.3)
for model in ['sex','batch']:
    v=kid[model+'_rho'];kid['meets_filter'] &= v.isna()|(np.sign(kid.M2_rho)*v>.3)
kid=kid.reset_index()
kid['double_LTR']=kid.locus_id.map(mem.S1)
kid=kid.merge(pair[['locus_id','gene_id','shared_host_symbols','chrom','erv_start','erv_end']],validate='one_to_one')
kid['abs_M2']=kid.M2_rho.abs()
kid=kid.sort_values(['abs_M2','locus_id','gene_id'],ascending=[False,True,True])
kid['confirmed_ends']=kid.double_LTR.eq('pass')
kid['gene_label']=kid.gene_symbol.fillna(kid.gene_id)
choice=kid[kid.meets_filter].sort_values(['confirmed_ends','abs_M2'],ascending=False).drop_duplicates('locus_id').head(3)
kid['shown_G']=kid.index.isin(choice.index) | ((kid.locus_id==T)&(kid.gene_id==G))
save(kid[kid.above_target|kid.shown_G],'audit/kidney_stronger_comparators.tsv')
# Include existing non-positional Salmon read audits, preserving unknown positional origin.
ev=read(OUT/'expression_origin_evidence.tsv')
for folder in ['chr10_23152268_locus_profile','chr12_101148970_locus_followup']:
    f=ROOT/'2026.11.18'/folder/'read_audit/sample_read_support.tsv'
    ra=read(f);loc=ra.locus_id.unique().item()
    ev=ev[ev.locus_id!=loc]
    other=ra.groupby('organ').agg(index_unique_fragments=('index_unique_compatible_fragments','sum'),index_ambiguous_fragments=('index_ambiguous_compatible_fragments','sum')).reset_index()
    other['locus_id']=loc;other['origin_status']='unknown';other['source']=str(f.relative_to(ROOT));other['evidence_type']='Salmon_index_compatibility_only'
    ev=pd.concat([ev,other],ignore_index=True)
ev['evidence_type']=ev.evidence_type.where(ev.evidence_type.notna(),np.where(ev.locus_id.eq(T),'regional_BAM','no_regional_data'))
save(ev,'expression_origin_evidence.tsv')
print(tar.query("organ=='kidney'")[['cohort','comparison','rank','N','percentile']].to_string(index=False))
print(kid[kid.shown_G][['locus_id','gene_label','shared_host_symbols','double_LTR','strict_structure','M2_rho','M2_fdr','spline_rho','sex_rho','batch_rho','batch_fdr']].to_string(index=False))

