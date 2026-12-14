from common import *
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from math import exp
def read(path):
    return pd.read_csv(path,sep='\t',low_memory=False)
def save(d,name):
    d.to_csv(OUT/name,index=False,sep='\t',na_rep='NA')
struct=read(OUT/'erv_structure_evidence.tsv').set_index('locus_id')
whole=read(OUT/'human_erv_genomic_context.tsv')
terms=read(OUT/'human_ltr_genomic_context.tsv')
h=read(OUT/'audit/terminal_utr_hosts.tsv')
partners=read(SRC['pairs']); base=read(SRC['coords']).set_index('locus_id')
win=read(SRC['window'])
assert len(win)==len(partners) and set(zip(win.locus_id,win.gene_id))==set(zip(partners.locus_id,partners.gene_id))
ids=struct.index
def yes(test): return 'pass' if test else 'fail'
def both(*flags):return 'fail' if 'fail' in flags else 'unknown' if 'unknown' in flags else 'pass'
def either(flags):return 'pass' if 'pass' in flags else 'unknown' if 'unknown' in flags else 'fail'
# All eligible pairs and all available significant genes remain in the numerator/denominator audit.
loci=base.copy()
for pref,ds in [('any',partners),('nonoverlap',partners.loc[partners.overlap_bp==0])]:
    sig=ds[ds.n_significant_organs>0];ev=ds[ds.n_evaluable_organs>0].copy()
    for name,x in [('window',ds),('evaluated',ev),('significant',sig)]:
        loci[pref+'_'+name+'_genes']=x.groupby('locus_id').size().reindex(ids,fill_value=0)
    loci[pref+'_testable_organs_sum']=ds.groupby('locus_id').n_evaluable_organs.sum().reindex(ids,fill_value=0)
    loci[pref+'_nearest_significant_tss_bp']=sig.groupby('locus_id').median_gene_distance.min()
    loci[pref+'_significant_symbols']=sig.groupby('locus_id').gene_symbol.agg(lambda x:joined(x.dropna()))
    best=ev.sort_values(['global_rank','gene_id']).drop_duplicates('locus_id').set_index('locus_id')
    for old,new in [('global_rank','best_pair_rank'),('gene_symbol','best_gene'),('n_evaluable_organs','best_evaluable_organs'),
                    ('n_same_direction_significant_organs','best_support'),('median_abs_partial_rho','best_median_abs_rho'),
                    ('significance_support_rate','best_support_rate'),('median_partial_rho','best_median_rho'),('median_concordant_strength','best_concordant_strength')]:
        loci[pref+'_'+new]=best[old]
    loci[pref+'_best_tied_gene_ids']=ev.merge(best[['global_rank']],on=['locus_id','global_rank']).groupby('locus_id').gene_id.agg(joined)
    loci[pref+'_locus_rank']=loci[pref+'_best_pair_rank'].rank(method='min')
    cols=[pref+'_'+x for x in ['window_genes','evaluated_genes','significant_genes','testable_organs_sum']]
    loci.loc[loci.n_window_genes.isna(),cols]=np.nan
loci['signal_nonoverlap_status']=[
    'pass' if p>0 else 'unknown' if pd.isna(w) or ev<7*w else 'fail'
    for p,w,ev in zip(loci.nonoverlap_significant_genes,loci.nonoverlap_window_genes,loci.nonoverlap_testable_organs_sum)]
rates={}; ns={}
with SRC['expr'].open() as f:
    rd=csv.reader(f);head=next(rd)
    for x in rd:
        if x[0] in base.index:
            ar=np.array(x[1:],float);ns[x[0]]=sum(np.isfinite(ar));rates[x[0]]=np.sum(ar>0)/ns[x[0]] if ns[x[0]] else np.nan
assert set(rates)==set(ids)
loci['detection_fraction_TPM_gt0']=pd.Series(rates);loci['samples_with_TPM']=pd.Series(ns);loci['length_bp']=struct.length_bp
loci['structure_evidence']=struct.structure_evidence
loci['exclusive_class']=whole[whole.view=='all'].set_index('locus_id').exclusive_class
organ=read(SRC['pair_organs'])[['locus_id','gene_id','organ','overlap_bp','partial_rho','partial_significant','test_evaluable']]
for pref,ds in [('any',organ),('nonoverlap',organ[organ.overlap_bp==0])]:
    ds=ds[ds.test_evaluable==True]
    loci[pref+'_median_abs_rho_all_tests']=ds.partial_rho.abs().groupby(ds.locus_id).median()
    loci[pref+'_organs_with_any_significant_gene']=ds[ds.partial_significant==True].groupby('locus_id').organ.nunique().reindex(ids,fill_value=0).where(loci[pref+'_evaluated_genes']>0)
loci.reset_index(inplace=True)
save(loci,'audit/locus_cis_metrics.tsv')
L=loci.set_index('locus_id')
raw=terms.set_index(['view','locus_id','region'])
W=whole.set_index(['view','locus_id'])
allcds=terms[terms.view=='all'].set_index(['locus_id','region']).CDS_bp.to_dict()
records=[]
for (view,k),endrows in terms.groupby(['view','locus_id'],sort=False):
    w=W.loc[view,k];known=w.exclusive_class!='unknown';zz=struct.loc[k]
    flags=defaultdict(list)
    for r in endrows.itertuples():
        u='unknown' if not known else yes(r.UTR3_bp>0)
        cross='unknown' if not known else yes(pd.notna(r.cross3_genes))
        cds=allcds[k,r.region]
        zero='fail' if cds>0 or r.refseq_CDS_bp>0 else 'unknown' if pd.isna(cds) or pd.isna(r.refseq_CDS_bp) else 'pass'
        ss=('unknown' if not known else yes(pd.notna(r.same_cross3_genes))) if zz.strand in ('+','-') else 'unknown'
        flags['u'].append(u);flags['cross'].append(both(u,cross))
        flags['safe'].append(both(u,cross,zero))
        flags['same'].append(both(u,cross,zero,ss,yes(zz.strand=='-' and r.biological_region=='5prime')))
    for definition,s1 in [('supported_ends',zz.S1),('predicted_ends','pass')]:
        s2=both(s1,either(flags['u']));s3=both(s1,either(flags['cross']));s4=both(s1,either(flags['safe']))
        records.append(dict(view=view,definition=definition,locus_id=k,S1=s1,S2=s2,S3=s3,S4=s4,S5=both(s4,L.at[k,'signal_nonoverlap_status']),
            double_intergenic=both(s1,yes(w.gene_bp==0) if known else 'unknown'),
            double_intronic=both(s1,yes(w.intron_bp==w.length_bp and w.exon_bp==0) if known else 'unknown'),
            any_predicted_end_utr3=either(flags['u']),same_minus_5prime_boundary=both(s1,either(flags['same']))))
mem=pd.DataFrame(records);save(mem,'audit/candidate_membership.tsv.gz')
sets=['S1','S2','S3','S4','S5','double_intergenic','double_intronic','any_predicted_end_utr3','same_minus_5prime_boundary']
cs=[]
for (v,de),d in mem.groupby(['view','definition']):
    for i,col in enumerate(sets):
        prev=(d[sets[i-1]]=='pass') if col in sets[1:5] else pd.Series(True,index=d.index)
        cs.append(dict(view=v,definition=de,level=col,n_total=len(d),**{x:int(d[col].eq(x).sum()) for x in ['pass','fail','unknown']},
                       previous_pass_n=int(prev.sum()),**{'of_previous_'+x:int((prev & d[col].eq(x)).sum()) for x in ['pass','fail','unknown']}))
save(pd.DataFrame(cs),'structural_candidate_counts.tsv')
m=mem[(mem.view=='all')&(mem.definition=='supported_ends')].set_index('locus_id')
for col in sets:L[col]=m[col]
L['utr3_host_symbols']=h[h.view=='all'].groupby('locus_id').symbol.agg(joined)
L['utr3_crossed_host_symbols']=h[(h.view=='all') & h.crosses_this_gene_3prime].groupby('locus_id').symbol.agg(joined)
save(L[L.any_predicted_end_utr3=='pass'].reset_index(),'utr_overlapping_candidates.tsv')
ranks=[]; summaries=[]
groups={'global':pd.Series(True,index=L.index)}
for col in sets:groups[col]=L[col]=='pass'
for x in L.exclusive_class.unique():groups['location_'+x]=L.exclusive_class==x
for x in L.structure_evidence.unique():groups['evidence_'+x]=L.structure_evidence==x
for group,mask in groups.items():
    a=L[mask]
    row=dict(group=group,n_loci=len(a))
    for col in ['any_evaluated_genes','any_significant_genes','nonoverlap_significant_genes','any_best_support','nonoverlap_best_support',
                'any_best_median_abs_rho','nonoverlap_best_median_abs_rho','any_median_abs_rho_all_tests','nonoverlap_median_abs_rho_all_tests',
                'any_nearest_significant_tss_bp','nonoverlap_nearest_significant_tss_bp','detection_fraction_TPM_gt0','length_bp','n_window_genes']:
        ds=a[col].dropna()
        row[col+'_n']=len(ds);row[col+'_median']=ds.median();row[col+'_q25']=ds.quantile(.25);row[col+'_q75']=ds.quantile(.75)
    summaries.append(row)
    for pref in ['any','nonoverlap']:
        ds=a[pref+'_best_pair_rank'].dropna()
        for target in [TARGET,BACKUP]:
            val=ds.get(target,np.nan)
            ranks.append(dict(locus_id=target,group=group,scope=pref,n_group=len(a),n_rankable=len(ds),belongs=(target in a.index),
               rank=1+sum(ds<val) if pd.notna(val) else np.nan,tied=sum(ds==val) if pd.notna(val) else np.nan,
               top_gene=L.at[target,pref+'_best_gene'],support_organs=L.at[target,pref+'_best_support'],median_abs_rho=L.at[target,pref+'_best_median_abs_rho']))
save(pd.DataFrame(ranks),'audit/chr20_chr11_context_ranks.tsv');save(pd.DataFrame(summaries),'structural_cis_comparison.tsv')
comp=L[L.any_predicted_end_utr3=='pass'].copy()
comp['comparison_class']=np.select([comp.same_minus_5prime_boundary=='pass',comp.S4=='pass',comp.S3=='pass',comp.S2=='pass'],['same_strand_S4','other_S4','other_S3','other_S2'],default='predicted_UTR_only')
comp['selection_order']=comp.comparison_class.map({'same_strand_S4':0,'other_S4':1,'other_S3':2,'other_S2':3,'predicted_UTR_only':4})
for pref in ['any','nonoverlap']:
    comp[pref+'_above_chr20']=np.where(comp[pref+'_best_pair_rank'].isna(),'unknown',np.where(comp[pref+'_best_pair_rank']<L.at[TARGET,pref+'_best_pair_rank'],'yes','no'))
comp=comp.reset_index().sort_values(['selection_order','nonoverlap_best_pair_rank','locus_id'])
eligible=comp[(comp.locus_id!=TARGET) & (comp.S2=='pass')]
exact=eligible[eligible.comparison_class=='same_strand_S4']
chosen=(exact if len(exact)>=3 else eligible).head(5).locus_id
comp['shown_F']=comp.locus_id.isin([TARGET,*chosen])
save(comp,'chr20_structural_comparators.tsv')
# Evaluate observed non-overlapping signals among loci with measured opportunities.
tests=[]
for name,mask in groups.items():
    if name not in ('S1','S2','S3','S4','same_minus_5prime_boundary','double_intergenic','double_intronic','any_predicted_end_utr3') and not name.startswith('location_'):continue
    if name in ('location_unknown',):continue
    known=(L[name]!='unknown') if name in sets else (L.exclusive_class!='unknown')
    subset=known&(L.nonoverlap_evaluated_genes>0)
    d=L[subset];x=mask[subset].astype(int);y=d.nonoverlap_significant_genes.gt(0).astype(int)
    tab=pd.crosstab(x,y).reindex(index=[1,0],columns=[1,0],fill_value=0)
    a,b,c,e=tab.to_numpy().ravel()
    feasible=min(a+b,c+e)>0
    or_,p=fisher_exact(tab) if feasible else (np.nan,np.nan)
    res=dict(group=name,n=len(d),in_yes=a,in_no=b,out_yes=c,out_no=e,fisher_OR=or_,p=p,adjusted_OR=np.nan,ci_low=np.nan,ci_high=np.nan,adjusted_p=np.nan,
             adjusted_status='insufficient_cells')
    if min(a,b,c,e)>=5:
        predictors=pd.DataFrame(dict(group=x,log_length=np.log(d.length_bp),detect=d.detection_fraction_TPM_gt0,
             log_nearby=np.log1p(d.n_window_genes),log_evaluable_nonoverlap=np.log1p(d.nonoverlap_evaluated_genes)))
        fit=sm.GLM(y,sm.add_constant(predictors),family=sm.families.Binomial()).fit(cov_type='HC1')
        ci=fit.conf_int().loc['group'];res.update(adjusted_OR=exp(fit.params['group']),ci_low=exp(ci.iloc[0]),ci_high=exp(ci.iloc[1]),
                               adjusted_p=fit.pvalues['group'],adjusted_status='estimated')
    tests.append(res)
tests=pd.DataFrame(tests)
for c in ('p','adjusted_p'):
    ix=tests[c].notna();tests.loc[ix,c+'_BH']=multipletests(tests.loc[ix,c],method='fdr_bh')[1]
save(tests,'audit/structure_enrichment.tsv')
stats=L.reset_index();save(stats,'audit/locus_cis_metrics.tsv')
print(pd.DataFrame(cs).query("view=='all' and definition=='supported_ends'")[['level','pass','unknown']].to_string(index=False))
print(comp[comp.shown_F][['locus_id','comparison_class','nonoverlap_best_gene','nonoverlap_best_support']].to_string(index=False))
