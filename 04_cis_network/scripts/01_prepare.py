from common import *
import hashlib,sys
from scipy.stats import false_discovery_control
files={}
def take(f,role,cols=None,sep='\t'):
    t=read(f,cols,sep)
    with open(f,'rb') as h:
        a=hashlib.sha256()
        for chunk in iter(lambda:h.read(1024*1024),b''):a.update(chunk)
    files[str(f.relative_to(ROOT))]=(role,len(t),f.stat().st_size,a.hexdigest())
    return t
def bh_check(t,p,q,mask=None):
    valid=t[p].notna()
    if mask is not None:valid &=mask
    assert valid.equals(t[q].notna()),(p,q,valid.sum(),t[q].notna().sum())
    b=false_discovery_control(t.loc[valid,p].to_numpy())
    error=np.max(np.abs(b-t.loc[valid,q].to_numpy()))
    assert error<1e-8,(p,q,error)
    return error
def same(a,b):
    assert np.allclose(a,b,rtol=1e-9,atol=1e-10,equal_nan=True)
loci=take(P1/'audit/locus_coordinates.tsv','01 locus universe').set_index(L)
inv=take(P3/'audit/locus_inventory.tsv','03 shared hosts').set_index(L).loc[loci.index]
ctx=take(P2/'human_erv_genomic_context.tsv','02 genomic contexts').query("view=='all'").set_index(L).loc[loci.index]
pairs=take(P1/'audit/gtf_pair_intervals.tsv','01 complete window and Ensembl 112 coordinates')
host=take(P3/'overlapping_host_gene_map.tsv','03 full gene overlap').rename(columns={'host_gene_id':G})
non=take(P3/'nonoverlapping_cis_pairs.tsv','03 non-overlapping catalog')
assert len(ctx)==len(inv)==len(loci)==7586 and loci.index.is_unique
for i,j in [('start','erv_start'),('end','erv_end')]:same(ctx[i],loci[j])
assert (ctx.chrom==loci.chrom).all()
assert not pairs.duplicated(K).any() and len(pairs)==30960
assert pairs.set_index(K).query('overlap_bp==0').index.sort_values().equals(non.set_index(K).index.sort_values())
same(np.maximum(0,np.minimum(pairs.erv_end,pairs.gene_end)-np.maximum(pairs.erv_start,pairs.gene_start)+1),pairs.overlap_bp)
same(np.maximum(0,np.maximum(pairs.erv_start-pairs.gene_tss,pairs.gene_tss-pairs.erv_end)),pairs.gene_distance)
assert pairs.gene_distance.max()<=100000
h=pairs.merge(host,on=K,how='left',validate='1:1')
same(h.span_bp.fillna(0),h.overlap_bp)
for c in ['exon_bp','UTR3_bp','UTR5_bp']:pairs['pair_'+c]=h[c].fillna(0).astype(int)
loci=loci.join(ctx[['length_bp','strand','exclusive_class','multilabel','gene_bp','exon_bp','UTR3_bp','UTR5_bp']]).join(inv[['host_class','shared_host_ids','shared_host_symbols','terminal_UTR','strict_structure']])
loci['position']='chr'+loci.chrom+':'+loci.erv_start.astype(str)+'-'+loci.erv_end.astype(str)
loci['any_overlap']=loci.n_any_overlapping_genes.clip(upper=1)
same(loci.length_bp,loci.erv_end-loci.erv_start+1)
obs=loci.any_overlap.notna()
same(loci.loc[obs,'any_overlap'],(loci.loc[obs,'gene_bp']>0).astype(int))
same(loci.loc[obs,'n_window_genes'],pairs.groupby(L).size().reindex(loci.index[obs],fill_value=0))
assert (loci.host_class.eq('exonic_or_UTR')==loci.index.isin(host[host.shared_source][L])).all()
# Read the existing mixed TPM file once. Only a binary detection vector per locus is used.
meta=take(P3/'audit/sample_map.tsv','03 sample identity / organ',[O,'sample_id','individual_known','donor_id'])
assert not meta.sample_id.duplicated().any() and len(meta)==297
assert not meta[meta.individual_known].duplicated([O,'donor_id']).any()
f=DATA/'gene_TPM/human_gene_TPM.csv'
from csv import reader
with f.open() as stream:
    rows=reader(stream); samples=next(rows)[1:]; found={}
    for row in rows:
        if row[0] in loci.index:
            assert row[0] not in found
            vals=np.asarray(row[1:],dtype=float); assert np.isfinite(vals).all() and min(vals)>=0
            found[row[0]]=vals>0
assert set(samples)==set(meta.sample_id) and set(found)==set(loci.index)
with f.open('rb') as stream:
    a=hashlib.sha256()
    for chunk in iter(lambda:stream.read(1024*1024),b''):a.update(chunk)
files[str(f.relative_to(ROOT))]=('original TPM / ERV rows used',len(found),f.stat().st_size,a.hexdigest())
det=pd.DataFrame.from_dict(found,orient='index',columns=samples)
for k,m in [('pooled',meta),('known',meta[meta.individual_known])]+list(meta.groupby(O)):
    loci['detected_'+k]=det[m.sample_id].sum(axis=1)
    loci['rate_'+k]=loci['detected_'+k]/len(m)
save(loci.reset_index(),'audit/locus_attributes.tsv')
save(pairs,'audit/spatial_pairs.tsv')
d=take(P1/'all_pair_organ_statistics.tsv','01 complete original tests',J+['partial_rho','p_partial','partial_fdr','test_evaluable','partial_significant','test_status','sparse_warning','erv_n_gt0','gene_n_gt0','n_organ_samples','nov19_partial_fdr','overlap_bp'])
assert not d.duplicated(J).any() and len(d)==len(pairs)*7
assert d.test_evaluable.equals(d.partial_fdr.notna())
assert (passing(d.partial_rho,d.partial_fdr)==d.partial_significant.eq(True)).all()
assert d.merge(pairs[K+['overlap_bp']],on=K+['overlap_bp']).shape[0]==len(d)
assert set(d[O])==set(ORG)
checks=[]
for o,g in d.groupby(O):
    same(loci.loc[g[L],'detected_'+o],g.erv_n_gt0)
    checks.append([o,'01','M1',len(g),g.test_evaluable.sum(),g.partial_significant.eq(True).sum(),bh_check(g,'p_partial','partial_fdr')])
cross=take(P1/'all_pair_cross_organ_ranking.tsv','01 cross-organ replication').set_index(K)
assert len(cross)==len(pairs)
same(d.groupby(K).test_evaluable.sum(),cross.sort_index().n_evaluable_organs)
same(d.partial_significant.eq(True).groupby([d[L],d[G]]).sum(),cross.sort_index().n_significant_organs)
window=take(OLD/'complete_human_cis_window.tsv','November original cis catalog',K+['tss_distance_bp','gene_body_overlap_bp','gene_tss_1based'])
w=window.merge(pairs,on=K,validate='1:1')
assert len(w)==len(window)
for i,j in [('gene_tss_1based','gene_tss'),('tss_distance_bp','gene_distance'),('gene_body_overlap_bp','overlap_bp')]:same(w[i],w[j])
old=take(OLD/'cis_target_evidence.tsv','November original partial Spearman',J+['rho_pc_corrected','p_pc_corrected','p_adj_pc_corrected'])
v=d.merge(old,on=J,validate='1:1')
assert len(v)==len(old)==len(window)*7
for i,j in [('partial_rho','rho_pc_corrected'),('p_partial','p_pc_corrected'),('nov19_partial_fdr','p_adj_pc_corrected')]:same(v[i],v[j])
legacy=take(DATA/'cis_cov/human_layered_cis_cov_100kb_pcorr.csv','S7 raw tests',sep=',').rename(columns={'tissue':O,'erv_id':L})
legacy_a=take(P1/'audit/legacy_S7_organ_statistics.tsv','S7 crosswalk',J+['partial_rho','partial_fdr'])
va=legacy.merge(legacy_a,on=J,validate='1:1')
assert len(va)==len(legacy)==len(legacy_a)
same(va.rho_pc,va.partial_rho); same(va.p_adj_pc,va.partial_fdr)
legacy_n=take(P1/'audit/legacy_S7_counts.tsv','S7 historical raw denominator').coordinate_unique_pairs.iloc[0]
def summary(t,r,q,label,n):
    sig=passing(t[r],t[q]); return [label,n,len(t[K].drop_duplicates()),len(t),t[q].notna().sum(),sig.sum(),len(t.loc[sig,K].drop_duplicates())]
save(pd.DataFrame([summary(legacy,'rho_pc','p_adj_pc','S7',legacy_n),summary(old,'rho_pc_corrected','p_adj_pc_corrected','Nov19',len(window)),summary(d,'partial_rho','partial_fdr','01',len(pairs))],columns=['version','spatial_pairs','represented_pairs','records','evaluable','passed','edges']),'audit/version_check.tsv')
save(d[d[L].isin(TARGET)].merge(pairs,on=K+['overlap_bp']),'audit/targets_all_organ_tests.tsv')
print('M1, coordinates, detection and previous versions reconciled',flush=True)
a=take(P3/'all_adjusted_nonoverlapping_pairs.tsv','03 conditional tests',J+['cohort','host_class','shared_host_ids','M1_rho','M1_p','M1_matched_fdr','M1_window_fdr','M1_matched_pass','M2_rho','M2_p','M2_fdr','M2_status','M2_pass','change','adaptive_fdr','n_cohort'])
assert not a.duplicated(J+['cohort']).any() and len(a)==14*len(non)
assert len(a.merge(non[K+['host_class','shared_host_ids']],on=K+['host_class','shared_host_ids']))==len(a)
bc=a[a.cohort=='all_libraries'].merge(d,on=J,validate='1:1')
assert len(bc)==len(non)*7
same(bc.M1_rho,bc.partial_rho);same(bc.M1_window_fdr,bc.partial_fdr)
for (co,o),t in a.groupby(['cohort',O]):
    ok=t.M2_fdr.notna()
    assert (t.M2_status.eq('ok')==ok).all()
    assert (t.M2_pass.eq(True)==passing(t.M2_rho,t.M2_fdr)).all()
    assert (t.M1_matched_pass.eq(True)==passing(t.M1_rho,t.M1_matched_fdr)).all()
    for m,q in [('M1','M1_matched_fdr'),('M2','M2_fdr')]:
        checks.append([o,co,m,len(t),ok.sum(),passing(t[m+'_rho'],t[q]).sum(),bh_check(t,m+'_p',q,ok)])
save(pd.DataFrame(checks,columns=[O,'source','model','records','evaluable','passed','max_BH_error']),'audit/bh_check.tsv')
save(a.groupby(['cohort',O,'host_class','M2_status']).size().reset_index(name='records'),'audit/E_status.tsv')
save(a[a[L].isin(TARGET)].merge(non[K+['gene_symbol']]),'audit/targets_adjustment.tsv')
for filename in ['expression_origin_evidence','audit/chr20_sensitivity']:
    t=take(P3/(filename+'.tsv'),'03 source and model sensitivity')
    save(t[t[L]==TARGET[0]],'audit/target_'+Path(filename).name+'.tsv')
save(pd.DataFrame([(f,*r) for f,r in files.items()],columns=['relative_to_project','role','rows_used_or_read','bytes','sha256']),'input_manifest.tsv')
save(d[J+['partial_rho','partial_fdr','p_partial','overlap_bp','sparse_warning','erv_n_gt0','gene_n_gt0','test_status']],'audit/M1_tests.tsv.gz')
save(a[a.M2_status=='ok'][J+['cohort','M1_rho','M1_p','M1_window_fdr','M1_matched_fdr','M2_rho','M2_p','M2_fdr','adaptive_fdr','M2_status','n_cohort','shared_host_ids']],'audit/M2_tests.tsv.gz')
save(a.query("cohort=='known_donors'").groupby('host_class').agg(n_loci=(L,'nunique'),records=(G,'size')).reset_index(),'audit/E_possible.tsv')
print('M2 cross-check finished',flush=True)
