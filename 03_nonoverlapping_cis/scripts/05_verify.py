from common import *
from scipy.stats import rankdata
from PIL import Image
from pathlib import Path
import subprocess,sys,hashlib,json,platform
subprocess.run(['Rscript','scripts/05_check_ppcor.R'],cwd=OUT,check=True)
p=read(OUT/'nonoverlapping_cis_pairs.tsv');h=read(OUT/'overlapping_host_gene_map.tsv')
d=read(OUT/'all_adjusted_nonoverlapping_pairs.tsv',usecols=['cohort','organ','locus_id','gene_id','M1_p','M1_fdr','M1_matched_fdr','M2_rho','M2_p','M2_fdr','adaptive_p','adaptive_fdr','M2_status','change'])
r=read(OUT/'audit/chr20_ranks.tsv');l=read(OUT/'audit/locus_inventory.tsv')
c=read(OUT/'audit/chr20_sensitivity.tsv');ss=read(OUT/'audit/shared_host_sensitivity.tsv.gz',usecols=['organ','model','cohort','locus_id','gene_id','p','fdr','status'])
tri=read(OUT/'chr20_three_variable_associations.tsv')
assert len(tri)==2*7*7 and len(c)==2*7*3
assert all(d.groupby(['cohort','organ']).size()==len(p)) and not d.duplicated(['cohort','organ','locus_id','gene_id']).any()
assert all(ss.groupby(['organ','model','cohort']).size()==(p.host_class=='exonic_or_UTR').sum())
def check_bh(a,pcol,qcol):
    keep=a[pcol].notna()
    assert np.array_equal(keep,a[qcol].notna()),(pcol,qcol)
    v=a.loc[keep].sort_values(pcol);raw=v[pcol].to_numpy()*len(v)/np.arange(1,len(v)+1)
    adj=np.minimum(1,np.minimum.accumulate(raw[::-1])[::-1])
    assert np.allclose(adj,v[qcol],atol=1e-10,rtol=1e-9)
for (_,org),a in d.groupby(['cohort','organ']):
    for mod in ['M1','M2','adaptive']:check_bh(a,mod+'_p',mod+'_fdr')
    m=a[a.M2_rho.notna()];check_bh(m,'M1_p','M1_matched_fdr')
    assert np.array_equal(a.M2_status=='ok',a.M2_rho.notna())
for _,a in ss.groupby(['cohort','organ','model']):check_bh(a,'p','fdr')
assert h[(h.locus_id==T)&h.shared_source].host_gene_id.tolist()==[H]
assert (p.overlap_bp==0).all() and (p.gene_distance<=100000).all()
assert p[(p.locus_id==T)&(p.gene_id==G)].strict_structure.item()=='pass'
legacy=read(OLD/'TBC1D20_CSNK2A1_host_control.tsv')
for a in legacy.itertuples():
    x=tri[(tri.organ==a.organ)&(tri.cohort=='all_libraries')&(tri.model=='M2')&(tri.relation=='ERV–TBC1D20')].rho.item()
    assert abs(x-a.ERV_target_age_host_partial_rho)<1e-9
for a in r[r.comparison=='shared'].itertuples():
    v=d[(d.cohort==a.cohort)&(d.organ==a.organ)&d.M2_rho.notna()]
    assert a.N==len(v) and a.rank==1+(v.M2_rho.abs().round(12)>round(abs(a.rho),12)).sum()
for pth in (OUT/'figures').glob('*.png'):
    im=Image.open(pth).convert('L');assert im.size[0]>1200 and im.getextrema()[0]<100
    assert pth.with_suffix('.pdf').read_bytes()[:4]==b'%PDF'
assert len(list((OUT/'figures').glob('*.png')))==7
assert set(read(OUT/'expression_origin_evidence.tsv').locus_id)==set(l.locus_id)
sources=[ROOT/'归档/data/03_metadata/meta_with_stage_groups_v2.csv',GTF,P1/'all_pair_organ_statistics.tsv',P1/'audit/locus_coordinates.tsv',P1/'audit/gtf_pair_intervals.tsv',P2/'human_erv_genomic_context.tsv',P2/'audit/candidate_membership.tsv.gz',P2/'audit/terminal_utr_hosts.tsv',OLD/'mapped_expression_cache.rds',OLD/'sample_metadata_and_independence.tsv',OLD/'TBC1D20_CSNK2A1_host_control.tsv',ROOT/'归档/data/02_processed/gene_TPM/human_gene_TPM.csv',ROOT/'归档/data/02_processed/转录本_gene/human_mart_export.csv',AUD/'actual_libraries_supplement_metadata_local.tsv',AUD/'human_ena_library_map.tsv',COV,ROOT/'归档/docs/code/13_cis_partial_correlation.R']
sources+=list((ROOT/'2026.11.18').glob('*/read_audit/sample_read_support.tsv'))
def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as fp:
        for z in iter(lambda:fp.read(2**20),b''):h.update(z)
    return h.hexdigest()
save(pd.DataFrame([dict(path=str(f.relative_to(ROOT)),bytes=f.stat().st_size,sha256=sha(f)) for f in sources]),'audit/input_manifest.tsv')
env={'python':sys.version,'R':subprocess.check_output(['Rscript','-e','cat(R.version.string,as.character(packageVersion("ppcor")))']).decode(),'platform':platform.platform()}
for mod in ['scipy','numpy','pandas','patsy','matplotlib','statsmodels']:
    env[mod]=__import__(mod).__version__
pp=read(OUT/'audit/direct_ppcor_check.tsv')
summary={'organ_cohort_models_checked':14,'non_overlapping_pairs':len(p),'organ_pair_cohort_records':len(d),'loci_with_origin_status':read(OUT/'expression_origin_evidence.tsv').locus_id.nunique(),'loci_with_organ_regional_BAM':read(OUT/'expression_origin_evidence.tsv').query("evidence_type=='regional_BAM'").locus_id.nunique(),'checked_ppcor_pairs':len(pp),'ppcor_max_rho_difference':pp.max_rho_error.max(),'ppcor_max_P_difference':pp.max_P_error.max(),'sensitivities_checked':42,'figures':7,'environment':env}
(OUT/'audit/verification.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
print(summary)

