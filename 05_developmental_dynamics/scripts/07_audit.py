from common import *
import hashlib,gzip,platform,matplotlib,openpyxl
import csv
paths={}
def add(src,tag):
 src=src.resolve()
 assert src.is_file(),src
 paths[src]=tag
for k,p in enumerate([p1,p2,p3,p4],1):
 for file in p.rglob('*'):
  if file.is_file() and (file.name.endswith(('.tsv','.tsv.gz','.R','.py','.md','.json','.sh'))):
   add(file,'0'+str(k))
for x in [v/'code',v/'reports',a/'scripts',b/'scripts',b/'config']:
 for file in x.rglob('*'):
  if file.name.endswith(('.R','.py','.json','.md','.tsv','.sh')):add(file,'methods')
for q in [*v.glob('checkpoints/*/human__*.tsv.gz'),v/'data/locus_timing_tau_cis.tsv.gz',v/'data/locus_gam_master.tsv.gz',v.parent/'fig2e_organ_family_supplements_v10_20260812/data/corrected_family_expression_native_age_long.tsv.gz',*[v.parent/'final_figures_v9_20260722/data/frozen_inputs/V3/qc'/x for x in ['published_stage_correspondence_collapsed.tsv','birth_coordinate_mapping.tsv']]]:add(q,'V10')
for q in [*a.glob('cache/human_*.rds'),a/'tables/A_locus_dynamics.tsv',a/'tables/A_native_directional_patterns.tsv',a/'config/shared_adapter/protocol_lock.yaml',a/'config/shared_adapter/sample_metadata.tsv']:add(q,'A')
for q in [*b.glob('tables/human_*_A_effects.tsv.gz'),b/'tables/species_organ_status.tsv']:add(q,'birth')
for q in [cell/'all_candidates_screen.tsv',cell/'cell_line_activity_evidence.tsv',hek]:add(q,'cells')
for q in [cell/'cis/mapped_expression_cache.rds',cell/'cis/recompute_cis.R',root/'归档/data/03_metadata/meta_with_stage_groups_v2.csv',root/'归档/data/02_processed/gene_TPM/human_gene_TPM.csv',root/'归档/data/02_processed/erv_expr/human_TPM_classification.csv',root/'归档/data/02_processed/转录本_gene/human_mart_export.csv',root/'未命名文件夹/config/user_confirmed_overrides.json',root/'归档/docs/code/08_09_GAM_trajectory_patterns.R']:add(q,'inputs')
def sha(q):
 h=hashlib.sha256()
 with open(q,'rb') as f:
  for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
 return h.hexdigest()
rows=[]
for q,tag in sorted(paths.items()):
 n=None;head=''
 if q.name.endswith(('.tsv','.tsv.gz')):
  with (gzip.open if q.name.endswith('.gz') else open)(q,'rb') as h:
   head=h.readline().decode('utf-8-sig').strip().replace('\t','|')
   n=sum(1 for line in h if line.strip())
 rows.append([tag,q.relative_to(root).as_posix(),q.stat().st_size,sha(q),n,head])
mf=pd.DataFrame(rows,columns=['source','project_path','bytes','sha256','data_lines','fields'])
save(mf,'input_manifest.tsv')
old=read(p1/'input_manifest.tsv')
check=old.merge(mf,left_on='project_relative_path',right_on='project_path')
assert len(check)>=5 and (check.sha256_x==check.sha256_y).all()
for src in [read(v/'reports/input_checksums_before.tsv'),read(p3/'audit/input_manifest.tsv')]:
 src['project_path']=src.path.str.replace(str(root)+'/', '',regex=False)
 k=src.merge(mf,on='project_path')
 assert len(k)>0 and (k.sha256_x==k.sha256_y).all()
pr=read(p4/'input_manifest.tsv').merge(mf,left_on='relative_to_project',right_on='project_path')
assert len(pr)>0 and (pr.sha256_x==pr.sha256_y).all()
print('files',len(mf),'01-04 tables',mf[mf.source.str.startswith('0')].data_lines.count(),'04 input hashes verified',len(pr))
f=read('all_human_erv_master_table.tsv').set_index('erv_id')
d=read('all_erv_developmental_metrics.tsv');r=read('organ_specific_dynamic_ranking.tsv')
u=read('candidate_union.tsv');z=read('final_candidate_comparison.tsv')
assert len(d)==len(r)==7586*7 and len(f)==7586 and f.index.is_unique and d.groupby('erv_id').organ.nunique().min()==7
assert not d.duplicated(['erv_id','organ']).any() and set(d.erv_id)==set(f.index)
assert r[['organ','erv_id']].equals(d[['organ','erv_id']])
assert (d.n_samples.ge(8)&d.n_unique_ages.ge(5)).all()
assert ((d.detection_rate_tpm_ge_0_1.ge(.2)&d.n_detected_ages.ge(3)&d.maximum_native_age_median_tpm.ge(1))==d.gam_eligible).all()
assert len(u)==18 and len(z)==12 and len(set(z.erv_id)-set(u.erv_id))==0
assert set(u.loc[u.Selected_experimental_locus,'erv_id'])=={T} and set(u.loc[u.Historical_candidate,'erv_id'])=={H}
assert d[d.erv_id==T].gam_fdr.isna().all() and r[r.erv_id==T].amplitude_rank.isna().all()
assert f.loc[T,'LTR_UTR_overlap_bp']==405 and f.loc[T,'LTR_length']==468
assert (d[d.gam_eligible].temporal_tau.between(0,1)).all()
assert d.loc[~d.gam_eligible,'dynamic_primary'].isna().all()
assert f.loc[f.n_eligible_organs==0,'significant_dynamic_organ_count'].isna().all()
assert f.loc[f.n_eligible_organs<3,'organ_tau'].isna().all()
for k in ['degree','weighted_degree','normalized_degree','nonoverlapping_degree','significant_dynamic_organ_count','adjusted_nonoverlapping_rho']:
 nm=dict(degree='network',weighted_degree='weighted',normalized_degree='normalized',nonoverlapping_degree='network_D',significant_dynamic_organ_count='development',adjusted_nonoverlapping_rho='adjusted_association')[k]
 x=f[k].abs()
 assert f.loc[T,nm+'_N']==x.count()
 if pd.notna(x[T]):assert (x>x[T]).sum()+1==f.loc[T,nm+'_rank']
for k in ['cross_organ','adjusted_association','network','structural','development']:
 for suffix in ['rank','pct']:
  assert np.allclose(z[k+'_'+suffix],f.loc[z.erv_id,k+'_'+suffix],equal_nan=True)
for o,q in d.groupby('organ'):
 qs=q[q.gam_eligible].sort_values('p_value'); p=qs.p_value.to_numpy()
 fdr=np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
 assert np.allclose(qs.gam_fdr,fdr,atol=1e-9)
 assert (qs.dynamic_primary==((qs.gam_fdr<=.05)&(qs.robust_amplitude>=1))).all()
 assert np.allclose(r.loc[qs.index,'amplitude_rank'],qs.robust_amplitude.rank(ascending=False,method='min'))
 assert ((qs.peak_native_age_dpc>=read('audit/metadata.tsv').query('organ==@o').age_dpc.min()-1e-6)&(qs.peak_native_age_dpc<=read('audit/metadata.tsv').query('organ==@o').age_dpc.max()+1e-6)).all()
assert len(d[d.gam_eligible])==10107 and d.dynamic_primary.sum()==3952
assert (f.significant_dynamic_organ_count>0).sum()==1859
assert len(read('source_data/leave_one_age.tsv.gz'))==read('leave_one_age_summary.tsv').attempted.sum()
s=read('source_data/plot_samples.tsv');c=read('source_data/plot_curves.tsv')
for (org,feature,mdl),q in c.groupby(['organ','feature','model']):
 md=s[(s.organ==org)&(s.feature==feature)]
 if mdl=='A':md=md[md.A_sample]
 assert np.allclose([q.day.min(),q.day.max()],[md.age_dpc.min(),md.age_dpc.max()])
assert s[s.feature=='chr20'].A_sample.sum()==290
assert len(c[(c.feature=='chr20')&(c.model=='V10')])==0
assert len(list(Path('figures').glob('*.pdf')))==len(list(Path('figures').glob('*.png')))==10
print('passed: keys, screen, ranges, separate denominators, label integrity, cohort, peak bounds, BH replay, counts, ranks, leave-one-age and figures')
Path('audit/python_versions.txt').write_text('\n'.join([platform.python_version(),*[m.__name__+' '+m.__version__ for m in (np,pd,matplotlib,openpyxl)]]))
