from common import *
from collections import defaultdict
import re
loci=read(P1/'audit/locus_coordinates.tsv')
ctx=read(P2/'human_erv_genomic_context.tsv').query("view == 'all'").set_index('locus_id')
mem=read(P2/'audit/candidate_membership.tsv.gz').query("view == 'all' and definition == 'supported_ends'").set_index('locus_id')
pairs=read(P1/'audit/gtf_pair_intervals.tsv')
assert set(loci.locus_id)==set(ids('erv'))==set(ctx.index)==set(mem.index)
assert not pairs.duplicated(['locus_id','gene_id']).any() and pairs.gene_distance.max()<=100000
near=defaultdict(list)
features=defaultdict(lambda:defaultdict(list))
for r in loci.itertuples():
    if pd.notna(r.any_overlapping_gene_ids):
        for gid in r.any_overlapping_gene_ids.split('|'):
            near[gid].append((r.locus_id,r.erv_start,r.erv_end))
genes={}; gid=None
with GTF.open() as f:
    for line in f:
        if line.startswith('#'):continue
        chrom,src,kind,a,b,score,strand,phase,at=line.split('\t',8)
        if kind=='gene':
            gid=re.search('gene_id "([^"]+)"',at)[1]
            if gid not in near: gid=None;continue
            sym=re.search('gene_name "([^"]+)"',at)
            genes[gid]=(sym[1] if sym else gid,strand,int(a),int(b))
        if gid is None or kind not in ('exon','three_prime_utr','five_prime_utr'):continue
        a,b=int(a),int(b)
        for loc,lo,hi in near[gid]:
            if a<=hi and b>=lo:features[loc,gid][kind].append((max(a,lo),min(b,hi)))
def union_bp(xs):
    total=0;end=-1
    for a,b in sorted(set(xs)):
        total+=max(0,b-max(a,end+1)+1);end=max(end,b)
    return total
hosts=[]; genes_with_tpm=set(ids('gene'))
for gid,items in near.items():
    sym,strand,a,b=genes[gid]
    for loc,lo,hi in items:
        v=features[loc,gid];ex,u3,u5=[union_bp(v[k]) for k in ['exon','three_prime_utr','five_prime_utr']]
        es=ctx.at[loc,'strand']
        hosts.append(dict(locus_id=loc,host_gene_id=gid,host_symbol=sym,host_start=a,host_end=b,host_strand=strand,erv_strand=es,
                     strand_relation=('same' if es==strand else 'opposite') if es in ('+','-') else 'unknown',
                     span_bp=min(hi,b)-max(lo,a)+1,exon_bp=ex,UTR3_bp=u3,UTR5_bp=u5,shared_source=(max(ex,u3,u5)>0),
                     gene_TPM_available=gid in genes_with_tpm))
host=pd.DataFrame(hosts).sort_values(['locus_id','host_gene_id'])
assert (host.span_bp>0).all()
save(host,'overlapping_host_gene_map.tsv')
share=host[host.shared_source]
shared_ids=share.groupby('locus_id').host_gene_id.agg('|'.join)
shared_symbols=share.groupby('locus_id').host_symbol.agg('|'.join)
loci['shared_host_ids']=loci.locus_id.map(shared_ids)
loci['shared_host_symbols']=loci.locus_id.map(shared_symbols)
loci['host_class']=np.select([loci.n_any_overlapping_genes.isna(),loci.shared_host_ids.notna(),loci.n_any_overlapping_genes.gt(0)],['unknown','exonic_or_UTR','span_only'],default='no_host')
assert set(share.locus_id)==set(ctx.index[(ctx.exon_bp>0)|(ctx.UTR3_bp>0)|(ctx.UTR5_bp>0)])
loci['terminal_UTR']=loci.locus_id.map(mem.S2)
loci['strict_structure']=loci.locus_id.map(mem.same_minus_5prime_boundary)
save(loci,'audit/locus_inventory.tsv')
p=pairs.query('overlap_bp == 0').merge(loci[['locus_id','host_class','shared_host_ids','shared_host_symbols','terminal_UTR','strict_structure','original_blast_group']],validate='many_to_one')
save(p,'nonoverlapping_cis_pairs.tsv')
m=read(OLD/'sample_metadata_and_independence.tsv',dtype={'individual':str})
s=read(AUD/'actual_libraries_supplement_metadata_local.tsv',dtype={'supplement_HDBR ID':str}).query("species == 'human'")
m=m.merge(s[['sample_id','organ','days','sex','supplement_HDBR ID','library_id','supplement_Organ','supplement_Used library?','supplement_Sequencing runs (machine run lane)','supplement_Extraction protocol']],on=['sample_id','days','sex'],validate='one_to_one')
assert set(m.sample_id)==set(ids('samples')) and (m.organ==m.tissue).all() and (m['supplement_Used library?']=='Yes').all()
ena=read(AUD/'human_ena_library_map.tsv')
ena['library_id']=ena.sample_alias.str.extract(r':(\d+)',expand=False).astype(int)
rawmeta=pd.read_csv(ROOT/'归档/data/03_metadata/meta_with_stage_groups_v2.csv').query("species=='human'")
assert set(rawmeta.sample_id)==set(m.sample_id)
assert len(m.merge(rawmeta,on=['sample_id','days','sex','age','tissue'],validate='one_to_one'))==len(m)
assert (m.sample_id.str.extract(r'^(\d+)',expand=False).astype(int)==m.library_id).all()
assert (m.public_sex==m.sex).all() and (m.public_organ.replace({'forebrain':'brain','hindbrain':'cerebellum'})==m.tissue).all()
m=m.merge(ena[['library_id','run_accession','sample_alias','sample_accession']],on='library_id',validate='one_to_one')
assert set(m.sample_id)==set(ids('samples')) and not m.run_accession.duplicated().any()
m['donor_id']=m.individual.where(m.individual_known)
assert (m.donor_id.dropna()==m.loc[m.donor_id.notna(),'supplement_HDBR ID']).all()
assert not m[m.donor_id.notna()].duplicated(['tissue','donor_id']).any() and not m.ENA_sample.duplicated().any()
def runs(s):
    return '|'.join(sorted(set(a+'_'+b for a,b in re.findall(r'([A-Z]{3,})\s+(\d+)',s))))
m['run_batch']=m['supplement_Sequencing runs (machine run lane)'].map(runs)
save(m,'audit/sample_map.tsv')
coverage=read(COV)
save(coverage,'audit/chr20_regional_BAM_counts.tsv')
k=coverage.query("filter=='mapq10_NH1'")
ev=[]
for loc in loci.locus_id:
    if loc!=T:
        ev.append(dict(locus_id=loc,origin_status='unknown',source='no_assessed_organ_regional_coverage_located'));continue
    for (sample,organ),a in k.groupby(['sample','organ']):
        a=a.set_index('region')
        ev.append(dict(locus_id=loc,organ=organ,sample=sample,filter='mapq10_NH1',source=str(COV.relative_to(ROOT)),
            UTR_overlap_reads=a.at['right_LTR_UTR','read_records'],UTR_overlap_covered_bp=a.at['right_LTR_UTR','covered_bp'],
            left_LTR_reads=a.at['left_LTR','read_records'],internal_reads=a.at['internal_full','read_records'],
            right_LTR_outside_UTR_reads=a.at['right_LTR_non_UTR','read_records'],origin_status='reads_confined_to_shared_UTR_in_this_sample'))
save(pd.DataFrame(ev),'expression_origin_evidence.tsv')
print('Mapped',len(host),'host overlaps;',len(share),'exonic host records;',len(p),'non-overlapping pairs',flush=True)

