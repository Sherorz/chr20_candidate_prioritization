"""Independent invariants, old whole-region checks, input provenance and delivery summaries."""
from common import *
from collections import Counter
import hashlib, json, sys
def get(name):return list(rows(OUT/name))
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()
manifest=[]
purposes={
'coords':'Prompt 01，全表达矩阵位点、原 BLAST 标签及 GRCh38 等价序列','window':'Prompt 01，±100 kb TSS 与全基因跨度',
'pairs':'Prompt 01，全量空间配对汇总及排序','locus_rank':'Prompt 01，独立核对位点级排名','pair_organs':'Prompt 01，逐器官校正偏相关',
'cis_methods':'原偏相关参数和检验家族','gtf':'Ensembl 112 GRCh38.p14，全量位置主分析','gtf114':'Ensembl 114 GRCh38，Salmon 目录匹配对照',
'assembly':'NCBI GRCh38.p14 序列别名','refseq':'UCSC ncbiRefSeq，RS_2025_08，全目录独立 CDS 核对',
'genome':'NCBI GCF_000001405.40，区间、方向及外侧 TSD 的实际序列','tabout':'2024 LTRdigest 原表，两端及 TSD',
'gff':'2024 LTRharvest/LTRdigest GFF3，方向与域级边界','harvest':'原始命令参数及双端预测',
'ends':'2026-12-11 逐端 RepeatMasker 4.2.4 / Dfam 4.0，含删除与保留全部记录','labels':'原始 gag/pol/env 项目标记，含未通过后续筛选的记录',
'parentfa':'原参考靶序列，全目录正反链复核','rm':'整条查询 RepeatMasker 既有 .out（可覆盖的 6,468 条）','rmfa':'原整段 RepeatMasker 查询序列',
'ucsc':'归档 UCSC hg38 rmsk 局部表，2022-10-18 数据快照，独立复核 chr20',
'expr':'原 Salmon 混合 TPM，全样本实际检出率','bam':'两个历史组织 BAM 的分段计数，hg19 比对及项目区域对照',
'promoter':'项目既有转录本 TSS ±2 kb 位置定义','old_promo':'项目既有 TSS ±2 kb 图示范围',
'quant':'实际 Salmon 1.10.3 靶 ID、版本、长度，用于鉴别两个 GTF','quant_command':'原 Salmon 索引路径与版本',
'old_whole':'独立旧全区间交集，用于逐位点一致性检查','rm_methods':'末端比对及已知证据范围',
'rm_run':'整段 RepeatMasker 运行记录','public_domain_check':'目标域的既有补充检查','refseq_metadata':'RefSeq 下载版本与日期'}
for key,path in SRC.items():
    manifest.append(dict(role=key,version_and_use=purposes[key],path=os.path.relpath(path,ROOT) if path.is_relative_to(ROOT) else str(path),bytes=path.stat().st_size,sha256=digest(path)))
write('input_manifest.tsv',manifest)
st={r['locus_id']:r for r in get('erv_structure_evidence.tsv')};w=get('human_erv_genomic_context.tsv');t=get('human_ltr_genomic_context.tsv')
old={r['parent_id']:r for r in rows(SRC['old_whole'])}
allw=[r for r in w if r['view']=='all' and r['exclusive_class']!='unknown']
pairs=[('gene_bp','gene_span_overlap_bp'),('CDS_bp','cds_overlap_bp'),('exon_bp','all_exon_overlap_bp'),('intron_bp','intron_any_transcript_overlap_bp'),('promoter_bp','promoter_TSS_plusminus_2000_overlap_bp')]
assert len(w)==2*len(st)==len(t)//2 and len(old)==len(st)
for new,prior in pairs:assert all(r[new]==old[r['locus_id']][prior] for r in allw)
for r in w+t:
    length=int(r['end'])-int(r['start'])+1
    assert length==int(r['length_bp'])
    for name in ('CDS_bp','gene_bp','exon_bp','UTR3_bp','refseq_CDS_bp'):
        assert r[name]=='NA' or 0<=int(r[name])<=length
for k,z in st.items():
    assert z['strand']==z['source_sequence_orientation'] and z['caller_motif_verified_at_reported_length']=='True'
    assert int(z['left_length'])+int(z['right_length'])+int(z['right_start'])-int(z['left_end'])-1==int(z['length_bp'])
m=get('audit/candidate_membership.tsv.gz');cs=get('structural_candidate_counts.tsv');steps=['S1','S2','S3','S4','S5']
assert len(m)==len(st)*4
for row in m:
    states=[row[c] for c in steps]
    assert not any(y=='pass' and x!='pass' or x=='fail' and y!='fail' for x,y in zip(states,states[1:]))
for c in cs:
    subset=[r for r in m if (r['definition'],r['view'])==(c['definition'],c['view'])]
    assert all(sum(r[c['level']]==x for r in subset)==int(c[x]) for x in ['pass','fail','unknown'])
write('audit/passing_candidate_ids.tsv.gz',({'view':r['view'],'definition':r['definition'],'set':col,'locus_id':r['locus_id']} for r in m for col in [*steps,'double_intergenic','double_intronic','any_predicted_end_utr3','same_minus_5prime_boundary'] if r[col]=='pass'))
q=get('audit/locus_cis_metrics.tsv');oldrank={r['locus_id']:r for r in rows(SRC['locus_rank'])}
assert all(r['any_locus_rank']==oldrank[r['locus_id']]['locus_rank'] or float(r['any_locus_rank'])==float(oldrank[r['locus_id']]['locus_rank']) for r in q)
zt=st[TARGET];host=next(r for r in get('audit/terminal_utr_hosts.tsv') if r['locus_id']==TARGET and r['view']=='all')
assert int(host['bp_outside_this_gene'])+int(host['utr3_bp'])==int(zt['right_length'])
strict={v:{r['locus_id'] for r in m if r['view']==v and r['definition']=='supported_ends' and r['same_minus_5prime_boundary']=='pass'} for v in ('all','primary')}
figs=list((OUT/'figures').glob('*.pdf'));assert len(figs)==7 and all(f.with_suffix('.png').exists() and f.read_bytes().startswith(b'%PDF') for f in figs)
result=dict(n_loci=len(st),whole_rows=len(w),terminal_rows=len(t),internal_and_domain_rows=len(get('audit/internal_and_domain_genomic_context.tsv.gz')),
    gtf_evaluable=len(allw),old_whole_matching_loci_per_feature=len(allw),old_verified_features=[p[0] for p in pairs],
    verified_sequence_orientation=len(st),all_caller_tsd_verified=True,strict_primary_all_same_ids=strict['all']==strict['primary'],
    evidence=dict(Counter(r['structure_evidence'] for r in st.values())),rank_crosscheck='All locus ranks equal Prompt 01',verified_figure_pairs=len(figs))
(OUT/'audit/verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result))
