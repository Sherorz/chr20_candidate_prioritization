from pathlib import Path
from collections import defaultdict
import csv, gzip, os

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[2]
CIS = OUT.parent/'01_cross_organ_cis'
OLD = ROOT/'2026.11.19/ERV_cell_candidate_screen'
ANN = ROOT/'2026.11.15/birth_ERV_pairs_20261116/annotation'
SERVER = Path(os.getenv('ERV_RAW_HUMAN', str(ROOT.parents[1]/'ERV_development交接/服务器/服务器计算的数据/春兰计算的病毒/LTR下机数据/GCF_000001405.40')))
DIG = SERVER/'sjie/LTR_digest'
SRC = {
'coords':CIS/'audit/locus_coordinates.tsv', 'window':CIS/'audit/gtf_pair_intervals.tsv',
'pairs':CIS/'all_pair_cross_organ_ranking.tsv','locus_rank':CIS/'all_erv_cross_organ_ranking.tsv',
'pair_organs':CIS/'all_pair_organ_statistics.tsv','cis_methods':OLD/'cis/parameters_addendum.json',
'gtf':ROOT/'归档/data/02_processed/gtf112/Homo_sapiens.GRCh38.112.gtf',
'assembly':ANN/'public_boundary_sources/GRCh38.p14_assembly_report.txt',
'refseq':OLD/'annotation/ncbiRefSeq.txt.gz',
'genome':SERVER/'GCF_000001405.40_GRCh38.p14_genomic.fna.gz',
'tabout':DIG/'GCF_000001405_ltrdigest_tabout.csv','gff':DIG/'GCF_000001405_output.gff3',
'harvest':SERVER/'sjie/LTR_harvest/GCF_000001405.result99',
'ends':ROOT/'删除line等片段的结果/核对记录/human_逐条判定.tsv.gz',
'labels':ROOT/'归档/新/验证/Norm_counts/2.blast/筛选/去重后的结果/human_GCF_000001405.40_gag_pol_env列中的任何一个.txt',
'parentfa':ROOT/'归档/新/史山代码/1/step5整理矩阵/gag_or_pol_or_env_GCF_000001405human.fa',
'rm':ANN/'RM/human/human.fixed_original_loci.fa.out','rmfa':ROOT/'2026.11.6/work/t1/sequences/human.fixed_original_loci.fa',
'ucsc':OLD/'structure_revalidation_v2/sequence/UCSC_repeatmasker_features.tsv',
'expr':ROOT/'归档/data/02_processed/gene_TPM/human_gene_TPM.csv',
'bam':ROOT/'2026.11.23/chr20_BAM_coverage/chr20_coverage_counts.tsv',
'promoter':OLD/'annotation/annotate_host.py',
}
TARGET='NC_000020.11_Homo_sa_467862_472902'
BACKUP='NC_000011.10_Homo_sa_77885529_77899042'
def rows(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8-sig') as f:
        yield from csv.DictReader(f,delimiter='\t')
def write(name, data, fields=None):
    data=list(data)
    if fields is None: fields=list(data[0])
    path=OUT/name
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'wt') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader()
        for r in data: w.writerow({k:'NA' if v is None else v for k,v in r.items()})
def fasta(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rb') as f:
        pieces=[]; key=None
        for line in f:
            if line.startswith(b'>'):
                if key is not None: yield key,b''.join(pieces).upper()
                key=line[1:].split()[0].decode(); pieces=[]
            else: pieces.append(line.strip())
        if key is not None: yield key,b''.join(pieces).upper()
def rev(seq):
    return seq.translate(bytes.maketrans(b'ACGTN',b'TGCAN'))[::-1]
def joined(s):
    return '|'.join(sorted(set(str(v) for v in s))) or ''
def union(xs):
    result=[]
    for a,b in sorted(xs):
        if b<a:continue
        if result and a<=result[-1][1]+1:result[-1][1]=max(result[-1][1],b)
        else: result.append([a,b])
    return result
def bp(xs):
    return sum(b-a+1 for a,b in union(xs))
SRC.update(quant=ROOT/'归档/新/史山代码/1/step5整理矩阵/salmon_mix/human/1439sTS.Human.Kidney.11w.Male/quant.sf',
           gtf114=ROOT/'归档/data/02_processed/gtf/Homo_sapiens.GRCh38.114.gtf')
SRC.update(old_whole=OLD/'annotation/whole_original_overlap.tsv',rm_methods=ROOT/'删除line等片段的结果/核对记录/筛选说明.md',
           rm_run=ANN/'RM/human/command.json',old_promo=ROOT/'归档/docs/code/16_genomic_context_enrichment.R',
           quant_command=SRC['quant'].parent/'cmd_info.json',public_domain_check=OLD/'structure_revalidation_v2/internal/domain_hits.tsv',
           refseq_metadata=OLD/'annotation/refseq_input_manifest.tsv')
