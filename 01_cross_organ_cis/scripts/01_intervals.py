"""Recover GRCh38 sequence aliases and reconstruct gene-span and TSS intervals."""
import bisect
import csv
import re
from collections import defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[2]
CIS = ROOT / '2026.11.19/ERV_cell_candidate_screen/cis'
GTF = ROOT / '归档/data/02_processed/gtf112/Homo_sapiens.GRCh38.112.gtf'
ASM = ROOT / '2026.11.15/birth_ERV_pairs_20261116/annotation/public_boundary_sources/GRCh38.p14_assembly_report.txt'

def records(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')

def write_table(name, columns, rows):
    with (OUT / 'audit' / name).open('w') as f:
        w = csv.DictWriter(f, columns, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

genes = defaultdict(list)
gtf_sequences = set()
with GTF.open() as f:
    for line in f:
        if line.startswith('#'):
            continue
        chrom, _, feature, rest = line.split('\t', 3)
        gtf_sequences.add(chrom)
        if feature != 'gene':
            continue
        start, end, _, strand, _, attrs = rest.rstrip().split('\t')
        attr = dict(re.findall(r'(\w+) "([^"]*)"', attrs))
        s, e = int(start), int(end)
        genes[chrom].append((s if strand == '+' else e, s, e, strand, attr['gene_id'],
                             attr.get('gene_name', 'NA'), attr.get('gene_biotype','NA')))
aliases = {}
with ASM.open() as f:
    for line in f:
        if line.startswith('#'):
            continue
        row = line.rstrip().split('\t')
        if row[5] == '=':
            aliases[row[6]] = (row[4],row[0],row[6],row[9])
by_tss, by_start = {}, {}
for chrom, rows in genes.items():
    ordered = sorted(rows)
    by_tss[chrom] = ([r[0] for r in ordered],ordered)
    ordered = sorted(rows,key=lambda r:r[1])
    # Running maximum of gene ends allows a backward scan that includes long genes.
    largest = 0
    maxends = []
    for r in ordered:
        largest = max(largest,r[2])
        maxends.append(largest)
    by_start[chrom] = ([r[1] for r in ordered],ordered,maxends)

regions, pairs = [], []
for loc in records(CIS/'expression_locus_universe.tsv'):
    lid,acc = loc['locus_id'],loc['nc_accession']
    s,e = int(loc['encoded_start']),int(loc['encoded_end'])
    assert lid.endswith(f'_{s}_{e}')
    names = aliases[acc]
    found = set(names).intersection(gtf_sequences)
    if loc['chrom'] != 'NA':
        found.add(loc['chrom'])
    assert len(found)<=1,(lid,found)
    chrom = next(iter(found),names[0])
    status = 'frozen_chromosome' if loc['chrom']!='NA' else (
        'resolved_alias_in_GTF' if found else 'assembly_sequence_absent_from_GTF')
    count = 0
    overlapping = []
    if chrom in by_tss:
        values,rows = by_tss[chrom]
        window = rows[bisect.bisect_left(values,s-100000):bisect.bisect_right(values,e+100000)]
        for tss,gs,ge,strand,gid,symbol,biotype in window:
            pairs.append(dict(locus_id=lid,gene_id=gid,gene_symbol=symbol,gene_biotype=biotype,
                              chrom=chrom,erv_start=s,erv_end=e,gene_start=gs,gene_end=ge,
                              gene_strand=strand,gene_tss=tss,gene_distance=max(s-tss,tss-e,0),
                              overlap_bp=max(0,min(e,ge)-max(s,gs)+1)))
        count = len(window)
        starts,rows,maxends = by_start[chrom]
        i=bisect.bisect_right(starts,e)-1
        while i>=0 and maxends[i]>=s:
            if rows[i][2]>=s:
                overlapping.append(rows[i][4])
            i-=1
    regions.append(dict(locus_id=lid,nc_accession=acc,chrom=chrom,erv_start=s,erv_end=e,
                        original_blast_group=loc['original_blast_group'],original_ref_seq=loc['original_ref_seq'],
                        catalog_member=loc['catalog_member'],coordinate_status=status,n_window_genes=count if found else "NA",
                        n_any_overlapping_genes=len(overlapping) if found else 'NA',
                        any_overlapping_gene_ids='|'.join(sorted(overlapping)) or 'NA'))
write_table('locus_coordinates.tsv',list(regions[0]),regions)
write_table('gtf_pair_intervals.tsv',list(pairs[0]),pairs)
keys={(r['locus_id'],r['gene_id']):r for r in pairs}
assert len(keys)==len(pairs)
prior = list(records(CIS/'complete_human_cis_window.tsv'))
for r in prior:
    v=keys[r['locus_id'],r['gene_id']]
    assert v['overlap_bp']==int(r['gene_body_overlap_bp']) and v['gene_distance']==int(r['tss_distance_bp'])
    assert v['chrom']==r['chrom'] and v['gene_tss']==int(r['gene_tss_1based'])
print(f'{len(regions)} original loci, {len(prior)} frozen pairs verified, {len(pairs)-len(prior)} additional pairs')
