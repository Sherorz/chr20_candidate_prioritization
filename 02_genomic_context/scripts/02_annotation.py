"""Ensembl gene-block intersection, with transcript-specific introns and gene-matched ends."""
from common import *
import re
C={r['locus_id']:r for r in rows(SRC['coords'])}
S={r['locus_id']:r for r in rows(OUT/'erv_structure_evidence.tsv')}
dom=defaultdict(list)
for r in rows(OUT/'audit/protein_domains.tsv'):dom[r['locus_id']].append(r)
bybin=defaultdict(set); regions={}
for k,r in C.items():
    a,b=int(r['erv_start']),int(r['erv_end'])
    for n in range(a//50000,b//50000+1):bybin[r['chrom'],n].add(k)
    z=S[k];l,h=int(z['left_end']),int(z['right_start'])
    regions[k]=[('whole',a,b,''),('left',a,l,''),('right',h,b,''),('internal',l+1,h-1,'')]
    regions[k]+= [('domain',int(d['start']),int(d['end']),d['model']) for d in dom[k]]
def lookup(ch,a,b):
    found=set()
    for n in range(a//50000,b//50000+1):found.update(bybin.get((ch,n),()))
    return [k for k in found if int(C[k]['erv_end'])>=a and int(C[k]['erv_start'])<=b]
def clip(xs,a,b):
    return [(max(x,a),min(y,b)) for x,y in xs if x<=b and y>=a]
def here(x,y,a,b):return x<=b and y>=a
aliases={}; uc={}
with SRC['assembly'].open() as f:
    for line in f:
        if line.startswith('#'):continue
        v=line.rstrip().split('\t')
        if v[5]=='=':uc[v[6]]=v[9]
uc_to_ch={uc[r['nc_accession']]:r['chrom'] for r in C.values() if uc[r['nc_accession']]!='na'}
refcov=set(); refcds=defaultdict(list);refdetails=[]
with gzip.open(SRC['refseq'],'rt') as f:
    for line in f:
        v=line.rstrip().split('\t');u=v[2]
        refcov.add(u)
        if u not in uc_to_ch:continue
        strand=v[3];a,b,cs,ce=map(int,v[4:8]);a+=1;cs+=1
        ks=lookup(uc_to_ch[u],a,b)
        if not ks:continue
        ex=list(zip([int(x)+1 for x in v[9].strip(',').split(',')],map(int,v[10].strip(',').split(','))))
        cds=clip(ex,cs,ce) if cs<=ce else []
        for k in ks:refcds[k].extend(cds)
        if TARGET in ks and v[12]=='CSNK2A1':
            ut=clip(ex,a,cs-1) if strand=='-' else clip(ex,ce+1,b)
            refdetails.append(dict(source='RefSeq',gene=v[12],transcript=v[1],start=a,end=b,strand=strand,primary='NA',
                           right_LTR_UTR3_bp=bp(clip(ut,int(S[TARGET]['right_start']),int(S[TARGET]['end'])))))
genes_by_loc=defaultdict(list); gene=None; relevant=[]; seen=set(); target_tx=[]; gene_tracks=[]; tx_selection=[]
def flush(g):
    if not g:return
    txs=g['tx']
    if not txs:raise ValueError(g['id'])
    for t in txs.values():
        ex=union(t['f']['exon']); t['f']['intron']=[(v[1]+1,w[0]-1) for v,w in zip(ex,ex[1:]) if w[0]>v[1]+1]
    p=min(txs,key=lambda tid:(txs[tid]['priority'],-bp(txs[tid]['f']['exon']),tid))
    g['primary']=p
    tx_selection.append(dict(gene_id=g['id'],symbol=g['name'],transcript_id=p,rule=['MANE_Select','Ensembl_canonical','longest_spliced'][txs[p]['priority']]))
    for k in relevant:genes_by_loc[k].append(g)
    if g['name'] in ('CSNK2A1','TBC1D20') and g['chrom']=='20':
        for tid,t in txs.items():
            if tid==p:
                for kind,ls in [('transcript',[(t['a'],t['b'])]),('exon',t['f']['exon']),('UTR3',t['f']['UTR3']),('CDS',t['f']['CDS'])]:
                    gene_tracks.extend(dict(gene=g['name'],transcript=tid,feature=kind,start=x,end=y,strand=g['strand']) for x,y in ls)
            if g['name']=='CSNK2A1':
                target_tx.append(dict(source='Ensembl112',gene=g['name'],transcript=tid,start=t['a'],end=t['b'],strand=g['strand'],primary=(tid==p),
                  right_LTR_UTR3_bp=bp(clip(t['f']['UTR3'],int(S[TARGET]['right_start']),int(S[TARGET]['end'])))))
features={'CDS':'CDS','five_prime_utr':'UTR5','three_prime_utr':'UTR3','exon':'exon','stop_codon':'stop_codon'}
atts=lambda s:dict(re.findall(r'(\w+) "([^"]*)"',s))
with SRC['gtf'].open() as f:
    for line in f:
        if line.startswith('#'):continue
        chrom,_,kind,aa,bb,_,strand,_,s=line.rstrip().split('\t')
        if kind=='gene':
            flush(gene);a,b=int(aa),int(bb);seen.add(chrom);relevant=lookup(chrom,a-2000,b+2000)
            special=chrom=='20' and any(f'gene_name "{v}"' in s for v in ['TBC1D20','CSNK2A1'])
            if relevant or special:
                d=atts(s);gene=dict(id=d['gene_id'],name=d.get('gene_name',d['gene_id']),chrom=chrom,a=a,b=b,strand=strand,tx={})
            else:gene=None
        elif gene and (kind=='transcript' or kind in features):
            d=atts(s);assert d['gene_id']==gene['id'];tid=d['transcript_id'];a,b=int(aa),int(bb)
            if kind=='transcript':
                gene['tx'][tid]=dict(a=a,b=b,priority=(0 if '"MANE_Select"' in s else 1 if '"Ensembl_canonical"' in s else 2),f=defaultdict(list))
            else:gene['tx'][tid]['f'][features[kind]].append((a,b))
flush(gene)
write('audit/primary_transcripts.tsv',tx_selection)
write('audit/chr20_transcript_check.tsv',target_tx+refdetails)
write('figures/source_data/G_primary_transcript_tracks.tsv',gene_tracks)
fkeys=['gene','intron','exon','CDS','stop_codon','UTR5','UTR3','promoter','same_strand','opposite_strand']
whole=[];ends=[];inside=[];host_detail=[]
for k,regs in regions.items():
    r=C[k];z=S[k];available=r['chrom'] in seen;strand=z['strand'];refok=uc[r['nc_accession']] in refcov
    for kind,a,b,model in regs:
        length=b-a+1
        for view in ('all','primary'):
            overlap=defaultdict(list);gs=set();bd=set();utgenes=set();cross3=set();same3=set()
            for g in genes_by_loc[k]:
                if not here(g['a']-2000,g['b']+2000,a,b):continue
                ts=g['tx'];p=ts[g['primary']]
                ga,gb=(g['a'],g['b']) if view=='all' else (p['a'],p['b'])
                span=clip([(ga,gb)],a,b); hit=bool(span)
                cross=hit and (a<ga or b>gb)
                if hit:
                    gs.add(g['id']);overlap['gene']+=span
                    if strand in '+-':overlap['same_strand' if strand==g['strand'] else 'opposite_strand']+=span
                if cross:bd.add(g['id'])
                gu=[];tids=[]
                for tid,t in (ts.items() if view=='all' else [(g['primary'],p)]):
                    tss=t['a'] if g['strand']=='+' else t['b']
                    overlap['promoter']+=clip([(tss-2000,tss+2000)],a,b)
                    if not here(t['a'],t['b'],a,b):continue
                    for feature,segments in t['f'].items():
                        sub=clip(segments,a,b);overlap[feature]+=sub
                        if feature=='UTR3' and sub:gu+=sub;tids.append(tid)
                if gu:
                    utgenes.add(g['id'])
                    edge=cross and (b>gb if g['strand']=='+' else a<ga)
                    if edge:
                        cross3.add(g['id'])
                        if strand==g['strand']:same3.add(g['id'])
                    if kind in ('left','right'):
                        host_detail.append(dict(locus_id=k,side=kind,view=view,gene_id=g['id'],symbol=g['name'],strand=g['strand'],
                           gene_start=ga,gene_end=gb,utr3_bp=bp(gu),utr3_intervals=joined(f'{x}-{y}' for x,y in union(gu)),
                           bp_outside_this_gene=length-bp(span),crosses_this_gene_3prime=edge,transcripts=joined(tids)))
            counts={f:bp(overlap[f]) for f in fkeys}
            labels=['CDS'] if counts['CDS'] else []
            if bd:labels.append('boundary')
            labels.extend(x for x in ['UTR3','UTR5','exon','intron','promoter'] if counts[x])
            if not counts['gene']:labels.append('intergenic')
            if counts['gene'] and not labels:labels.append('genic_other')
            location=(labels[0] if available else 'unknown')
            side=('5prime' if (kind=='left')==(strand=='+') else '3prime') if kind in ('left','right') and strand in ('-','+') else ('unoriented' if kind in ('left','right') else kind)
            record=dict(locus_id=k,chrom=r['chrom'],original_blast_group=r['original_blast_group'],region=kind,biological_region=side,model=model,start=a,end=b,length_bp=length,
              strand=strand,view=view,exclusive_class=location,multilabel=joined(labels) if available else None,
              gene_ids=joined(gs) if available else None,boundary_genes=joined(bd) if available else None,
              utr3_genes=joined(utgenes) if available else None,cross3_genes=joined(cross3) if available else None,
              same_cross3_genes=joined(same3) if available and strand in ('+','-') else None,
              refseq_CDS_bp=bp(clip(refcds[k],a,b)) if refok else None)
            for f,v in counts.items():
                record[f+'_bp']=v if available and (f not in ('same_strand','opposite_strand') or strand in ('+','-')) else None
                if f in ('CDS','UTR5','UTR3','exon'):record[f+'_fraction']=round(v/length,7) if available else None
            (whole if kind=='whole' else ends if kind in ('left','right') else inside).append(record)
write('human_erv_genomic_context.tsv',whole)
write('human_ltr_genomic_context.tsv',ends)
write('audit/internal_and_domain_genomic_context.tsv.gz',inside)
write('audit/terminal_utr_hosts.tsv',host_detail)
print('Views for whole, ends and internal/domain regions:',len(whole),len(ends),len(inside))
