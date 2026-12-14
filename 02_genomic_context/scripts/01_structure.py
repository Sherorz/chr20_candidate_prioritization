"""Join original structural predictions by ID, and validate against the source assembly."""
from common import *
import re
from Bio.Align import PairwiseAligner

coords={r['locus_id']:r for r in rows(SRC['coords'])}
assert len(coords)==7586
ends={r['sequence_id']:r for r in rows(SRC['ends']) if r['sequence_id'] in coords}
labels={r['sequence_name']:r for r in rows(SRC['labels']) if r['sequence_name'] in coords}
tab={}
for r in rows(SRC['tabout']):
    k='_'.join(r[v] for v in ('sequence','element start','element end'))
    if k in coords: tab[k]=r
assert set(coords)==set(ends)==set(tab)==set(labels)
parent={k:s for k,s in fasta(SRC['parentfa']) if k in coords}
fixed={k:s for k,s in fasta(SRC['rmfa']) if k in coords}
rm=defaultdict(list)
with SRC['rm'].open() as f:
    for line in f:
        v=line.split()
        if v and v[0].isdigit() and v[4] in coords:
            rm[v[4]].append((int(v[5]),int(v[6]),v[9],v[10]))
byacc=defaultdict(list)
for k,r in coords.items():byacc[r['nc_accession']].append(k)
info={}; keys={}; sizes={}
aligner=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
for idx,(acc,seq) in enumerate(fasta(SRC['genome'])):
    sizes[f'seq{idx}']=len(seq)
    for k in byacc[acc]:
        r=tab[k]; s,e,le,rs=map(int,(r['element start'],r['element end'],r['lLTR end'],r['rLTR start']))
        ls,re_=int(r['lLTR start']),int(r['rLTR end'])
        assert (s,le,rs,e)==tuple(int(ends[k][f]) for f in ('left_start','left_end','right_start','right_end'))
        assert 1<=s==ls<=le<rs<=e==re_<=len(seq) and int(r['element length'])==e-s+1
        keys[(f'seq{idx}',s,e)]=k
        a,b=seq[s-1:le],seq[rs-1:e]
        alignment=aligner.align(a,b)[0]
        c=alignment.counts()
        ref=seq[s-1:e]
        orient=lambda source: ('absent' if k not in source else '+' if ref==source[k] else '-' if rev(ref)==source[k] else 'mismatch')
        direction=orient(parent); rd=orient(fixed)
        left=seq[max(0,s-21):s-1];right=seq[e:e+20]
        tests=[n for n in range(5,21) if n<=min(len(left),len(right)) and set(left[-n:]+right[:n])<=set(b'ACGT')]
        hits=[n for n in tests if left[-n:]==right[:n]]
        longest=max(hits,default=0)
        motif=right[:longest]
        state='exact' if hits else ('no_match' if len(tests)==16 else 'unknown')
        # Whole-locus repeat hits originally use the (potentially reverse-complemented) reference target.
        whole=rm[k]; wn=joined(v[2] for v in whole) if rd in '+-' else None
        side_models={}
        for side,start,end in [('left',s,le),('right',rs,e)]:
            model=set()
            if rd in ('+','-'):
                for u,v,name,cl in whole:
                    x,y=(s+u-1,s+v-1) if rd=='+' else (e-v+1,e-u+1)
                    if x<=end and y>=start:model.add(name)
            side_models[side]=model
        info[k]=dict(locus_id=k,accession=acc,start=s,end=e,length_bp=e-s+1,left_start=s,left_end=le,left_length=len(a),
            right_start=rs,right_end=e,right_length=len(b),ltr_global_identity=round(c.identities/alignment.length,6),
            alignment_columns=alignment.length,identical_columns=c.identities,source_sequence_orientation=direction,
            whole_rm_sequence_orientation=rd,tsd_status=state,tsd_lengths=joined(hits),tsd_max_bp=longest if hits else None,
            tsd_plus=motif.decode() or None,tsd_revcomp=rev(motif).decode() or None,tsd_lengths_evaluable=len(tests),
            caller_reported_motif=r['lTSD motif'].upper(),caller_motif_bp=len(r['lTSD motif']),
            caller_motif_verified_at_reported_length=(
                len(r['lTSD motif']) in hits and r['lTSD motif'].upper().encode() in (
                   right[:len(r['lTSD motif'])],rev(right[:len(r['lTSD motif'])]))
                and r['lTSD motif'].upper()==r['rTSD motif'].upper()),whole_rm_models=wn,
            whole_rm_has_Alu=(any(v[3]=='SINE/Alu' for v in whole) if rd in ('+','-') else None))
        for side,models in side_models.items():
            hit=ends[k][side+'_hits_class|name@start-end']
            names=set(re.findall(r'\|([^@|;,]+)@',hit))
            state1=ends[k][side+'_state']
            cert=('yes' if state1=='LTR' and any(not re.search(r'[-_]int(?:$|[-_])',n,re.I) for n in names) else
                  'no' if state1=='non_LTR' else 'unknown')
            info[k].update({side+'_state':state1,side+'_hits':hit,side+'_model_names':joined(names),side+'_support':cert,
               side+'_LTR_class_bp':ends[k][side+'_LTR_bp'],side+'_non_LTR_bp':ends[k][side+'_non_LTR_bp'],
               side+'_Alu':('SINE/Alu|' in hit),side+'_whole_rm_models':joined(models) if rd in ('+','-') else None,
               side+'_rm_same_model':('yes' if models & names else 'no' if names and models else 'unknown')})
assert len(info)==len(coords)
domains=[]; children=defaultdict(list); pid={}; strand_count=0
with SRC['gff'].open() as f:
    for line in f:
        if line.startswith('##sequence-region'):
            _,name,_,n=line.split(); assert sizes[name]==int(n)
        if line.startswith('#'):continue
        chrom,tool,feat,a,b,score,strand,frame,attrs=line.rstrip().split('\t')
        a,b=int(a),int(b);att=dict(x.split('=',1) for x in attrs.split(';') if '=' in x)
        if feat=='LTR_retrotransposon':
            k=keys.get((chrom,a,b))
            if k:
                pid[att['ID']]=k;info[k].update(strand=strand,harvest_similarity_pct=att['ltr_similarity'])
        elif att.get('Parent') in pid:
            k=pid[att['Parent']]
            if feat=='long_terminal_repeat':children[k].append((a,b))
            if feat=='protein_match':
                domains.append(dict(locus_id=k,start=a,end=b,strand=strand,model=att['name'],score=score))
counts=defaultdict(list)
for r in domains: counts[r['locus_id']].append(r['model'])
uc=list(rows(SRC['ucsc']))
for k,z in info.items():
    assert sorted(children[k])==[(z['left_start'],z['left_end']),(z['right_start'],z['right_end'])]
    z['original_blast_group']=coords[k]['original_blast_group']
    z['domain_models']=joined(counts[k])
    for col in ('gag','pol','env'):
        z[col+'_original_call']='annotated' if labels[k][col].strip().lower()==col else 'not_annotated'
    l,r=z['left_support'],z['right_support']
    z['S1']='pass' if l==r=='yes' else 'fail' if 'no' in (l,r) else 'unknown'
    z['tsd_in_erv_orientation']=(z['tsd_plus'] if z['strand']=='+' else z['tsd_revcomp'] if z['strand']=='-' else None)
    z['longest_motif_agrees_with_caller_either_orientation']=(z['caller_reported_motif'] in (z['tsd_plus'],z['tsd_revcomp']) if z['tsd_status']=='exact' else None)
    z['structure_evidence']=('confirmed' if z['S1']=='pass' and z['tsd_status']=='exact' and z['source_sequence_orientation'] in ('+','-') else 'supported' if z['S1']=='pass' else 'unknown' if z['left_state']==z['right_state']=='no_hit' else 'ambiguous')
    for side in ('left','right'):
        u=[f for f in uc if int(f['genomic_start_1based'])<=z[side+'_end'] and int(f['genomic_end_1based'])>=z[side+'_start']] if k==TARGET else []
        z[side+'_UCSC_models']=joined(f['repeat_name'] for f in u) if k==TARGET else None
write('erv_structure_evidence.tsv',info.values())
write('audit/protein_domains.tsv',domains)
print('Structure',len(info),'domains',len(domains),'orientation mismatches',sum(r['source_sequence_orientation']=='mismatch' for r in info.values()),flush=True)
