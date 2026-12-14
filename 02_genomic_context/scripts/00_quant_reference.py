from common import *
import re
q={r['Name']:int(r['Length']) for r in rows(SRC['quant']) if r['Name'].startswith('ENST')}
res=[]
for src in ('gtf','gtf114'):
    lengths=defaultdict(int)
    with SRC[src].open() as f:
        for l in f:
            if '\texon\t' not in l:continue
            v=l.split('\t');a=v[8]
            tid=re.search(r'transcript_id "([^"]+)"',a)[1]
            version=re.search(r'transcript_version "([^"]+)"',a)[1]
            lengths[tid+'.'+version]+=int(v[4])-int(v[3])+1
    both=q.keys()&lengths.keys()
    res.append(dict(gtf=SRC[src].name,quant_transcripts=len(q),gtf_transcripts=len(lengths),id_version_match=len(both),
                   id_version_exonic_length_match=sum(q[i]==lengths[i] for i in both)))
write('audit/quant_reference_match.tsv',res)
