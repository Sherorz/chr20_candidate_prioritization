from common import *
from scipy.stats import rankdata
import scipy, networkx as nx, json, sys, matplotlib, PIL
from PIL import Image
from collections import defaultdict
from math import isclose
ms=read('all_erv_network_metrics.tsv')
summary=read('network_summary.tsv').set_index('network')
assert len(ms)==len(NET)*7586 and not ms.duplicated(['network',L]).any()
assert set(ms.network)==set(NET)
m1=read('audit/M1_tests.tsv.gz')
m2=read('audit/M2_tests.tsv.gz')
m1=m1[m1.partial_fdr.notna()]
assert len(m1)==99197 and len(m2)==17400
assert read('audit/bh_check.tsv').max_BH_error.max()<1e-8
# Independent per-pair record traversal for all primary, single-organ and sensitivity layers.
def iterrows(net):
    if net.startswith('E'):
        cohort='all_libraries' if net in ('E_D','E_all') else 'known_donors'
        for r in m2[m2.cohort==cohort].itertuples(index=False):
            q=r.adaptive_fdr if net=='E_wide' else r.M2_fdr
            sig=q<.05 and abs(r.M2_rho)>.30
            q1=r.M1_window_fdr if net=='E_D' else r.M1_matched_fdr
            if net!='E_M2':sig=sig and q1<.05 and abs(r.M1_rho)>.30 and r.M1_rho*r.M2_rho>0
            yield r.locus_id,r.gene_id,r.organ,r.M2_rho,sig
    else:
        var=m1[m1.organ==net[2:]] if net.startswith('A_') else m1
        for r in var.itertuples(index=False):
            if net=='D' and r.overlap_bp>0:continue
            if net=='B_dense' and (r.gene_n_gt0<=1 or r.erv_n_gt0<=1):continue
            yield r.locus_id,r.gene_id,r.organ,r.partial_rho,r.partial_fdr<.05 and abs(r.partial_rho)>.30
checks=[]
for net in NET:
    p=locpath(net)
    m=ms[ms.network==net].set_index(L)
    e=read(p+'/network_edges.tsv')
    assert not e.duplicated(K).any() and e.network.eq(net).all()
    eligible=m[m.eligible]; missing=m[~m.eligible]
    assert missing[[x for x in MET if x!='evaluable_nearby_genes']].isna().all().all()
    assert (missing.evaluable_nearby_genes==0).all()
    for v in MET:
        arr=eligible[v].astype(float).to_numpy().round(12)
        for how,suffix in [('min','_rank'),('max','_rank_end')]:
            assert np.array_equal(rankdata(-arr,method=how),eligible[v+suffix]),(net,v,how)
            assert missing[v+suffix].isna().all()
    cov=defaultdict(int);pos=defaultdict(list)
    for i,gid,o,r,sig in iterrows(net):
        cov[i,gid]+=1
        if sig:pos[i,gid].append((o,r))
    possible=defaultdict(int);good={}
    for k,c in cov.items():
        if net.startswith('C') and c<3 or net=='B_7' and c<7:continue
        possible[k[0]]+=1
        vals=pos[k]
        if not vals:continue
        np_=sum(r>0 for o,r in vals);nn_=len(vals)-np_
        if net.startswith('C') and max(np_,nn_)<3:continue
        if net=='C_strict' and np_*nn_!=0:continue
        good[k]=vals
    assert dict(possible)==eligible.evaluable_nearby_genes.to_dict()
    assert len(good)==len(e)==summary.at[net,'edges']
    G0=nx.Graph();G0.add_nodes_from(eligible.index)
    for row in e.itertuples(index=False):
        k=(row.locus_id,row.gene_id); vals=good[k]
        assert {o for o,_ in vals}==set(row.support_organs.split('|'))
        assert len(vals)==row.n_support and cov[k]==row.n_evaluable_organs
        w=sum(abs(r) for o,r in vals)/cov[k]
        assert isclose(w,row.weight,abs_tol=1e-12)
        G0.add_edge(*k,weight=w)
    sizes={j:len(s) for s in nx.connected_components(G0) for j in s}
    assert np.allclose(eligible.component_size,[sizes[v] for v in eligible.index])
    assert np.allclose(eligible.weighted_degree,[G0.degree(v,weight='weight') for v in eligible.index])
    assert np.allclose(eligible.normalized_degree,eligible.degree/eligible.evaluable_nearby_genes)
    assert eligible.degree.sum()==len(e)
    if net=='B':
        g=nx.read_graphml('network_global.graphml')
        t=read('network_nodes.tsv')
        assert set(g.nodes)==set(t.node_id) and not g.is_directed() and nx.is_bipartite(g)
        assert len(g.edges)==len(e) and len(g)==16850
        for r in e.itertuples(index=False):
            v=g.edges[r.locus_id,r.gene_id]
            assert abs(v['weight']-r.weight)<1e-12 and v['direction']==r.direction and v['overlap']==r.overlap
        a=read('figures/source_data/A_coordinates.tsv')
        assert set(a.node_id)=={v for v in g if g.degree(v)>0} and not a.duplicated(['x','y']).any()
        assert all(g.degree(v)==vdeg for v,vdeg in zip(t.node_id,t.degree))
    checks.append([net,len(eligible),len(e),len(MET)*2*len(eligible),'OK'])
out=read('top20_all_lists.tsv')
assert (out.groupby('selection').size()==20).all() and len(out)==80
assert not out.duplicated(['selection',L]).any()
assert out.query("selection=='B_normalized_min5'").evaluable_nearby_genes.min()>=5
assert len(read('chr20_ego_network.tsv'))==3 and len(read('chr11_ego_network.tsv'))==4
assert set(read('networks/E/network_edges.tsv').query('locus_id==@TARGET[0]').support_organs)=={'kidney|liver'}
for letter in 'ABCDEFG':
    pdf,=Path('figures').glob(letter+'_*.pdf')
    png,=Path('figures').glob(letter+'_*.png')
    assert pdf.read_bytes()[:4]==b'%PDF'
    with Image.open(png) as im:im.verify()
save(pd.DataFrame(checks,columns=['network','evaluated','edges_reconstructed','rank_values_verified','status']),'audit/validation.tsv')
out={'tests':'PASS','network_layers':len(checks),'rank_values_verified':sum(r[3] for r in checks),'graphml_nodes':len(g),'graphml_edges':len(g.edges),'figures_pdf_png':7,'python':sys.version,'versions':{p.__name__:p.__version__ for p in [pd,np,scipy,nx,matplotlib,PIL]}}
Path('audit/verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
