from common import *
import networkx as nx
import itertools
loci=read('audit/locus_attributes.tsv').set_index(L)
pairs=read('audit/spatial_pairs.tsv')
D=read('audit/M1_tests.tsv.gz',J+['partial_rho','partial_fdr','overlap_bp','sparse_warning','erv_n_gt0','gene_n_gt0'])
D=D[D.partial_fdr.notna()].rename(columns={'partial_rho':'rho','partial_fdr':'fdr'})
D['pass_rule']=passing(D.rho,D.fdr)
AD=read('audit/M2_tests.tsv.gz',J+['cohort','M1_rho','M1_window_fdr','M1_matched_fdr','M2_rho','M2_fdr','adaptive_fdr','M2_status','n_cohort','shared_host_ids'])
AD=AD[AD.M2_status=='ok'].copy()
AD['same']=AD.M1_rho*AD.M2_rho>0
AD['after']=passing(AD.M2_rho,AD.M2_fdr)
AD['retained']=AD.same&AD.after&passing(AD.M1_rho,AD.M1_matched_fdr)
AD['direct']=AD.same&AD.after&passing(AD.M1_rho,AD.M1_window_fdr)
AD['wide']=AD.same&passing(AD.M1_rho,AD.M1_matched_fdr)&passing(AD.M2_rho,AD.adaptive_fdr)
save(AD,'audit/E_evaluable_tests.tsv')
save(AD.groupby(['cohort',O]).agg(samples=('n_cohort','first'),tested=(G,'size'),loci=(L,'nunique'),after=('after','sum'),retained=('retained','sum'),direct=('direct','sum'),wide=('wide','sum')).reset_index(),'audit/E_coverage.tsv')
def getdata(net):
    if net.startswith('A_'):return D[D.organ==net[2:]]
    if net=='D':return D[D.overlap_bp==0]
    if net=='B_dense':return D[~D.sparse_warning]
    if net.startswith('E'):
        x=AD[AD.cohort==('all_libraries' if net in ('E_all','E_D') else 'known_donors')].copy()
        x['pass_rule']=x[dict(E_M2='after',E_D='direct',E_wide='wide').get(net,'retained')]
        x['rho']=x.M2_rho
        x['fdr']=x.adaptive_fdr if net=='E_wide' else x.M2_fdr
        x['sparse_warning']=False
        return x
    return D
def aggregate(net):
    x=getdata(net).sort_values(J)
    nmin=3 if net.startswith('C') else 7 if net=='B_7' else 1
    b=x.groupby(K).agg(n_evaluable_organs=(O,'size'),evaluable_organs=(O,'|'.join)).reset_index()
    b=b[b.n_evaluable_organs>=nmin].merge(pairs,on=K,validate='1:1')
    passed=x[x.pass_rule].copy()
    passed['positive']=(passed.rho>0).astype(int)
    passed['abs']=passed.rho.abs()
    passed['org_effect']=passed.organ+'='+passed.rho.map('{:+.9g}'.format)
    passed['org_fdr']=passed.organ+'='+passed.fdr.map('{:.9g}'.format)
    support=passed.groupby(K).agg(n_support=(O,'size'),n_positive=('positive','sum'),abs_sum=('abs','sum'),support_organs=(O,'|'.join),rho_by_organ=('org_effect','|'.join),fdr_by_organ=('org_fdr','|'.join),sparse_support=('sparse_warning','sum')).reset_index()
    e=b.merge(support,on=K,validate='1:1')
    e['n_negative']=e.n_support-e.n_positive
    e['same_direction_support']=e[['n_positive','n_negative']].max(axis=1)
    if net.startswith('C'):e=e[e.same_direction_support>=3].copy()
    e['direction']=np.select([e.n_positive==0,e.n_negative==0],['negative','positive'],default='mixed')
    if net=='C_strict':e=e[e.direction!='mixed'].copy()
    e['weight']=e.abs_sum/e.n_evaluable_organs
    e['overlap']=e.overlap_bp>0
    e['network']=net
    e['label']=e.gene_symbol.fillna(e.gene_id)
    e['model']='M2' if net.startswith('E') else 'M1'
    e['cohort']='known_donors' if net in ('E','E_M2','E_wide') else 'all_libraries'
    e['shared_host_symbols']=e[L].map(loci.shared_host_symbols)
    e['position']=e[L].map(loci.position)
    e=e[['network',L,G,'position','label','direction','weight','n_support','n_evaluable_organs','support_organs','rho_by_organ','fdr_by_organ','overlap','overlap_bp','n_positive','n_negative','same_direction_support','evaluable_organs','sparse_support','model','cohort','shared_host_symbols']+[c for c in e.columns if c not in ['network',L,G,'position','label','direction','weight','n_support','n_evaluable_organs','support_organs','rho_by_organ','fdr_by_organ','overlap','overlap_bp','n_positive','n_negative','same_direction_support','evaluable_organs','sparse_support','model','cohort','shared_host_symbols']]]
    return b,e
def attrs(row):
    return {k:(v.item() if isinstance(v,np.generic) else v) for k,v in row.items() if pd.notna(v)}
def network(net):
    b,e=aggregate(net)
    sub=locpath(net)
    graph=nx.Graph()
    graph.add_nodes_from(sorted(set(b[L])|set(b[G])))
    graph.add_edges_from(e[K].itertuples(index=False,name=None))
    assert graph.number_of_edges()==len(e) and nx.is_bipartite(graph)
    comps=sorted(nx.connected_components(graph),key=lambda c:(-len(c),min(c)))
    comp={v:(i+1,len(c)) for i,c in enumerate(comps) for v in c}
    m=loci[['position','chrom','erv_start','erv_end','original_blast_group','coordinate_status','length_bp','strand','host_class','shared_host_symbols','exclusive_class','any_overlap','n_window_genes']].copy()
    k=net[2:] if net.startswith('A_') else 'known' if net in ('E','E_M2','E_wide') else 'pooled'
    m['detection_rate']=loci['rate_'+k]
    m['network']=net
    m['evaluable_nearby_genes']=b.groupby(L).size().reindex(m.index,fill_value=0)
    m['evaluable_nonoverlapping_genes']=b[~b.overlap_bp.gt(0)].groupby(L).size().reindex(m.index,fill_value=0)
    m['evaluable_gene_organ_tests']=b.groupby(L).n_evaluable_organs.sum().reindex(m.index,fill_value=0)
    m['eligible']=m.evaluable_nearby_genes>0
    m['status']=np.select([m.eligible,m.n_window_genes.isna(),m.n_window_genes.eq(0),net.startswith('E')&m.host_class.ne('exonic_or_UTR')],['evaluated','annotation_unknown','no_TSS','M2_not_applicable'],default='no_eligible_pair')
    m['small_denominator']=(m.evaluable_nearby_genes<MIN_GENES).astype('boolean').where(m.eligible)
    ids=m.index[m.eligible]
    def counts(z):
        return z.groupby(L).size().reindex(ids,fill_value=0).astype('Int64')
    m['degree']=counts(e)
    for direct in ['positive','negative','mixed']:m[direct+'_degree']=counts(e[e.direction==direct])
    m['nonoverlapping_degree']=counts(e[~e.overlap])
    m['normalized_degree']=m.degree.astype(float)/m.evaluable_nearby_genes.replace(0,np.nan)
    m['weighted_degree']=e.groupby(L).weight.sum().reindex(ids,fill_value=0.)
    m['cross_organ_edge_support']=e.groupby(L).n_support.sum().reindex(ids,fill_value=0).astype('Int64')
    m['distinct_support_organs']=e.groupby(L).support_organs.agg(lambda x:len(set('|'.join(x).split('|')))).reindex(ids,fill_value=0).astype('Int64')
    m['component_size']=pd.Series({v:comp[v][1] for v in ids},dtype='Int64')
    m['component_id']=pd.Series({v:comp[v][0] for v in ids},dtype='Int64')
    assert m.degree.sum()==len(e) and (m.degree.dropna()==pd.Series({i:graph.degree(i) for i in ids})).all()
    assert (m.degree==m.positive_degree+m.negative_degree+m.mixed_degree).all() and (m.degree<=m.evaluable_nearby_genes).all()
    for var in MET:
        x=m[var].astype(float).where(m.eligible)
        m[var+'_rank']=rank(x)
        m[var+'_rank_end']=x.round(12).rank(ascending=False,method='max').astype('Int64')
        assert m.loc[~m.eligible,var+'_rank'].isna().all() and m[var+'_rank_end'].max()==len(ids)
    m['rank_N']=len(ids)
    m['normalized_rank_min5']=rank(m.normalized_degree.where(m.evaluable_nearby_genes>=MIN_GENES))
    m['normalized_N_min5']=(m.evaluable_nearby_genes>=MIN_GENES).sum()
    m=m.reset_index()
    m=m[['network',L,'position','eligible','status']+MET+[v for v in m.columns if v not in MET+['network',L,'position','eligible','status']]]
    m=order(m)
    save(e,sub+'/network_edges.tsv')
    if net!='B':save(m,sub+'/metrics.tsv')
    if net in ('C','D','E','B') or net.startswith('A_'):
        n1=loci.loc[ids,['position','chrom','erv_start','erv_end','strand','original_blast_group']].reset_index()
        n1=n1.rename(columns={L:'node_id','position':'label','erv_start':'start','erv_end':'end'}).assign(node_type='ERV')
        n2=b[[G,'chrom','gene_start','gene_end','gene_symbol','gene_strand','gene_biotype']].drop_duplicates().rename(columns={G:'node_id','gene_symbol':'label','gene_start':'start','gene_end':'end','gene_strand':'strand'}).assign(node_type='gene')
        n2['label']=n2.label.fillna(n2.node_id)
        nodes=pd.concat([n1,n2]).sort_values(['node_type','node_id'])
        nodes['network']=net
        nodes['degree']=nodes.node_id.map(dict(graph.degree()))
        nodes['weighted_degree']=nodes.node_id.map(pd.concat([e.groupby(L).weight.sum(),e.groupby(G).weight.sum()])).fillna(0.)
        nodes['component_id']=nodes.node_id.map(lambda v:comp[v][0])
        nodes['component_size']=nodes.node_id.map(lambda v:comp[v][1])
        assert len(nodes)==len(graph) and nodes.node_id.is_unique
        save(nodes,sub+'/network_nodes.tsv')
        if net=='B':
            nx.set_node_attributes(graph,{r['node_id']:attrs(r) for r in nodes.to_dict('records')})
            nx.set_edge_attributes(graph,{(r[L],r[G]):attrs(r) for r in e.to_dict('records')})
            nx.write_graphml(graph,'network_global.graphml',prettyprint=False)
            for target,name in zip(TARGET,['chr20','chr11']):
                nei=e[e[L]==target].copy()
                nei['erv_degree']=graph.degree(target)
                nei['gene_degree']=nei[G].map(dict(graph.degree()))
                save(nei,name+'_ego_network.tsv')
                c=nx.node_connected_component(graph,target)
                save(e[e[L].isin(c)],'audit/'+name+'_full_component.tsv')
    row=[net,len(ids),len(loci)-len(ids),b[G].nunique(),len(b),b.n_evaluable_organs.sum(),len(e),e.n_support.sum(),e[G].nunique(),e[L].nunique(),len(ids)-e[L].nunique(),m.degree.max(),m.degree.median(),m.weighted_degree.max(),e.overlap.sum(),*(e.direction.eq(x).sum() for x in ['positive','negative','mixed']),sum(len(c)>1 for c in comps),len(comps[0])]
    print(net,len(b),len(e),len(ids),m.loc[m[L].isin(TARGET),[L,'degree','degree_rank','weighted_degree','weighted_degree_rank']].to_string(index=False),flush=True)
    return m,row
rows=[];ml=[]
for net in NET:
    table,sm=network(net)
    rows.append(sm)
    ml.append(table)
metrics=pd.concat(ml,ignore_index=True)
save(metrics,'all_erv_network_metrics.tsv')
for net,file in [('B','network_centrality_ranking'),('D','nonoverlapping_network_ranking')]:
    save(metrics[metrics.network==net],file+'.tsv')
save(metrics[metrics[L].isin(TARGET)],'target_all_network_ranks.tsv')
save(pd.DataFrame(rows,columns=['network','evaluable_erv','ineligible_erv','evaluable_gene','evaluable_pairs','evaluable_tests','edges','edge_organ_support','connected_genes','connected_erv','evaluated_zero_degree','max_degree','median_degree','max_weighted','overlap_edges','positive','negative','mixed','active_components','largest_component']),'network_summary.tsv')
