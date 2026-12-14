from common import *
from scipy.stats import spearmanr
m=read('all_erv_network_metrics.tsv')
b=m[m.network.eq('B')].copy()
d=m[m.network.eq('D')].copy()
e=read('network_edges.tsv')
en='evaluable_nearby_genes'
factors=['n_window_genes',en,'detection_rate','length_bp','any_overlap']
fr=[]; strat=[]; counts=[]; cut=[];byover=[]
def partial_rank(x,y,z):
    a=pd.concat([x,y,z],axis=1).rank().to_numpy()
    design=np.column_stack([np.ones(len(a)),a[:,2:]])
    res=a[:,:2]-design@np.linalg.lstsq(design,a[:,:2],rcond=None)[0]
    return np.corrcoef(res.T)[0,1]
for net in ['B','C','D','E']+AN:
    q=m[m.eligible&m.network.eq(net)].copy()
    for y in SCORE:
        for x in factors:
            keep=q[[y]+factors].dropna()
            if keep[x].nunique()<=1 or keep[y].nunique()<=1:
                fr.append([net,y,x,len(keep),np.nan,np.nan]); continue
            fr.append([net,y,x,len(keep),spearmanr(keep[x],keep[y]).statistic,partial_rank(keep[x],keep[y],keep[[i for i in factors if i!=x]])])
    for v,t in q.groupby('any_overlap'):
        byover.append([net,int(v),len(t),t.degree.mean(),t.degree.median(),(t.degree>0).mean(),t.normalized_degree.mean(),t.weighted_degree.mean()])
    sub=q[['network',L,'position']+factors+SCORE].copy()
    sub['rate_bin']=pd.cut(sub.detection_rate,[-.001,.25,.50,.75,1],labels=['0-25%','>25-50%','>50-75%','>75-100%'])
    for field,keys in [('tested',[en]),('window',['n_window_genes']),('joint',[en,'rate_bin','any_overlap']),('exact_plus_rate',[en,'n_window_genes','rate_bin','any_overlap'])]:
        g=sub.groupby(keys,observed=True)
        sub[field+'_N']=g[L].transform('size')
        for var in SCORE:
            rounded=sub[var].round(12)
            g2=rounded.groupby([sub[k] for k in keys],observed=True)
            sub[field+'_'+var+'_rank']=g2.rank(method='min',ascending=False).astype(int)
            sub[field+'_'+var+'_end']=g2.rank(method='max',ascending=False).astype(int)
    strat.append(sub)
    s=q.groupby('degree').agg(n=(L,'size'),median_weight=('weighted_degree','median')).reset_index()
    s['network']=net;s['share']=s.n/len(q);s['at_least']=s.n[::-1].cumsum()
    counts.append(s)
    for threshold in [1,2,3,4,5,7,10]:
        v=q[q[en]>=threshold]
        cut.append([net,threshold,len(v),v.normalized_degree.eq(1).sum(),v.normalized_degree.median(),v.normalized_degree.nlargest(20).min(),TARGET[0] in set(v[L])])
save(pd.DataFrame(fr,columns=['network','metric','factor','n','spearman','partial_rank_other_four']),'connectivity_factors.tsv')
save(pd.DataFrame(byover,columns=['network','any_overlap','n','degree_mean','degree_median','connected_fraction','normalized_mean','weighted_mean']),'audit/by_overlap.tsv')
save(pd.DataFrame(cut,columns=['network','minimum_evaluable','N','perfect','median','top20_cut','chr20_in_scope']),'audit/normalization_thresholds.tsv')
st=pd.concat(strat,ignore_index=True)
save(st,'stratified_ranking.tsv')
save(st[st[L].isin(TARGET)],'target_matched_ranks.tsv')
save(pd.concat(counts),'degree_distribution.tsv')
# Separate all-evaluable ranks and a fixed intersection to isolate the change in ranking pool.
items=[L,'position','eligible',en,'rank_N']+SCORE+[v+w for v in SCORE for w in ['_rank','_rank_end']]
shift=b[items].merge(d[items],on=[L,'position'],suffixes=('_B','_D'),validate='1:1')
shift['common']=shift.eligible_B&shift.eligible_D
for v in SCORE:
    for n in ['B','D']:
        x=shift[v+'_'+n].where(shift.common)
        shift[v+'_fixed_rank_'+n]=rank(x)
        shift[v+'_fixed_end_'+n]=x.round(12).rank(ascending=False,method='max').astype('Int64')
    shift[v+'_fixed_delta']=shift[v+'_fixed_rank_D']-shift[v+'_fixed_rank_B']
    shift[v+'_delta']=shift[v+'_D']-shift[v+'_B']
save(shift,'rank_change_B_D.tsv')
assert (shift.loc[shift.common,'degree_delta']<=0).all()
base=['network',L,'position','original_blast_group','n_window_genes',en,'detection_rate','any_overlap','degree','positive_degree','negative_degree','mixed_degree','nonoverlapping_degree','normalized_degree','weighted_degree','cross_organ_edge_support','component_size','degree_rank','degree_rank_end','normalized_degree_rank','normalized_rank_min5','weighted_degree_rank','rank_N']
tops=[];groups={};extra=[]
for name,df,v in [('B_degree',b,'degree'),('B_weighted',b,'weighted_degree'),('B_normalized_min5',b[b[en]>=MIN_GENES],'normalized_degree'),('D_degree',d,'degree')]:
    t=order(df[df.eligible],v)[base].copy()
    t['selection']=name;t['display_order']=np.arange(1,len(t)+1);t['within_list_rank']=rank(t[v])
    t['list_N']=len(t)
    tops.append(t.iloc[:20])
    save(t.iloc[:20],'top20_'+name+'.tsv')
    u=t[t[v].round(12)>=round(t.iloc[19][v],12)]
    extra.append(u)
    for z in t.head(20)[L]:groups.setdefault(z,[]).append(name)
for z in TARGET:groups.setdefault(z,[]).append('target')
save(pd.concat(tops),'top20_all_lists.tsv')
save(pd.concat(extra),'audit/top20_including_cutoff_ties.tsv')
idx=list(groups.keys())
c=b[b[L].isin(idx)][base].copy()
c.insert(0,'selection',c[L].map(lambda z:'|'.join(groups[z])))
c['gene_labels']=c[L].map(e.groupby(L).label.agg('|'.join))
c['sparse_organ_hits']=c[L].map(e.groupby(L).sparse_support.sum())
for n in ['C','D','E','E_D','B_dense','B_7']:
    t=m[m.network.eq(n)][[L,'status',en,'degree','normalized_degree','weighted_degree','degree_rank','weighted_degree_rank','rank_N']].set_index(L).add_prefix(n+'_')
    c=c.join(t,on=L)
save(c,'network_candidate_comparison.tsv')
save(e[e[L].isin(idx)],'audit/candidate_ego_edges_B.tsv')
for n,q in [('B',b),('D',d)]:
    target=q.set_index(L).loc[TARGET[0]]
    q=q[q.eligible][base].copy()
    for var in SCORE:q['higher_'+var]=q[var].round(12)>round(target[var],12)
    save(q[q.higher_degree|q.higher_weighted_degree|q.higher_normalized_degree],'higher_than_chr20_'+n+'.tsv')
save(b[b.eligible].groupby([en,'degree']).size().reset_index(name='n'),'figures/source_data/C_opportunity.tsv')
save(m[(m.network=='B')&m.eligible][base],'figures/source_data/B_distributions.tsv')
save(shift[shift.common],'figures/source_data/E_fixed_ranks.tsv')
save(pd.concat(tops+[b[b[L].isin(TARGET)][base],d[d[L].isin(TARGET)][base]]),'figures/source_data/D_rankings.tsv')
save(e[e[L].isin(TARGET+list(tops[0].head(4)[L]))],'figures/source_data/G_ego_edges.tsv')
print('comparison',len(c),'candidates,',len(shift[shift.common]),'common ranks')
