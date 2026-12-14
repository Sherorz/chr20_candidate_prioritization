from style import *
from matplotlib.collections import LineCollection
from collections import defaultdict
import textwrap
ed=read('network_edges.tsv')
n=read('network_nodes.tsv').query('degree>0').set_index('node_id')
b=read('network_centrality_ranking.tsv').set_index(L)
gene=n[n.node_type=='gene']
# Bipartite components. Equal horizontal distance between layers, 8 barycentric sweeps.
def global_panel():
    fig=plt.figure(figsize=(19,22))
    heading(fig,'A','Human ERV–gene cis associations across seven organs','Network B    /    2,696 connected ERVs     ·     4,185 connected genes     ·     5,092 edges     ·     2,063 connected components')
    ax=fig.add_axes([.038,.062,.924,.881])
    nb=defaultdict(list)
    for a,g in ed[K].itertuples(index=False,name=None):nb[a].append(g);nb[g].append(a)
    rng=np.random.default_rng(SEED)
    cols=46
    levels=np.zeros(cols);pos={}
    for comp,w in n.groupby('component_id'):
        left=sorted(w[w.node_type=='ERV'].index)
        right=sorted(w[w.node_type=='gene'].index)
        rng.shuffle(left);rng.shuffle(right)
        for i in range(8):
            for source,dest in [(left,right),(right,left)]:
                order={v:j for j,v in enumerate(source)}
                dest.sort(key=lambda v:sum(order[u] for u in nb[v])/len(nb[v]))
        c=levels.argmin()
        height=max(len(left),len(right))
        for side,x in [(left,c+.19),(right,c+.81)]:
            y=levels[c]+height/2
            for j,v in enumerate(side):
                pos[v]=(x,y+(j-(len(side)-1)/2)*(height/len(side)))
        levels[c]+=height+.75
    assert set(pos)==set(n.index)
    ax.set_xlim(0,cols);ax.set_ylim(max(levels),0);ax.axis('off')
    for overlap,vals in ed.groupby('overlap'):
        seg=[(pos[a],pos[g]) for a,g in vals[K].itertuples(index=False,name=None)]
        ax.add_collection(LineCollection(seg,colors=vals.direction.map(colors),linewidths=.36+2.35*vals.weight,linestyles=(0,(2.0,1.25)) if overlap else 'solid',zorder=1))
    for tp,vals in n.groupby('node_type'):
        x,y=zip(*(pos[v] for v in vals.index))
        flag=vals.index==TARGET[0]
        ax.scatter(x,y,s=4.5+2.6*vals.degree,marker='s' if tp=='gene' else 'o',facecolor='#F0F6F8' if tp=='gene' else teal,edgecolors=np.where(flag,orange,ink),lw=np.where(flag,1.1,.4),zorder=3)
    save(n.join(pd.DataFrame.from_dict(pos,orient='index',columns=['x','y'])).reset_index(),'figures/source_data/A_coordinates.tsv')
    key(fig,.029)
    finish(fig,'A_global_network','Components are packed by size. Positions have no genomic meaning. Area increases with degree and width with edge weight. Evaluable isolates remain in GraphML. Zoom in for individual edges.')
def local(ax,loc,big=False):
    t=ed[ed[L]==loc].sort_values(G)
    deg=int(n.at[loc,'degree'])
    assert deg==len(t)
    # Common circular ego layout. Order based on stable ID, starting at 12 o’clock.
    angles=np.pi/2-2*np.pi*np.arange(deg)/deg
    ax.set_aspect('equal');ax.set_xlim(-1.83,1.83);ax.set_ylim(-1.48,1.48);ax.axis('off')
    scale=2.9 if big else 1.13
    for r,angle in zip(t.itertuples(),angles):
        x,y=np.cos(angle),np.sin(angle)
        ax.plot([0,x],[0,y],**styleedge(r,1.42 if big else 1),zorder=1)
        plot_node(ax,x,y,n.at[r.gene_id,'degree'],True,scale=scale)
        if big:
            ax.text(x*1.29,(1.40 if y>.8 else -.74),r.label,ha='center',va='center',weight='bold',fontsize=12)
            ax.text(x*1.29,(1.20 if y>.8 else -.94),f'{r.n_support}/{r.n_evaluable_organs} organs',ha='center',va='center',color=colors[r.direction],fontsize=10)
            ax.text(.60*x,.60*y,f'w = {r.weight:.3f}',bbox=dict(fc='white',ec='none',pad=1),ha='center',va='center',color=colors[r.direction],fontsize=8.5,zorder=3)
        else:
            ha='left' if x>.24 else 'right' if x<-.24 else 'center'
            txt=r.label if not r.label.startswith('ENSG') else ('ENSG…'+r.label[-6:])
            ax.text(1.14*x,1.18*y,txt,ha=ha,va='center',fontsize=8.1,weight='medium',color=ink)
    plot_node(ax,0,0,deg,False,loc==TARGET[0],scale)
    if big:ax.text(0,-.255,'chr20',ha='center',fontsize=10,weight='bold')
def focus():
    fig=plt.figure(figsize=(13.6,7.2))
    heading(fig,'F','Three genes form the local chr20 network','hg38 chr20:467862–472902   /   Network B   ·   all libraries   ·   age-adjusted associations   ·   one step from the focal ERV')
    ax=fig.add_axes([.002,.26,.417,.535]);local(ax,TARGET[0],True)
    fig.text(.043,.811,'Local connections',weight='bold',fontsize=12)
    fig.text(.043,.266,'CSNK2A1 shares 405 bp with the ERV.\nY_RNA lacks a mapped expression value.',color=mute,fontsize=10,linespacing=1.5)
    src=read('audit/targets_all_organ_tests.tsv')
    src=src[src[L]==TARGET[0]].copy()
    cond=read('audit/targets_adjustment.tsv')
    cond=cond[(cond[L]==TARGET[0])&(cond.cohort=='known_donors')]
    u=src[['gene_symbol',O,'partial_rho','partial_fdr','test_evaluable','n_organ_samples']].rename(columns={'partial_rho':'rho','partial_fdr':'fdr','n_organ_samples':'n'}).copy()
    u['model']='M1_all_libraries';u['retained']=passing(u.rho,u.fdr)
    v=cond[['gene_symbol',O,'M2_rho','M2_fdr','M2_status','change','n_cohort']].rename(columns={'M2_rho':'rho','M2_fdr':'fdr','n_cohort':'n'}).copy()
    v['model']='M2_known_donors';v['test_evaluable']=v.M2_status.eq('ok');v['retained']=v.change.eq('Retained')
    save(pd.concat([u,v]),'figures/source_data/F_organ_evidence.tsv')
    for df,order,y,head in [(u,['CSNK2A1','TBC1D20','RBCK1','Y_RNA'],.54,'B    Age only   /   all libraries'),(v,['TBC1D20','RBCK1'],.276,'E    Age and CSNK2A1   /   known donors')]:
        hh=.055*len(order)
        ax=fig.add_axes([.519,y,.448,hh])
        ax.set_ylim(len(order)-.5,-.5);ax.set_xlim(-.5,6.5)
        fig.text(.431,y+hh+.051,head,weight='bold',fontsize=12)
        for i,lab in enumerate(order):
            for j,o in enumerate(ORG):
                r=df[(df.organ==o)&(df.gene_symbol==lab)].iloc[0]
                val=r.rho
                color=colors['positive'] if val>0 else colors['negative']
                face=mpl.colors.to_rgba(color,abs(val)*.49) if np.isfinite(val) else '#E8EEF0'
                ax.add_patch(patches.Rectangle((j-.49,i-.48),.98,.96,facecolor=face,edgecolor='white',lw=.5))
                s=f'{val:+.2f}'+('*' if r.retained else '') if np.isfinite(val) else 'NA'
                ax.text(j,i,s,ha='center',va='center',fontsize=9.5,color=ink if r.retained else mute,weight='bold' if r.retained else 'normal')
        ax.set_xticks(range(7),['Brain','Cereb.','Heart','Kidney','Liver','Ovary','Testis'],fontsize=9)
        ax.set_yticks(range(len(order)),order,fontsize=9.5)
        ax.tick_params(length=0,pad=6);ax.xaxis.tick_top()
        for sp in ax.spines.values():sp.set_visible(False)
    fig.text(.431,.215,'*  Passes the network rule. Values are partial Spearman correlations.',fontsize=9.5,color=mute)
    key(fig,.102)
    finish(fig,'F_chr20_ego','Node area reflects full-network degree. Edge width encodes weight w. E requires same-direction significance before and after adjustment within the tested host subset.')
def comparison():
    fig,axes=plt.subplots(2,3,figsize=(16.3,10.1))
    fig.subplots_adjust(left=.02,right=.98,top=.817,bottom=.142,wspace=.022,hspace=.32)
    heading(fig,'G','Local networks of the two focal ERVs and four degree leaders','Network B   /   All significant first neighbors are shown for every ERV. The four comparison loci are selected by degree, then weight.')
    ids=TARGET+list(b.index[:4])
    for i,(ax,z) in enumerate(zip(axes.flat,ids)):
        local(ax,z)
        r=b.loc[z]
        ax.text(.5,1.078,r.position,ha='center',transform=ax.transAxes,fontsize=12.3,weight='bold')
        ax.text(.5,.992,f'Degree {r.degree:.0f} of {r.evaluable_nearby_genes:.0f} evaluable   ·   Weight {r.weighted_degree:.3f}',transform=ax.transAxes,ha='center',fontsize=10,color=mute)
    key(fig,.059)
    finish(fig,'G_ego_comparison','All panels use the same radius and node scale. Area increases with full-network degree and width with edge weight. Shortened Ensembl IDs are expanded in the data table.')
if __name__=='__main__':
    focus();comparison();global_panel()
