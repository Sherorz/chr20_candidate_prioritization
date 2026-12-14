from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LogNorm
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'pdf.fonttype':42,'savefig.dpi':300})
blue='#286A82'; purple='#77638C'; amber='#BE671B'; gray='#79848A'; ink='#233842'
colors=[gray,blue,amber]
dest='figures/source_data/'
def finish(fig,name):
    fig.savefig(OUT/'figures'/(name+'.pdf'),bbox_inches='tight',pad_inches=.12)
    fig.savefig(OUT/'figures'/(name+'.png'),bbox_inches='tight',pad_inches=.12,facecolor='white')
    plt.close(fig)
def head(fig,title):
    fig.suptitle(title,fontsize=13,fontweight='semibold',color=ink)
def fmt(n):return f'{n:,.0f}'
t=read(OUT/'chr20_three_variable_associations.tsv').query("cohort=='known_donors'")
d=read(OUT/'all_adjusted_nonoverlapping_pairs.tsv',usecols=['cohort','organ','locus_id','gene_id','M1_rho','M2_rho','M2_fdr','delta_abs_rho','change']).query("cohort=='known_donors' and M2_rho==M2_rho")
r=read(OUT/'adjusted_pair_ranking.tsv',usecols=['cohort','organ','locus_id','gene_id','comparison','rho','rank','N','percentile']).query("cohort=='known_donors' and organ=='kidney'")
a=t[t.model.isin(['M0','M1'])];save(a,dest+'A_trio.tsv')
fig,axes=plt.subplots(1,2,figsize=(8.6,4.1),layout='constrained',sharey=True)
for ax,md,lab in zip(axes,['M0','M1'],['Unadjusted','Adjusted for age']):
    order=['ERV–CSNK2A1','ERV–TBC1D20','CSNK2A1–TBC1D20']
    values=a[a.model==md].pivot(index='organ',columns='relation',values='rho').loc[ORG,order]
    im=ax.imshow(values,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
    for i in range(7):
        for j in range(3):
            val=values.iat[i,j];ax.text(j,i,f'{val:.2f}',ha='center',va='center',color='white' if abs(val)>.6 else ink)
    ax.set(yticks=range(7),yticklabels=[x.title() for x in ORG],xticks=range(3),xticklabels=['ERV /\nCSNK2A1','ERV /\nTBC1D20','CSNK2A1 /\nTBC1D20'],title=lab)
fig.colorbar(im,ax=axes,label='Rank correlation',shrink=.8);head(fig,'Pairwise expression correlations in verified donors')
finish(fig,'A_three_variable_heatmap')
s=read(OUT/(dest+'B_sample_TPM.tsv'));s=s[s.organ=='kidney']
fig,axes=plt.subplots(1,3,figsize=(9.7,3.6),layout='constrained')
for ax,(x,y) in zip(axes,[('ERV','CSNK2A1'),('ERV','TBC1D20'),('CSNK2A1','TBC1D20')]):
    for known,col,marker in [(True,blue,'o'),(False,amber,'^')]:
        u=s[s.individual_known==known];ax.scatter(np.log1p(u[x]),np.log1p(u[y]),color=col,s=30,alpha=.84,marker=marker,edgecolor='white',lw=.35)
    q=t[(t.organ=='kidney')&(t.model=='M0')&(t.relation==x+'–'+y)].iloc[0]
    ax.set(xlabel=x+'  ·  log(1 + TPM)',ylabel=y+'  ·  log(1 + TPM)',title=f'Known-donor ρ = {q.rho:.2f}')
fig.legend(handles=[Line2D([],[],marker='o',ls='',color=blue,label='Verified prenatal donor (27)'),Line2D([],[],marker='^',ls='',color=amber,label='Postnatal library, donor ID missing (9)')],loc='outside lower center',ncol=2,frameon=False)
head(fig,'Three expression measurements in human kidney');finish(fig,'B_kidney_expression')
a=t[t.relation=='ERV–TBC1D20'];save(a,dest+'C_models.tsv')
fig,ax=plt.subplots(figsize=(7.4,4.7),layout='constrained')
for j,md in enumerate(['M0','M1','M2']):
    u=a[a.model==md].set_index('organ').loc[ORG]
    yy=np.arange(7)+(j-1)*.21
    ax.hlines(yy,u.ci_low,u.ci_high,color=colors[j],lw=1.15)
    ax.scatter(u.rho,yy,s=23,color=colors[j],label=['M0  Unadjusted','M1  Age','M2  Age + CSNK2A1'][j],zorder=3)
ax.axvline(0,lw=.8,color='0.6');ax.set(yticks=np.arange(7),yticklabels=[i.title() for i in ORG],xlim=(-1,1),xlabel='Rank correlation with 95% paired bootstrap interval')
ax.invert_yaxis();ax.legend(loc='lower center',bbox_to_anchor=(.5,-.27),frameon=False,ncol=3);head(fig,'ERV–TBC1D20 across adjustment models');finish(fig,'C_models_by_organ')
save(d,dest+'D_M1_vs_M2.tsv.gz')
fig,axes=plt.subplots(2,4,figsize=(10,5.7),layout='constrained',sharex=True,sharey=True)
for ax,org in zip(axes.flat,ORG):
    a=d[d.organ==org];ax.scatter(a.M1_rho,a.M2_rho,s=5,alpha=.18,color=blue,rasterized=True,linewidths=0)
    v=a[(a.locus_id==T)&(a.gene_id==G)].iloc[0]
    ax.plot([-1,1],[-1,1],color='0.55',lw=.7,ls='--');ax.scatter(v.M1_rho,v.M2_rho,s=68,marker='*',c=amber,edgecolors=ink,lw=.4,zorder=5)
    ax.set(title=f'{org.title()}  ·  n = {fmt(len(a))}',xlim=(-1,1),ylim=(-1,1),aspect='equal',xticks=[-1,0,1],yticks=[-1,0,1])
axes.flat[-1].axis('off');axes.flat[-1].legend(handles=[Line2D([],[],ls='',marker='*',color=amber,label='chr20–TBC1D20'),Line2D([],[],ls='--',color='0.55',label='Equal effects')],loc='center',frameon=False)
fig.supxlabel('Age-adjusted correlation (M1)',fontsize=10);fig.supylabel('Age- and host-adjusted correlation (M2)',fontsize=10)
head(fig,'Host adjustment across all estimable shared-host pairs');finish(fig,'D_shared_pairs')
fig,ax=plt.subplots(figsize=(7,4.3),layout='constrained')
bins=np.linspace(-1,1,61);hist=[]
for i,org in enumerate(ORG):
    a=d[d.organ==org];n,_=np.histogram(a.delta_abs_rho,bins);frac=n/len(a);yy=(len(ORG)-1)-i
    ax.fill_between((bins[:-1]+bins[1:])/2,yy,yy+frac*3.5,color=blue,alpha=.65,linewidth=0)
    v=a[(a.locus_id==T)&(a.gene_id==G)].iloc[0]
    ax.scatter(v.delta_abs_rho,yy+.08,marker='v',s=32,color=amber,edgecolors='white',lw=.45,zorder=5)
    hist.extend(dict(organ=org,left=l,right=r,count=h,fraction=f,target_delta=v.delta_abs_rho) for l,r,h,f in zip(bins[:-1],bins[1:],n,frac))
ax.axvline(0,ls=':',color=ink,lw=.8);ax.set(yticks=np.arange(7),yticklabels=[i.title() for i in ORG[::-1]],xlim=(-1,1),xlabel='Change in absolute rank correlation, |M2| − |M1|')
ax.legend(handles=[Line2D([],[],ls='',marker='v',color=amber,label='chr20–TBC1D20')],frameon=False,loc='upper right')
head(fig,'Distribution of effect changes within each organ');save(pd.DataFrame(hist),dest+'E_effect_distribution.tsv');finish(fig,'E_effect_change')
fig,axes=plt.subplots(2,2,figsize=(8,5.7),layout='constrained',sharey=True)
s=r[r.comparison.isin(['all_adaptive','shared','terminal_UTR','strict'])];save(s,dest+'F_kidney_rank.tsv.gz')
for ax,(key,lab) in zip(axes.flat,[('all_adaptive','All non-overlapping · M1/M2'),('shared','Exonic or UTR host · M2'),('terminal_UTR','Supported LTR in 3′ UTR · M2'),('strict','Strict structural comparators · M2')]):
    u=s[s.comparison==key].sort_values('rank');v=u[(u.locus_id==T)&(u.gene_id==G)].iloc[0]
    ax.plot(u['rank'],u.rho.abs(),c=blue,lw=1.5);ax.scatter(v['rank'],abs(v.rho),c=amber,s=55,zorder=5,marker='*')
    ax.text(.98,.90,f'chr20: {fmt(v["rank"])} / {fmt(v.N)}',ha='right',va='top',color=ink,transform=ax.transAxes)
    ax.set(title=lab,ylim=(0,1));ax.xaxis.set_major_locator(MaxNLocator(4,integer=True))
fig.supxlabel('Pair rank within comparison set',fontsize=10);fig.supylabel('Absolute rank correlation',fontsize=10)
head(fig,'Kidney rank depends on the comparison set');finish(fig,'F_kidney_rank')
u=read(OUT/'audit/kidney_stronger_comparators.tsv').query('shown_G==True').sort_values('M2_rho',ascending=False)
save(u,dest+'G_kidney_examples.tsv')
fig,ax=plt.subplots(figsize=(8,3.9),layout='constrained')
for j,model in enumerate(['M1','M2']):
    y=np.arange(len(u))+(j-.5)*.24;ax.hlines(y,u[model+'_ci_low'],u[model+'_ci_high'],color=colors[1+j],lw=1.6)
    ax.scatter(u[model+'_rho'],y,color=colors[1+j],s=30,label=['M1  Age','M2  Age + host'][j])
labels=[f'chr{v.chrom}:{int(v.erv_start):,}–{int(v.erv_end):,}\n{v.gene_label}' for v in u.itertuples()]
ax.set(xlim=(0,1),yticks=np.arange(len(u)),yticklabels=labels,xlabel='Rank correlation with approximate 95% interval')
ax.invert_yaxis();ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,-.33),ncol=2);head(fig,'Kidney associations compared on the same 27 donors');finish(fig,'G_kidney_forest')

