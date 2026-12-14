"""Publication-size vector panels and matching numeric source data."""
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import pandas as pd
import numpy as np
figdir=OUT/'figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.labelcolor':'#25323a','axes.titleweight':'bold','pdf.fonttype':42,'savefig.dpi':220})
teal='#116d73';gold='#edaa46';wine='#ac3c52';slate='#536b86';grey='#dadfe1';dark='#26343f'
def read(name):return pd.read_csv(OUT/name,sep='\t',low_memory=False)
def source(name,d):d.to_csv(figdir/'source_data'/name,index=False,sep='\t',na_rep='NA')
def finish(fig,name):
    for ext in ('pdf','png'):fig.savefig(figdir/(name+'.'+ext),bbox_inches='tight',facecolor='white')
    plt.close(fig)
def header(fig,title,note):
    fig.suptitle(title,x=.02,y=.986,ha='left',fontweight='bold',fontsize=15)
    fig.text(.02,.986-.34/fig.get_figheight(),note,va='top',ha='left',fontsize=9,color='#485764')
def rect(ax,a,b,y,h,color,**kw):
    ax.add_patch(Rectangle((a,y-h/2),b-a+1,h,facecolor=color,**kw))
def fmtaxis(ax):
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter('{x:,.0f}'))
    ax.tick_params(axis='x',labelsize=9);ax.spines['left'].set_visible(False);ax.set_yticks([])
whole=read('human_erv_genomic_context.tsv');terms=read('human_ltr_genomic_context.tsv');stats=read('audit/locus_cis_metrics.tsv')
s=read('erv_structure_evidence.tsv').set_index('locus_id');target=s.loc[TARGET]
h=read('audit/terminal_utr_hosts.tsv');dom=read('audit/protein_domains.tsv');counts=read('structural_candidate_counts.tsv')
classes=['intergenic','intron','boundary','CDS','UTR3','UTR5','exon','promoter','genic_other','unknown']
labels={'intergenic':'Intergenic','intron':'Intronic','boundary':'Gene boundary','CDS':'Coding sequence','UTR3':'3′ UTR','UTR5':'5′ UTR','exon':'Other exon','promoter':'Promoter-proximal','genic_other':'Other genic','unknown':'Unknown'}
agg=whole.groupby(['view','exclusive_class']).size().rename('n').reset_index()
source('A_position_counts.tsv',agg)
ordered=[c for c in classes if c in set(agg.exclusive_class)]
fig,ax=plt.subplots(figsize=(8.5,5.1));fig.subplots_adjust(left=.23,top=.81,bottom=.12)
for j,(view,col) in enumerate([('all',teal),('primary',gold)]):
    v=agg[agg.view==view].set_index('exclusive_class').n.reindex(ordered,fill_value=0)
    yy=np.arange(len(v))+(j-.5)*.35;ax.barh(yy,v,height=.32,color=col,label=view.title())
    for y,n in zip(yy,v):ax.text(n+24,y,f'{n:,}',va='center',fontsize=7)
ax.set_yticks(range(len(ordered)),[labels[x] for x in ordered]);ax.invert_yaxis();ax.set_xlabel('Original loci');ax.margins(x=.14);ax.legend(frameon=False,loc='lower right')
header(fig,'A   Genomic position of the full interval','One category per locus in each transcript view. Both views include all 7,586 loci.')
finish(fig,'A_genomic_positions')
features=['CDS','UTR3','UTR5','exon','intron','promoter','gene']
data=[]
for (view,region),d in pd.concat([whole,terms]).groupby(['view','biological_region']):
    for ft in features:
        ds=d[ft+'_bp'].dropna();data.append(dict(view=view,region=region,feature=ft,n=len(ds),overlap=(ds>0).sum(),pct=100*(ds>0).mean()))
hm=pd.DataFrame(data);source('B_feature_overlap.tsv',hm)
fig,ax=plt.subplots(figsize=(9,4));fig.subplots_adjust(left=.25,top=.80,bottom=.17)
mat=np.array([[hm[(hm.view==v)&(hm.region==r)&(hm.feature==f)].pct.iloc[0] for f in features] for v in ['all','primary'] for r in ['whole','5prime','3prime']])
im=ax.imshow(mat,cmap='BuGn',aspect='auto',vmin=0,vmax=65)
for (i,j),x in np.ndenumerate(mat):ax.text(j,i,f'{x:.1f}%',ha='center',va='center',color='white' if x>38 else dark,fontsize=9)
ax.set_xticks(range(7),['CDS','3′ UTR','5′ UTR','Exon','Intron','TSS ±2 kb','Gene']);ax.set_yticks(range(6),[v+' · '+r for v in ['All','Primary'] for r in ['Whole ERV','5′ LTR','3′ LTR']]);ax.axhline(2.5,c='white',lw=3)
header(fig,'B   Overlap with host features','Percentage of evaluable intervals with any overlap. A region can occupy several columns.')
finish(fig,'B_functional_overlap')
d=counts[(counts.view=='all')&(counts.definition=='supported_ends')&counts.level.isin(['S1','S2','S3','S4','S5'])]
source('C_nested_sets.tsv',d)
fig,(ax,bx)=plt.subplots(1,2,figsize=(9.2,4.4),gridspec_kw={'width_ratios':[1.05,1.4]});fig.subplots_adjust(top=.77,left=.08,right=.94,bottom=.16,wspace=.28)
for x,n in enumerate(d['pass']):ax.bar(x,n,color=teal);ax.text(x,n*1.08,str(n),ha='center',fontsize=10)
ax.set_yscale('log');ax.set_ylim(.8,max(d['pass'])*2.8);ax.set_xticks(range(5),d.level);ax.set_ylabel('Loci passing (log scale)');ax.set_title('Nested sets',fontsize=11)
prev=np.zeros(5)
for cls,col in [('pass',teal),('unknown',gold),('fail',grey)]:
    bx.barh(range(5),d[cls],left=prev,color=col,label=cls.title());prev+=d[cls].to_numpy()
bx.set_yticks(range(5),d.level);bx.invert_yaxis();bx.set_xlabel('All catalog loci');bx.legend(frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.50,-.15),ncol=3)
header(fig,'C   The 3′ UTR boundary analysis','S1 = both ends supported. S2 = UTR overlap. S3 = gene boundary. S4 = no CDS. S5 = non-overlapping cis partner.')
finish(fig,'C_nested_candidates')
d=terms[(terms.view=='all')&(terms.UTR3_bp>0)].copy();d['S1']=d.locus_id.map(s.S1)
source('D_positive_ends.tsv',d[['locus_id','region','length_bp','UTR3_bp','UTR3_fraction','S1']])
fig,ax=plt.subplots(figsize=(8,4));fig.subplots_adjust(top=.78,left=.09,bottom=.15)
bins=np.linspace(0,1,21)
ax.hist(d.UTR3_fraction,bins=bins,color=grey,label=f'All positive predicted ends (n={len(d)})')
ax.hist(d.loc[d.S1=='pass','UTR3_fraction'],bins=bins,color=teal,label=f'Ends from S1 loci (n={(d.S1=="pass").sum()})')
frac=d.loc[(d.locus_id==TARGET)&(d.region=='right'),'UTR3_fraction'].iloc[0]
ax.axvline(frac,color=wine,ls='--',lw=2);ax.text(frac-.013,ax.get_ylim()[1]*.81,f'chr20\n{frac:.1%}',ha='right',color=wine,fontweight='bold')
ax.legend(frameon=False,loc='upper left',fontsize=8);ax.set_xlabel('Fraction of terminal LTR overlapping a 3′ UTR');ax.set_ylabel('Predicted ends');ax.set_xlim(0,1.01)
header(fig,'D   How much of each terminal LTR overlaps a 3′ UTR?','All-transcript union. Ends with zero overlap or unavailable annotation are outside this distribution.')
finish(fig,'D_UTR_fraction')
d=stats[stats.any_evaluated_genes>0].copy()
source('E_position_cis.tsv',d[['locus_id','exclusive_class','any_median_abs_rho_all_tests','nonoverlap_median_abs_rho_all_tests','any_best_support','nonoverlap_best_support']])
order=[v for v in ordered if v in set(d.exclusive_class)]
fig,axes=plt.subplots(1,2,figsize=(10,5),sharey=True);fig.subplots_adjust(left=.21,right=.95,top=.81,bottom=.16)
for ax,val,xlabel in zip(axes,['median_abs_rho_all_tests','best_support'],['Median |partial ρ| per locus','Same-direction significant organs\nfor the best pair']):
    for j,(pref,col) in enumerate([('any',slate),('nonoverlap',gold)]):
        arrays=[d.loc[d.exclusive_class==c,pref+'_'+val].dropna() for c in order]
        ax.boxplot(arrays,positions=np.arange(len(order))+(j-.5)*.32,widths=.28,vert=False,showfliers=False,patch_artist=True,
            boxprops=dict(facecolor=col,edgecolor=col),medianprops=dict(color='black'),whiskerprops=dict(color=col),capprops=dict(color=col))
    ax.set_xlabel(xlabel);ax.grid(axis='x',alpha=.15)
axes[0].set_yticks(range(len(order)),[f'{labels[c]}  ({sum(d.exclusive_class==c)})' for c in order]);axes[0].invert_yaxis()
axes[1].legend(handles=[Patch(color=slate,label='All genes'),Patch(color=gold,label='Non-overlapping')],frameon=False,fontsize=8,loc='lower right')
header(fig,'E   cis associations by genomic position','Each locus contributes once per analysis. Labels give the number with at least one evaluable pair (all genes).')
finish(fig,'E_position_cis')
# Comparable diagrams, all in genomic left-to-right orientation and on a common fractional scale.
candidate=read('chr20_structural_comparators.tsv')
show=candidate[candidate.shown_F].copy();show['key']=(show.locus_id!=TARGET).astype(int);show=show.sort_values(['key','selection_order','nonoverlap_best_pair_rank'])
source('F_selected_loci.tsv',show);tracks=[]
fig,axes=plt.subplots(len(show),1,figsize=(10.2,1.00*len(show)+1.65),squeeze=False);fig.subplots_adjust(left=.32,right=.96,top=.84,bottom=.09,hspace=.26)
for ax,rr in zip(axes.flat,show.itertuples()):
    k=rr.locus_id;z=s.loc[k];size=z.length_bp
    def interval(a,b,y,ht,color,feature):
        ax.add_patch(Rectangle(((a-z.start)/size,y-ht/2),(b-a+1)/size,ht,facecolor=color))
        tracks.append(dict(locus_id=k,feature=feature,start=a,end=b))
    interval(z.start,z.end,.65,.13,grey,'original interval')
    for side in ['left','right']:interval(z[side+'_start'],z[side+'_end'],.65,.32,gold,side+' LTR')
    for dd in dom[dom.locus_id==k].itertuples():interval(dd.start,dd.end,.65,.21,slate,dd.model)
    host=h[(h.locus_id==k)&(h.view=='all')]
    for hr in host.itertuples():
        interval(max(z.start,hr.gene_start),min(z.end,hr.gene_end),.21,.08,'#8c9e93',hr.symbol+' span')
        for uv in hr.utr3_intervals.split('|'):
            a,b=map(int,uv.split('-'));interval(a,b,.21,.18,teal,hr.symbol+' UTR3')
    ax.text(0,1.02,f'{size:,} bp  ·  '+', '.join(sorted(set(host.symbol))),fontsize=8,color=dark)
    ax.text(-.02,.52,f'chr{rr.chrom}:{z.start:,}–{z.end:,}\nERV strand {z.strand}',ha='right',va='center',fontsize=9,color=wine if k==TARGET else dark)
    ax.set(xlim=(0,1),ylim=(-.03,1.27));ax.axis('off')
fig.legend(handles=[Patch(color=gold,label='Predicted LTR'),Patch(color=slate,label='Domain hit'),Patch(color='#8c9e93',label='Host span'),Patch(color=teal,label='3′ UTR overlap')],loc='lower center',ncol=4,frameon=False,fontsize=9)
header(fig,'F   chr20 and structurally comparable loci','Each row is scaled to its own full length. All displayed loci share the negative-strand 5′ LTR / host 3′ boundary.')
source('F_feature_intervals.tsv',pd.DataFrame(tracks));finish(fig,'F_comparator_structures')
# Three nested physical scales retain exon positions, protein-domain coordinates and the 63-bp segment.
g=read('figures/source_data/G_primary_transcript_tracks.tsv');z=target
d=dom[dom.locus_id==TARGET].copy();source('G_original_domains.tsv',d)
ht=h[(h.locus_id==TARGET)&(h.view=='primary')&(h.side=='right')].iloc[0]
u,v=map(int,ht.utr3_intervals.split('-'));ts=int(z.tsd_max_bp)
source('G_locus_features.tsv',pd.DataFrame([dict(feature=ft,start=x,end=y) for ft,x,y in [('left_3prime_LTR',z.start,z.left_end),('internal',z.left_end+1,z.right_start-1),('right_5prime_LTR_experimental',z.right_start,z.end),('UTR_overlap',u,v),('left_TSD',z.start-ts,z.start-1),('right_TSD',z.end+1,z.end+ts)]]))
fig,(a,b,c)=plt.subplots(3,1,figsize=(11,7.4));fig.subplots_adjust(top=.85,bottom=.085,left=.16,right=.96,hspace=.86)
header(fig,'G   The chr20 LTR crosses the CSNK2A1 3′ boundary','GRCh38.p14   ·   Ensembl 112 MANE transcripts   ·   Reference coordinates increase from left to right')
for name in ['TBC1D20','CSNK2A1']:
    tx=g[(g.gene==name)&(g.feature=='transcript')].iloc[0]
    a.hlines(.55,tx.start,tx.end,color=teal,linewidth=1)
    for ex in g[(g.gene==name)&(g.feature=='exon')].itertuples():rect(a,ex.start,ex.end,.55,.22,teal)
    arrowx=np.linspace(tx.start,tx.end,9)[1:-1];a.plot(arrowx,[.55]*len(arrowx),'<',color=teal,ms=4)
    a.text((tx.start+tx.end)/2,.86,name+'  (−)',ha='center',fontsize=11)
rect(a,z.start,z.end,.16,.18,gold);a.text(z.start,.0,'ERV',ha='center',va='top',fontsize=8)
a.set(xlim=(432000,546000),ylim=(-.3,1.25));a.set_title('Host genes and the full ERV',loc='left',fontsize=11);fmtaxis(a)
rect(b,z.start,z.end,.8,.12,grey)
for x,y in [(z.start,z.left_end),(z.right_start,z.end)]:rect(b,x,y,.8,.29,gold)
for x,y,l in [(z.start,z.left_end,'3′ LTR'),(z.right_start,z.end,'5′ LTR')]:b.text((x+y)/2,1.03,l,ha='center',fontsize=9)
for dd in d.itertuples():rect(b,dd.start,dd.end,.43,.20,slate if 'Gag' not in dd.model else '#93659c')
b.text(z.start-.02*z.length_bp,.43,'Domains',ha='right',va='center',fontsize=9)
b.text((z.left_end+z.right_start)/2,1.06,'←  ERV  (5,041 bp)',ha='center',fontsize=10);b.text(z.start+.44*z.length_bp,.16,'pol-like fragments',ha='center',fontsize=8,color=slate);b.text(z.end-.17*z.length_bp,.16,'gag-like',ha='center',fontsize=8,color='#805686')
for x in [z.start-ts/2,z.end+ts/2]:b.plot([x],[.81],marker='|',markersize=20,color=wine,markeredgewidth=2.4)
b.text(.5,-.48,f'External TSD on both sides: {z.tsd_plus} (+) / {z.tsd_revcomp} (−), {ts} bp each',transform=b.transAxes,ha='center',fontsize=9,color=wine)
b.set(xlim=(z.start-120,z.end+120),ylim=(-.04,1.35));b.set_title('Original LTRdigest boundaries and domain hits',loc='left',fontsize=11);fmtaxis(b)
rect(c,z.right_start,z.end,.77,.32,gold);rect(c,u,v,.77,.32,teal)
c.text((z.right_start+u-1)/2,.77,f'{u-z.right_start} bp',ha='center',va='center',fontsize=9)
c.text((u+v)/2,.77,f'{v-u+1} bp within CSNK2A1 3′ UTR',ha='center',va='center',color='white',fontsize=10)
c.plot([z.right_start,z.right_start,z.end,z.end],[.34,.23,.23,.34],c=wine);c.text((z.right_start+z.end)/2,.08,f'Experimental fragment · {z.right_length} bp',ha='center',va='center',color=wine,fontsize=10)
c.axvline(u,ls=':',c=teal,lw=1);c.set_xticks([z.right_start,u,z.end]);c.set(xlim=(z.right_start-22,z.end+22),ylim=(-.12,1.11));fmtaxis(c)
c.set_title('Right 5′ LTR (LTR22E) and the host UTR',loc='left',fontsize=11);c.set_xlabel('chr20 position (bp, 1-based closed)')
finish(fig,'G_chr20_genomic_structure')
