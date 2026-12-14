from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator, FuncFormatter
from matplotlib.lines import Line2D
ink='#15324A';mut='#526B7E';grid='#DBE5E9';soft='#EEF4F6';teal='#0A7779';orange='#B64C1A';gray='#DCE1E6';blue='#395F95';purple='#87549C'
colors=['#33ABC1','#ABD7EC','#F59B7B','#FCC41E','#81B21F','#8D73BA','#ED8828']
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'font.size':10,'axes.edgecolor':grid,'axes.spines.top':False,'axes.spines.right':False,'axes.titlelocation':'left','axes.titleweight':'bold','xtick.color':mut,'ytick.color':mut,'pdf.fonttype':42,'ps.fonttype':42,'axes.axisbelow':True,'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':6,'ytick.major.pad':5})
def start(letter,title,subtitle,size):
 f=plt.figure(figsize=size)
 f.text(.038,1-.4/size[1],letter+'    '+title,weight='bold',size=17,va='center')
 f.text(.038,1-.78/size[1],subtitle,size=10.4,color=mut,va='center')
 return f
def finish(fig,name,foot):
 fig.text(.038,.27/fig.get_figheight(),foot,va='center',color=mut,size=9.3)
 fig.savefig('figures/'+name+'.pdf',metadata={'CreationDate':None})
 fig.savefig('figures/'+name+'.png',dpi=250)
 plt.close(fig)
d=read('all_erv_developmental_metrics.tsv'); r=read('organ_specific_dynamic_ranking.tsv')
m=read('final_candidate_comparison.tsv').set_index('erv_id')
v=d[d.gam_eligible];s=read('audit/organ_summary.tsv').set_index('organ')
f=start('A','Developmental amplitude across human ERV loci','Primary GAM fits only. Each point distribution represents one organ. The dashed line marks the amplitude criterion.',(11.7,6.1))
ax=f.add_axes([.145,.16,.665,.63]);ax.grid(axis='x',color=grid,lw=.6)
for j,o in enumerate(orgs):
 x=v[v.organ==o].robust_amplitude
 violin=ax.violinplot(x,positions=[j],vert=False,widths=.8,showextrema=False,points=150)
 for item in violin['bodies']:item.set_facecolor(colors[j]);item.set_edgecolor('none');item.set_alpha(.94)
 q=x.quantile([.25,.5,.75]).values
 ax.plot(q[[0,2]],[j,j],lw=3,color=ink,solid_capstyle='round')
 ax.scatter(q[1],j,c='white',edgecolor=ink,lw=1.25,s=37,zorder=4)
 ax.text(1.03,j,f'{len(x):,}',va='center',transform=ax.get_yaxis_transform())
 ax.text(1.15,j,f'{q[1]:.2f}',va='center',transform=ax.get_yaxis_transform())
ax.text(1.03,1.03,'Eligible',transform=ax.transAxes,weight='bold');ax.text(1.15,1.03,'Median',transform=ax.transAxes,weight='bold')
ax.axvline(1,color=mut,lw=1,ls='--');ax.set(xlim=(0,9.4),ylim=(6.6,-.6),yticks=range(7),yticklabels=[o.title() for o in orgs],xlabel='Fitted P95 − P5 on the log₂(TPM + 0.1) scale')
finish(f,'A_amplitude','White dots and bars show medians and interquartile ranges. The chr20 locus did not meet the expression criteria in any organ.')
f=start('B','Age association and fitted effect size','Primary calls require BH FDR ≤ 0.05 and amplitude ≥ 1. Counts above each panel show dynamic / eligible loci.',(13.2,7.25))
axs=f.subplots(2,4);f.subplots_adjust(left=.071,right=.97,top=.789,bottom=.166,wspace=.28,hspace=.49)
for k,o in enumerate(orgs):
 ax=axs.flat[k];z=v[v.organ==o].sort_values('dynamic_primary');x=z.robust_amplitude;y=-np.log10(np.maximum(z.gam_fdr,1e-12))
 ax.grid(axis='y',color=grid,lw=.52);ax.scatter(x,y,c=np.where(z.dynamic_primary.eq(True),teal,'#B2C1CB'),s=7,alpha=.56,lw=0,rasterized=True)
 ax.axvline(1,color=orange,lw=.85,ls='--');ax.axhline(-np.log10(.05),color=orange,lw=.85,ls='--')
 ax.set(xticks=[0,3,6,9],xlim=(-.2,9.4),yticks=[0,3,6,9,12],ylim=(-.35,12.6))
 ax.set_title(f'{o.title()}   {s.loc[o,"dynamic"]:,} / {len(z):,}',fontsize=11)
 if k%4==0:ax.set_ylabel('−log₁₀(FDR)')
ax=axs.flat[7];ax.axis('off')
for j,(t,lab) in enumerate([('10,107','eligible locus–organ tests'),('3,952','primary dynamic calls'),('2,837','stable across thresholds')]):
 ax.text(.04,.86-j*.33,t,size=17,weight='bold',color=teal,transform=ax.transAxes);ax.text(.04,.74-j*.33,lab,color=mut,transform=ax.transAxes)
f.text(.5,.079,'Fitted P95 − P5 on the log₂(TPM + 0.1) scale',ha='center')
finish(f,'B_GAM','Teal marks primary calls. For display, FDR values ≤ 10⁻¹² are shown at 12. Unmodified values are retained in the source table.')
ss=read('source_data/samples.tsv'); cv=read('source_data/curves.tsv')
ss['z']=np.nan;cv['z']=np.nan
for (w,o),q in ss.groupby(['feature','organ']):
 x=q[q.A_sample].TPM
 ss.loc[q.index,'z']=(q.TPM-x.mean())/x.std()
 ii=(cv.feature==w)&(cv.organ==o);cv.loc[ii,'z']=(cv.loc[ii,'fitted_tpm']-x.mean())/x.std()
save(ss,'source_data/plot_samples.tsv');save(cv,'source_data/plot_curves.tsv')
def trajectory(ax,w,o,cl,standard=False,zoom=False,log=False):
 x=ss[(ss.feature==w)&(ss.organ==o)]; y=cv[(cv.feature==w)&(cv.organ==o)&(cv.model=='A')];fit=y.z if standard else y.fitted_tpm
 ax.grid(axis='y',color=grid,lw=.6)
 if standard: ax.axhline(0,c=mut,ls=':',lw=.8)
 if log:
  ax.set_xscale('log')
  ticks=[t for t in (30,60,100,300,1000,3000,10000) if min(x.age_dpc)*.92<t<max(x.age_dpc)*1.06 and (t!=60 or max(x.age_dpc)<150)]
  ax.set_xticks(ticks,labels=[str(t) if t<1000 else str(t//1000)+'k' for t in ticks]);ax.minorticks_off()
 else: ax.xaxis.set_major_locator(MaxNLocator(4,integer=True))
 for inc in [True,False]:
  xx=x[x.A_sample==inc]
  ax.scatter(xx.age_dpc,xx.z if standard else xx.TPM,c=cl if inc else '#9BA4AE',s=21,alpha=.65,edgecolor='white',lw=.45,marker='o' if inc else 's',zorder=3)
 ax.plot(y.day,fit,color=ink,lw=1.85,zorder=4)
 if not standard:
  lo=np.maximum(2**(y.fitted_log-y.se*1.96)-1,0);hi=np.maximum(2**(y.fitted_log+y.se*1.96)-1,0)
  ax.fill_between(y.day,lo,hi,color=cl,alpha=.15,lw=0);ax.set_ylim(bottom=-max(x.TPM)*.034)
 if zoom:ax.set_xlim(21,145);ax.set_xticks([28,56,84,112,140])
 if o=='kidney' and not zoom and not log:ax.set_xlim(-45,3280);ax.set_xticks([0,800,1600,2400,3200])
 ax.tick_params(labelsize=8.4);ax.yaxis.set_major_locator(MaxNLocator(4))
for w in ['chr20','chr11']:
 for log in ([False,True] if w=='chr20' else [False]):
  f=start('C' if w=='chr20' else 'S1',w+' interval expression across organs','Secondary A models on native ages. Lines show back-transformed fits and shading shows pointwise 95% intervals.',(13,7.65))
  axs=f.subplots(2,4);f.subplots_adjust(left=.069,right=.968,top=.782,bottom=.165,wspace=.32,hspace=.51)
  for j,o in enumerate(orgs):
   ax=axs.flat[j];z=d[(d.erv_id==(T if w=='chr20' else H))&(d.organ==o)].iloc[0]
   trajectory(ax,w,o,colors[j],log=log)
   if log and o=='kidney':ax.set_xlim(24,3600);ax.set_xticks([30,100,300,1000,3000],labels=['30','100','300','1k','3k'])
   if j%4==0:ax.set_ylabel('TPM')
   ax.set_title(o.title()+f'    n = {int(z.A_n_samples)}',size=11,pad=19)
   ax.text(0,1.037,'Age FDR  %.3g'%z.A_q_age_locus_allorgans,transform=ax.transAxes,color=mut,size=9)
  ax=axs.flat[7];ax.axis('off')
  ax.text(.02,.94,'How to read these curves',transform=ax.transAxes,weight='bold')
  ax.text(.02,.84,'Colored dots show samples used\nin the A models. Gray squares\nshow excluded senior samples.\n\nEach panel has its own scale.\nAge FDR refers to the original\n170,152 tests across species.\n\n'+('All seven profiles were classified\nas flat or low in the A analysis.' if w=='chr20' else 'The primary analysis used all\n297 samples, including seniors.'),transform=ax.transAxes,va='top',linespacing=1.33,color=mut,fontsize=9.4)
  f.text(.5,.079,'Days post conception'+('  •  logarithmic display' if log else '  •  linear display'),ha='center')
  finish(f,('C_chr20' if w=='chr20' else 'S1_chr11')+('_log_age' if log else '_native_age'),'The interval TPM can include host-derived RNA. Curves stop at the first and last observed ages used in each model.')
f=start('D','Kidney trajectories for the interval and its neighbors','All 36 kidney libraries. Native-age fits use the A model. The central column enlarges the prenatal segment of the same fit.',(12.7,9))
axs=f.subplots(3,3);f.subplots_adjust(left=.10,right=.97,top=.815,bottom=.125,hspace=.36,wspace=.28)
for i,(w,cl) in enumerate(zip(['chr20','CSNK2A1','TBC1D20'],[orange,teal,blue])):
 for j in range(3):
  ax=axs[i,j];trajectory(ax,w,'kidney',cl,j==2,j==1)
  if j==0:ax.set_ylabel(w+'\nTPM',color=cl,weight='bold',labelpad=8)
  if j==2:ax.set_ylim(-2.95,2.95);ax.set_yticks([-2,0,2])
  if i==0:ax.set_title(['Absolute expression','Prenatal detail · TPM','Standardized expression · z'][j],size=11,pad=12)
  if i==2:ax.set_xlabel('Days post conception')
f.text(.038,.063,'Each z score uses the mean and sample SD of its own 36 TPM values. Shading shows pointwise 95% intervals on the absolute scale.',color=mut,size=9.3)
finish(f,'D_kidney','The 27 known prenatal donors form a separate association analysis. A shared trajectory alone cannot establish a regulatory effect.')
cmap=LinearSegmentedColormap.from_list('sea',['#F3F8F9','#BBE1DE','#60B6B1','#1D8186','#114562'])
cmap.set_bad(gray)
names=[z.position.split('-')[0]+(' *' if z.erv_id.startswith('NC_000013.11_Homo_sa_56040251_') else '') for z in m.reset_index().itertuples()]
def heat(ax,t,lab,yl=True,fmt='.0f'):
 mat=np.asarray(t,dtype=float)
 ax.imshow(mat,vmin=0,vmax=100,aspect='auto',cmap=cmap,interpolation='nearest')
 ax.set_xticks(np.arange(len(lab)),lab);ax.xaxis.tick_top()
 ax.set_yticks(np.arange(len(m)),names if yl else ['']*len(m))
 if yl:ax.get_yticklabels()[0].set_color(orange);ax.get_yticklabels()[0].set_weight('bold')
 for (i,j),val in np.ndenumerate(mat):
  ax.text(j,i,'NA' if np.isnan(val) else format(val,fmt),ha='center',va='center',color=mut if np.isnan(val) else ('white' if val>=66 else ink),fontsize=9)
 for y in np.arange(.5,len(m),1):ax.axhline(y,c='white',lw=1.4)
 for x in np.arange(.5,len(lab),1):ax.axvline(x,c='white',lw=1.5)
 for spine in ax.spines.values():spine.set_visible(False)
 ax.add_patch(patches.Rectangle((-.48,-.47),len(lab)-.04,.94,fill=False,ec=orange,lw=1.55))
def scale(f,y):
 ax=f.add_axes([.65,y,.295,.016]);bar=f.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0,100),cmap=cmap),cax=ax,orientation='horizontal',ticks=[0,25,50,75,100]);bar.outline.set_visible(False);bar.ax.tick_params(labelsize=8.5)
f=start('E','Amplitude percentiles for the representative loci','Each organ and analysis has its own eligible set. Darker cells indicate higher percentiles. Gray cells indicate no eligible fit.',(13.4,7.7))
for j,(x,col,t) in enumerate([(.19,'amplitude_pct','Primary  ·  P95 − P5, log₂(TPM + 0.1)'),(.59,'A_amplitude_pct','Secondary A  ·  P90 − P10, ln(1 + fitted TPM)')]):
 ax=f.add_axes([x,.19,.372,.575]);f.text(x,.84,t,weight='bold',size=10.5)
 heat(ax,r.pivot(index='erv_id',columns='organ',values=col).loc[m.index,orgs],['Brain','Cbl','Heart','Kidney','Liver','Ovary','Testis'],j==0)
 ax.tick_params(axis='x',labelsize=8.7)
scale(f,.121)
f.text(.038,.117,'Cbl = cerebellum. Row labels give chromosome and start coordinate.',size=9.2,color=mut)
finish(f,'E_amplitude_ranks','* Sparse kidney association. Values are rounded for display. The A analysis was restricted to the 6,468 original catalog loci.')
f=start('F','Evidence profiles of the 12 representative loci','Percentiles are specific to each column. All rankings are retrospective. Higher UTR overlap is a structural descriptor only.',(12.5,7.95))
cols=['cross_organ','adjusted_association','network','structural','development']
ax=f.add_axes([.207,.185,.535,.604])
heat(ax,m[[k+'_pct' for k in cols]],['Cross-organ\ncis','Kidney\n|ρ|','Network\ndegree','3′ UTR\nfraction','Dynamic\norgans'],fmt='.2f')
ax=f.add_axes([.76,.185,.225,.604]);ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(11.5,-.5)
ax.text(.03,-.76,'Included for',weight='bold',size=10);ax.text(.92,-.76,'LTR pair',ha='right',weight='bold',size=10)
for i,z in enumerate(m.itertuples()):
 ax.text(.03,i,['Selected','Historical','Cross-organ','Cross-organ','Kidney','Kidney','Network','Network','Network + UTR','UTR','Dynamics','Dynamics'][i],va='center',fontsize=9.4)
 ax.text(.92,i,z.paired_LTR_status,ha='right',va='center',color=teal if z.paired_LTR_status=='pass' else mut,fontsize=9.4)
scale(f,.119)
f.text(.038,.116,'NA = unavailable or outside the comparison set. Ties use the first rank.',color=mut,size=9.1)
finish(f,'F_candidate_evidence','* The kidney correlation is driven by one double-positive donor. No composite score was calculated. LTR status follows the original S1 review.')
f=start('G','Where the chr20 interval ranks','The same locus is compared with five different sets. Bars between endpoints show the range of tied positions.',(11.7,5.85))
ax=f.add_axes([.277,.199,.452,.57]);ax.set_xlim(-2,102);ax.set_ylim(4.5,-.5)
ax.set_yticks(range(5),['Cross-organ cis association','Kidney association  |ρ|','Network degree','3′ UTR overlap fraction','Significant dynamic organs'])
ax.set_xticks([0,25,50,75,100]);ax.set_xlabel('Percentile within comparison set')
ax.grid(axis='x',color=grid,lw=.7);ax.spines['left'].set_visible(False)
ax.text(1.08,1.055,'Rank / eligible',transform=ax.transAxes,weight='bold');ax.text(1.39,1.055,'Percentile',transform=ax.transAxes,weight='bold')
for i,z in enumerate(read('chr20_actual_rankings.tsv').head(5).itertuples()):
 if np.isnan(z.percentile):
  ax.plot([0,100],[i,i],color=gray,lw=13);ax.text(50,i,'Below expression filter',ha='center',va='center',color=mut,size=9);txt='NA / 2,390';pc='NA'
 else:
  color=teal if i<3 else purple
  ax.plot([0,100],[i,i],color=grid,lw=2);ax.plot([z.percentile_low,z.percentile],[i,i],lw=4,c=color)
  ax.scatter([z.percentile_low,z.percentile],[i,i],s=72,c=color,zorder=4);txt=f'{int(z.rank)}'+(f'–{int(z.tie_end)}' if z.rank!=z.tie_end else '')+f' / {int(z.N):,}';pc=(f'{z.percentile_low:.2f}–' if z.rank!=z.tie_end else '')+f'{z.percentile:.2f}'
 for xx,string in [(1.08,txt),(1.39,pc)]:ax.text(xx,i,string,va='center',transform=ax.get_yaxis_transform(),fontsize=10)
finish(f,'G_chr20_percentiles','UTR overlap is ranked among 36 supported pairs of LTRs with 3′ UTR overlap. It does not measure regulatory strength.')
f=start('H','How the retrospective comparison was assembled','The experimental target was chosen before this analysis. Separate paths show statistical ranks, structural matching and prior decisions.',(13.5,7.8))
ax=f.add_axes([.025,.081,.95,.78]);ax.set_xlim(0,13);ax.set_ylim(0,7);ax.axis('off')
def box(x,y,w,h,title,sub,c=teal,fill='#EFF7F6'):
 ax.add_patch(patches.FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.01,rounding_size=.07',lw=.9,edgecolor=c,facecolor=fill))
 ax.text(x+.16,y+h-.28,title,va='center',weight='bold',color=c,fontsize=11.1)
 ax.text(x+.16,y+h-.56,sub,va='top',color=ink,linespacing=1.22,fontsize=9.6)
def arrow(x,y,xx,yy,c=mut):ax.annotate('',xy=(xx,yy),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.25,mutation_scale=12))
box(.15,5.65,8.4,1.15,'Human expression catalog  •  7,586 interval IDs','6,468 with BLAST labels and 1,118 without. Eligibility was assessed separately for each analysis.',ink,soft)
box(.15,2.9,4.4,2.21,'Four statistical lists','Cross-organ cis       5,096 ranked      →    4\nKidney association  3,583 ranked      →    4\nNetwork degree      5,096 ranked      →    3\nDynamic organs      2,390 ranked      →    3')
box(4.87,2.9,3.68,2.21,'Structural comparison','36 supported LTR–UTR loci\n5 strict matches including chr20\n4 other loci available\n3 selected by prior ordering',purple,'#F6F1F9')
box(9,2.9,3.83,3.9,'Earlier experimental decisions','Selected locus\nchr20:467862–472902\nRight 5′ LTR, 468 bp\n\nHistorical alternative\nchr11:77885529–77899042\n\nBoth retained regardless of rank.',orange,'#FFF4EE')
arrow(2.35,5.65,2.35,5.12);arrow(6.71,5.65,6.71,5.12,purple)
box(.15,.39,8.4,1.58,'Complete union  •  18 distinct loci','17 list positions yielded 16 distinct loci. One network candidate also matched the structure.\nAdding the two prespecified loci yielded the full comparison set.',ink,soft)
arrow(2.35,2.9,2.35,1.98);arrow(6.71,2.9,6.71,1.98,purple)
ax.plot([10.9,10.9,7.87],[2.9,2.49,2.49],color=orange,lw=1.2);arrow(7.87,2.49,7.87,1.98,orange)
box(9,.39,3.83,1.58,'Main comparison  •  12 loci','Two earlier choices plus two new\nrepresentatives from each list.',ink,soft)
arrow(8.55,1.18,8.99,1.18)
finish(f,'H_selection','All list memberships were retained. No pooled score, reclassification of BLAST assignments or new RNA quantification was used.')
