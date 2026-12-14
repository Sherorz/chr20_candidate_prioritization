from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LogNorm,LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
import matplotlib.patches as patches
from PIL import Image
ink='#183249';mute='#52697B';grid='#DCE6E9';soft='#EDF4F5'
teal='#167B82';light='#9DCACB';orange='#DB7018';purple='#81599F'
colors={'positive':'#D34548','negative':'#2671BE','mixed':purple}
cmap=LinearSegmentedColormap.from_list('frequency',['#B7D9DA','#57A6AE','#177888','#10364E'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':grid,'xtick.color':mute,'ytick.color':mute,'axes.titleweight':'bold','axes.titlelocation':'left','pdf.fonttype':42,'ps.fonttype':42,'lines.dash_capstyle':'butt','lines.scale_dashes':False})
def heading(fig,letter,title,sub):
    h=fig.get_figheight()
    fig.text(.043,1-.38/h,letter+'    '+title,fontsize=17,weight='bold',va='center')
    fig.text(.043,1-.73/h,sub,fontsize=10.5,color=mute,va='center')
def axis(ax,gridaxis='y'):
    ax.set_axisbelow(True);ax.tick_params(length=0,pad=6)
    ax.grid(axis=gridaxis,linewidth=.6,color=grid)
def finish(fig,name,foot=None):
    if foot:fig.text(.043,.25/fig.get_figheight(),foot,fontsize=9.2,color=mute,va='center')
    f='figures/'+name
    fig.savefig(f+'.pdf',facecolor='white',metadata={'CreationDate':None})
    fig.savefig(f+'.png',facecolor='white',dpi=300)
    plt.close(fig)
def key(fig,y=.075,extra=True):
    x=[Line2D([0],[0],marker=a,color='none',markerfacecolor=b,markeredgecolor=ink,ms=7,label=c) for a,b,c in [('o',teal,'ERV'),('s','#EFF4F7','Gene')]]
    x+=[Line2D([0],[0],lw=2,color=v,label=k.title()) for k,v in colors.items()]
    x+=[Line2D([0],[0],color=ink,lw=1.25,ls=ls,label=lab) for ls,lab in [('-','Non-overlap'),((0,(4,2)),'Overlap')]]
    if extra:x+=[Line2D([0],[0],marker='o',ms=7,color='none',markerfacecolor=teal,markeredgecolor=orange,markeredgewidth=1.8,label='chr20')]
    fig.legend(handles=x,loc='lower center',bbox_to_anchor=(.5,y),frameon=False,ncol=len(x),handlelength=1.8,fontsize=9.5,columnspacing=1.45,handletextpad=.6)
def styleedge(row,scale=1):
    return dict(color=colors[row.direction],lw=(.6+7*row.weight)*scale,ls=(0,(4*scale,2.7*scale)) if row.overlap else '-')
def marker_size(degree,scale=1):
    return (40+26*degree)*scale
def plot_node(ax,x,y,degree,isgene,highlight=False,scale=1):
    ax.scatter(x,y,s=marker_size(degree,scale),marker='s' if isgene else 'o',color='#F0F6F8' if isgene else teal,edgecolors=orange if highlight else ink,lw=2 if highlight else 1,zorder=4)
