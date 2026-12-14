from pathlib import Path
import numpy as np,pandas as pd
import os,sys
root=Path('../../..').resolve()
p1,p2,p3,p4=[next(Path('..').glob('0%d_*'%i)) for i in range(1,5)]
v=root/'未命名文件夹/results/dynamic_locus_family_fig5_v1_20260907'
a=root/'2026.11.8/two_track_exploration_20261108/track_A_locus_first'
b=root/'2026.11.15/birth_ERV_pairs_20261116'
cell=root/'2026.11.19/ERV_cell_candidate_screen'
hek=next((root/'2026.11.23').glob('HEK*/*.xlsx'))
T='NC_000020.11_Homo_sa_467862_472902'
H='NC_000011.10_Homo_sa_77885529_77899042'
orgs=['brain','cerebellum','heart','kidney','liver','ovary','testis']
def read(f,**kw):return pd.read_csv(f,sep='\t',low_memory=False,**kw)
def save(x,f):
 x.to_csv(f,sep='\t',na_rep='NA',index=False,float_format='%.12g')
def idx(d):return d.set_index('locus_id',verify_integrity=True)
def join(x):return '|'.join(dict.fromkeys(x.dropna().astype(str))) or np.nan
def ranks(x,name,ascending=False,by=None):
 g=x if by is None else x.groupby(by)
 div=x.count() if by is None else g.transform('count')
 r=g.rank(method='min',ascending=ascending);end=g.rank(method='max',ascending=ascending)
 return pd.DataFrame({name+'_rank':r,name+'_end':end,name+'_N':div,name+'_pct':100*(div-r)/(div-1),name+'_pct_low':100*(div-end)/(div-1)},index=x.index)
def label(z):return 'chr'+str(z.chr)+':'+str(int(z.start))
