"""Shared constants, identifiers and TSV I/O. No input file is modified."""
from pathlib import Path
import pandas as pd
import numpy as np
import os
OUT=Path(__file__).resolve().parents[1]
os.chdir(OUT)
ROOT=OUT.parent.parent.parent
P1,P2,P3=[OUT.parent/x for x in ('01_cross_organ_cis','02_genomic_context','03_nonoverlapping_cis')]
OLD=ROOT/'2026.11.19/ERV_cell_candidate_screen/cis'
DATA=ROOT/'归档/data/02_processed'
L='locus_id'; G='gene_id'; O='organ'; K=[L,G]; J=K+[O]
TARGET=['NC_000020.11_Homo_sa_467862_472902','NC_000011.10_Homo_sa_77885529_77899042']
ORG=['brain','cerebellum','heart','kidney','liver','ovary','testis']
AN=['A_'+v for v in ORG]
NET=AN+['B','C','D','E','E_all','E_M2','E_D','E_wide','B_dense','B_7','C_strict']
MET=['degree','positive_degree','negative_degree','mixed_degree','nonoverlapping_degree','evaluable_nearby_genes','normalized_degree','weighted_degree','cross_organ_edge_support','component_size','distinct_support_organs']
SCORE=['degree','weighted_degree','normalized_degree']
MIN_GENES=5
SEED=20261211
def read(path,cols=None,sep='\t'):
    return pd.read_csv(path,sep=sep,usecols=cols,low_memory=False,dtype={'chrom':str},float_precision='round_trip',keep_default_na=False,na_values=['NA',''])
def save(t,path):
    Path(path).parent.mkdir(parents=True,exist_ok=True)
    t.to_csv(path,sep='\t',index=False,float_format='%.17g',na_rep='NA')
def passing(x,q):
    return (x.abs()>.30)&(q<.05)
def locpath(key):
    return 'network_by_organ/'+key[2:] if key.startswith('A_') else ('networks/'+key if key!='B' else '.')
def rank(x):
    return x.astype(float).round(12).rank(ascending=False,method='min').astype('Int64')
def order(t,metric='degree'):
    keys=list(dict.fromkeys([metric,'weighted_degree','degree','cross_organ_edge_support',L]))
    return t.sort_values(keys,ascending=[False]*(len(keys)-1)+[True])
