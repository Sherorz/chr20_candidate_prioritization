from pathlib import Path
import os
import pandas as pd
import numpy as np
OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[2]
P1 = OUT.parent/'01_cross_organ_cis'
P2 = OUT.parent/'02_genomic_context'
OLD = ROOT/'2026.11.19/ERV_cell_candidate_screen/cis'
AUD = ROOT/'ERV_cis_audit_20261014/audit'
GTF = ROOT/'归档/data/02_processed/gtf112/Homo_sapiens.GRCh38.112.gtf'
COV = ROOT/'2026.11.23/chr20_BAM_coverage/chr20_coverage_counts.tsv'
T = 'NC_000020.11_Homo_sa_467862_472902'
G = 'ENSG00000125875'
H = 'ENSG00000101266'
ORG = ['brain','cerebellum','heart','kidney','liver','ovary','testis']
def read(p,**kw):
    return pd.read_csv(p,sep='\t',low_memory=False,**kw)
def save(x,p):
    x.to_csv(OUT/p,sep='\t',index=False,na_rep='NA',float_format='%.12g')
def ids(name):
    return (Path(os.environ['ERV03_CACHE'])/(name+'.ids')).read_text().splitlines()
def matrix(name):
    return np.fromfile(Path(os.environ['ERV03_CACHE'])/(name+'.bin'),dtype='<f8').reshape(len(ids(name)),-1)

