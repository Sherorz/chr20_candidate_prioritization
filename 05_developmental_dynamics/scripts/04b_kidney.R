library(data.table)
m=fread('audit/metadata.tsv')[organ=='kidney'&individual_known==TRUE]
stopifnot(nrow(m)==27)
X=readRDS('../../../2026.11.19/ERV_cell_candidate_screen/cis/mapped_expression_cache.rds')
k=fread("candidate_union.tsv")[!is.na(adjusted_gene_id)]
q=rbindlist(lapply(1:nrow(k),function(i){
 id=k$erv_id[i];gene=k$adjusted_gene_id[i]
 ev=X$erv_tpm[id,m$sample_id];gv=X$gene_tpm[gene,m$sample_id]
 data.table(erv_id=id,gene_id=gene,adjusted_gene=k$adjusted_gene[i],sample_id=m$sample_id,day=m$age_dpc,erv_tpm=ev,gene_tpm=gv)
}))
fwrite(q,"source_data/kidney_candidate_samples.tsv",sep='\t')
fwrite(q[,.(n=.N,erv_nonzero=sum(erv_tpm>0),gene_nonzero=sum(gene_tpm>0),both_nonzero=sum(erv_tpm>0 & gene_tpm>0),erv_distinct=uniqueN(erv_tpm),gene_distinct=uniqueN(gene_tpm),raw_rho=cor(erv_tpm,gene_tpm,method='spearman')),by=.(erv_id,gene_id,adjusted_gene)],'audit/kidney_sparsity.tsv',sep='\t')
