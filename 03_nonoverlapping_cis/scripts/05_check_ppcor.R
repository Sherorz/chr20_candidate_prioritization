library(data.table)
setDTthreads(3)
data <- fread("all_adjusted_nonoverlapping_pairs.tsv",select=c("cohort","organ","locus_id","gene_id","M0_rho","M0_p","M1_rho","M1_p","M2_rho","M2_p","shared_host_ids","M2_status"))
cache <- readRDS("../../../2026.11.19/ERV_cell_candidate_screen/cis/mapped_expression_cache.rds")
meta <- fread("audit/sample_map.tsv")
set.seed(20261211)
data[,host_count:=lengths(strsplit(shared_host_ids,"|",fixed=TRUE))]
pick <- data[M2_status=="ok",.SD[sample.int(.N,min(8,.N))],by=.(organ,cohort,host_count)]
target <- data[locus_id=="NC_000020.11_Homo_sa_467862_472902"&gene_id=="ENSG00000125875"]
pick <- unique(rbind(pick,target,fill=TRUE),by=c("locus_id","gene_id","organ","cohort"))
checks <- lapply(seq_len(nrow(pick)),function(i){
 r <- pick[i]
 m <- meta[tissue==r$organ]
 if(r$cohort=="known_donors") m <- m[!is.na(donor_id)]
 s <- m$sample_id
 x <- cache$erv_tpm[r$locus_id,s]
 y <- cache$gene_tpm[r$gene_id,s]
 host <- t(cache$gene_tpm[strsplit(r$shared_host_ids,"|",fixed=TRUE)[[1]],s,drop=FALSE])
 m0 <- suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE))
 m1 <- suppressWarnings(ppcor::pcor.test(x,y,m$days,method="spearman"))
 m2 <- suppressWarnings(ppcor::pcor.test(x,y,cbind(m$days,host),method="spearman"))
 data.table(organ=r$organ,cohort=r$cohort,locus_id=r$locus_id,gene_id=r$gene_id,n=length(s),n_hosts=ncol(host),
            max_rho_error=max(abs(c(m0$estimate,m1$estimate,m2$estimate)-c(r$M0_rho,r$M1_rho,r$M2_rho))),
            max_P_error=max(abs(c(m0$p.value,m1$p.value,m2$p.value)-c(r$M0_p,r$M1_p,r$M2_p))))
})
z <- rbindlist(checks);stopifnot(max(z$max_rho_error)<1e-9,max(z$max_P_error)<1e-9)
fwrite(z,"audit/direct_ppcor_check.tsv",sep="\t")

