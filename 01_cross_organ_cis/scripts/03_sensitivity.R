source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))),"common.R"))
cache <- readRDS(file.path(cis,"mapped_expression_cache.rds"))
pair <- fread(audit("gtf_pair_intervals.tsv"),na.strings="NA")
focus <- fread(audit("target_before_sensitivity.tsv"))
make_key <- function(dt) paste(dt$locus_id,dt$gene_id,sep="|")
pairkeys <- make_key(pair)
ee <- intersect(unique(pair$locus_id),rownames(cache$erv_tpm))
gg <- intersect(unique(pair$gene_id),rownames(cache$gene_tpm))
ei <- match(pair$locus_id,ee); gi <- match(pair$gene_id,gg)
boot_pc <- function(x,y,z) {
  x<-rank(x);y<-rank(y);z<-rank(z)
  x<-x-mean(x);y<-y-mean(y);z<-z-mean(z)
  zz<-sum(z*z)
  if(zz<1e-12) return(NA_real_)
  x<-x-z*sum(x*z)/zz; y<-y-z*sum(y*z)/zz
  den<-sqrt(sum(x*x)*sum(y*y))
  if(den<1e-12) return(NA_real_)
  sum(x*y)/den
}
loo <- list(); cisum <- list()
set.seed(20261211)
for(org in organs) {
  cv <- cache$meta[tissue==org][order(sample_id)]
  ref <- focus[organ==org][order(locus_id,gene_id)]
  sel <- match(make_key(ref),pairkeys)
  stopifnot(!anyNA(sel),nrow(ref)==4)
  samples <- cv$sample_id
  e <- cache$erv_tpm[ee,samples,drop=FALSE]
  g <- cache$gene_tpm[gg,samples,drop=FALSE]
  for(age in sort(unique(cv$days))) {
    keep <- cv$days!=age
    z <- test_window(e[,keep,drop=FALSE],g[,keep,drop=FALSE],cv$days[keep],ei,gi)
    z[, `:=`(raw_fdr=p.adjust(p_raw,"BH"),partial_fdr=p.adjust(p_partial,"BH"))]
    sub <- z[sel]
    sub[, `:=`(locus_id=ref$locus_id,gene_id=ref$gene_id,gene_symbol=ref$gene_symbol,organ=org,
               omitted_days=age,omitted_age_labels=paste(sort(unique(cv$age[!keep])),collapse="|"),
               n_omitted=sum(!keep),n_remaining=sum(keep),n_remaining_ages=uniqueN(cv$days[keep]),
               n_global_tests=sum(is.finite(z$p_partial)),original_partial_rho=ref$partial_rho,
               original_partial_fdr=ref$partial_fdr,original_significant=ref$partial_significant,
               delta_partial_rho=partial_rho-ref$partial_rho,sign_retained=sign(partial_rho)==sign(ref$partial_rho),
               partial_significant=sigpc(partial_rho,partial_fdr),status=fifelse(is.finite(partial_rho),"tested","undefined_after_omission"))]
    loo[[length(loo)+1L]] <- sub
  }
  # Paired nonparametric bootstrap within organ. Re-rank all three variables at every draw.
  n <- length(samples); B <- 4000L
  ix <- matrix(sample.int(n,n*B,replace=TRUE),nrow=n)
  for(j in seq_len(nrow(ref))) {
    x <- e[ei[sel[j]],]; y <- g[gi[sel[j]],]
    stopifnot(abs(boot_pc(x,y,cv$days)-ref$partial_rho[j])<1e-10)
    draws <- apply(ix,2,function(i)boot_pc(x[i],y[i],cv$days[i]))
    v <- draws[is.finite(draws)]
    reliable <- n>=15 && length(v)>=.99*B && length(unique(x))>=5 && length(unique(y))>=5
    ci <- if(reliable) quantile(v,c(.025,.975),names=FALSE) else c(NA,NA)
    cisum[[length(cisum)+1L]] <- data.table(locus_id=ref$locus_id[j],gene_id=ref$gene_id[j],organ=org,
              ci_low=ci[1],ci_high=ci[2],bootstrap_requested=B,n_bootstrap_valid=length(v),
              ci_method=if(reliable)"paired_sample_percentile_pointwise" else "NA_insufficient_information")
  }
  message(org," completed")
}
s <- rbindlist(loo);ci <- rbindlist(cisum)
setcolorder(s,c("locus_id","gene_id","gene_symbol","organ","omitted_days","omitted_age_labels","n_remaining","partial_rho","partial_fdr","partial_significant"))
writeout(s,"sensitivity_analysis.tsv")
summary <- s[,.(n_age_deletions=.N,n_valid_deletions=sum(is.finite(partial_rho)),n_sign_retained=sum(sign_retained,na.rm=TRUE),
                n_significant_deletions=sum(partial_significant,na.rm=TRUE),loo_rho_min=min(partial_rho,na.rm=TRUE),
                loo_rho_max=max(partial_rho,na.rm=TRUE),loo_fdr_min=min(partial_fdr,na.rm=TRUE),
                loo_fdr_max=max(partial_fdr,na.rm=TRUE),max_abs_change=max(abs(delta_partial_rho),na.rm=TRUE),
                day_with_max_change=omitted_days[which.max(abs(delta_partial_rho))]),
             by=.(locus_id,gene_id,organ)]
review <- merge(merge(focus,ci,by=c("locus_id","gene_id","organ")),summary,by=c("locus_id","gene_id","organ"))
review[,i:=match(organ,organs)];setorder(review,global_rank,i);review[,i:=NULL]
setcolorder(review,c("locus_id","gene_id","gene_symbol","organ","global_rank","overlap_rank","nonoverlap_rank","seven_evaluable_rank",
                     "n_organ_samples","n_unique_ages","rho_raw","p_raw","raw_fdr","partial_rho","p_partial","partial_fdr",
                     "ci_low","ci_high","test_status","organ_strength_rank","organ_FDR_rank"))
writeout(review,"chr20_chr11_pair_review.tsv")
