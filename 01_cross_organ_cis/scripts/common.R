suppressPackageStartupMessages({library(data.table); library(matrixStats)})
setDTthreads(3)
script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
out <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg))))
root <- normalizePath(file.path(out, "../../.."))
cis <- file.path(root, "2026.11.19/ERV_cell_candidate_screen/cis")
audit <- function(name) file.path(out, "audit", name)
readout <- function(name) fread(file.path(out,name), na.strings="NA")
writeout <- function(x,name) fwrite(x,file.path(out,name),sep="\t",na="NA",quote=FALSE)
organs <- c("brain","cerebellum","heart","kidney","liver","ovary","testis")
pvalue <- function(r,df) 2*pt(-pmin(abs(r),1)*sqrt(df/pmax(1e-15,1-r*r)),df)
normrows <- function(x) {
  norms <- sqrt(rowSums(x*x))
  norms[norms < 1e-9] <- NA_real_
  x/norms
}
rankmats <- function(x,z) {
  ranks <- rowRanks(x,ties.method="average",useNames=FALSE)
  ranks <- ranks-rowMeans(ranks)
  aligned <- drop(ranks %*% z)
  list(raw=normrows(ranks), pc=normrows(ranks-tcrossprod(aligned,z)), sd=rowSds(x))
}
# Midrank days is centered and unit length. The same sample columns are used in both matrices.
test_window <- function(em,gm,days,ei,gi) {
  n <- length(days)
  z <- rank(days)-mean(rank(days))
  z <- z/sqrt(sum(z*z))
  er <- rankmats(em,z)
  gr <- rankmats(gm,z)
  rho <- function(m) {
    v <- rowSums(er[[m]][ei,,drop=FALSE]*gr[[m]][gi,,drop=FALSE])
    pmin(pmax(v,-1),1)
  }
  raw <- rho("raw")
  pc <- rho("pc")
  exp_ok <- er$sd[ei]>=1e-8 & gr$sd[gi]>=1e-8
  exp_ok[is.na(gi)] <- NA
  pc[is.na(exp_ok) | !exp_ok | n<5 | sd(days)<1e-8] <- NA_real_
  data.table(rho_raw=raw,p_raw=pvalue(raw,n-2),partial_rho=pc,p_partial=pvalue(pc,n-3),
             pass_expression_filter=exp_ok,erv_sd=er$sd[ei],gene_sd=gr$sd[gi])
}
sigpc <- function(r,q) fifelse(is.finite(r)&is.finite(q),abs(r)>.3 & q<.05,NA)
target_set <- function(loci,pairs) {
  wanted <- data.table(chrom=c("20","20","11","11"),erv_start=c(467862L,467862L,77885529L,77885529L),
                       erv_end=c(472902L,472902L,77899042L,77899042L),gene_symbol=c("CSNK2A1","TBC1D20","RSF1","INTS4"))
  loc <- merge(wanted,loci[,.(chrom=as.character(chrom),erv_start,erv_end,locus_id)],by=c("chrom","erv_start","erv_end"))
  ans <- merge(loc,pairs[,.(locus_id,gene_id,gene_symbol)],by=c("locus_id","gene_symbol"))
  stopifnot(nrow(ans)==4,uniqueN(ans$locus_id)==2)
  ans
}
med <- function(v) if(length(v)) median(v) else NA_real_
summarize_pairs <- function(stats) {
  stats[,{
    ok <- is.finite(partial_rho)&is.finite(partial_fdr)
    v <- partial_rho[ok]
    s <- v[partial_significant[ok]]
    np <- sum(s>0); nn <- sum(s<0); direction <- sign(np-nn)
    resolved_by <- "significant_organs"
    if(direction==0) {
      direction <- sign(sum(v>0)-sum(v<0))
      resolved_by <- if(direction==0) "unresolved" else "all_evaluable_signs"
    }
    aligned <- v*direction
    list(n_evaluable_organs=length(v),n_significant_organs=length(s),n_positive_significant_organs=np,
         n_negative_significant_organs=nn,n_same_direction_significant_organs=max(np,nn),
         n_positive_partial_organs=sum(v>0),n_negative_partial_organs=sum(v<0),
         n_raw_significant_organs=sum(raw_fdr<.05,na.rm=TRUE),
         dominant_direction=if(direction==0) NA_character_ else if(direction>0) "positive" else "negative",
         direction_basis=resolved_by,significance_support_rate=if(length(v)) length(s)/length(v) else NA_real_,
         median_partial_rho=med(v),median_abs_partial_rho=med(abs(v)),minimum_abs_partial_rho=if(length(v))min(abs(v)) else NA_real_,
         direction_consistency=if(length(v)&&direction!=0) mean(aligned>0) else NA_real_,
         median_concordant_strength=med(aligned[aligned>0]),
         median_direction_aligned_all=if(direction!=0)med(aligned) else NA_real_,
         median_gene_distance=med(gene_distance[is.finite(gene_distance)]))
  },by=.(locus_id,gene_id)]
}
rank_keys <- c("n_same_direction_significant_organs","significance_support_rate","median_concordant_strength")
competition <- function(dt) {
  # Round only the final numeric strength to suppress machine-precision pseudo-differences.
  keys <- dt[,..rank_keys]
  keys[[3]] <- round(keys[[3]],12)
  as.integer(frankv(keys,cols=names(keys),order=rep(-1L,3),na.last=TRUE,ties.method="min"))
}
