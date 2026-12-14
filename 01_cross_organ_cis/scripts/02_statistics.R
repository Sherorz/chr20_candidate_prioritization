source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))),"common.R"))
cache <- readRDS(file.path(cis,"mapped_expression_cache.rds"))
loci <- fread(audit("locus_coordinates.tsv"),na.strings="NA")
pairs <- fread(audit("gtf_pair_intervals.tsv"),na.strings="NA")
meta <- fread(file.path(root,"归档/data/03_metadata/meta_with_stage_groups_v2.csv"))[species=="human"]
setorder(meta,sample_id)
mm <- cache$meta[order(sample_id)]
stopifnot(identical(meta$sample_id,mm$sample_id),identical(meta$days,mm$days),identical(meta$tissue,mm$tissue),
          !anyDuplicated(meta$sample_id),all(is.finite(cache$erv_tpm)),all(is.finite(cache$gene_tpm)),
          !anyDuplicated(loci$locus_id),setequal(loci$locus_id,rownames(cache$erv_tpm)),
          all(pairs$gene_distance<=100000),!anyDuplicated(pairs,by=c("locus_id","gene_id")))
# Compare raw mixed TPM and real BioMart aggregation to both cached matrices.
raw <- fread(file.path(root,"归档/data/02_processed/gene_TPM/human_gene_TPM.csv"),check.names=FALSE)
tx <- fread(file.path(root,"归档/data/02_processed/转录本_gene/human_mart_export.csv"))
mp <- unique(tx[,.(tid=get("Transcript stable ID"),gid=get("Gene stable ID"))]); stopifnot(!anyDuplicated(mp$tid))
ids <- sub("\\.\\d+$","",raw[[1]]); samples <- colnames(cache$erv_tpm)
stopifnot(!anyDuplicated(ids),setequal(names(raw)[-1],samples))
ei <- match(rownames(cache$erv_tpm),ids)
stopifnot(!anyNA(ei),max(abs(as.matrix(raw[ei,..samples])-cache$erv_tpm))<1e-12)
ix <- which(!seq_along(ids)%in%ei); g <- mp$gid[match(ids[ix],mp$tid)]
keep <- !is.na(g)
sums <- rowsum(as.matrix(raw[ix[keep],..samples]),g[keep],reorder=FALSE)
stopifnot(setequal(rownames(sums),rownames(cache$gene_tpm)),
          max(abs(sums[rownames(cache$gene_tpm),samples]-cache$gene_tpm[,samples]))<1e-7)
cls <- fread(file.path(root,"归档/data/02_processed/erv_expr/human_TPM_classification.csv"),check.names=FALSE)
stopifnot(!anyDuplicated(cls$Gene_ID),setequal(cls$Gene_ID,loci[catalog_member==TRUE,locus_id]),
          identical(cls$HERV_Type,loci$original_blast_group[match(cls$Gene_ID,loci$locus_id)]),
          max(abs(as.matrix(cls[,..samples])-cache$erv_tpm[cls$Gene_ID,samples]))<1e-9)
writeout(data.table(mixed_rows=nrow(raw),transcript_rows=length(ix),mapped_transcripts=sum(keep),unmapped_transcripts=sum(!keep),
                    mapped_genes=nrow(sums),unique_erv_rows=nrow(loci),blast_classified=nrow(cls),samples=length(samples)),
         "audit/input_dimensions.tsv")
rm(raw,sums,tx,cls);invisible(gc())
# Reconstruct the S7 pre-expression coordinate denominator using its own archived BED and TSS.
a <- fread(file.path(root,"归档/data/02_processed/erv_bed/a.csv"))[species=="human"]
n_old_bed <- nrow(a)
a <- a[erv_id %chin% loci$locus_id]
bed <- fread(file.path(root,"归档/data/02_processed/gtf/bed/human_gene_tss.bed"),header=FALSE,
             col.names=c("chrom","tss0","end","gene_id"))
bed[,chrom:=sub("^chr","",chrom)]; bed[,tss:=tss0+1L]
a[,lo:=pmax(1,start+1L-100000L)]; a[,hi:=end+100000L]
oldwin <- a[bed,on=.(chrom,lo<=tss,hi>=tss),nomatch=0L,allow.cartesian=TRUE,.(locus_id=erv_id,gene_id=i.gene_id)]
old <- fread(file.path(root,"归档/data/02_processed/cis_cov/human_layered_cis_cov_100kb_pcorr.csv"))
setnames(old,c("tissue","erv_id","dist_bp","rho_pc","p_pc","p_adj_pc","p_adj_raw"),c("organ","locus_id","gene_distance","partial_rho","p_partial","partial_fdr","raw_fdr"))
old[,partial_significant:=sigpc(partial_rho,partial_fdr)]
old_sig <- fread(file.path(root,"归档/results/所有物种/human/cis/human_significant_cis_pairs_100kb_pcorr.tsv"))
stopifnot(!anyDuplicated(old,by=c("organ","locus_id","gene_id")),
          fsetequal(old[partial_significant==TRUE,.(organ,locus_id,gene_id)],old_sig[,.(organ=tissue,locus_id=erv_id,gene_id)]),
          nrow(fsetdiff(unique(old[,.(locus_id,gene_id)]),unique(oldwin)))==0)
writeout(old,"audit/legacy_S7_organ_statistics.tsv")
oldrank <- summarize_pairs(old); oldrank[,legacy_S7_rank:=competition(oldrank)]
writeout(oldrank[order(legacy_S7_rank,locus_id,gene_id)],"audit/legacy_S7_ranking.tsv")
writeout(data.table(source="legacy_S7",bed_loci=n_old_bed,bed_loci_matching_expression=nrow(a),coordinate_pair_rows=nrow(oldwin),coordinate_unique_pairs=uniqueN(oldwin),
                    matrix_join_pairs=nrow(oldrank),record_rows=nrow(old),finite_partial=sum(is.finite(old$partial_fdr)),
                    significant_records=nrow(old_sig),unique_significant_pairs=uniqueN(old_sig,by=c("erv_id","gene_id"))),
         "audit/legacy_S7_counts.tsv")
oldfields <- old[,.(organ,locus_id,gene_id,S7_n=n,S7_raw_rho=rho_raw,S7_raw_p=p_raw,S7_raw_fdr=raw_fdr,
                    S7_partial_rho=partial_rho,S7_partial_p=p_partial,S7_partial_fdr=partial_fdr,S7_partial_significant=partial_significant)]
frozen <- fread(file.path(cis,"cis_target_evidence.tsv"),select=c("organ","locus_id","gene_id","rho_raw_corrected","p_raw_corrected",
  "rho_pc_corrected","p_pc_corrected","p_adj_raw_corrected","p_adj_pc_corrected","test_eligible_corrected","corrected_pc_threshold_pass"))
setnames(frozen,4:11,c("f_raw","f_p","f_pc","f_pp","nov19_raw_fdr","nov19_partial_fdr","f_eligible","nov19_significant"))
identical_numbers <- function(x,y) identical(is.na(x),is.na(y)) && (all(is.na(x)) || max(abs(x-y),na.rm=TRUE)<1e-10)
results <- list()
for(org in organs) {
  cv <- meta[tissue==org]
  s <- cv$sample_id
  em <- cache$erv_tpm[,s,drop=FALSE]
  gm <- cache$gene_tpm[,s,drop=FALSE]
  ei <- match(pairs$locus_id,rownames(em))
  gi <- match(pairs$gene_id,rownames(gm))
  stat <- test_window(em,gm,cv$days,ei,gi)
  z <- cbind(copy(pairs),stat)
  z[, `:=`(organ=org,n_organ_samples=length(s),n_unique_ages_organ=uniqueN(cv$days),
          n_complete_samples=fifelse(is.na(gi),0L,length(s)),n_unique_ages=fifelse(is.na(gi),0L,uniqueN(cv$days)),
          erv_n_gt0=rowSums(em>0)[ei],gene_n_gt0=rowSums(gm>0)[gi])]
  z <- merge(z,frozen[organ==org],by=c("organ","locus_id","gene_id"),all.x=TRUE,sort=FALSE)
  present <- !is.na(z$f_eligible)
  for(cols in list(c("rho_raw","f_raw"),c("p_raw","f_p"),c("partial_rho","f_pc"),c("p_partial","f_pp"))) {
    if(!identical_numbers(z[[cols[1]]][present],z[[cols[2]]][present])) stop("frozen mismatch: ",org," ",cols[1])
    set(z,which(present),cols[1],z[[cols[2]]][present])
  }
  stopifnot(identical_numbers(p.adjust(z$f_p[present],"BH"),z$nov19_raw_fdr[present]),
            identical_numbers(p.adjust(z$f_pp[present],"BH"),z$nov19_partial_fdr[present]))
  z[, `:=`(in_nov19_freeze=present,raw_fdr=p.adjust(p_raw,"BH"),partial_fdr=p.adjust(p_partial,"BH"))]
  z[, `:=`(partial_significant=sigpc(partial_rho,partial_fdr),raw_significant=fifelse(is.finite(raw_fdr),raw_fdr<.05,NA),
          n_tested=fifelse(is.finite(partial_rho),n_complete_samples,NA_integer_),
          gene_expression_available=!is.na(gene_sd),test_evaluable=is.finite(partial_rho)&is.finite(partial_fdr))]
  z[, test_status:=fcase(!gene_expression_available,"gene_expression_unavailable",
            !is.na(pass_expression_filter)&!pass_expression_filter,"failed_expression_variation",
            !test_evaluable,"correlation_undefined",partial_significant==TRUE,"tested_significant",default="tested_nonsignificant")]
  z[, test_reason:=fcase(!gene_expression_available,"no_mapped_TPM_for_gene",erv_sd<1e-8 & gene_sd<1e-8,"both_SD_below_1e-8",
            erv_sd<1e-8,"ERV_SD_below_1e-8",gene_sd<1e-8,"gene_SD_below_1e-8",!test_evaluable,"insufficient_sample_age_or_residual_variation",
            default="passed_original_test_conditions")]
  z[,sparse_warning:=test_evaluable & (erv_n_gt0<=1L | gene_n_gt0<=1L)]
  z[,c("f_raw","f_pc","f_p","f_pp","f_eligible"):=NULL]
  results[[org]] <- z
}
d <- rbindlist(results)
d <- merge(d,loci[,.(locus_id,original_blast_group,catalog_member,n_any_overlapping_genes)],by="locus_id",all.x=TRUE)
d <- merge(d,oldfields,by=c("organ","locus_id","gene_id"),all.x=TRUE,sort=FALSE)
d[,overlap_class:=fifelse(overlap_bp>0,"overlap","nonoverlap")]
d[,S7_status:=fcase(is.na(S7_n),"outside_legacy_test_set",!is.finite(S7_partial_fdr),"legacy_not_evaluable",
                    S7_partial_significant==TRUE,"legacy_significant",default="legacy_tested_nonsignificant")]
d[,nov19_status:=fcase(!in_nov19_freeze,"outside_nov19_test_set",!is.finite(nov19_partial_fdr),"nov19_not_evaluable",
                      nov19_significant==TRUE,"nov19_significant",default="nov19_tested_nonsignificant")]
d[,organ_strength_rank:=frank(-abs(partial_rho),ties.method="min",na.last="keep"),by=organ]
d[,organ_FDR_rank:=frank(partial_fdr,ties.method="min",na.last="keep"),by=organ]
d[,organ_order:=match(organ,organs)]
setorder(d,locus_id,gene_id,organ_order); d[,organ_order:=NULL]
stopifnot(nrow(d)==7L*nrow(pairs),!anyDuplicated(d,by=c("organ","locus_id","gene_id")),
          identical(d$test_evaluable,is.finite(d$partial_fdr)),all(d[test_evaluable==FALSE,is.na(partial_significant)]))
setcolorder(d,c("locus_id","gene_id","gene_symbol","organ","n_organ_samples","n_unique_ages_organ","n_complete_samples","n_unique_ages",
  "rho_raw","p_raw","raw_fdr","partial_rho","p_partial","partial_fdr","test_status","test_reason"))
writeout(d,"all_pair_organ_statistics.tsv")
annotation <- unique(d[,.(locus_id,gene_id,gene_symbol,chrom,erv_start,erv_end,gene_biotype,original_blast_group,catalog_member,
             overlap_bp,overlap_class,n_any_overlapping_genes,in_nov19_freeze)])
rank <- merge(summarize_pairs(d),annotation,by=c("locus_id","gene_id"))
nov <- copy(d[in_nov19_freeze==TRUE]); nov[, `:=`(raw_fdr=nov19_raw_fdr,partial_fdr=nov19_partial_fdr,partial_significant=nov19_significant)]
nov[is.na(partial_rho),partial_significant:=NA]
r0 <- summarize_pairs(nov);r0[,nov19_rank:=competition(r0)]
rank <- merge(rank,r0[,.(locus_id,gene_id,nov19_rank,nov19_same_direction=n_same_direction_significant_organs)],by=c("locus_id","gene_id"),all.x=TRUE)
rank[,global_rank:=competition(rank)]
rank[overlap_class=="overlap",overlap_rank:=competition(.SD)]
rank[overlap_class=="nonoverlap",nonoverlap_rank:=competition(.SD)]
rank[n_evaluable_organs==7L,seven_evaluable_rank:=competition(.SD)]
rank[n_any_overlapping_genes==0,host_free_locus_pair_rank:=competition(.SD)]
rank[, `:=`(initial_candidate=n_evaluable_organs>=5 & n_same_direction_significant_organs>=3,
            high_priority=n_same_direction_significant_organs>=5,seven_organ_candidate=n_same_direction_significant_organs==7)]
rank[,rank_tie_count:=.N,by=global_rank]
setorder(rank,global_rank,locus_id,gene_id)
setcolorder(rank,c("global_rank","locus_id","gene_id","gene_symbol","n_evaluable_organs","n_same_direction_significant_organs","overlap_class"))
writeout(rank,"all_pair_cross_organ_ranking.tsv")
writeout(rank[global_rank<=20],"top20_cross_organ_candidates.tsv")
best <- rank[,{
  sel <- which(global_rank==min(global_rank))
  i <- sel[1]
  list(n_associated_genes=.N,n_evaluable_genes=sum(n_evaluable_organs>0),n_genes_with_significance=sum(n_significant_organs>0),
       best_pair_global_rank=if(max(n_evaluable_organs)>0)global_rank[i] else NA_integer_,
       best_gene_ids=if(max(n_evaluable_organs)>0)paste(gene_id[sel],collapse="|") else NA_character_,
       best_gene_symbols=if(max(n_evaluable_organs)>0)paste(fcoalesce(gene_symbol[sel],gene_id[sel]),collapse="|") else NA_character_,
       n_best_tied=if(max(n_evaluable_organs)>0)length(sel) else NA_integer_,
       best_n_same_direction=if(max(n_evaluable_organs)>0)n_same_direction_significant_organs[i] else NA_integer_,
       best_support_rate=significance_support_rate[i],best_concordant_strength=median_concordant_strength[i])
},by=locus_id]
lr <- merge(loci,best,by="locus_id",all.x=TRUE)
for(k in c("n_associated_genes","n_evaluable_genes","n_genes_with_significance")) set(lr,which(is.na(lr[[k]]) & lr$coordinate_status!="assembly_sequence_absent_from_GTF"),k,0L)
lr[,locus_status:=fcase(coordinate_status=="assembly_sequence_absent_from_GTF","sequence_absent_in_GTF",n_window_genes==0,"no_TSS_in_window",
                        n_evaluable_genes==0,"no_evaluable_pair",default="ranked")]
lr[,locus_rank:=frank(best_pair_global_rank,ties.method="min",na.last="keep")]
setorder(lr,locus_rank,locus_id,na.last=TRUE)
writeout(lr,"all_erv_cross_organ_ranking.tsv")
target <- target_set(loci,pairs)
review <- merge(d,target[,.(locus_id,gene_id)],by=c("locus_id","gene_id"))
review <- merge(review,rank[,.(locus_id,gene_id,global_rank,overlap_rank,nonoverlap_rank,seven_evaluable_rank,
 n_evaluable_organs,n_same_direction_significant_organs,n_raw_significant_organs,n_positive_partial_organs,nov19_rank)],by=c("locus_id","gene_id"))
writeout(review,"audit/target_before_sensitivity.tsv")
writeout(d[,.(n_samples=first(n_organ_samples),n_ages=first(n_unique_ages_organ),n_records=.N,n_raw=sum(is.finite(raw_fdr)),
              n_evaluable=sum(test_evaluable),n_significant=sum(partial_significant==TRUE,na.rm=TRUE),n_raw_significant=sum(raw_significant,na.rm=TRUE),
              missing_gene=sum(!gene_expression_available),failed_expression=sum(test_status=="failed_expression_variation"),
              undefined=sum(test_status=="correlation_undefined"),max_nov19_fdr_change=max(abs(nov19_partial_fdr-partial_fdr),na.rm=TRUE),
              changed_frozen_decisions=sum(partial_significant!=nov19_significant,na.rm=TRUE)),by=organ],"audit/organ_counts.tsv")
writeout(rank[,.N,by=.(n_evaluable_organs,n_same_direction_significant_organs)],"audit/evaluable_by_support.tsv")
capture.output(sessionInfo(),file=audit("R_session.txt"))
