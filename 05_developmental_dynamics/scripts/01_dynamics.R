suppressPackageStartupMessages({library(data.table);library(mgcv);library(matrixStats)})
setDTthreads(1); options(stringsAsFactors=FALSE)
root=normalizePath('../../..')
v=file.path(root,'未命名文件夹/results/dynamic_locus_family_fig5_v1_20260907')
a=file.path(root,'2026.11.8/two_track_exploration_20261108/track_A_locus_first')
b=file.path(root,'2026.11.15/birth_ERV_pairs_20261116')
for(f in c("core","fit","pipeline")) source(file.path(v,"code/R",paste0(f,'.R')))
source(file.path(v,"code/config.R"))
cfg=analysis_config(v)
for(e in parse(file.path(v,'code/run_analysis.R'))) if(is.call(e)&&as.character(e[[1]])[1]=='<-'&&as.character(e[[2]])[1]=='extract_profile_metrics') eval(e)
writeT=function(d,f)fwrite(d,f,sep='\t',na='NA',quote=FALSE)
targets=c(chr20='NC_000020.11_Homo_sa_467862_472902',chr11='NC_000011.10_Homo_sa_77885529_77899042',CSNK2A1='ENSG00000101266',TBC1D20='ENSG00000125875',RSF1='ENSG00000048649',INTS4='ENSG00000149262')
orgs=c('brain','cerebellum','heart','kidney','liver','ovary','testis')
m=unique(fread(cfg$v10_metadata,select=c('species','sample_id','tissue','age_dpc','age','sex','stage','stage_group','stage_id'))[species=='human'], by='sample_id')
setnames(m,'tissue','organ')
s=fread('../03_nonoverlapping_cis/audit/sample_map.tsv')
m=s[,.(sample_id,days,individual_known,run_accession,public_age_with_unit_raw)][m,on='sample_id']
anch=fread(cfg$anchors)[species=='human'&qc_status=='pass',.(source_age_dpc,matched_stage_index=mapping_midpoint_index)]
birth=fread(cfg$birth)[species=='human'&mapping_variant=='midpoint',birth_matched_stage_index][1]
cache=readRDS(file.path(root,'2026.11.19/ERV_cell_candidate_screen/cis/mapped_expression_cache.rds'))
X=cache$erv_tpm; ids=rownames(X); stopifnot(length(ids)==7586,!anyDuplicated(ids),nrow(m)==297,setequal(colnames(X),m$sample_id),all(is.finite(X)),min(X)>=0)
txraw=fread(file.path(root,'归档/data/02_processed/gene_TPM/human_gene_TPM.csv'),check.names=FALSE)
txmap=unique(fread(file.path(root,'归档/data/02_processed/转录本_gene/human_mart_export.csv'))[,.(tid=get('Transcript stable ID'),gid=get('Gene stable ID'))])
txid=sub('\\.[0-9]+$','',txraw[[1]]); ss=colnames(X)
stopifnot(!anyDuplicated(txmap$tid),all(X==as.matrix(txraw[match(ids,txid),..ss])))
ts=txmap$gid[match(txid,txmap$tid)]; ii=which(!is.na(ts))
genes=rowsum(as.matrix(txraw[ii,..ss]),ts[ii],reorder=FALSE)
stopifnot(setequal(rownames(cache$gene_tpm),rownames(genes)),max(abs(genes[rownames(cache$gene_tpm),ss]-cache$gene_tpm[,ss]))<1e-7)
annot=fread(cfg$expression_files[['human']],check.names=FALSE)
stopifnot(all(X[annot$Gene_ID,ss]==as.matrix(annot[,..ss])))
subX=rbind(X[targets[1:2],],genes[targets[-(1:2)],]);rownames(subX)=names(targets)
rm(genes,txraw,cache,txmap,annot);invisible(gc())
writeT(m,'audit/metadata.tsv')
writeT(rbindlist(lapply(names(targets),function(w) cbind(m,feature=w,id=unname(targets[w]),TPM=subX[w,m$sample_id]))),'source_data/target_samples.tsv')
oldtau=fread(file.path(v,'data/locus_timing_tau_cis.tsv.gz'),select=c('species','organ','locus_id','organ_tau','temporal_tau','timing_class','gam_fdr','dynamic_primary'))[species=='human']
atab=fread(file.path(a,'tables/A_locus_dynamics.tsv'))[species=='human']
# Original mathematical model. Add a return field for explained deviance only.
ff=paste(deparse(fit_one_locus,width.cutoff=500),collapse='\n')
ff=sub('smooth_table <- summary(model)', 'dev_expl <- summary(model)$dev.expl; smooth_table <- summary(model)',ff,fixed=TRUE)
ff=sub('values <- pmax','dev_expl <- NA_real_; values <- pmax',ff,fixed=TRUE)
ff=gsub('fit_status = fit_status,','dev_expl = dev_expl, fit_status = fit_status,',ff,fixed=TRUE)
fit_extra=eval(parse(text=ff))
stopifnot('dev_expl'%in%names(fit_extra(1:20,1:20)$summary))
near_stage=function(day,md){
 if(!is.finite(day))return(NA_character_)
 paste(unique(md$age[abs(md$age_dpc-day)==min(abs(md$age_dpc-day))]),collapse='|')
}
amplitude=function(x)diff(quantile(x,c(.1,.9),names=FALSE))
# Preserve original T50 classification. Direction is an endpoint description only.
one=function(i,z,md){
 f=fit_extra(z[i,],md$age_dpc)
 g=f$grid; if(is.null(g))stop('fit failure')
 pr=extract_profile_metrics(g,anch,birth)$metrics
 delta=diff(range(g$native_log_age)); h=log1p(g$fitted_tpm)
 data.table(locus_id=rownames(z)[i],f$summary,log1p_p90_p10=amplitude(h),log1p_range=diff(range(h)),end_minus_start_log2=tail(g$fitted_log2,1)-g$fitted_log2[1],nearest_observed_stage=near_stage(f$summary$peak_native_age_dpc,md),
 temporal_tau=if(is.null(pr))NA_real_ else pr$temporal_tau,n_ref=if(is.null(pr))NA_integer_ else pr$supported_reference_stage_n,t50_class=if(is.null(pr))NA_character_ else pr$timing_class,activation_t50=if(is.null(pr))NA_real_ else pr$activation_t50,peak_aligned_stage=if(is.null(pr))NA_real_ else pr$peak_aligned_stage,multimodal=if(is.null(pr))NA else pr$multimodal)
}
run=function(o){
 md=m[organ==o]; z=X[,md$sample_id]; age=md$age_dpc
 d=data.table(locus_id=ids,organ=o,mean_tpm=rowMeans(z),median_tpm=rowMedians(z),max_tpm=rowMaxs(z),gt0_fraction=rowMeans(z>0),compute_matrix_prefit_metrics(z,age))
 old=fread(file.path(v,'checkpoints/gam',paste0('human__',o,'.tsv.gz')))
 dense=fread(file.path(v,'checkpoints/dense',paste0('human__',o,'.tsv.gz')))
 ix=match(old$locus_id,ids)
 stopifnot(all(d$prefit_eligible_20[ix]==old$gam_eligible),max(abs(d$mean_tpm[ix]-old$mean_tpm))<1e-7,all(dense$locus_id%in%old[dynamic_primary==TRUE,locus_id]))
 pp=rbindlist(lapply(which(d$prefit_eligible_10),one,z=z,md=md))
 d=pp[d,on='locus_id'];d[is.na(fit_status),fit_status:='not_prefit_eligible']
 oi=match(ids,old$locus_id)
 d[,in_original_Fig5:=!is.na(oi)]
 test=d$in_original_Fig5 & d$prefit_eligible_10
 err=function(x,y)max(abs(x-y),na.rm=TRUE)
 ep=err(d$p_value[test],old$p_value[oi[test]]); ea=err(d$robust_amplitude[test],old$robust_amplitude[oi[test]])
 et=err(d$temporal_tau,old$temporal_tau[oi])
 cat(o,'max differences',ep,ea,et,'\n')
 stopifnot(ep<1e-6,ea<1e-6,et<1e-6)
 # Keep exact old P and amplitude for original ERV IDs.
 for(j in c('p_value','robust_amplitude','peak_fitted_tpm','peak_native_age_dpc','effective_df')) set(d,which(test),j,old[[j]][oi[test]])
 d[,original_Fig5_FDR:=old$gam_fdr[oi]]
 d[,original_Fig5_dynamic:=ifelse(old$gam_eligible[oi],old$dynamic_primary[oi],NA)]
 d=as.data.table(apply_stratum_fdr(as.data.frame(d)))
 d[,prefit_reason:=paste0(ifelse(n_samples<8,'N<8|',''),ifelse(n_unique_ages<5,'ages<5|',''),ifelse(n_detected_ages<3,'detected_ages<3|',''),ifelse(detection_rate_tpm_ge_0_1<.2,'detected_fraction<20%|',''),ifelse(maximum_native_age_median_tpm<1,'max_age_median<1|',''))]
 d[,prefit_reason:=ifelse(gam_eligible,'eligible',sub('[|]$','',prefit_reason))]
 d[,trend:=fifelse(end_minus_start_log2>0,'up',fifelse(end_minus_start_log2<0,'down','unchanged'))]
 d[,pattern:=ifelse(!gam_eligible,NA_character_,ifelse(dynamic_primary,t50_class,'not_dynamic'))]
 d[,stability_passes:=ifelse(gam_eligible,as.integer(dynamic_primary)+dynamic_strict+dynamic_detection_10+dynamic_detection_30,NA_integer_)]
 d[gam_eligible==FALSE,c('dynamic_primary','dynamic_strict','dynamic_relaxed','stable_across_thresholds'):=NA]
 d[gam_eligible_10==FALSE,dynamic_detection_10:=NA];d[gam_eligible_30==FALSE,dynamic_detection_30:=NA]
 d[,boundary_peak:=abs(peak_native_age_dpc-min(age))<=diff(range(age))/400+1e-10 | abs(peak_native_age_dpc-max(age))<=diff(range(age))/400+1e-10]
 d[,species:='human']
 writeT(data.table(organ=o,old_n=nrow(old),old_fits=sum(test),dense_rows=nrow(dense),old_dynamic=sum(old$dynamic_primary),new_n=nrow(d),new_eligible=sum(d$gam_eligible),dynamic=sum(d$dynamic_primary,na.rm=T),max_diff_p=ep,max_diff_amplitude=ea,max_diff_tau=et),paste0('audit/check_',o,'.tsv'))
 writeT(d,paste0('audit/v_',o,'.tsv.gz'))
}
nt=as.integer(Sys.getenv('ERV05_CORES','5'))
results=parallel::mclapply(orgs,run,mc.cores=nt,mc.preschedule=FALSE)
if(any(vapply(results,inherits,logical(1),"try-error")))print(results)
stopifnot(!any(vapply(results,inherits,logical(1),'try-error')))
allV=rbindlist(lapply(orgs,function(o)fread(paste0('audit/v_',o,'.tsv.gz'))))
ot=as.data.table(compute_organ_tau_table(as.data.frame(allV)))
allV=ot[allV,on=c('species','locus_id')]
allV[is.na(n_eligible_organs),n_eligible_organs:=0L]
stopifnot(max(abs(oldtau$organ_tau-ot$organ_tau[match(oldtau$locus_id,ot$locus_id)]),na.rm=T)<1e-6)
writeT(allV,'audit/V10_metrics.tsv.gz')
capture.output(sessionInfo(),file='audit/sessionInfo.txt')
