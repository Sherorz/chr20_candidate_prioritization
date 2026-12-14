suppressPackageStartupMessages({library(data.table);library(mgcv);library(matrixStats)})
setDTthreads(1)
root=normalizePath('../../..'); a=file.path(root,'2026.11.8/two_track_exploration_20261108/track_A_locus_first')
v=file.path(root,'未命名文件夹/results/dynamic_locus_family_fig5_v1_20260907')
for(f in c('core','fit','pipeline'))source(file.path(v,'code/R',paste0(f,'.R')))
orgs=c('brain','cerebellum','heart','kidney','liver','ovary','testis')
at=fread(file.path(a,'tables/A_locus_dynamics.tsv'))[species=='human']
dr=fread(file.path(a,'tables/A_native_directional_patterns.tsv'))[species=='human']
T0=fread('source_data/target_samples.tsv')
writeT=function(d,f)fwrite(d,f,sep='\t',na='NA',quote=FALSE)
cache=function(o)readRDS(file.path(a,'cache',paste0('human_',o,'.rds')))
form=function(adj)if(adj)y~s(log_age,bs='cr',k=kk)+sex else y~s(log_age,bs='cr',k=kk)
afit=function(y,md,adj,grid){
 kk=min(6L,max(3L,uniqueN(md$age_dpc)-1L)); z=data.frame(log_age=log1p(md$age_dpc),sex=factor(md$sex),y=log2(y+1))
 fm=form(adj);environment(fm)=environment()
 f=gam(fm,data=z,method='REML')
 L=Reduce('+',lapply(levels(z$sex),function(sx)predict(f,newdata=data.frame(log_age=log1p(grid),sex=factor(rep(sx,length(grid)),levels=levels(z$sex))),type='lpmatrix')))/nlevels(z$sex)
 list(pred=drop(L%*%coef(f)),se=sqrt(pmax(rowSums((L%*%f$Vp)*L),0)),p=summary(f)$s.table[1,'p-value'],dev=summary(f)$dev.expl,df=f$df.residual)
}
analyze=function(o){
 q=cache(o); dev=which(q$metadata$development_inclusion); md=q$metadata[dev];ids=q$eligibility$original_locus_id
 tab=at[organ==o][match(ids,original_locus_id)]
 stopifnot(identical(tab$original_locus_id,ids),length(ids)==6468)
 adj=any(tab$sex_adjustment); y=log2(q$tpm[,dev]+1); grid=q$native_age_grid
 fit=which(tab$model_status=='FIT_OK'); zz=q$native_prediction[fit,]; k=6L;kk=k
 # Reconstruct fitted values from the stored model coefficients in the original basis.
 des=data.frame(log_age=log1p(md$age_dpc),sex=factor(md$sex),y=y[fit[1],])
 fm=form(adj); environment(fm)=environment()
 G=gam(fm,data=des,method='REML',fit=FALSE)
 cf=do.call(rbind,lapply(q$models[ids[fit]],function(x)x$coefficients))
 stopifnot(all(is.finite(cf)),all(tab$k[fit]==6))
 devexp=1-rowSums((y[fit,]-cf%*%t(G$X))^2)/((length(dev)-1)*rowVars(y[fit,]))
 for(i in fit[c(1,length(fit))]){
  check=afit(q$tpm[i,dev],md,adj,grid)
  stopifnot(abs(check$dev-devexp[match(i,fit)])<1e-6,max(abs(check$pred-q$native_prediction[i,]))<1e-6)
 }
 pmax0=function(x)pmax(x,0)
 tm=log1p(pmax0(2^zz-1))
 am=rowQuantiles(tm,probs=c(.1,.9)); peak=grid[max.col(zz,ties.method='first')]
 tt=t(apply(q$predictions[fit,,drop=FALSE],1,function(r){r[!is.finite(q$prediction_ages)|q$prediction_ages<min(md$age_dpc)|q$prediction_ages>max(md$age_dpc)]=NA_real_;n=sum(is.finite(r));c(n,if(n>=5)tau_score(pmax(2^r-1,0)) else NA_real_)}))
 tab[fit,`:=`(dev_expl=devexp,log1p_p90_p10=am[,2]-am[,1],log1p_range=rowMaxs(tm)-rowMins(tm),peak_day=peak,peak_fitted_tpm=pmax(2^rowMaxs(zz)-1,0),endpoint_delta_log2p1=zz[,ncol(zz)]-zz[,1],node_n=tt[,1],node_tau=tt[,2])]
 tab=dr[organ==o,.(original_locus_id,native_direction,observed_amplitude,timing_status)][tab,on='original_locus_id']
 tab[,locus_id:=original_locus_id]
 ss=T0[organ==o];ss[,A_sample:=sample_id%in%md$sample_id];writeT(ss,paste0('audit/samples_',o,'.tsv'))
 paths=list()
 for(w in unique(ss$feature)){
  r=ss[feature==w]; val=r$TPM[match(md$sample_id,r$sample_id)]
  ac=afit(val,md,adj,grid);j=match(r$id[1],ids)
  if(!is.na(j)){stopifnot(all(val==q$tpm[j,dev]),max(abs(ac$pred-q$native_prediction[j,]))<1e-6,abs(ac$p-tab$p_age[j])<1e-6)}
  paths[[w]]=data.table(feature=w,organ=o,model='A',day=grid,fitted_log=ac$pred,se=ac$se,fitted_tpm=pmax(2^ac$pred-1,0),p=ac$p,dev_expl=ac$dev)
  # V10 trajectory only if eligible or a reference gene, without relaxing any primary prefilter.
  if(is.na(j)||compute_prefit_metrics(r$TPM,r$age_dpc)$prefit_eligible_20){
   f=fit_one_locus(r$TPM,r$age_dpc)
   paths[[paste0(w,'V')]]=data.table(feature=w,organ=o,model='V10',day=f$grid$native_age_dpc,fitted_log=f$grid$fitted_log2,se=f$grid$se,fitted_tpm=f$grid$fitted_tpm,p=f$summary$p_value,dev_expl=NA_real_)
  }
 }
 writeT(rbindlist(paths),paste0('audit/curves_',o,'.tsv'))
 tab
}
if(!exists('skipA')){
 aa=rbindlist(lapply(orgs,analyze))
 aa[,A_organ_tau:=if(sum(is.finite(peak_fitted_tpm))>=3)tau_score(peak_fitted_tpm) else NA_real_,by=locus_id]
 writeT(aa,'audit/A_metrics.tsv.gz')
 for(k in c('curves','samples'))writeT(rbindlist(lapply(orgs,function(o)fread(paste0('audit/',k,'_',o,'.tsv')))),paste0('source_data/',k,'.tsv'))
}
