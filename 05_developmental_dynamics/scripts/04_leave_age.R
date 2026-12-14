skipA=TRUE
source("scripts/02_secondary.R")
U=fread('candidate_union.tsv')$erv_id
M=fread('all_erv_developmental_metrics.tsv')[erv_id%in%U]
m=fread('audit/metadata.tsv')
X=readRDS(file.path(root,'2026.11.19/ERV_cell_candidate_screen/cis/mapped_expression_cache.rds'))$erv_tpm[U,]
calc=function(o){
 q=cache(o); md=q$metadata[development_inclusion==TRUE];adj=any(q$eligibility$sex_adjustment)
 d=M[organ==o]; out=list()
 for(id in U)for(mdl in c('A','V10')){
  vrow=d[erv_id==id]
  isA=mdl=='A'
  if(if(isA)vrow$A_model_status!='FIT_OK' else !vrow$gam_eligible)next
  meta=if(isA)md else m[organ==o];age=meta$age_dpc;vals=X[id,meta$sample_id]
  base=function(mask){
    ages=age[mask]; x=vals[mask]
    if(isA){
     if(length(x)<8||uniqueN(ages)<5||sum(x>=.1)<2||diff(range(x))<1e-10)return(NULL)
     z=expm1(seq(min(log1p(ages)),max(log1p(ages)),length.out=60))
     re=afit(x,meta[mask],adj,z)
     if(re$df<4)return(NULL)
     return(list(z=z,y=re$pred,p=re$p))
    }
    if(!compute_prefit_metrics(x,ages)$prefit_eligible_20)return(NULL)
    re=fit_one_locus(x,ages)
    if(is.null(re$grid))stop("fit failed")
    list(z=re$grid$native_age_dpc,y=re$grid$fitted_log2,p=re$summary$p_value)
  }
  allfit=base(rep(TRUE,length(age)));stopifnot(!is.null(allfit),abs(allfit$p-(if(isA)vrow$A_p_age else vrow$p_value))<1e-6)
  for(h in sort(unique(age))){
   one=base(age!=h)
   item=data.table(erv_id=id,organ=o,model=mdl,removed_day=h,removed_n=sum(age==h),remaining_n=sum(age!=h),remaining_ages=uniqueN(age)-1,full_p=allfit$p,eligible=!is.null(one))
   if(!is.null(one)){
     y=one$y; x=approx(log1p(allfit$z),allfit$y,xout=log1p(one$z),rule=1)$y
     stopifnot(all(is.finite(x)))
     item[,`:=`(from=min(one$z),to=max(one$z),nominal_p=one$p,full_change_common=tail(x,1)-x[1],loo_change=tail(y,1)-y[1],trend_retained=sign(tail(y,1)-y[1])==sign(tail(x,1)-x[1]),curve_r=if(sd(y)>0&&sd(x)>0)cor(x,y) else NA_real_,max_abs_log_difference=max(abs(x-y)),loo_log_range=diff(range(y)),loo_abs_amp=diff(quantile(y,c(.05,.95),names=FALSE)))]
   }
   out[[length(out)+1]]=item
  }
 }
 rbindlist(out,fill=TRUE)
}
out=parallel::mclapply(orgs,calc,mc.cores=as.integer(Sys.getenv('ERV05_CORES','5')),mc.preschedule=FALSE)
stopifnot(all(vapply(out,is.data.table,logical(1))))
loo=rbindlist(out,fill=TRUE)
writeT(loo,'source_data/leave_one_age.tsv.gz')
safe=function(x,fun)if(any(is.finite(x)))fun(x[is.finite(x)]) else NA_real_
agg=loo[,.(attempted=.N,valid=sum(eligible),same_trend=sum(trend_retained,na.rm=TRUE),nominal_p_lt05=sum(nominal_p<.05,na.rm=TRUE),median_curve_r=safe(curve_r,median),min_curve_r=safe(curve_r,min),min_p=safe(nominal_p,min),max_p=safe(nominal_p,max),largest_change=safe(max_abs_log_difference,max),most_influential_age=if(any(eligible))removed_day[which.max(max_abs_log_difference)] else NA_real_,max_range=safe(loo_log_range,max)),by=.(erv_id,organ,model)]
writeT(agg,"leave_one_age_summary.tsv")
