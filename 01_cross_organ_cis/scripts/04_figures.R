source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))),"common.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ggrepel)})
r <- readout("all_pair_cross_organ_ranking.tsv")
tgt <- readout("chr20_chr11_pair_review.tsv")
d <- fread(file.path(out,"all_pair_organ_statistics.tsv"),select=c("organ","locus_id","gene_id","partial_rho","partial_fdr","partial_significant"))
target <- unique(tgt[,.(locus_id,gene_id,gene_symbol,global_rank)])
pal <- c(CSNK2A1="#AC482C",TBC1D20="#D17643",RSF1="#245E7B",INTS4="#488488")
ink <- "#213D4B"; light <- "#CFD8D8"; teal <- "#367474"
theme_set(theme_minimal(base_family="Helvetica",base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
 plot.title=element_text(face="bold",size=14,color=ink),plot.subtitle=element_text(size=10,color=ink),axis.title=element_text(color=ink),
 legend.position="bottom",legend.title=element_blank(),plot.caption=element_text(size=9,hjust=0,color="#40515B"),strip.text=element_text(face="bold",color=ink)))
fmt <- scales::label_number(big.mark=",",accuracy=1)
export <- function(plot,name,w,h) {
  ggsave(file.path(out,"figures",paste0(name,".pdf")),plot,width=w,height=h,device=grDevices::cairo_pdf,bg="white")
  ggsave(file.path(out,"figures",paste0(name,".png")),plot,width=w,height=h,device=ragg::agg_png,dpi=320,bg="white")
}
source_data <- function(x,f) writeout(x,paste0("figures/source_data/",f,".tsv"))
# A. Keep untestable windows visible as a separate part of the zero-support column.
a <- r[,.(pairs=.N),by=.(organs=n_significant_organs,coverage=ifelse(n_evaluable_organs==0,"No evaluable organ","At least one evaluable organ"))]
a <- merge(CJ(organs=0:7,coverage=unique(a$coverage)),a,all.x=TRUE);a[is.na(pairs),pairs:=0L]
source_data(a,"A_significant_organs")
labels <- a[,.(pairs=sum(pairs)),by=organs]
p <- ggplot(a,aes(organs,pairs,fill=coverage))+geom_col(width=.72)+geom_text(data=labels,aes(organs,pairs,label=fmt(pairs)),inherit.aes=FALSE,vjust=-.6,size=3.3)+
 scale_x_continuous(breaks=0:7)+scale_y_continuous(labels=fmt,expand=expansion(mult=c(0,.1)))+
 scale_fill_manual(values=c("No evaluable organ"=light,"At least one evaluable organ"=teal))+
 labs(title="A   Number of organs with a significant association",subtitle="Each genomic ERV–gene pair contributes once.",
      x="Significant organs, either direction",y="ERV–gene pairs")
export(p,"A_significant_organs",7.5,4.2)
# B. Relative frequencies under two denominator choices; all 0–7 bins retained.
b <- rbindlist(lapply(c("All genomic pairs","Pairs with an evaluable organ"),function(scope){
  v <- if(scope=="All genomic pairs") r else r[n_evaluable_organs>0]
  f <- v[,.(pairs=.N),by=.(overlap_class,k=n_same_direction_significant_organs)]
  f <- merge(CJ(overlap_class=c("overlap","nonoverlap"),k=0:7),f,all.x=TRUE);f[is.na(pairs),pairs:=0L]
  f[,denominator:=sum(pairs),by=overlap_class];f[,fraction:=pairs/denominator];f[,scope:=scope];f
}))
source_data(b,"B_overlap")
p <- ggplot(b,aes(k,100*fraction,fill=overlap_class))+geom_col(position=position_dodge(width=.78),width=.72)+facet_wrap(~scope,ncol=1)+
 scale_x_continuous(breaks=0:7)+scale_y_continuous(transform="sqrt",breaks=c(0,1,5,10,25,50,75,100),labels=function(x)paste0(x,"%"))+
 scale_fill_manual(values=c(overlap="#BC7547",nonoverlap=teal),labels=c(nonoverlap="No overlap with paired gene",overlap="Overlap with paired gene"))+
 labs(title="B   Cross-organ support by gene overlap",subtitle="Percentages on a square-root scale show the low-frequency tail.",x="Same-direction significant organs",y="Percentage within overlap class",
 caption="Overlap uses the complete ERV interval and the span of its paired gene (Ensembl 112).")
export(p,"B_overlap",7.5,5.5)
# C. Exact competition rank selects the rows. Stable IDs substitute for missing gene symbols.
top <- r[global_rank<=20]
h <- merge(top[,.(global_rank,locus_id,gene_id,gene_symbol,chrom,erv_start,erv_end)],d,by=c("locus_id","gene_id"))
h[,row_label:=sprintf("%02d   chr%s:%s–%s   %s",global_rank,chrom,erv_start,erv_end,fcoalesce(gene_symbol,gene_id))]
h[,row_label:=factor(row_label,levels=rev(unique(h[order(global_rank),row_label])))];h[,organ:=factor(organ,levels=organs)]
source_data(h,"C_top20_heatmap")
p <- ggplot(h,aes(organ,row_label,fill=partial_rho))+geom_tile(color="white",linewidth=.35)+
 geom_text(aes(label=sprintf("%.2f",partial_rho),color=abs(partial_rho)>.62),size=2.7)+scale_color_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
 scale_fill_gradient2(low="#285B83",mid="#F6F5ED",high="#A83F2B",limits=c(-1,1),name="Partial rho",na.value=light)+
 scale_x_discrete(position="top",labels=tools::toTitleCase)+theme(panel.grid=element_blank(),axis.text.y=element_text(size=8),legend.title=element_text())+
 labs(title="C   The 20 highest-ranked ERV–gene pairs",subtitle="Age-adjusted Spearman correlations across all seven organs.",
      x=NULL,y=NULL,caption="Cell values are partial rho. Rank uses all evaluable organs.")
export(p,"C_top20_heatmap",9,7.1)
# D. All 28 estimates, including those below the FDR/effect threshold.
forest <- copy(tgt);forest[,organ:=factor(organ,levels=rev(organs))]
forest[,facet:=factor(paste0("chr",chrom,"  ·  ",gene_symbol),levels=c("chr20  ·  CSNK2A1","chr20  ·  TBC1D20","chr11  ·  RSF1","chr11  ·  INTS4"))]
source_data(forest[,.(locus_id,gene_id,gene_symbol,organ,n_organ_samples,partial_rho,partial_fdr,ci_low,ci_high,partial_significant)],"D_target_forest")
p <- ggplot(forest,aes(partial_rho,organ))+geom_vline(xintercept=0,color="#9BA6AA",linetype=2)+
 geom_segment(aes(x=ci_low,xend=ci_high,yend=organ),color=ink,linewidth=.55)+geom_point(aes(shape=partial_significant),color=ink,size=2.6)+
 scale_shape_manual(values=c("TRUE"=16,"FALSE"=1),labels=c("FALSE"="Below threshold","TRUE"="Passed threshold"))+
 facet_wrap(~facet,ncol=2)+scale_y_discrete(labels=tools::toTitleCase)+scale_x_continuous(limits=c(-1,1),breaks=seq(-1,1,.5))+
 labs(title="D   Partial correlations for the four focal pairs",x="Partial Spearman rho",y=NULL,
 caption="Bars show pointwise 95% paired-bootstrap intervals. Filled points pass organ-wide BH and the effect cutoff.")
export(p,"D_target_forest",8.2,5.5)
# E. Every pair occupies a displayed position, including ties and fully unevaluable pairs.
e <- copy(r);e[,display_position:=seq_len(.N)]
e <- merge(e,target[,.(locus_id,gene_id,focus=gene_symbol)],by=c("locus_id","gene_id"),all.x=TRUE,sort=FALSE)
setorder(e,display_position)
source_data(e[,.(locus_id,gene_id,global_rank,display_position,rank_tie_count,n_evaluable_organs,n_same_direction_significant_organs,focus)],"E_global_rank")
lab <- e[!is.na(focus)];lab[,label:=paste0(focus,"   #",fmt(global_rank))]
br <- c(1,10,100,1000,10000,nrow(e))
scale_rank <- function() scale_x_log10(breaks=br,labels=fmt,limits=c(1,nrow(e)*1.03),expand=expansion(mult=c(0,.01)))
g1 <- ggplot(e,aes(display_position,n_same_direction_significant_organs))+
 annotate("rect",xmin=min(e[n_evaluable_organs==0,display_position]),xmax=nrow(e),ymin=-.3,ymax=7.2,fill="#E2E7E7")+
 geom_step(color=teal,linewidth=.85)+geom_point(data=lab,aes(color=focus),size=2.7)+scale_color_manual(values=pal,guide="none")+
 scale_rank()+scale_y_continuous(breaks=0:7)+labs(title="E   Positions in the complete ranking",x=NULL,y="Same-direction\nsignificant organs")
lab[,track:=factor(label,levels=rev(lab[order(global_rank),label]))]
g2 <- ggplot(lab,aes(display_position,track,color=focus))+geom_segment(aes(x=1,xend=display_position,yend=track),linewidth=.55)+geom_point(size=2.6)+
 scale_color_manual(values=pal,guide="none")+scale_rank()+labs(x="Position across all genomic pairs (log scale)",y=NULL,
 caption="Equal scores share a rank. The shaded tail contains pairs with no evaluable organ.")
export(g1/g2+plot_layout(heights=c(1.55,1)),"E_global_rank",8.2,5.7)
# F. Horizontal offsets only prevent overplotting. The unjittered count is in the source table.
set.seed(20261211); f <- copy(e);f[,x_display:=n_same_direction_significant_organs+runif(.N,-.22,.22)];f[!is.na(focus),x_display:=n_same_direction_significant_organs]
source_data(f[,.(locus_id,gene_id,n_same_direction_significant_organs,n_evaluable_organs,median_abs_partial_rho,x_display,focus)],"F_support_strength")
p <- ggplot(f[n_evaluable_organs>0],aes(x_display,median_abs_partial_rho))+geom_point(color="#466C78",alpha=.18,size=.55)+
 geom_point(data=f[!is.na(focus)],aes(color=focus),size=3.2,shape=18)+
 geom_label_repel(data=f[!is.na(focus)],aes(label=focus,color=focus),seed=25,size=3,min.segment.length=0,show.legend=FALSE,box.padding=.45)+
 scale_color_manual(values=pal,guide="none")+scale_x_continuous(breaks=0:7,limits=c(-.5,7.5))+scale_y_continuous(limits=c(0,1))+
 labs(title="F   Organ support and median association strength",x="Same-direction significant organs",y="Median absolute partial rho",
 caption=sprintf("Each point is a pair. Strength is undefined for %s pairs with no evaluable organ.",fmt(sum(f$n_evaluable_organs==0))))
export(p,"F_support_strength",8,4.8)
