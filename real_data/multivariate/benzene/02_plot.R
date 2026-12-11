# Original two-panel layout: adjusted p-value ratios and total-sample-size ratios.
# Classic is the dashed ratio=1 reference; Shared U and BOOTEI are plotted.
# Positive-effect endpoints contribute to the sample-size panel only if the
# 80% target is reached by both methods on the grid; no extrapolation/smoothing.
script_dir<-function() {
  f<-vapply(sys.frames(),function(z)if(is.null(z$ofile))""else z$ofile,"");f<-f[nzchar(f)]
  if(!length(f))f<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
  if(length(f))dirname(normalizePath(tail(f,1L)))else normalizePath(getwd())
}
required<-c("ggplot2","patchwork","scales")
missing<-required[!vapply(required,requireNamespace,logical(1L),quietly=TRUE)]
if(length(missing))stop("Install R packages: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
DIR<-script_dir()
z<-readRDS(file.path(DIR,"results.rds"))
if(!isTRUE(z$complete))stop("Complete BENZENE_STAGE=all before plotting both panels.")
METHODS<-c("randomized","bootei")
LABELS<-c(randomized="Shared U",bootei="BOOTEI")
COLOURS<-c(randomized="#0072B2",bootei="#D55E00")
SHAPES<-c(randomized=5L,bootei=16L)
p<-z$observed;s<-z$targets
pdat<-do.call(rbind,lapply(METHODS,function(method) data.frame(
  contrast_id=p$contrast_id,endpoint_id=p$endpoint_id,method=method,
  p_classic=p$p_classic,p_method=p[[paste0("p_",method)]],
  ratio=p[[paste0("p_",method)]]/p$p_classic)))
sdat<-do.call(rbind,lapply(METHODS,function(method) {
  N<-s[[paste0("N_",method)]]
  ok<-s$positive_effect & is.finite(s$N_classic) & is.finite(N)
  data.frame(contrast_id=s$contrast_id[ok],endpoint_id=s$endpoint_id[ok],method=rep(method,sum(ok)),
    N_classic=s$N_classic[ok],N_method=N[ok],ratio=N[ok]/s$N_classic[ok])
}))
if(any(!is.finite(pdat$ratio))||any(pdat$ratio>1+1e-12)||any(sdat$ratio>1+1e-12))
  stop("Invalid ratio or failure of paired dominance.")
pdat$method<-factor(pdat$method,levels=METHODS)
sdat$method<-factor(sdat$method,levels=METHODS)
low<-max(0,floor((min(c(pdat$ratio,sdat$ratio))-.02)*20)/20)
lims<-c(low,1.025);breaks<-pretty(c(low,1),n=5)
breaks<-sort(unique(c(breaks[breaks>=low&breaks<=1],1)))
style<-function()theme_classic(base_size=10)+theme(
  axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),
  axis.text=element_text(colour="black"),plot.title=element_text(hjust=.5,face="plain"),
  legend.position="bottom",legend.title=element_blank(),
  legend.key.width=grid::unit(.65,"cm"),plot.margin=margin(6,8,5,6))
scales_common<-function()list(
  scale_colour_manual(values=COLOURS,breaks=METHODS,labels=unname(LABELS),drop=FALSE),
  scale_shape_manual(values=SHAPES,breaks=METHODS,labels=unname(LABELS),drop=FALSE),
  scale_y_continuous(limits=lims,breaks=breaks,expand=expansion(mult=c(0,0))))
p1<-ggplot(pdat,aes(p_classic,ratio,colour=method,shape=method))+
  geom_hline(yintercept=1,linewidth=.5,linetype="dashed",colour="#666666")+
  geom_point(size=2,stroke=.65,alpha=.70)+
  scale_x_continuous(limits=c(0,1),breaks=c(0,.25,.5,.75,1),
    labels=c("0","0.25","0.50","0.75","1"),expand=expansion(mult=c(.01,.01)))+
  scales_common()+labs(title="Adjusted p-values",x="Classic FWER-adjusted p-value",
    y="Method / Classic adjusted p-value")+style()
if(nrow(sdat)) {
  nb<-c(20,50,100,300,1000,2000);rr<-range(sdat$N_classic)
  nb<-nb[nb>=rr[1L]&nb<=rr[2L]]
  if(length(nb)<2L)nb<-sort(unique(c(nb,rr)))
  p2<-ggplot(sdat,aes(N_classic,ratio,colour=method,shape=method))+
    geom_hline(yintercept=1,linewidth=.5,linetype="dashed",colour="#666666")+
    geom_point(size=2,stroke=.65,alpha=.70)+
    scale_x_log10(breaks=nb,labels=scales::label_number(accuracy=1),
                 expand=expansion(mult=c(.04,.04)))+
    scales_common()+labs(title="Required sample size",x="Classic required total sample size",
      y="Method / Classic required total sample size")+style()
} else {
  p2<-ggplot()+annotate("text",x=0,y=0,
    label="No positive-effect endpoint reached the target\nunder both methods on this grid.",size=3.5)+
    theme_void()+labs(title="Required sample size")+
    theme(plot.title=element_text(hjust=.5,size=10))
}
fig<-(p1+p2)+plot_layout(ncol=2,guides="collect")
fig<-fig&theme(legend.position="bottom")
ggsave(file.path(DIR,"benzene.pdf"),fig,width=11.8,height=5.3,units="in")
if(interactive())print(fig)
summary<-do.call(rbind,lapply(METHODS,function(method) {
  a<-pdat[pdat$method==method,,drop=FALSE];b<-sdat[sdat$method==method,,drop=FALSE]
  N<-s[[paste0("N_",method)]]
  data.frame(method=LABELS[method],endpoint_pvalues=nrow(a),
    pvalues_reduced=sum(a$ratio<1-1e-12),discoveries=sum(a$p_method<=z$config$alpha),
    finite_sample_size_comparisons=nrow(b),sample_size_reduced=sum(b$ratio<1-1e-12),
    positive_neither_target=sum(s$positive_effect & is.na(s$N_classic)&is.na(N)),
    positive_method_only_target=sum(s$positive_effect & is.na(s$N_classic)&!is.na(N)))
}))
print(summary,row.names=FALSE)
cat("Classic discoveries: ",sum(p$p_classic<=z$config$alpha),"\n",sep="")
cat("Sample-size requirements are empirical grid-crossing estimates at target power 0.80.\n")
