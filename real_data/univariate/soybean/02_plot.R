# Soybean: print example/scan summaries and plot the exploratory comparisons.
# Reads results.rds produced by 01_analyse.R; saves soybean.pdf.
local({
  script_dir <- function() {
    f <- vapply(sys.frames(), function(z) if (is.null(z$ofile)) "" else z$ofile, "")
    f <- f[nzchar(f)]
    if (!length(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
    if (length(f)) dirname(normalizePath(tail(f, 1L))) else normalizePath(getwd())
  }
  DIR <- script_dir()
  z <- readRDS(file.path(DIR, "results.rds"))
  
  # Report the original analyses and near-threshold scan summaries.
  cat("\nChi-square example\n");print(z$examples$chi2)
  cat("\nWelch example\n");print(z$examples$welch)
  d<-z$scan
  if(!nrow(d)){cat("No retained comparisons at these settings.\n")}else{
    summary<-do.call(rbind,lapply(split(d,d$test),function(x)data.frame(
      test=x$test[1L],eligible=unname(z$n_eligible[x$test[1L]]),kept=nrow(x),
      bootei_smaller=sum(x$p_bootei<x$p_classic-1e-12),
      randomized_smaller=sum(x$p_randomized<x$p_classic-1e-12),
      bootei_crossings=sum(x$p_classic>z$config$alpha & x$p_bootei<=z$config$alpha),
      randomized_crossings=sum(x$p_classic>z$config$alpha & x$p_randomized<=z$config$alpha))))
    cat("\nExploratory scan restricted to p_classic < ",z$config$pperm_max,"\n",sep="")
    print(summary,row.names=FALSE)
    cross<-d[d$p_classic>z$config$alpha & d$p_bootei<=z$config$alpha,,drop=FALSE]
    cat("\nBOOTEI crossings\n");print(cross,row.names=FALSE)
  }
  
  # Generate the original two-panel BOOTEI/Classic p-value ratio figure.
  required<-c("ggplot2","patchwork")
  missing<-required[!vapply(required,requireNamespace,logical(1L),quietly=TRUE)]
  if(length(missing))stop("Install R packages: ",paste(missing,collapse=", "))
  suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
  d<-z$scan
  if(!is.data.frame(d)||!nrow(d))stop("No retained Soybean comparisons to plot.")
  if(!all(c("test","p_classic","p_bootei")%in%names(d)))
    stop("Missing Soybean scan columns in results.rds.")
  d<-d[d$test%in%c("chi2","welch"),,drop=FALSE]
  if(!nrow(d))stop("No chi2 or Welch comparisons to plot.")
  alpha<-z$config$alpha
  if(length(alpha)!=1L||!is.finite(alpha)||alpha<=0||alpha>=1)
    stop("Invalid significance level in results.rds.")
  if(any(!is.finite(d$p_classic)|d$p_classic<=0|d$p_classic>1))
    stop("Classic p-values must be finite and in (0, 1].")
  
  pdat<-data.frame(test=d$test,p_classic=d$p_classic,p_bootei=d$p_bootei,
                   ratio=d$p_bootei/d$p_classic)
  if(any(!is.finite(pdat$ratio))||any(pdat$ratio<0)||any(pdat$ratio>1+1e-12))
    stop("Invalid ratio or failure of paired dominance.")
  pdat$crossing<-pdat$p_classic>alpha & pdat$p_bootei<=alpha
  pdat$series<-ifelse(pdat$crossing,"bootei_crossing","bootei")
  # Draw crossings last so their symbols remain visible.
  pdat<-pdat[order(pdat$crossing),,drop=FALSE]
  LABELS<-c(bootei="BOOTEI",bootei_crossing="BOOTEI (crossing)")
  COLOURS<-c(bootei="#D55E00",bootei_crossing="#4B0082")
  SHAPES<-c(bootei=16L,bootei_crossing=17L)
  SERIES<-c("bootei","bootei_crossing")
  SERIES<-SERIES[SERIES%in%unique(pdat$series)]
  pdat$series<-factor(pdat$series,levels=SERIES)
  
  low<-max(0,floor((min(pdat$ratio)-.02)*20)/20)
  lims<-c(low,1.025);breaks<-pretty(c(low,1),n=5)
  breaks<-sort(unique(c(breaks[breaks>=low&breaks<=1],1)))
  xmax<-z$config$pperm_max
  if(length(xmax)!=1L||!is.finite(xmax)||xmax<=0||xmax>1)
    stop("Invalid exploratory scan threshold in results.rds.")
  xmax<-max(xmax,pdat$p_classic)
  xbreaks<-pretty(c(0,xmax),n=5)
  xbreaks<-xbreaks[xbreaks>=0&xbreaks<=xmax]
  style<-function()theme_classic(base_size=10)+theme(
    axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),
    axis.text=element_text(colour="black",size=10),axis.title=element_text(size=12),
    plot.title=element_text(hjust=.5,face="plain",size=14),
    legend.position="bottom",legend.title=element_blank(),
    legend.text=element_text(size=9),
    legend.key.width=grid::unit(.65,"cm"),plot.margin=margin(6,8,5,6))
  scales_common<-function()list(
    scale_colour_manual(values=COLOURS,limits=SERIES,breaks=SERIES,
                        labels=unname(LABELS[SERIES]),drop=FALSE),
    scale_shape_manual(values=SHAPES,limits=SERIES,breaks=SERIES,
                       labels=unname(LABELS[SERIES]),drop=FALSE),
    scale_y_continuous(limits=lims,breaks=breaks,expand=expansion(mult=c(0,0))))
  panel<-function(test,title) {
    a<-pdat[pdat$test==test,,drop=FALSE]
    p<-ggplot(a,aes(p_classic,ratio,colour=series,shape=series))+
      geom_hline(yintercept=1,linewidth=.5,linetype="dashed",colour="#666666")+
      geom_point(size=2,stroke=.65,alpha=.70,show.legend=TRUE)+
      scale_x_continuous(limits=c(0,xmax),breaks=xbreaks,
                         labels=function(x)ifelse(x==0,"0",format(x,trim=TRUE,scientific=FALSE)),
                         expand=expansion(mult=c(.01,.01)))+
      scales_common()+labs(title=title,x="Classic p-value",y="BOOTEI / Classic p-value")+
      style()
    if(!nrow(a))p<-p+annotate("text",x=xmax/2,y=mean(lims),
                              label="No retained comparisons.",size=3.5)
    p
  }
  p1<-panel("chi2",expression(chi^2))
  p2<-panel("welch","Welch")
  fig<-(p1+p2)+plot_layout(ncol=2,guides="collect")
  fig<-fig&theme(legend.position="bottom")
  ggsave(file.path(DIR,"soybean.pdf"),fig,width=11.8,height=5.3,units="in")
  invisible(NULL)
})
