# Soybean: the two manuscript examples and the original exploratory scan.
# Classic, Randomized and BOOTEI use the same permutations. The scan retains
# p_classic < .10; it is descriptive and does not adjust across the scan.
# Rscript 01_analyse.R; then Rscript 02_plot.R
script_dir <- function() {
  f <- vapply(sys.frames(), function(z) if (is.null(z$ofile)) "" else z$ofile, "")
  f <- f[nzchar(f)]
  if (!length(f)) f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
  if (length(f)) dirname(normalizePath(tail(f, 1L))) else normalizePath(getwd())
}
DIR <- script_dir()
source(file.path(DIR, "../../../code/bootei.R"))
if (!requireNamespace("mlbench", quietly=TRUE)) stop("Install R package mlbench.")
opt <- function(name, default) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, default)))
  if (length(x)!=1L || !is.finite(x) || x<1 || x!=floor(x) || x>.Machine$integer.max)
    stop(name, " must be a positive integer.")
  as.integer(x)
}
CFG <- list(n_perm=opt("BOOTEI_PERM",1000L), B=opt("BOOTEI_BOOT",200L),
            n_cores=opt("BOOTEI_CORES",64L), alpha=.05, pperm_max=.10,
            n_min_paired=9L, n_min_unpaired=5L,
            bootstrap="sobol", seed=910L)
OUT <- DIR
dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
available<-parallel::detectCores();if(is.na(available))available<-1L
workers <- min(CFG$n_cores, max(1L,available))
if (.Platform$OS.type=="windows") workers<-1L
RNGkind("Mersenne-Twister","Inversion","Rejection")
METHODS <- c("classic","randomized","bootei")
env <- new.env()
utils::data("Soybean",package="mlbench",envir=env)
dd <- env$Soybean
dd$Class <- droplevels(dd$Class)
classes <- levels(dd$Class)
attrs <- setdiff(seq_len(ncol(dd)),match("Class",names(dd)))
cat_attrs <- attrs[vapply(dd[attrs],function(z)is.factor(z)||is.character(z),logical(1L))]
to_numeric <- function(z) suppressWarnings(as.numeric(if(is.factor(z))as.character(z)else z))
seed_from <- function(v) {
  s<-as.integer(sum(as.double(v)*c(1,97,997,9973)[seq_along(v)])%%2147483647)
  if(is.na(s)||s<=0L)1L else s
}
fit_one <- function(x,y,test,seed,method=METHODS) {
  bootei_test(x=x,y=y,test=test,inference="univariate",method=method,
    n_perm=CFG$n_perm,B=CFG$B,bootstrap=CFG$bootstrap,
    perm_seed=seed,u_seed=if("randomized"%in%method)as.integer((as.double(seed)+29)%%2147483646)else NULL,
    alternative="two.sided")$p_value
}
# Preserve the same row/column selections and deletion rules as soybean_examples.R.
sub <- dd[dd$Class==classes[3L],,drop=FALSE]
ok <- complete.cases(sub[,c(3L,31L)])
x_chi <- droplevels(sub[[3L]][ok]); y_chi <- droplevels(sub[[31L]][ok])
x_t <- to_numeric(dd[dd$Class==classes[3L],9L]); x_t<-x_t[!is.na(x_t)]
y_t <- to_numeric(dd[dd$Class==classes[4L],9L]); y_t<-y_t[!is.na(y_t)]
examples <- list(
  chi2=list(class=classes[3L],variables=names(dd)[c(3L,31L)],
            table=table(x_chi,y_chi),p_value=fit_one(x_chi,y_chi,"chi2",910L)),
  welch=list(classes=classes[c(3L,4L)],variable=names(dd)[9L],
             n=c(length(x_t),length(y_t)),table=table(c(x_t,y_t),
             rep(classes[c(3L,4L)],c(length(x_t),length(y_t)))),
             p_value=fit_one(x_t,y_t,"welch",910L)))

# Build exactly the original eligible comparisons before evaluating any p-value.
tasks <- list()
add_task <- function(x,y,test,seed,meta) {
  tasks[[length(tasks)+1L]] <<- list(x=x,y=y,test=test,seed=seed,meta=meta)
}
for (a in seq_len(length(classes)-1L)) for (b in (a+1L):length(classes)) {
  for (j in attrs) {
    x<-to_numeric(dd[dd$Class==classes[a],j]); x<-x[!is.na(x)]
    y<-to_numeric(dd[dd$Class==classes[b],j]); y<-y[!is.na(y)]
    ux<-length(unique(x)); uy<-length(unique(y))
    if(min(length(x),length(y))<CFG$n_min_unpaired || min(ux,uy)<2L || max(ux,uy)<3L)next
    add_task(x,y,"welch",seed_from(c(200L,a,b,j)),
      data.frame(test="welch",class1=classes[a],class2=classes[b],
        variable1=names(dd)[j],variable2=names(dd)[j],n1=length(x),n2=length(y),
        levels1=ux,levels2=uy,stringsAsFactors=FALSE))
  }
}
for (a in seq_along(classes)) {
  z<-dd[dd$Class==classes[a],,drop=FALSE]
  for (ii in seq_len(length(cat_attrs)-1L)) for (jj in (ii+1L):length(cat_attrs)) {
    i<-cat_attrs[ii]; j<-cat_attrs[jj]; ok<-complete.cases(z[,c(i,j)])
    if(sum(ok)<CFG$n_min_paired)next
    x<-droplevels(factor(z[[i]][ok])); y<-droplevels(factor(z[[j]][ok]))
    if(min(nlevels(x),nlevels(y))<2L)next
    add_task(x,y,"chi2",seed_from(c(300L,a,i,j)),
      data.frame(test="chi2",class1=classes[a],class2=classes[a],
        variable1=names(dd)[i],variable2=names(dd)[j],n1=length(x),n2=length(y),
        levels1=nlevels(x),levels2=nlevels(y),stringsAsFactors=FALSE))
  }
}
run_task <- function(i) {
  z<-tasks[[i]]
  # Cheap prescreen is exact for the retained set: same explicit permutation seed.
  pc<-fit_one(z$x,z$y,z$test,z$seed,"classic")[["classic"]]
  if(pc>=CFG$pperm_max)return(NULL)
  p<-fit_one(z$x,z$y,z$test,z$seed)
  cbind(z$meta,seed=z$seed,p_classic=p[["classic"]],
        p_randomized=p[["randomized"]],p_bootei=p[["bootei"]])
}
message("Soybean: ",length(tasks)," eligible comparisons; ",workers," worker(s).")
ans<-if(workers==1L)lapply(seq_along(tasks),run_task)else
  parallel::mclapply(seq_along(tasks),run_task,mc.cores=workers,mc.set.seed=FALSE)
if(any(vapply(ans,inherits,logical(1L),"try-error")))stop("A Soybean worker failed.")
kept<-Filter(Negate(is.null),ans)
scan<-if(length(kept))do.call(rbind,kept)else data.frame()
result<-list(config=CFG,examples=examples,scan=scan,
  n_eligible=table(vapply(tasks,`[[`,"","test")),
  source="mlbench::Soybean",mlbench_version=as.character(utils::packageVersion("mlbench")))
saveRDS(result,file.path(OUT,"results.rds"),compress="xz")
message("Saved ",file.path(OUT,"results.rds"))
