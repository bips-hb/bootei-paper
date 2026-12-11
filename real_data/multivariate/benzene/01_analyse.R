# NTP TR-289 benzene: six separate sex x dose-versus-control maxT families.
# Load the included analysis-ready data; no external converter or download.
# Inclusion rules, whole-animal resampling, sample-size grid and seeds unchanged.
# Every run starts from scratch; results.rds is saved only on completion.
# Optional BENZENE_STAGE=all/pvalues; BENZENE_N_GRID=10,15,... (PER ARM).
script_dir <- function() {
  f<-vapply(sys.frames(),function(z)if(is.null(z$ofile))""else z$ofile,""); f<-f[nzchar(f)]
  if(!length(f))f<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
  if(length(f))dirname(normalizePath(tail(f,1L)))else normalizePath(getwd())
}
DIR<-script_dir()
source(file.path(DIR,"../../../code/bootei.R"))
opt<-function(name,default) {
  x<-suppressWarnings(as.numeric(Sys.getenv(name,default)))
  if(length(x)!=1L||!is.finite(x)||x<1||x!=floor(x)||x>.Machine$integer.max)
    stop(name," must be a positive integer.")
  as.integer(x)
}
CFG<-list(alpha=.05,power_target=.80,min_complete=30L,
  n_perm=opt("BOOTEI_PERM",1000L),B=opt("BOOTEI_BOOT",200L),
  n_reps=opt("BOOTEI_REPS",1000L),n_cores=opt("BOOTEI_CORES",64L),
  n_grid=as.integer(c(seq(10,50,5),seq(60,100,10),seq(150,250,50),
    seq(300,500,50),seq(600,1000,100))),bootstrap="sobol",observed_seed=289L)
grid_option<-Sys.getenv("BENZENE_N_GRID","")
if(nzchar(grid_option)) {
  x<-suppressWarnings(as.numeric(strsplit(grid_option,",",fixed=TRUE)[[1L]]))
  if(!length(x)||any(!is.finite(x))||any(x<2|x>10000|x!=floor(x)))
    stop("BENZENE_N_GRID must contain integers from 2 to 10000.")
  CFG$n_grid<-sort(unique(as.integer(x)))
}
OUT<-DIR
dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
STAGE<-Sys.getenv("BENZENE_STAGE","all")
if(!STAGE%in%c("all","pvalues"))stop("BENZENE_STAGE must be all or pvalues.")
RNGkind("Mersenne-Twister","Inversion","Rejection")
METHODS<-c("classic","randomized","bootei")
DOSES<-c("25 mg/kg","50 mg/kg","100 mg/kg")
available<-parallel::detectCores();if(is.na(available))available<-1L
workers<-min(CFG$n_cores,max(1L,available))
if(.Platform$OS.type=="windows")workers<-1L
seed_int<-function(x)as.integer(as.double(x)%%2000000000)

endpoint_metadata<-function(cd) data.frame(
  contrast_id=cd$id,sex=cd$sex,dose=cd$dose,
  endpoint_id=seq_len(ncol(cd$Y0)),endpoint=cd$endpoint,organ=cd$organ,
  n_control=nrow(cd$Y0),n_dose=nrow(cd$Y1),p0=cd$p0,p1=cd$p1,
  positive_effect=cd$p1>cd$p0,stringsAsFactors=FALSE)
fit_closed<-function(Y,group,perm_seed,u_seed,unit_id=NULL) {
  bootei_test(Y,group=group,test="binary",inference="closed",method=METHODS,
    n_perm=CFG$n_perm,B=CFG$B,bootstrap=CFG$bootstrap,
    perm_seed=perm_seed,u_seed=u_seed,alternative="greater",unit_id=unit_id)
}
observed_fit<-function(cd) {
  Y<-rbind(cd$Y0,cd$Y1);group<-c(rep(0L,nrow(cd$Y0)),rep(1L,nrow(cd$Y1)))
  fit<-fit_closed(Y,group,CFG$observed_seed,
    seed_int(CFG$observed_seed+1000*cd$id+29),rownames(Y))
  p<-as.data.frame(fit$p_adjusted[,METHODS,drop=FALSE]);names(p)<-paste0("p_",METHODS)
  marginal<-as.data.frame(fit$p_marginal[,METHODS,drop=FALSE]);names(marginal)<-paste0("marginal_",METHODS)
  d<-cbind(endpoint_metadata(cd),p,marginal)
  list(endpoints=d,global=data.frame(contrast_id=cd$id,method=METHODS,
                                   p_value=unname(fit$p_global[METHODS])))
}
power_at_n<-function(cd,n) {
  m<-ncol(cd$Y0); group<-rep(0:1,each=n); counts<-matrix(0L,m,length(METHODS))
  seed_base<-seed_int(1000000*cd$id+1000*n+289)
  for(r in seq_len(CFG$n_reps)) {
    set.seed(seed_int(seed_base+7919*r))
    # Resample complete rows; never drop constant endpoints in a simulated study.
    Y<-rbind(cd$Y0[sample.int(nrow(cd$Y0),n,replace=TRUE),,drop=FALSE],
             cd$Y1[sample.int(nrow(cd$Y1),n,replace=TRUE),,drop=FALSE])
    fit<-fit_closed(Y,group,seed_int(seed_base+104729*r+17),
      seed_int(seed_base+130363*r+29),seq_len(2L*n))
    reject<-fit$p_adjusted[,METHODS,drop=FALSE]<=CFG$alpha
    if(any(reject[,"classic"] & !reject[,"bootei"]) ||
       any(reject[,"classic"] & !reject[,"randomized"]))stop("Paired dominance check failed.")
    counts<-counts+reject
  }
  d<-endpoint_metadata(cd); d$n_per_group<-n;d$N_total<-2L*n
  for(j in seq_along(METHODS)) {
    d[[paste0("reject_",METHODS[j])]]<-counts[,j]
    d[[paste0("power_",METHODS[j])]]<-counts[,j]/CFG$n_reps
  }
  d
}
targets_from_grid<-function(d) {
  if(!nrow(d))return(data.frame())
  pieces<-split(d,interaction(d$contrast_id,d$endpoint_id,drop=TRUE))
  ans<-lapply(pieces,function(z) {
    z<-z[order(z$n_per_group),,drop=FALSE]
    out<-z[1L,c("contrast_id","sex","dose","endpoint_id","endpoint","p0","p1","positive_effect"),drop=FALSE]
    for(method in METHODS) {
      hit<-if(out$positive_effect)which(z[[paste0("power_",method)]]>=CFG$power_target)else integer()
      out[[paste0("N_",method)]]<-if(length(hit))2L*min(z$n_per_group[hit])else NA_integer_
    }
    out
  })
  ans<-do.call(rbind,ans);rownames(ans)<-NULL
  for(method in METHODS[-1L])if(any(!is.na(ans$N_classic) &
    (is.na(ans[[paste0("N_",method)]])|ans[[paste0("N_",method)]]>ans$N_classic)))
      stop("Sample-size dominance check failed for ",method)
  ans
}
# The matrices retain the original animal/endpoint order and inclusion rules.
data_file <- file.path(DIR, "benzene_data.rds")
if (!file.exists(data_file)) stop("Missing bundled data: ", data_file)
data <- readRDS(data_file)
if (!identical(data$min_complete, CFG$min_complete))
  stop("The bundled data were prepared with min_complete = ", data$min_complete, ".")
contrasts <- data$contrasts
stopifnot(length(contrasts) == 6L)
print(data$contrast_summary, row.names = FALSE)
path <- file.path(OUT, "results.rds")
result <- list(config = CFG, audit = data$contrast_summary,
  cohort_counts = data$cohort_counts, selected_organs = data$selected_organs,
  observed = NULL, power_blocks = list(), targets = data.frame(), complete = FALSE)

obs <- lapply(contrasts, observed_fit)
result$observed <- do.call(rbind, lapply(obs, `[[`, "endpoints"))
result$global <- do.call(rbind, lapply(obs, `[[`, "global"))
if (STAGE == "all") {
  tasks <- expand.grid(contrast = seq_along(contrasts), n = CFG$n_grid,
                       KEEP.OUT.ATTRS = FALSE)
  tasks$key <- paste(tasks$contrast, tasks$n, sep = ":")
  message(nrow(tasks), " contrast x n tasks; ", workers, " worker(s).")
  # Batches limit memory use; each task has its original deterministic seeds.
  ids <- seq_len(nrow(tasks))
  for (batch in split(ids, ceiling(seq_along(ids) / workers))) {
    task <- function(i)power_at_n(contrasts[[tasks$contrast[i]]],tasks$n[i])
    ans <- if (workers == 1L) lapply(batch, task) else
      parallel::mclapply(batch, task, mc.cores = min(workers, length(batch)),
                         mc.set.seed = FALSE)
    if (any(vapply(ans, function(x) is.null(x) || inherits(x, "try-error"), logical(1L))))
      stop("A power worker failed.")
    names(ans) <- tasks$key[batch]
    result$power_blocks <- c(result$power_blocks, ans)
    message(length(result$power_blocks), " / ", nrow(tasks), " tasks completed.")
  }
  power_grid <- do.call(rbind, result$power_blocks)
  rownames(power_grid) <- NULL
  result$targets <- targets_from_grid(power_grid)
  result$complete <- length(result$power_blocks) == nrow(tasks)
  result$completed_keys <- names(result$power_blocks)
}
saveRDS(result, path, compress = "xz")
message("Saved ", path)
