# From the extracted project root: Rscript --vanilla run_all.R
args <- commandArgs(trailingOnly=TRUE)
workers <- as.integer(Sys.getenv("IDP_WORKERS","1"))
stopifnot(length(workers)==1L,workers>=1L,workers<=4L)
needed <- c("cluster","MASS","glmnet","sandwich","gbm","dplyr","tidyr","spdep")
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Missing packages: ",paste(missing,collapse=", "),". See README.md")
if(!file.exists("data/provincial_data.csv")) stop("Run from the extracted project root.")
source("R/00_common.R")
source("R/01_descriptive.R")
source("R/02_weights.R")
source("R/03_models.R")
source("R/04_spatial.R")
source("R/05_clusters.R")
source("R/06_brt.R")
source("R/07_brt_summary.R")
dir.create("results",showWarnings=FALSE)
status <- "results/status.txt"
writeLines("RUNNING",status)
message("Validating analysis tables")
describe_data()
graph_summary()
# Each task has an independent, deterministic random stream and a separate output prefix.
jobs <- c("regression","ridge","screen","clusters","primary NAPR","primary Human",
          "temperature NAPR","temperature Human")
run_task <- function(task){
  message("Running ",task)
  if(task=="clusters") run_clusters() else if(grepl(" ",task)){
    pair <- strsplit(task," ",fixed=TRUE)[[1]]
    run_brt(pair[2],pair[1])
  } else run_models(task)
  task
}
run_batch <- function(){
 if(workers==1L) return(lapply(jobs,run_task))
 pool <- parallel::makeCluster(workers)
 on.exit(parallel::stopCluster(pool))
 parallel::clusterCall(pool,function(root){
   setwd(root)
   for(src in c("00_common","03_models","05_clusters","06_brt")) source(paste0("R/",src,".R"))
   TRUE
 },getwd())
 parallel::parLapplyLB(pool,jobs,run_task)
}
invisible(run_batch())
message("Computing spatial statistics and validation summaries")
spatial_analysis()
summarize_brt()
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
out("package_versions",data.frame(package=needed,version=vapply(needed,function(n)as.character(packageVersion(n)),character(1))))
source("R/08_validate.R")
validate_results()
writeLines("PASS",status)
message("Analysis checks passed. Outputs are in results/.")
