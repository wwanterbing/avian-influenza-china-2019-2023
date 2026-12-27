# Shared file interface. Run from the project root.
options(stringsAsFactors = FALSE, digits = 16)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
input <- function(name) read.csv(file.path("data",paste0(name,".csv")),
    colClasses = "character",check.names=FALSE,encoding="UTF-8")
num <- function(d,names) {
  d[names] <- lapply(d[names],as.numeric)
  stopifnot(all(is.finite(as.matrix(d[names]))))
  d
}
out <- function(name,x) {
  stopifnot(is.data.frame(x),nrow(x)>0)
  f <- file.path("results",paste0(name,".csv"))
  dir.create(dirname(f),recursive=TRUE,showWarnings=FALSE)
  write.csv(x,f,row.names=FALSE,na="",fileEncoding="UTF-8")
}
result <- function(name) read.csv(file.path("results",paste0(name,".csv")),check.names=FALSE)
p <- input("provincial_data")
stopifnot(nrow(p)==31L,!anyDuplicated(p$province_code),identical(p$province_code,sort(p$province_code)))
d <- num(p,names(p)[4:19])
vars <- c("Mean_Precipitation","Mean_Temperature","Forest_Coverage","Wetland_pct",
  "Water_pct","Road_density","Poultry_Consumption","Poultry_density","Pop_density",
  "GDP_per_capita","Health_exp_per_capita","Beds_per_10000_population")
names(d)[c(2,4:19)] <- c("Province","NAPR","Cases","Person_years","Incidence_10M",vars)
d$region <- factor(d$region,levels=c("North","South"))
d$NAPR_fraction <- d$NAPR/100
stopifnot(sum(d$Cases)==136,sum(d$Cases==0)==13,sum(d$NAPR==0)==3,
          max(abs(d$Cases*1e7/d$Person_years-d$Incidence_10M))<5.0001e-7)
code <- d$province_code
