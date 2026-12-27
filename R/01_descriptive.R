# Check annual denominators and both views of the same monthly series.
describe_data <- function(){
  annual <- input("annual_inputs")
  annual <- num(annual,names(annual)[-1])
  stopifnot(nrow(annual)==155,!anyDuplicated(annual[c("province_code","year")]),
            setequal(annual$year,2019:2023))
  counts <- input("provincial_subtypes")
  counts <- num(counts,names(counts)[-1])
  stopifnot(identical(counts$province_code,code),all(rowSums(counts[-1])==d$Cases))
  for(i in seq_along(code)){
    x <- subset(annual,province_code==code[i])
    stopifnot(nrow(x)==5,sum(x$resident_population)==d$Person_years[i],
      isTRUE(all.equal(unname(colMeans(x[-(1:3)])),as.numeric(d[i,vars]),tolerance=1e-12)))
  }
  regional <- input("monthly_regional")
  regional <- num(regional,setdiff(names(regional),"region"))
  subtypes <- input("monthly_subtypes")
  subtypes <- num(subtypes,c("year","month","human_cases"))
  months <- function(data) as.Date(sprintf("%04d-%02d-01",data$year,data$month))
  regional$date <- months(regional)
  subtypes$date <- months(subtypes)
  stopifnot(all(table(regional$date,regional$region)==1),all(table(subtypes$date,subtypes$subtype)==1),
    identical(sort(unique(regional$date)),seq(as.Date("2019-01-01"),by="month",length.out=58)),
    identical(sort(unique(subtypes$date)),sort(unique(regional$date))),
    all(tapply(regional$human_cases,regional$date,sum)==tapply(subtypes$human_cases,subtypes$date,sum)),
    sum(regional$human_cases)==132,all(sort(tapply(regional$human_cases,regional$region,sum))==c(8,124)),
    setequal(subtypes$subtype,names(counts)[-1]))
  st <- names(counts)[-1]
  out("descriptive/subtypes",data.frame(subtype=st,full_period=colSums(counts[st]),
      monthly_period=tapply(subtypes$human_cases,subtypes$subtype,sum)[st]))
  out("descriptive/regions",aggregate(cbind(Cases,Person_years)~region,d,sum))
  out("descriptive/provincial",data.frame(d[c("province_code","Province","region","NAPR","Cases","Person_years","Incidence_10M")],counts[st]))
  out("descriptive/regional_months",regional)
  out("descriptive/subtype_months",subtypes)
}
