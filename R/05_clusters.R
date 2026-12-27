# Ward clustering and resampling stability.
VARIABLES_RAW <- c('NAPR','Incidence_10M','Mean_Precipitation','Pop_density',
                   'Poultry_Consumption','Beds_per_10000_population')
VARIABLES_CLUSTER <- c('NAPR','log_Incidence','Mean_Precipitation','Pop_density',
                       'Poultry_Consumption','Beds_per_10000_population')
ari <- function(x,y) {
    stopifnot(length(x)==length(y),!anyNA(x),!anyNA(y))
    choose2<-function(v)v*(v-1)/2
    tab<-table(x,y);n<-sum(tab);s<-sum(choose2(tab));sx<-sum(choose2(rowSums(tab)));sy<-sum(choose2(colSums(tab)))
    expected<-sx*sy/choose2(n);denom<-(sx+sy)/2-expected
    if(abs(denom)<1e-14)return(if(identical(outer(x,x,'=='),outer(y,y,'==')))1 else 0)
    (s-expected)/denom
  }
  permutations <- function(x) {
    if(length(x)==1)return(matrix(x,nrow=1))
    do.call(rbind,lapply(seq_along(x),function(i)cbind(x[i],permutations(x[-i]))))
  }
  align_labels <- function(candidate,reference) {
    labs<-sort(unique(candidate));rlabs<-sort(unique(reference))
    destinations<-c(paste0('C',rlabs),if(length(labs)>length(rlabs))paste0('New',seq_len(length(labs)-length(rlabs))))
    pp<-permutations(destinations)
    scores<-apply(pp,1,function(p)sum(p[match(candidate,labs)]==paste0('C',reference)))
    best<-which(scores==max(scores));mapping<-setNames(pp[best[1],],labs)
    list(label=unname(mapping[as.character(candidate)]),mapping=mapping,n_optimal=length(best))
  }

run_clusters <- function() {
  a <- d
  K_VALUES <- 2:6
  n <- nrow(d)
  raw <- as.matrix(d[VARIABLES_RAW])
  rownames(raw) <- d$Province
  x <- raw
  x[,2] <- log1p(x[,2])
  colnames(x) <- VARIABLES_CLUSTER
  z <- scale(x)
  dis <- dist(z)
  tree <- hclust(dis,"ward.D2")
  groups <- cutree(tree,K_VALUES)
  out("clusters/standardized",data.frame(province_code=code,z))
  out("clusters/assignments",data.frame(province_code=code,province=d$Province,groups))
  # Rescale the six columns from the sampled jurisdictions in each replicate.
  set.seed(20261129)
  B <- 1000L
  seen <- matrix(0,n,n)
  joint <- array(0,c(n,n,length(K_VALUES)))
  singleton <- matrix(NA,B,length(K_VALUES))
  sh <- match("Shanghai",d$Province)
  for(b in seq_len(B)){
    ii <- sort(sample.int(n,round(0.8*n)))
    fit <- hclust(dist(scale(x[ii,])),"ward.D2")
    lab <- cutree(fit,K_VALUES)
    seen[ii,ii] <- seen[ii,ii]+1
    for(j in seq_along(K_VALUES)){
      joint[ii,ii,j] <- joint[ii,ii,j] + outer(lab[,j],lab[,j],"==")
      if(sh %in% ii) singleton[b,j] <- sum(lab[,j]==lab[match(sh,ii),j])==1
    }
  }
  stopifnot(all(seen>0))
  within <- diagnostics <- list()
  for(j in seq_along(K_VALUES)){
    k <- K_VALUES[j]
    g <- groups[,j]
    same <- outer(g,g,"==")
    P <- joint[,,j]/seen
    pair <- upper.tri(P)
    diagnostics[[j]] <- data.frame(K=k,silhouette=mean(cluster::silhouette(g,dis)[,3]),
      sizes=paste(table(g),collapse=" / "),singletons=sum(table(g)==1),
      within=mean(P[pair & same]),between=mean(P[pair & !same]),
      Shanghai_included=sum(!is.na(singleton[,j])),Shanghai_singleton=sum(singleton[,j],na.rm=TRUE))
    if(k %in% c(3,4)){
      out(paste0("clusters/consensus_k",k),data.frame(province_code=code,P,check.names=FALSE) |>
        setNames(c("province_code",code)))
      within[[j]] <- do.call(rbind,lapply(seq_len(k),function(i){
        f <- P[g==i,g==i,drop=FALSE]
        data.frame(K=k,cluster=i,n=nrow(f),pairs=choose(nrow(f),2),
          mean_within=if(nrow(f)>1)mean(f[upper.tri(f)]) else NA_real_)
      }))
    }
  }
  out("clusters/solutions",do.call(rbind,diagnostics))
  out("clusters/within",do.call(rbind,within))
  out("clusters/profiles",aggregate(z,list(cluster=groups[,"4"]),mean))
  compare <- function(label,mat,k=4L,method="ward.D2",metric="euclidean",idx=seq_len(n)){
    distance <- dist(mat,method=metric)
    ref <- groups[idx,as.character(k)]
    cl <- cutree(hclust(distance,method),k)
    mapped <- align_labels(cl,ref)$label
    delta <- mapped!=paste0("C",ref)
    if(label=="log_population"){
      out("clusters/log_population",data.frame(province_code=code,original=ref,aligned=mapped))
      tab <- table(ref,factor(mapped,levels=paste0("C",1:4)))
      out("clusters/log_cross",data.frame(original=1:4,unclass(tab)))
    }
    data.frame(scenario=label,K=k,ARI=ari(cl,ref),changed=sum(delta),
      silhouette=if(method=="average")mean(cluster::silhouette(cl,distance)[,3]) else NA_real_)
  }
  lower <- z
  lower[,3:6] <- lower[,3:6]/sqrt(2)
  logged <- x
  logged[,4] <- log(x[,4])
  tests <- list(compare("log_population",scale(logged)),compare("raw_incidence",scale(raw)),
     compare("context_weights",lower),compare("omit_precipitation",z[,-3]),
     compare("omit_poultry",z[,-5]))
  for(metric in c("euclidean","manhattan")) for(k in 3:4)
    tests[[length(tests)+1]] <- compare(paste0("average_",metric),z,k,"average",metric)
  out("clusters/sensitivity",do.call(rbind,tests))
  out("clusters/omissions",do.call(rbind,lapply(seq_len(n),function(i)
     compare(d$Province[i],scale(x[-i,]),idx=seq_len(n)[-i]))))
  invisible(tree)
}
