spatial_analysis <- function() {
 n <- nrow(d)
 a <- d
 codes <- code
 fields <- c("province_code","Province")
 FDR_ALPHA <- ALPHA <- 0.05
 NSIM <- 9999L
 SEED <- 20261130L
 spdep::set.coresOption(1L)
 edges <- input("spatial_weights")
 points <- input("spatial_points")
 stopifnot(identical(points$province_code,codes))
 xy <- as.matrix(num(points,c("x_m","y_m"))[c("x_m","y_m")])
 W <- function(id) {
   e <- edges[edges$graph==id,]
   mat <- matrix(0,n,n,dimnames=list(codes,codes))
   mat[cbind(match(e$from_code,codes),match(e$to_code,codes))] <- as.numeric(e$weight)
   stopifnot(sum(mat>0)==nrow(e),all(diag(mat)==0),
             all(abs(rowSums(mat)-1)<1e-10 | rowSums(mat)==0))
   mat
 }


 x <- a$NAPR
 y <- a$Incidence_10M
 # Sign changes in the centered spectral basis preserve rank-score power.
 seed <- 20261223L
 S <- (W("knn5")+t(W("knn5")))/2
seed_boot <- 20261128L 
seed_msr <- 20261223L  
B <- 9999L
nboot <- 10000L
rx <- rank(x,ties.method="average")
ry <- rank(y,ties.method="average")
X <- rx-mean(rx)
Y <- ry-mean(ry)
rho <- cor(x,y,method="spearman")
p0 <- cor.test(x,y,method="spearman",exact=FALSE,alternative="two.sided")$p.value
set.seed(seed_boot)
boot <- replicate(nboot,{
  i <- sample.int(n,n,replace=TRUE)
  cor(x[i],y[i],method="spearman")
})
ci <- unname(quantile(boot,c(.025,.975),type=7))
 D <- matrix(1,n,1)
  fit <- qr(D)
  Q <- qr.Q(fit,complete=TRUE)[,seq.int(fit$rank+1,n),drop=FALSE]
  e <- eigen(crossprod(Q,S%*%Q),symmetric=TRUE)
  E <- Q%*%e$vectors
  k <- ncol(E)
  xx <- qr.resid(fit,X)
  yy <- qr.resid(fit,Y)
  ax <- drop(crossprod(E,xx))
  ay <- drop(crossprod(E,yy))
  power <- ax^2/sum(ax^2)
  contrib <- ax*ay/sqrt(sum(xx^2)*sum(yy^2))
  obs <- cor(xx,yy)
  set.seed(seed)
  signs <- matrix(sample(c(-1,1),k*B,replace=TRUE),k,B)
  M <- E%*%(ax*signs)

  stat <- as.numeric(cor(yy,M))
  extreme <- abs(stat)>=abs(obs)-1e-12
  p <- (1+sum(extreme))/(B+1)

 stopifnot(abs(obs-rho)<1e-12,max(abs(colSums(M*(S%*%M))/colSums(M^2)-sum(xx*(S%*%xx))/sum(xx^2)))<1e-10)
 out("spatial/rank_association",data.frame(rho,independence_p=p0,bootstrap_lower=ci[1],
       bootstrap_upper=ci[2],MSR_p=p,extreme=sum(extreme),simulations=B,seed=seed))

SEEDS <- c(A=20261201L, B=20261202L, NAPR_LISA=20262130L, NAPR_GiStar=20262131L,
           Incidence_LISA=20263130L, Incidence_GiStar=20263131L)
  # The union graph is symmetric before row standardization.
  graph <- function(k) {
    direct <- spdep::knn2nb(spdep::knearneigh(xy,k=k,longlat=FALSE),sym=FALSE,row.names=codes)
    nb <- spdep::make.sym.nb(direct)
    lw <- spdep::nb2listw(nb,style="W",zero.policy=TRUE)
    star <- spdep::nb2listw(spdep::include.self(nb),style="W",zero.policy=TRUE)
    W <- spdep::listw2mat(lw)
    G <- spdep::listw2mat(star)

   stopifnot(max(abs(W-getW(paste0("knn",k))))<1e-12)
   list(k=k,lw=lw,star=star,W=W,G=G)
 }
 getW <- W
 lws <- list(knn5=graph(5L)$lw,queen=spdep::mat2listw(W("queen"),style="W",zero.policy=TRUE),
             inverse_distance=spdep::mat2listw(W("inverse_distance"),style="W",zero.policy=TRUE))
permutation_two_sided <- function(observed,simulated) {

 min(1,2*min((1+sum(simulated>=observed))/(length(simulated)+1),
             (1+sum(simulated<=observed))/(length(simulated)+1)))
}
global_one <- function(x,lw,outcome,seed,role='Core outcome') {
 names(x)<-a$province_code;set.seed(seed)
 mc<-spdep::moran.mc(x,lw,nsim=NSIM,alternative='two.sided',zero.policy=TRUE,adjust.n=FALSE,spChk=TRUE)
 aux<-spdep::listw2U(lw)
 ana<-spdep::moran.test(x,aux,randomisation=TRUE,alternative='two.sided',zero.policy=TRUE,adjust.n=FALSE,spChk=FALSE)
 p_mc<-permutation_two_sided(unname(mc$statistic),mc$res[seq_len(NSIM)])
 data.frame(Outcome=outcome,Role=role,Morans_I=unname(mc$statistic),Expected_I=unname(ana$estimate[2]),
  Variance=unname(ana$estimate[3]),Z_score=unname(ana$statistic),Analytical_P=ana$p.value,
  Permutation_P=p_mc,N=length(x),Isolated_units=sum(spdep::card(lw$neighbours)==0),
  NSIM=NSIM,Seed=seed,Alternative='two.sided',Adjust_N_for_islands=FALSE,
  Analytical_weights='U=(W+t(W))/2; no renormalization',
  P_definition='Two times smaller inclusive tail; +1 correction; capped at1',
  Significance=if(p_mc<FDR_ALPHA)'P < 0.05'else'Not significant')
}
globals<-list()
for(o in c('NAPR','Incidence_10M'))for(k in seq_along(lws)) {
 z<-global_one(a[[o]],lws[[k]],o,SEED+100L+match(o,c('NAPR','Incidence_10M')),names(lws)[k])
 z$Spatial_weight<-names(lws)[k];z$Primary<-k==1;globals[[length(globals)+1L]]<-z
}
global_results<-dplyr::bind_rows(globals)

 out("spatial/global",global_results)
 rs <- result("models/residuals")
 residual <- lapply(1:3,function(i) {
   id <- c("NAPR","Poisson","NB2")[i]
   r <- rs[rs$model==id,]
   stopifnot(identical(as.character(r$province_code),codes))
   global_one(r$pearson,lws[[1]],id,SEED+5000L+i,"Pearson residuals")
 })
 out("spatial/residual_moran",do.call(rbind,residual))

  z <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
  zx <- z(a$NAPR)
  zy <- z(a$Incidence_10M)
  # A uses focal NAPR. B uses focal incidence. Randomize the neighboring field.
  one_direction <- function(gr,dir) {
    x <- if (dir=="A") zx else zy
    y <- if (dir=="A") zy else zx
    stat <- function(v) sum(x*as.vector(gr$W %*% v))/n
    obs <- stat(y)
    set.seed(SEEDS[[dir]])
    idx <- matrix(NA_integer_,NSIM,n)
    sim <- numeric(NSIM)
    for (j in seq_len(NSIM)) {
      idx[j,] <- sample.int(n,n,replace=FALSE)
      sim[j] <- stat(y[idx[j,]])
    }
    ext <- sum(abs(sim)>=abs(obs))
    P <- (1+ext)/(1+NSIM)
    list(row=data.frame(k=gr$k,Direction=dir,I=obs,Raw_P=P,Extreme=ext,
                        NSIM=NSIM,Seed=SEEDS[[dir]]),sim=sim,idx=idx)
  }

  # Separate BH families for each indicator and each local statistic.
  local_tests <- function(gr,measure) {
    x <- setNames(if(measure=="NAPR") a$NAPR else a$Incidence_10M,codes)
    s <- SEEDS[[paste0(measure,"_LISA")]]
    li <- spdep::localmoran_perm(x,gr$lw,nsim=NSIM,alternative="two.sided",
      iseed=s,zero.policy=TRUE,mlvar=TRUE,no_repeat_in_row=TRUE,spChk=TRUE)
    gi <- spdep::localG_perm(x,gr$star,nsim=NSIM,alternative="two.sided",
      iseed=s+1L,zero.policy=TRUE,spChk=TRUE,fix_i_in_Gstar_permutations=TRUE,no_repeat_in_row=TRUE)
    ints <- attr(gi,"internals")
    lp <- li[,"Pr(z != E(Ii)) Sim"]
    gp <- ints[,"Pr(z != E(Gi)) Sim"]
    lq <- p.adjust(lp,"BH",n=n)
    gq <- p.adjust(gp,"BH",n=n)
    dev <- x-mean(x)
    lag <- as.numeric(spdep::lag.listw(gr$lw,dev,zero.policy=TRUE))
    quad <- ifelse(dev==0 | lag==0,"NS",paste0(ifelse(dev>0,"H","L"),ifelse(lag>0,"H","L")))
    L <- ifelse(lq<ALPHA,quad,"NS")
    G <- ifelse(gq<ALPHA,ifelse(as.numeric(gi)>0,"Hot","Cold"),"NS")
    localmean <- as.vector(gr$G %*% x)

    zz <- (localmean-mean(x))/(sqrt(mean(dev^2))*sqrt((n*rowSums(gr$G^2)-1)/(n-1)))
    data.frame(k=gr$k,a[,fields],Indicator=measure,Local_I=li[,"Ii"],LISA_P=lp,LISA_q=lq,LISA=L,
      Gi_Z=as.numeric(gi),Gi_P=gp,Gi_q=gq,GiStar=G,Centered=dev,Lag_centered=lag,
      Mean_with_self=localmean,Gi_permutation_Z=ints[,"StdDev.Gi"],LISA_seed=s,Gi_seed=s+1L,
      NSIM=NSIM,row.names=NULL)
  }
  overlap <- function(loc,m) {
    lev <- if (m=="LISA") c("HH","LL","LH","HL","NS") else c("Hot","Cold","NS")
    e <- loc[[m]][loc$Indicator=="NAPR"]
    u <- loc[[m]][loc$Indicator=="Incidence"]
    mat <- table(factor(e,levels=lev),factor(u,levels=lev))
    full <- rbind(cbind(mat,Total=rowSums(mat)),Total=c(colSums(mat),sum(mat)))
    k <- unique(loc$k)
    counts <- c(sum(e!="NS" & u!="NS"),sum(e!="NS" & u=="NS"),
                sum(e=="NS" & u!="NS"),sum(e=="NS" & u=="NS"))
    data.frame(k=k,Method=m,Both=counts[1],NAPR_only=counts[2],Incidence_only=counts[3],Neither=counts[4],Total=sum(counts))
  }

  run_k <- function(k) {
    gr <- graph(k)
    tests <- list(A=one_direction(gr,"A"),B=one_direction(gr,"B"))
    glob <- do.call(rbind,lapply(tests,"[[","row"))
    glob$Holm <- p.adjust(glob$Raw_P,method="holm")
    loc <- rbind(local_tests(gr,"NAPR"),local_tests(gr,"Incidence"))
    ov <- rbind(overlap(loc,"LISA"),overlap(loc,"GiStar"))
    list(graph=gr,tests=tests,global=glob,local=loc,overlap=ov)
  }
  primary <- run_k(5L)
  sensitive <- run_k(6L)

 for(nm in c("global","local","overlap")){
   out(paste0("spatial/",if(nm=="global")"bivariate" else nm),rbind(primary[[nm]],sensitive[[nm]]))
 }

 GRAPH_OUTCOMES <- c("NAPR","Incidence_10M")
 KDE_GRID_M <- 40000
 SDE_AXIS_FACTOR <- sqrt(2)
 eval_xy <- as.matrix(expand.grid(x=seq(-2730000,2510000,40000),y=seq(270000,6050000,40000)))
 kde_parameters <- sde_parameters <- list()
 for(o in GRAPH_OUTCOMES) {
   w <- a[[o]]
 p<-w/sum(w);mu<-colSums(xy*p);delta<-sweep(xy,2,mu)
 C<-crossprod(delta*sqrt(p));S<-C/(1-sum(p^2));neff<-1/sum(p^2);factor<-neff^(-1/6);H<-S*factor^2
 density<-numeric(nrow(eval_xy));invH<-solve(H)
 for(i in which(w>0)) {
  dd<-sweep(eval_xy,2,xy[i,]);q<-rowSums((dd%*%invH)*dd)
  density<-density+p[i]*exp(-q/2)/(2*pi*sqrt(det(H)))
 }
 shown<-density*1e12
 hv<-sqrt(eigen(H,symmetric=TRUE)$values)/1000
 kde_parameters[[o]]<-data.frame(Outcome=o,Weight=o,Weight_sum=sum(w),Retained_provinces=length(w),
  Positive_weights=sum(w>0),Zero_weights=sum(w==0),Effective_n=neff,Scott_factor=factor,
  Kernel='Weighted 2D Gaussian',Covariance='Unbiased analytic-weight covariance C/(1-sum(p^2))',
  H_xx_m2=H[1,1],H_xy_m2=H[1,2],H_yy_m2=H[2,2],
  Bandwidth_major_km=hv[1],Bandwidth_minor_km=hv[2],Grid_km=KDE_GRID_M/1000,
  Density_unit='Relative weight density per million km^2',Boundary='Uncorrected Gaussian density, clipped for display only; no post-clipping renormalization')
 eig<-eigen(C,symmetric=TRUE);axes<-SDE_AXIS_FACTOR*sqrt(eig$values)
 bearing<-(90-atan2(eig$vectors[2,1],eig$vectors[1,1])*180/pi)%%180
 theta<-seq(0,2*pi,length.out=361);poly<-t(eig$vectors%*%(axes*rbind(cos(theta),sin(theta))))
 poly<-sweep(poly,2,mu,'+');poly[nrow(poly),]<-poly[1,]
 sde_parameters[[o]]<-data.frame(Outcome=o,Weight=o,Weight_sum=sum(w),Zero_weights=sum(w==0),
  Mean_x_m=mu[1],Mean_y_m=mu[2],Semi_major_km=axes[1]/1000,Semi_minor_km=axes[2]/1000,
  Full_major_km=2*axes[1]/1000,Full_minor_km=2*axes[2]/1000,
  Rotation_clockwise_from_north_deg=bearing,Variance_major_m2=eig$values[1],Variance_minor_m2=eig$values[2],
  Axis_multiplier=SDE_AXIS_FACTOR,Definition='Weighted population covariance; 1 directional standard-distance ellipse; not a confidence region')

   out(paste0("spatial/kde_",o),data.frame(eval_xy,density=shown))
   out(paste0("spatial/ellipse_",o),data.frame(x=poly[,1],y=poly[,2]))
 }
 out("spatial/bandwidth",dplyr::bind_rows(kde_parameters))
 out("spatial/ellipses",dplyr::bind_rows(sde_parameters))
}
