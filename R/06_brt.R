rb_config <- function() list(
  seed=20261129L,repeats=10L,outer_folds=5L,inner_folds=5L,
  depths=c(1L,2L),learning_rates=c(.005,.01),bags=c(.75,.90),
  min_node=2L,max_trees=3000L,near_cap_fraction=.9,pdp_grid_n=51L,
  models=list(NAPR=c('Mean_Precipitation','Pop_density'),
    Human=c('Mean_Precipitation','Poultry_Consumption','Beds_per_10000_population'))

)
brt_check <- function(ok,msg)if(!isTRUE(ok))stop(msg,call.=FALSE)
brt_bind <- function(x)do.call(rbind,unname(x))
brt_grid <- function(cfg) {
  g<-expand.grid(interaction.depth=cfg$depths,shrinkage=cfg$learning_rates,bag.fraction=cfg$bags,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  g<-g[order(g$interaction.depth,g$shrinkage,g$bag.fraction),];rownames(g)<-NULL
  g$grid_id<-seq_len(nrow(g));g$n.minobsinnode<-cfg$min_node;g$max_trees<-cfg$max_trees;g
}
brt_folds <- function(n,k,seed) {
  set.seed(seed);sample(rep(seq_len(k),length.out=n))
}
brt_seed <- function(cfg,oc,context,grid=0L,fold=0L) {
  as.integer(cfg$seed+match(oc,c('NAPR','Human'))*100000000+context*10000+grid*100+fold)
}
brt_y <- function(d,oc)if(oc=='NAPR')d$NAPR else log1p(d$Incidence_10M)
brt_observed <- function(d,oc)if(oc=='NAPR')d$NAPR else d$Incidence_10M
brt_inverse <- function(z,oc)if(oc=='NAPR')z else expm1(z)

brt_fit <- function(ctx,d,oc,p,seed,context,stage,inner_fold=NA_integer_) {
  cfg<-ctx$cfg;xs<-cfg$models[[oc]];warnings<-character()
  set.seed(seed)
  fit<-tryCatch(withCallingHandlers(gbm::gbm.fit(x=d[xs],y=brt_y(d,oc),
    distribution='gaussian',n.trees=cfg$max_trees,interaction.depth=as.integer(p$interaction.depth),
    n.minobsinnode=cfg$min_node,shrinkage=p$shrinkage,bag.fraction=p$bag.fraction,
    nTrain=nrow(d),keep.data=TRUE,verbose=FALSE,var.names=xs,response.name=oc),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
    error=function(e)e)
  if(length(warnings)) warning(paste(unique(warnings),collapse=' / '))
  ok<-!inherits(fit,'error')
  if(!ok)stop('GBM fit failed',oc,'/',context,'/',stage,': ',conditionMessage(fit),call.=FALSE)
  brt_check(fit$n.trees==cfg$max_trees,'GBM fit failed')
  fit
}

brt_prune <- function(fit,n,d,xs) {
  n<-as.integer(n);before<-as.numeric(stats::predict(fit,d[xs],n.trees=n))
  fit$trees<-head(fit$trees,n);fit$n.trees<-n
  for(field in c('train.error','valid.error','oobag.improve'))if(length(fit[[field]]))fit[[field]]<-head(fit[[field]],n)
  fit$fit<-before
  brt_check(max(abs(stats::predict(fit,d[xs],n.trees=n)-before))<1e-10,'Pruning changed predictions')
  attr(fit,'selected_n_trees')<-n
  fit
}


# Pool held-out squared errors over the five inner folds for every tree count.
brt_tune <- function(ctx,d,oc,context,stage,grid) {
  cfg<-ctx$cfg;xs<-cfg$models[[oc]]
  folds<-brt_folds(nrow(d),cfg$inner_folds,cfg$seed+300000L+context)
  brt_check(length(folds)==nrow(d)&&!anyNA(folds)&&all(seq_len(cfg$inner_folds)%in%folds),'Invalid inner folds')
  curves<-matrix(NA_real_,nrow=cfg$max_trees,ncol=nrow(grid))
  results<-list();fold_rows<-list()
  for(j in seq_len(nrow(grid))){
    p<-grid[j,,drop=FALSE];sse<-numeric(cfg$max_trees)
    for(k in seq_len(cfg$inner_folds)){
      training<-d[folds!=k,,drop=FALSE];validation<-d[folds==k,,drop=FALSE]
      seed<-brt_seed(cfg,oc,context,p$grid_id,k)
      f<-brt_fit(ctx,training,oc,p,seed,context,paste0(stage,'_inner'),k)
      pred<-stats::predict(f,validation[xs],n.trees=seq_len(cfg$max_trees))
      brt_check(identical(dim(pred),c(nrow(validation),cfg$max_trees)),'Invalid tree prediction dimensions')
      brt_check(all(is.finite(pred)),'Nonfinite inner predictions')
      sse<-sse+colSums((pred-brt_y(validation,oc))^2)
    }
    loss<-sse/nrow(d);curves[,j]<-loss
    n<-which.min(loss)
    results[[j]]<-data.frame(outcome=oc,context=context,stage=stage,p,
      inner_n=nrow(d),inner_folds=cfg$inner_folds,best_trees=n,
      inner_CV_MSE_model_scale=loss[n],loss_at_cap=loss[cfg$max_trees],
      loss_at_90pct_cap=loss[ceiling(cfg$max_trees*.9)],
      best_near_cap=n>=ceiling(cfg$max_trees*cfg$near_cap_fraction),
      best_at_cap=n==cfg$max_trees)
  }
  result<-brt_bind(results)

  minimum<-min(result$inner_CV_MSE_model_scale)
  ties<-which(result$inner_CV_MSE_model_scale<=minimum+max(1e-12,abs(minimum)*1e-10))
  pick<-ties[order(result$interaction.depth[ties],result$best_trees[ties],
                   result$shrinkage[ties],result$bag.fraction[ties])][1]
  result$selected<-seq_len(nrow(result))==pick
  for(k in seq_len(cfg$inner_folds))fold_rows[[k]]<-data.frame(outcome=oc,context=context,
    stage=stage,province_key=d$province_key,inner_fold=folds,
    validation_fold=k,used_for_training=folds!=k)
  list(best=result[pick,,drop=FALSE],results=result,curves=curves,
       folds=brt_bind(fold_rows))
}

brt_metrics <- function(observed,predicted,baseline=NULL) {
  brt_check(length(observed)==length(predicted)&&all(is.finite(predicted)),'Invalid test data')
  error<-predicted-observed;sse<-sum(error^2);sst<-sum((observed-mean(observed))^2)
  varying<-length(unique(predicted))>1L&&length(unique(observed))>1L
  data.frame(n=length(observed),Pearson_R=if(varying)stats::cor(observed,predicted)else NA_real_,
    Spearman_rho=if(varying)stats::cor(observed,predicted,method='spearman')else NA_real_,
    Predictive_R2=if(sst>0)1-sse/sst else NA_real_,RMSE=sqrt(mean(error^2)),MAE=mean(abs(error)),
    SSE=sse,SST=sst,Skill_vs_training_mean=if(!is.null(baseline)&&sum((baseline-observed)^2)>0)
      1-sse/sum((baseline-observed)^2)else NA_real_)
}

brt_predict <- function(f,d,xs,oc) {
  link<-as.numeric(stats::predict(f,d[xs],n.trees=f$n.trees))
  value<-brt_inverse(link,oc)
  brt_check(all(is.finite(value)),'Nonfinite inverse transformation')
  list(link=link,value=value)
}

brt_contribution <- function(f,xs,oc,repeat_id=NA_integer_,fold=NA_integer_,context=NA_integer_) {
  raw<-gbm::relative.influence(f,n.trees=f$n.trees,scale.=FALSE,sort.=FALSE)[xs]
  brt_check(all(is.finite(raw)&raw>=0),'GBM fit failed')
  total<-sum(raw);contribution<-if(total>0)100*raw/total else rep(NA_real_,length(raw))
  ranks<-if(total>0)rank(-contribution,ties.method='min')else rep(NA_real_,length(raw))
  data.frame(outcome=oc,repeat_id=repeat_id,fold=fold,context=context,variable=xs,
    raw_loss_contribution=unname(raw),relative_contribution=unname(contribution),
    rank=unname(ranks),zero_total=total<=0,tree_count=f$n.trees)
}


# Average predictions on the outcome scale within each training range.
brt_pdp <- function(f,background,xs,oc,grids,repeat_id=NA_integer_,fold=NA_integer_) {
  out<-list();n<-nrow(background)
  for(v in xs){
    grid<-grids[[v]];supported<-grid>=min(background[[v]])&grid<=max(background[[v]])
    pd<-rep(NA_real_,length(grid))
    if(any(supported)){
      supported_grid<-grid[supported]
      new<-background[rep(seq_len(n),times=length(supported_grid)),xs,drop=FALSE]
      new[[v]]<-rep(supported_grid,each=n)
      pred<-brt_predict(f,new,xs,oc)$value
      pd[supported]<-colMeans(matrix(pred,nrow=n,ncol=length(supported_grid)))
    }
    out[[v]]<-data.frame(outcome=oc,repeat_id=repeat_id,fold=fold,variable=v,
      x=grid,pdp=pd,within_training_range=supported,training_min=min(background[[v]]),
      training_max=max(background[[v]]),background_n=n)
  }
  brt_bind(out)
}
# Nested tuning on the training provinces in each held-out evaluation.
run_brt <- function(oc, scenario) {
  cfg <- rb_config()
  if(scenario=="temperature") cfg$models <- lapply(cfg$models, function(x)
    replace(x,x=="Mean_Precipitation","Mean_Temperature"))
  xs <- cfg$models[[oc]]
  ctx <- list(cfg=cfg)
  dd <- d
  dd$province_key <- dd$province_code
  grids <- lapply(dd[xs],function(z) seq(min(z),max(z),length.out=cfg$pdp_grid_n))
  grid <- brt_grid(cfg)
  prefix <- paste0("brt/",scenario,"_",oc,"_")
  emit <- function(id,x) out(paste0(prefix,id),x)
  refit <- function(tr,context,stage,fixed=NULL,r=NA_integer_,k=NA_integer_){
    tune <- if(is.null(fixed)) brt_tune(ctx,tr,oc,context,stage,grid) else NULL
    param <- if(is.null(fixed)) tune$best else fixed
    fit <- brt_fit(ctx,tr,oc,param,brt_seed(cfg,oc,context,90L),context,stage)
    fit <- brt_prune(fit,param$best_trees,tr,xs)
    list(fit=fit,param=param,grid=tune$results,
      contributions=brt_contribution(fit,xs,oc,r,k,context),
      curves=if(stage!="LOPO") brt_pdp(fit,tr,xs,oc,grids,r,k))
  }
  full <- refit(dd,1L,"Final")
  emit("settings",full$param)
  emit("contributions",full$contributions)
  emit("pdp",full$curves)
  predict_fold <- function(obj,tr,te,r,k){
    data.frame(province_code=te$province_code,repeat_id=r,fold=k,actual=brt_observed(te,oc),
       prediction=brt_predict(obj$fit,te,xs,oc)$value,training_mean=mean(brt_observed(tr,oc)),
       trees=obj$param$best_trees)
  }
  evaluate <- function(label, omit=FALSE, fixed=NULL){
    pred <- imp <- curves <- tuning <- list()
    for(r in seq_len(cfg$repeats)){
      folds <- brt_folds(nrow(dd),cfg$outer_folds,cfg$seed+1000L+r)
      keep <- !omit | dd$province_code!='36'
      for(k in seq_len(cfg$outer_folds)){
        tr <- dd[keep & folds!=k,]
        te <- dd[keep & folds==k,]
        obj <- refit(tr,1000L+r*10L+k,"Repeated_CV",fixed,r,k)
        id <- paste(r,k)
        pred[[id]] <- predict_fold(obj,tr,te,r,k)
        imp[[id]] <- obj$contributions
        curves[[id]] <- obj$curves
        tuning[[id]] <- obj$grid
      }
      message(oc," ",scenario," ",label," repeat ",r)
    }
    emit(paste0(label,"_predictions"),brt_bind(pred))
    emit(paste0(label,"_importance"),brt_bind(imp))
    emit(paste0(label,"_curves"),brt_bind(curves))
    if(is.null(fixed)) emit("tuning",brt_bind(c(list(full$grid),tuning)))
  }
  evaluate("cv")
  if(scenario=="primary"){
    lopo <- lapply(seq_len(nrow(dd)),function(i) {
      tr <- dd[-i,]
      obj <- refit(tr,2000L+i,"LOPO")
      predict_fold(obj,tr,dd[i,],1L,i)
    })
    emit("lopo_predictions",brt_bind(lopo))
    # Retain full-data settings and the original fold numbers in both comparisons.
    evaluate("fixed",FALSE,full$param)
    evaluate("without_jiangxi",TRUE,full$param)
    minus <- refit(dd[dd$province_code!="36",],1L,"Excluded",full$param)
    emit("without_jiangxi_contributions",minus$contributions)
    emit("without_jiangxi_pdp",minus$curves)
  }
}
