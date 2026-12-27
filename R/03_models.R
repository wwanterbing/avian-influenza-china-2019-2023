# Outcome-specific regression, penalization and repeated validation.
check <- function(ok,msg) if(!isTRUE(ok)) stop(msg,call.=FALSE)
eco_config <- function() {
 list(
    case_vars=c('Mean_Precipitation','Poultry_Consumption','Beds_per_10000_population'),
    napr_vars=c('Mean_Precipitation','Pop_density'),
    seed=20261128L,bootstrap_rho=10000L,bootstrap_regression=2000L,
    lasso_repeats=50L,lasso_folds=5L,cv_repeats=10L,outer_folds=5L,inner_folds=5L,
    lambda_grid=10^seq(2,-4,length.out=19L),poisson_simulations=999L)
}

eco_specs <- function(cfg) list(
  Cases=list(Primary=cfg$case_vars,
    Temperature_replacement=replace(cfg$case_vars,1,'Mean_Temperature')),
  NAPR=list(Primary=cfg$napr_vars,
    Temperature_replacement=replace(cfg$napr_vars,1,'Mean_Temperature')))

eco_terms <- function(vars)paste0('z_',vars)
variable_labels <- function() c(Mean_Precipitation='Precipitation',
  Mean_Temperature='Temperature',Forest_Coverage='Forest',Wetland_pct='Wetland',
  Water_pct='Water',Road_density='Road density',Poultry_Consumption='Poultry intake',
  Poultry_density='Poultry density',Pop_density='Population density',
  GDP_per_capita='GDP per capita',Health_exp_per_capita='Health spending',
  Beds_per_10000_population='Health institution beds')
vif_table <- function(d,vars,set_name) {
  complete<-stats::complete.cases(d[vars]);dd<-d[complete,vars,drop=FALSE]
  rows<-lapply(vars,function(v){others<-setdiff(vars,v)
    if(!length(others))vf<-1 else {
      mod<-stats::lm(stats::reformulate(others,response=v),data=dd)
      r2<-summary(mod)$r.squared;vf<-if(r2>=1-1e-12)Inf else 1/(1-r2)
    }
    data.frame(set=set_name,variable=v,VIF=vf,n=nrow(dd),flag_5=vf>=5,flag_10=vf>=10)
  })
  as.data.frame(dplyr::bind_rows(rows))
}

scale_for_model <- function(d,vars) {
  params<-data.frame(variable=vars,mean=vapply(d[vars],mean,numeric(1)),sd=vapply(d[vars],stats::sd,numeric(1)))
  check(all(is.finite(params$sd)&params$sd>0),'Undefined predictor scale')
  for(i in seq_along(vars))d[[paste0('z_',vars[i])]]<-(d[[vars[i]]]-params$mean[i])/params$sd[i]
  list(data=d,parameters=params)
}

capture_fit <- function(fun) {
  warnings<-character();error<-NA_character_
  fit<-tryCatch(withCallingHandlers(fun(),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
    error=function(e){error<<-conditionMessage(e);NULL})
  list(fit=fit,warnings=paste(unique(warnings),collapse='; '),error=error)
}

coefficient_table <- function(fit,model,n,robust=FALSE) {

  vc<-if(robust)sandwich::vcovHC(fit,type='HC3')else stats::vcov(fit)
  b<-stats::coef(fit);se<-sqrt(diag(vc));df<-stats::df.residual(fit)
  crit<-if(robust)stats::qt(.975,df)else stats::qnorm(.975)
  p<-if(robust)2*stats::pt(-abs(b/se),df)else 2*stats::pnorm(-abs(b/se))
  lo<-b-crit*se;hi<-b+crit*se
  data.frame(model=model,term=names(b),beta=unname(b),std_error=unname(se),
    ci_low=unname(lo),ci_high=unname(hi),p_value=unname(p),
    p_display=ifelse(p<1e-16,'<1e-16',format(p,digits=5,scientific=TRUE)),n=n,
    IRR=if(robust)NA_real_ else unname(exp(b)),IRR_low=if(robust)NA_real_ else unname(exp(lo)),
    IRR_high=if(robust)NA_real_ else unname(exp(hi)),
    inference=if(robust)'HC3 sandwich; t with residual df' else 'model-based Wald normal',
    effect_scale=if(robust)'fractional logit coefficient per 1 SD; not percentage points' else 'IRR per 1 SD; offset log(raw person-years)')
}

fit_fractional <- function(d,terms) {
  f<-stats::reformulate(terms,response='NAPR_fraction')
  stats::glm(f,data=d,family=stats::quasibinomial('logit'),
             na.action=stats::na.fail,control=stats::glm.control(maxit=100))
}

fit_count <- function(d,terms,distribution='NB') {
  rhs<-paste(c(if(length(terms))terms else '1','offset(log(Person_years))'),collapse=' + ')
  f<-stats::as.formula(paste('Cases ~',rhs))
  if(distribution=='NB')
    MASS::glm.nb(f,data=d,na.action=stats::na.fail,control=stats::glm.control(maxit=150))
  else stats::glm(f,data=d,family=stats::poisson(),na.action=stats::na.fail,
                  control=stats::glm.control(maxit=100))
}

valid_count <- function(f) {
  !is.null(f)&&isTRUE(f$converged)&&all(is.finite(stats::coef(f)))&&
    (!inherits(f,'negbin')||(is.finite(f$theta)&&f$theta>0&&is.null(f$th.warn)))
}

count_fit_row <- function(f,id,distribution,warnings='') {
  n<-stats::nobs(f);k<-attr(stats::logLik(f),'df')
  mu<-stats::fitted(f)
  theta<-if(inherits(f,'negbin'))f$theta else NA_real_
  data.frame(model=id,distribution=distribution,n=n,parameters=k,
    logLik=as.numeric(stats::logLik(f)),AIC=stats::AIC(f),
    AICc=stats::AIC(f)+2*k*(k+1)/(n-k-1),BIC=stats::BIC(f),
    Pearson_phi=sum(stats::residuals(f,type='pearson')^2)/stats::df.residual(f),
    theta=theta,observed_zeros=sum(f$y==0),
    expected_zeros=sum(if(inherits(f,'negbin'))(theta/(theta+mu))^theta else exp(-mu)),
    converged=valid_count(f),warnings=warnings)
}

softplus <- function(x) pmax(x,0)+log1p(exp(-abs(x)))


# Penalize standardized slopes only. Keep the intercept and dispersion unpenalized.
ridge_components <- function(par,X,y,offset,lambda,outcome,gradient=FALSE) {
  k<-ncol(X);b<-par[seq_len(k)];eta<-drop(X%*%b)+offset
  penalty<-lambda*sum(b[-1]^2)/2
  if(outcome=='NAPR'){
    if(gradient)return(drop(crossprod(X,stats::plogis(eta)-y))/length(y)+
                          lambda*c(0,b[-1]))
    return(mean(softplus(eta)-y*eta)+penalty)
  }
  theta<-exp(par[k+1]);q<-eta-log(theta);prob<-stats::plogis(q)
  if(gradient){
    score_eta<-y-(theta+y)*prob
    score_theta<-digamma(y+theta)-digamma(theta)+1-softplus(q)-
      (1+y/theta)*(1-prob)
    return(c(-drop(crossprod(X,score_eta))/length(y)+lambda*c(0,b[-1]),
             -theta*mean(score_theta)))
  }
  ll<-lgamma(y+theta)-lgamma(theta)-lgamma(y+1)+y*q-(y+theta)*softplus(q)
  -mean(ll)+penalty
}

ridge_scaling <- function(d,vars) {
  if(!length(vars))return(list(
    X=matrix(1,nrow(d),1,dimnames=list(NULL,'(Intercept)')),
    center=stats::setNames(numeric(),character()),sd=stats::setNames(numeric(),character())))
  x<-as.matrix(d[vars]);center<-colMeans(x);sdev<-apply(x,2,stats::sd)
  check(all(is.finite(sdev)&sdev>0),'Invalid training-set SD')
  list(X=cbind('(Intercept)'=1,sweep(sweep(x,2,center),2,sdev,'/')),
       center=center,sd=sdev)
}

nb_null_mean_rate <- function(d) {

  sc<-ridge_scaling(d,character());ans<-list()
  for(t in c(.2,1,5)){
    z<-capture_fit(function()ridge_fit(d,character(),0,'Cases',
      c(log(sum(d$Cases)/sum(d$Person_years)),log(t)),sc))
    if(!is.null(z$fit))ans[[length(ans)+1L]]<-z$fit
  }
  check(length(ans)>0,'Negative-binomial baseline optimization failed')
  f<-ans[[which.min(vapply(ans,function(z)z$objective,numeric(1)))]]
  rate<-if(f$theta>9.9e5)sum(d$Cases)/sum(d$Person_years)*1e7 else
    unname(exp(f$beta[1])*1e7)
  list(rate=rate,theta=f$theta,projected_gradient=f$projected_gradient)
}

ridge_fit <- function(d,vars,lambda,outcome,start=NULL,scaling=NULL) {
  sc<-if(is.null(scaling))ridge_scaling(d,vars)else scaling
  X<-sc$X
  y<-if(outcome=='NAPR')d$NAPR_fraction else d$Cases
  off<-if(outcome=='NAPR')rep(0,nrow(d))else log(d$Person_years)
  k<-ncol(X)
  if(is.null(start)){
    b0<-if(outcome=='NAPR')stats::qlogis(mean(y))else log(sum(y)/sum(d$Person_years))
    start<-c(b0,rep(0,k-1),if(outcome!='NAPR')log(1))
  }
  extra<-as.integer(outcome!='NAPR')
  low<-c(rep(-100,k),if(extra)log(1e-4));up<-c(rep(100,k),if(extra)log(1e6))
  ff<-function(p)ridge_components(p,X,y,off,lambda,outcome)
  gg<-function(p)ridge_components(p,X,y,off,lambda,outcome,TRUE)
  opt<-stats::optim(start,ff,gg,method='L-BFGS-B',lower=low,upper=up,
       control=list(maxit=1200,factr=1e6,pgtol=1e-7))
  maxgrad<-max(abs(gg(opt$par)))

  projected<-gg(opt$par)
  projected[opt$par<=low+1e-7&projected>0]<-0
  projected[opt$par>=up-1e-7&projected<0]<-0
  if(opt$convergence!=0||max(abs(projected))>2e-4){
    alt<-stats::nlminb(opt$par,ff,gg,lower=low,upper=up,
      control=list(iter.max=1500,eval.max=3000,rel.tol=1e-10))
    if(is.finite(alt$objective)&&alt$objective<=opt$value+1e-8){
      opt$par<-alt$par;opt$value<-alt$objective;opt$convergence<-alt$convergence
    }
    projected<-gg(opt$par)
    projected[opt$par<=low+1e-7&projected>0]<-0
    projected[opt$par>=up-1e-7&projected<0]<-0
  }
  good<-is.finite(opt$value)&&all(is.finite(opt$par))&&max(abs(projected))<1e-3
  check(good,paste('Ridge did not converge:',outcome,'lambda=',lambda))
  list(beta=stats::setNames(opt$par[seq_len(k)],colnames(X)),par=opt$par,
    theta=if(extra)exp(opt$par[k+1])else NA_real_,vars=vars,center=sc$center,sd=sc$sd,
    lambda=lambda,outcome=outcome,objective=opt$value,convergence=opt$convergence,
    projected_gradient=max(abs(projected)),
    theta_boundary=if(extra)opt$par[k+1]<low[k+1]+1e-5||opt$par[k+1]>up[k+1]-1e-5 else FALSE)
}

ridge_path <- function(d,vars,lambda,outcome) {
  sc<-ridge_scaling(d,vars);ans<-vector('list',length(lambda));start<-NULL
  for(j in seq_along(lambda)){
    ans[[j]]<-ridge_fit(d,vars,lambda[j],outcome,start,sc);start<-ans[[j]]$par
  }
  ans
}

ridge_predict <- function(f,d) {
  x<-as.matrix(d[f$vars])
  X<-cbind(1,sweep(sweep(x,2,f$center),2,f$sd,'/'))
  eta<-drop(X%*%f$beta)+if(f$outcome=='NAPR')0 else log(d$Person_years)
  if(f$outcome=='NAPR')stats::plogis(eta)else exp(eta)
}

ridge_loss <- function(f,d,pred) {
  if(f$outcome=='NAPR')return((d$NAPR_fraction-pred)^2)
  -stats::dnbinom(d$Cases,mu=pred,size=f$theta,log=TRUE)
}

balanced_folds <- function(n,K,seed) {
  set.seed(seed);sample(rep(seq_len(K),length.out=n))
}

ridge_tune <- function(d,vars,outcome,cfg,seed) {
  folds<-balanced_folds(nrow(d),cfg$inner_folds,seed)
  losses<-matrix(NA_real_,cfg$inner_folds,length(cfg$lambda_grid))
  gradients<-theta_bounds<-numeric(length(cfg$lambda_grid))
  for(k in seq_len(cfg$inner_folds)){
    train<-d[folds!=k,,drop=FALSE];test<-d[folds==k,,drop=FALSE]
    path<-ridge_path(train,vars,cfg$lambda_grid,outcome)
    for(j in seq_along(path)){
      pred<-ridge_predict(path[[j]],test)
      losses[k,j]<-mean(ridge_loss(path[[j]],test,pred))
      gradients[j]<-max(gradients[j],path[[j]]$projected_gradient)
      theta_bounds[j]<-theta_bounds[j]+as.integer(path[[j]]$theta_boundary)
    }
  }
  check(all(is.finite(losses)),'Nonfinite inner-fold loss')

  means<-colMeans(losses);ses<-apply(losses,2,stats::sd)/sqrt(nrow(losses))
  imin<-which.min(means);i1se<-which(means<=means[imin]+ses[imin])[1]
  curve<-data.frame(outcome=outcome,lambda=cfg$lambda_grid,loss_mean=means,loss_SE=ses,
    chosen_min=seq_along(means)==imin,chosen_1se=seq_along(means)==i1se,
    max_projected_gradient=gradients,theta_boundary_fits=theta_bounds,
    loss=if(outcome=='NAPR')'Fraction-scale Brier squared error'else 'NB negative log likelihood')
  list(index_min=imin,index_1se=i1se,curve=curve,fold=folds,losses=losses)
}

ridge_coef_rows <- function(f,reference_sd,repeat_id,fold,rule) {

  raw<-f$beta[-1]/f$sd
  data.frame(outcome=f$outcome,repeat_id=repeat_id,fold=fold,rule=rule,
    variable=names(raw),beta_per_full_sample_SD=as.numeric(raw*reference_sd[names(raw)]),
    beta_original=as.numeric(raw),lambda=f$lambda,theta=f$theta,
    projected_gradient=f$projected_gradient,theta_boundary=f$theta_boundary)
}

eco_metrics <- function(y,pred,baseline,matched_baseline=baseline) {
  sse<-sum((y-pred)^2);sst<-sum((y-mean(y))^2);sseb<-sum((y-baseline)^2)
  c(Pearson_R=if(stats::sd(pred)>0)stats::cor(y,pred)else NA_real_,
    Predictive_R2=1-sse/sst,Skill_vs_training_baseline=1-sse/sseb,
    Skill_vs_same_family_null=1-sse/sum((y-matched_baseline)^2),
    RMSE=sqrt(mean((y-pred)^2)),MAE=mean(abs(y-pred)))
}

poisson_check <- function(ctx,d,terms,fit) {
  phi<-sum(stats::residuals(fit,type='pearson')^2)/stats::df.residual(fit)
  set.seed(ctx$cfg$seed+60000L);sim<-rep(NA_real_,ctx$cfg$poisson_simulations)
  for(b in seq_along(sim)){
    dd<-d;dd$Cases<-stats::rpois(nrow(d),stats::fitted(fit))
    ff<-capture_fit(function()fit_count(dd,terms,'Poisson'))
    if(valid_count(ff$fit))sim[b]<-sum(stats::residuals(ff$fit,type='pearson')^2)/stats::df.residual(ff$fit)
  }
  good<-is.finite(sim)
  data.frame(Pearson_phi=phi,chi_square_P=stats::pchisq(phi*stats::df.residual(fit),
    stats::df.residual(fit),lower.tail=FALSE),simulation_R=length(sim),valid_R=sum(good),
    simulation_P=(1+sum(sim[good]>=phi))/(1+sum(good)))
}


# Repeated balanced tuning splits for the two endpoints.
eco_lasso <- function(ctx,d,vars) {
  cfg<-ctx$cfg
  all_frequency<-all_stability<-all_settings<-all_curve<-all_basecoef<-all_lambda<-all_selected<-all_path<-all_warning<-list()

  for(outcome in c('NAPR','Cases')){
    x<-as.matrix(d[vars]);y<-if(outcome=='NAPR')d$NAPR_fraction else d$Cases
    family<-if(outcome=='NAPR')'gaussian'else'poisson'
    selected<-lambdas<-warnings<-list();base<-NULL;folds_saved<-list()
    for(r in seq_len(cfg$lasso_repeats)){
      fold<-balanced_folds(nrow(d),cfg$lasso_folds,cfg$seed+1000L+r)
      args<-list(x=x,y=y,family=family,alpha=1,nfolds=cfg$lasso_folds,
        foldid=fold,standardize=TRUE,type.measure=if(outcome=='NAPR')'mse'else'deviance',nlambda=100)
      if(outcome=='Cases')args$offset<-log(d$Person_years)
      ff<-capture_fit(function()do.call(glmnet::cv.glmnet,args))
      good<-!is.null(ff$fit)&&all(is.finite(ff$fit$cvm))
      warnings[[r]]<-data.frame(outcome=outcome,repeat_id=r,success=good,warning=ff$warnings,error=ff$error)
      check(good,paste('Invalid LASSO fit:',outcome,r))
      if(r==1L)base<-ff$fit
      folds_saved[[r]]<-data.frame(outcome=outcome,repeat_id=r,province_code=d$province_code,fold=fold)
      lambdas[[r]]<-data.frame(outcome=outcome,repeat_id=r,
        lambda_min=ff$fit$lambda.min,lambda_1se=ff$fit$lambda.1se)
      for(rule in c('lambda.min','lambda.1se')){
        co<-as.matrix(stats::coef(ff$fit,s=rule))[,1]
        selected[[length(selected)+1L]]<-data.frame(outcome=outcome,repeat_id=r,
          rule=rule,variable=vars,coefficient=unname(co[vars]),selected=abs(co[vars])>1e-10)
      }
    }
    ss<-as.data.frame(dplyr::bind_rows(selected))
    freq<-ss |>
      dplyr::group_by(outcome,rule,variable) |>
      dplyr::summarise(selected_repeats=sum(selected),successful_repeats=dplyr::n(),
        selection_fraction=mean(selected),.groups='drop')
    freq<-as.data.frame(freq)
    all_frequency[[outcome]]<-freq;all_selected[[outcome]]<-ss
    for(rule in c('lambda.min','lambda.1se')){
      z<-ss[ss$rule==rule,]
      sizes<-vapply(seq_len(cfg$lasso_repeats),function(r)sum(z$selected[z$repeat_id==r]),integer(1))
      sets<-vapply(seq_len(cfg$lasso_repeats),function(r)
        paste(sort(z$variable[z$repeat_id==r&z$selected]),collapse='; '),character(1))
      counts<-sort(table(sets),decreasing=TRUE)
      all_stability[[paste(outcome,rule)]]<-data.frame(outcome=outcome,rule=rule,
        repeats=cfg$lasso_repeats,n_min=min(sizes),n_median=stats::median(sizes),n_max=max(sizes),
        null_models=sum(sizes==0),unique_sets=length(counts),
        modal_set=if(names(counts)[1]=='')'Intercept only'else names(counts)[1],
        modal_fraction=as.numeric(counts[1])/cfg$lasso_repeats)
      co<-as.matrix(stats::coef(base,s=rule))[,1]
      all_basecoef[[paste(outcome,rule)]]<-data.frame(outcome=outcome,rule=rule,
        term=names(co),coefficient=unname(co),selected=abs(co)>1e-10)

      if(outcome=='Cases'){
        predicted<-as.numeric(stats::predict(base,newx=x,s=rule,type='response',newoffset=log(d$Person_years)))
        manual<-exp(co[1]+drop(x%*%co[-1])+log(d$Person_years))
        check(max(abs(predicted-manual)/pmax(1,abs(manual)))<1e-7,'Offset mismatch')
      }
    }
    all_settings[[outcome]]<-data.frame(outcome=outcome,family=family,n=nrow(d),candidates=length(vars),
      alpha=1,folds=cfg$lasso_folds,repeats=cfg$lasso_repeats,standardize=TRUE,
      base_repeat=1,lambda_min=base$lambda.min,lambda_1se=base$lambda.1se,
      offset=if(outcome=='Cases')'log(original Person_years)'else'None',
      package_version=as.character(utils::packageVersion('glmnet')),
      interpretation='Historical variable exploration; not final distribution or causal selection')
    all_curve[[outcome]]<-data.frame(outcome=outcome,lambda=base$lambda,log_lambda=log(base$lambda),
      loss=base$cvm,SE=base$cvsd,n_nonzero=base$nzero,
      lambda_min=base$lambda.min,lambda_1se=base$lambda.1se)
    path<-as.matrix(base$glmnet.fit$beta)
    pp<-tidyr::expand_grid(variable=rownames(path),j=seq_len(ncol(path)))
    pp$outcome<-outcome;pp$lambda<-base$glmnet.fit$lambda[pp$j]
    pp$coefficient<-path[cbind(match(pp$variable,rownames(path)),pp$j)]
    all_path[[outcome]]<-as.data.frame(pp)
    all_lambda[[outcome]]<-as.data.frame(dplyr::bind_rows(lambdas))
    all_warning[[outcome]]<-as.data.frame(dplyr::bind_rows(warnings))
  }
  list(settings=as.data.frame(dplyr::bind_rows(all_settings)),
    frequency=as.data.frame(dplyr::bind_rows(all_frequency)),
    stability=as.data.frame(dplyr::bind_rows(all_stability)),
    coefficients=as.data.frame(dplyr::bind_rows(all_basecoef)),
    curve=as.data.frame(dplyr::bind_rows(all_curve)),
    paths=as.data.frame(dplyr::bind_rows(all_path)),
    lambdas=as.data.frame(dplyr::bind_rows(all_lambda)),
    selected=as.data.frame(dplyr::bind_rows(all_selected)),
    warnings=as.data.frame(dplyr::bind_rows(all_warning)))
}

# Rank correlations with percentile intervals. Adjust the 24 tests as one family.
eco_screen <- function(ctx,d,vars) {

  rows<-draws<-list();cfg<-ctx$cfg
  for(j in seq_along(vars))for(oc in c('NAPR','Cases')){
    v<-vars[j];y<-if(oc=='NAPR')'NAPR'else'Incidence_10M'
    set.seed(cfg$seed+70000L+j);b<-rep(NA_real_,cfg$bootstrap_rho)
    for(k in seq_along(b)){
      ii<-sample.int(nrow(d),nrow(d),replace=TRUE)
      if(stats::sd(d[[v]][ii])>0&&stats::sd(d[[y]][ii])>0)
        b[k]<-stats::cor(d[[v]][ii],d[[y]][ii],method='spearman')
    }
    cc<-suppressWarnings(stats::cor.test(d[[v]],d[[y]],method='spearman',exact=FALSE))
    ci<-stats::quantile(b,c(.025,.975),na.rm=TRUE,type=7)
    rows[[length(rows)+1L]]<-data.frame(outcome=oc,variable=v,label=unname(variable_labels()[v]),
      n=31,rho=unname(cc$estimate),CI_low=unname(ci[1]),CI_high=unname(ci[2]),
      p_value=cc$p.value,requested_R=cfg$bootstrap_rho,valid_R=sum(is.finite(b)))
    draws[[length(draws)+1L]]<-data.frame(outcome=oc,variable=v,replicate=seq_along(b),rho=b)
  }
  z<-as.data.frame(dplyr::bind_rows(rows))

  z$q_BH24<-stats::p.adjust(z$p_value,'BH')
  z
}

eco_coefs <- function(f,id,oc,robust=TRUE) {
  a<-coefficient_table(f,id,stats::nobs(f),robust)
  a$outcome<-oc;a$variable<-sub('^z_','',a$term)
  a$label<-unname(variable_labels()[a$variable])
  a$effect<-if(oc=='Cases')exp(a$beta)else a$beta
  a$effect_low<-if(oc=='Cases')exp(a$ci_low)else a$ci_low
  a$effect_high<-if(oc=='Cases')exp(a$ci_high)else a$ci_high
  a$measure<-if(oc=='Cases')'IRR per 1 SD'else'Fractional-logit beta per 1 SD'
  a$effect_scale<-a$measure
  a$IRR<-a$IRR_low<-a$IRR_high<-NA_real_
  if(oc=='Cases'){a$IRR<-a$effect;a$IRR_low<-a$effect_low;a$IRR_high<-a$effect_high}
  a
}

eco_recover_nb <- function(d,terms) {
  sc<-ridge_scaling(d,terms);k<-ncol(sc$X);ans<-list()
  for(theta in c(.2,1,5)){
    f<-capture_fit(function()ridge_fit(d,terms,0,'Cases',
      c(log(sum(d$Cases)/sum(d$Person_years)),rep(0,k-1),log(theta)),sc))
    if(!is.null(f$fit)&&max(abs(f$fit$beta))<80&&f$fit$theta>1.01e-4)ans[[length(ans)+1L]]<-f$fit
  }
  check(length(ans)>0,'No valid count model')
  best<-ans[[which.min(vapply(ans,function(x)x$objective,numeric(1)))]]
  beta<-c('(Intercept)'=unname(best$beta[1]-sum(best$beta[-1]*best$center/best$sd)),
    stats::setNames(unname(best$beta[-1]/best$sd),terms))
  limit<-best$theta>9.9e5
  if(limit){p<-fit_count(d,terms,'Poisson');check(valid_count(p),'Invalid Poisson limit');beta<-stats::coef(p)}
  list(beta=beta,theta=best$theta,poisson_limit=limit,gradient=best$projected_gradient)
}

eco_fit_values <- function(d,terms,oc,distribution='NB') {
  ff<-capture_fit(function()if(oc=='NAPR')fit_fractional(d,terms)else fit_count(d,terms,distribution))
  ok<-if(oc=='Cases')valid_count(ff$fit)else !is.null(ff$fit)&&isTRUE(ff$fit$converged)&&
    all(is.finite(stats::coef(ff$fit)))&&ff$fit$rank==length(terms)+1L
  beta<-if(ok)stats::coef(ff$fit)else NULL
  result<-list(fit=ff$fit,beta=beta,success=ok,initial_valid=ok,recovered=FALSE,
    theta=if(ok&&inherits(ff$fit,'negbin'))ff$fit$theta else NA_real_,
    poisson_limit=FALSE,gradient=NA_real_,warning=ff$warnings,error=ff$error,recovery_error=NA_character_)
  if(!ok&&oc=='Cases'&&distribution=='NB'){
    rr<-capture_fit(function()eco_recover_nb(d,terms))
    if(!is.null(rr$fit)){
      result$beta<-rr$fit$beta;result$theta<-rr$fit$theta;result$poisson_limit<-rr$fit$poisson_limit
      result$gradient<-rr$fit$gradient;result$success<-TRUE;result$recovered<-TRUE
    }else result$recovery_error<-rr$error
  }
  result
}

eco_diagnostics <- function(f,d,id,oc) {
  h<-stats::hatvalues(f);r<-stats::residuals(f,type='pearson');mu<-stats::fitted(f)
  if(oc=='NAPR')mu<-mu*100
  z<-data.frame(model=id,outcome=oc,province_code=d$province_code,Province=d$Province,
    observed=if(oc=='NAPR')d$NAPR else d$Cases,fitted=mu,pearson_residual=r,
    standardized_pearson=r/sqrt(pmax(1e-12,1-h)),leverage=h,
    cooks_distance=stats::cooks.distance(f))
  z$flag_cook<-z$cooks_distance>4/nrow(d);z$flag_leverage<-h>2*length(stats::coef(f))/nrow(d)
  z
}


# Use identical resampled province indices for the four specifications.
eco_bootstrap <- function(ctx,ds,terms,oc,id,distribution) {
  cfg<-ctx$cfg;set.seed(cfg$seed+50000L);R<-cfg$bootstrap_regression
  ii<-matrix(sample.int(nrow(ds),nrow(ds)*R,replace=TRUE),nrow=nrow(ds));rows<-list();fits<-list()
  for(b in seq_len(R)){
    z<-eco_fit_values(ds[ii[,b],,drop=FALSE],terms,oc,distribution)
    fits[[b]]<-data.frame(outcome=oc,model=id,replicate=b,success=z$success,
      initial_valid=z$initial_valid,recovered=z$recovered,theta=z$theta,poisson_limit=z$poisson_limit,
      gradient=z$gradient,warning=z$warning,error=z$error,recovery_error=z$recovery_error)
    rows[[b]]<-data.frame(outcome=oc,model=id,replicate=b,term=terms,
      beta=if(z$success)unname(z$beta[terms])else NA_real_)

  }
  dr<-as.data.frame(dplyr::bind_rows(rows));ff<-as.data.frame(dplyr::bind_rows(fits));out<-list()
  for(t in terms){
    v<-dr$beta[dr$term==t];n<-sum(is.finite(v))
    ci<-if(n>=.95*R)stats::quantile(v,c(.025,.975),na.rm=TRUE,type=7)else c(NA,NA)
    out[[t]]<-data.frame(outcome=oc,model=id,term=t,requested_R=R,valid_R=n,
      beta_low=unname(ci[1]),beta_high=unname(ci[2]),
      effect_low=if(oc=='Cases')exp(unname(ci[1]))else unname(ci[1]),
      effect_high=if(oc=='Cases')exp(unname(ci[2]))else unname(ci[2]))
  }
  list(draws=dr,fits=ff,summary=as.data.frame(dplyr::bind_rows(out)))
}


# Fit both count families, compare dispersion and AICc, and compute HC3 and model-based intervals.
eco_model_run <- function(ctx,d,vars,specs) {
  sc<-scale_for_model(d,vars);ds<-sc$data;models<-coefs<-wald<-metrics<-vifs<-diagnostics<-loo<-boot<-family_coefs<-list()

  t<-eco_terms(specs$Cases$Primary)
  pp<-capture_fit(function()fit_count(ds,t,'Poisson'));nn<-capture_fit(function()fit_count(ds,t,'NB'))
  check(valid_count(pp$fit)&&valid_count(nn$fit),'Invalid count-model fit')
  fp<-count_fit_row(pp$fit,'Primary','Poisson',pp$warnings)
  fn<-count_fit_row(nn$fit,'Primary','NB',nn$warnings)
  distribution<-if(fp$Pearson_phi>1.2&&fn$AICc<fp$AICc)'NB'else'Poisson'
  choice<-data.frame(selected=distribution,Poisson_phi=fp$Pearson_phi,Poisson_AICc=fp$AICc,
    NB_AICc=fn$AICc,rule='Convergence, Poisson phi >1.2 and lower NB AICc; no coefficient P selection')
  pcheck<-poisson_check(ctx,ds,t,pp$fit)
  for(oc in names(specs))for(id in names(specs[[oc]])){
    key<-paste(oc,id,sep='_');tt<-eco_terms(specs[[oc]][[id]])
    f<-if(oc=='NAPR')fit_fractional(ds,tt)else fit_count(ds,tt,distribution)
    check(if(oc=='Cases')valid_count(f)else isTRUE(f$converged),paste('Convergence failed:',key))
    check(f$rank==length(tt)+1L,paste('Rank-deficient fit:',key))
    models[[key]]<-f
    coefs[[key]]<-eco_coefs(f,id,oc,TRUE);wald[[key]]<-eco_coefs(f,id,oc,FALSE)
    if(oc=='Cases')for(family in c('Poisson','NB')){
      zz<-capture_fit(function()fit_count(ds,tt,family));check(valid_count(zz$fit),'Invalid sensitivity fit')
      metrics[[paste(key,family)]]<-count_fit_row(zz$fit,id,family,zz$warnings)
      family_coefs[[paste(key,family)]]<-transform(eco_coefs(zz$fit,id,oc,TRUE),distribution=family)
    }
    vifs[[key]]<-transform(vif_table(ds,tt,key),outcome=oc,model=id)
    diagnostics[[key]]<-eco_diagnostics(f,ds,id,oc)
    ll<-list()
    for(i in seq_len(nrow(ds))){
      zz<-eco_fit_values(ds[-i,,drop=FALSE],tt,oc,distribution)
      b<-if(zz$success)zz$beta[tt]else rep(NA_real_,length(tt))
      ll[[i]]<-data.frame(outcome=oc,model=id,omitted_province=ds$Province[i],term=tt,
        full_beta=unname(stats::coef(f)[tt]),loo_beta=unname(b),success=zz$success,
        recovered=zz$recovered,warning=zz$warning,error=zz$error)
    }
    loo[[key]]<-as.data.frame(dplyr::bind_rows(ll))
    boot[[key]]<-eco_bootstrap(ctx,ds,tt,oc,id,distribution)

  }
  a<-as.data.frame(dplyr::bind_rows(coefs));a<-a[a$term!='(Intercept)',]
  a$q_primary<-NA_real_
  for(oc in names(specs)){
    ix<-a$outcome==oc&a$model=='Primary';a$q_primary[ix]<-stats::p.adjust(a$p_value[ix],'BH')
  }
  w<-as.data.frame(dplyr::bind_rows(wald));w<-w[w$term!='(Intercept)',]
  bs<-as.data.frame(dplyr::bind_rows(lapply(boot,function(x)x$summary)))
  all<-a[c('outcome','model','term','variable','label','measure','n','effect','effect_low','effect_high','p_value','q_primary')]
  names(all)[names(all)=='effect_low']<-'HC3_low';names(all)[names(all)=='effect_high']<-'HC3_high'
  key<-paste(a$outcome,a$model,a$term);kw<-paste(w$outcome,w$model,w$term);kb<-paste(bs$outcome,bs$model,bs$term)
  all$Wald_low<-w$effect_low[match(key,kw)];all$Wald_high<-w$effect_high[match(key,kw)]
  all$Bootstrap_low<-bs$effect_low[match(key,kb)];all$Bootstrap_high<-bs$effect_high[match(key,kb)]
  all$Bootstrap_valid<-bs$valid_R[match(key,kb)]
  list(data=ds,scaling=sc$parameters,specs=specs,fits=models,coefficients=a,wald=w,
    all_intervals=all,distribution=choice,poisson_check=pcheck,
    count_fits=as.data.frame(dplyr::bind_rows(metrics)),vif=as.data.frame(dplyr::bind_rows(vifs)),
    diagnostics=as.data.frame(dplyr::bind_rows(diagnostics)),loo=as.data.frame(dplyr::bind_rows(loo)),
    family_coefficients=as.data.frame(dplyr::bind_rows(family_coefs)),bootstrap=boot)
}

# Inner tuning and all scale estimates are restricted to the outer training set.
eco_nested_cv <- function(ctx,d,vars,case_family) {
  cfg<-ctx$cfg;pred<-foldrows<-coef<-curves<-metric<-fitlog<-list()
  reference_sd<-vapply(d[vars],stats::sd,numeric(1))
  for(r in seq_len(cfg$cv_repeats)){
    fold<-balanced_folds(nrow(d),cfg$outer_folds,cfg$seed+20000L+r)
    foldrows[[r]]<-data.frame(repeat_id=r,province_code=d$province_code,Province=d$Province,fold=fold)
    for(k in seq_len(cfg$outer_folds)){
      tr<-d[fold!=k,,drop=FALSE];te<-d[fold==k,,drop=FALSE]
      null<-nb_null_mean_rate(tr)
      for(oc in c('NAPR','Cases')){

        tu<-ridge_tune(tr,vars,oc,cfg,cfg$seed+30000L+r*100L+k)
        curves[[length(curves)+1L]]<-transform(tu$curve,repeat_id=r,outer_fold=k)
        indices<-c(Ridge_min=tu$index_min,Ridge_1se=tu$index_1se)
        predictions<-list()
        for(rule in names(indices)){
          f<-ridge_fit(tr,vars,cfg$lambda_grid[indices[[rule]]],oc)
          predictions[[rule]]<-ridge_predict(f,te)
          coef[[length(coef)+1L]]<-ridge_coef_rows(f,reference_sd,r,k,rule)
        }

        selected_vars<-if(oc=='Cases')cfg$case_vars else cfg$napr_vars
        sc<-scale_for_model(tr,selected_vars);train<-sc$data;test<-te
        for(v in selected_vars)test[[paste0('z_',v)]]<-(test[[v]]-
          sc$parameters$mean[sc$parameters$variable==v])/sc$parameters$sd[sc$parameters$variable==v]
        terms<-eco_terms(selected_vars);ff<-eco_fit_values(train,terms,oc,case_family)
        check(ff$success,'Failed training fit')
        X<-stats::model.matrix(stats::reformulate(terms),test)
        eta<-drop(X%*%ff$beta[colnames(X)])
        p<-if(oc=='NAPR')stats::plogis(eta)else exp(eta+log(test$Person_years))
        predictions$Selected_primary<-p
        fitlog[[length(fitlog)+1L]]<-data.frame(outcome=oc,repeat_id=r,fold=k,
          family=if(oc=='Cases')case_family else'Fractional logit',
          initial_valid=ff$initial_valid,recovered=ff$recovered,theta=ff$theta,
          poisson_limit=ff$poisson_limit,gradient=ff$gradient,warning=ff$warning,error=ff$error)
        for(rule in names(predictions)){
          p<-predictions[[rule]];check(all(is.finite(p)),'Nonfinite predictions')
          pred[[length(pred)+1L]]<-data.frame(outcome=oc,repeat_id=r,fold=k,
            province_code=te$province_code,Province=te$Province,model=rule,
            observed=if(oc=='NAPR')te$NAPR else te$Incidence_10M,
            predicted=if(oc=='NAPR')p*100 else p/te$Person_years*1e7,
            baseline=if(oc=='NAPR')mean(tr$NAPR)else sum(tr$Cases)/sum(tr$Person_years)*1e7,
            matched_baseline=if(oc=='NAPR')mean(tr$NAPR)else if(rule=='Selected_primary'&&case_family=='Poisson')
              sum(tr$Cases)/sum(tr$Person_years)*1e7 else null$rate,
            observed_count=if(oc=='Cases')te$Cases else NA_real_,
            predicted_count=if(oc=='Cases')p else NA_real_)
        }
      }
    }
    z<-as.data.frame(dplyr::bind_rows(pred));z<-z[z$repeat_id==r,]
    for(oc in c('NAPR','Cases'))for(id in c('Ridge_min','Ridge_1se','Selected_primary')){
      a<-z[z$outcome==oc&z$model==id,]
      check(nrow(a)==31&&!anyDuplicated(a$province_code),'Held-out folds do not cover each province once')
      metric[[length(metric)+1L]]<-data.frame(outcome=oc,model=id,repeat_id=r,
        as.list(eco_metrics(a$observed,a$predicted,a$baseline,a$matched_baseline)),check.names=FALSE)
    }

  }
  list(predictions=as.data.frame(dplyr::bind_rows(pred)),folds=as.data.frame(dplyr::bind_rows(foldrows)),
    coefficients=as.data.frame(dplyr::bind_rows(coef)),tuning=as.data.frame(dplyr::bind_rows(curves)),
    metrics=as.data.frame(dplyr::bind_rows(metric)),selected_fit_log=as.data.frame(dplyr::bind_rows(fitlog)))
}


# The first split supplies coefficients. Prediction metrics use nested validation.
eco_ridge <- function(ctx,d,vars,case_family) {
  cfg<-ctx$cfg;coef<-curve<-choices<-list()
  for(oc in c('NAPR','Cases'))for(r in seq_len(cfg$cv_repeats)){
    tu<-ridge_tune(d,vars,oc,cfg,cfg$seed+80000L+r)
    choices[[length(choices)+1L]]<-data.frame(outcome=oc,repeat_id=r,
      lambda_min=cfg$lambda_grid[tu$index_min],lambda_1se=cfg$lambda_grid[tu$index_1se])
    if(r==1L){
      curve[[oc]]<-tu$curve
      for(rule in c('Ridge_min','Ridge_1se')){
        index<-if(rule=='Ridge_min')tu$index_min else tu$index_1se
        f<-ridge_fit(d,vars,cfg$lambda_grid[index],oc)
        coef[[paste(oc,rule)]]<-ridge_coef_rows(f,vapply(d[vars],stats::sd,numeric(1)),1,0,rule)
      }
    }
  }
  co<-as.data.frame(dplyr::bind_rows(coef))
  cv<-eco_nested_cv(ctx,d,vars,case_family)
  long<-tidyr::pivot_longer(cv$metrics,cols=c('Pearson_R','Predictive_R2','RMSE','MAE',
    'Skill_vs_training_baseline','Skill_vs_same_family_null'),names_to='metric',values_to='value')
  performance<-long|>dplyr::group_by(outcome,model,metric)|>dplyr::summarise(
    repeats=dplyr::n(),median=stats::median(value),Q1=unname(stats::quantile(value,.25)),
    Q3=unname(stats::quantile(value,.75)),.groups='drop')
  stability<-cv$coefficients|>dplyr::group_by(outcome,rule,variable)|>dplyr::summarise(
    outer_fits=dplyr::n(),median=stats::median(beta_per_full_sample_SD),
    Q1=unname(stats::quantile(beta_per_full_sample_SD,.25)),Q3=unname(stats::quantile(beta_per_full_sample_SD,.75)),
    positive_fraction=mean(beta_per_full_sample_SD>0),.groups='drop')
  list(coefficients=co,curve=as.data.frame(dplyr::bind_rows(curve)),
    lambdas=as.data.frame(dplyr::bind_rows(choices)),performance=as.data.frame(performance),
    stability=as.data.frame(stability),cv=cv)
}

# Full-sample screening and sensitivity analyses use separate random streams.
run_models <- function(part="all"){
 cfg <- eco_config()
 ctx <- list(cfg=cfg)
 save_group <- function(obj,keys,section){
   for(k in keys) out(paste0(section,"/",k),obj[[k]])
 }
 if(part %in% c("all","regression")){
   fit <- eco_model_run(ctx,d,vars,eco_specs(cfg))
   stopifnot(fit$distribution$selected=="Poisson")
   save_group(fit,c("scaling","coefficients","all_intervals","poisson_check","count_fits",
                    "vif","diagnostics","loo","family_coefficients"),"models")
   out("models/bootstrap",dplyr::bind_rows(lapply(fit$bootstrap,function(z) z$summary)))
   out("models/bootstrap_fits",dplyr::bind_rows(lapply(fit$bootstrap,function(z) z$fits)))
   ff <- list(NAPR=fit$fits$NAPR_Primary,Poisson=fit$fits$Cases_Primary,
              NB2=fit_count(fit$data,eco_terms(cfg$case_vars),"NB"))
   out("models/residuals",do.call(rbind,lapply(names(ff),function(id){
     f <- ff[[id]]
     data.frame(model=id,province_code=code,pearson=residuals(f,"pearson"),
       deviance=residuals(f,"deviance"),leverage=hatvalues(f),cook=cooks.distance(f),
       residual_df=df.residual(f),total_deviance=deviance(f))
   })))
 }
 if(part %in% c("all","screen")){
   out("screen/correlations",data.frame(variable=vars,cor(d[vars],method="spearman")))
   out("screen/full_vif",vif_table(d,vars,"Full12"))
   la <- eco_lasso(ctx,d,vars)
   save_group(la,c("settings","frequency","stability","curve","selected"),"lasso")
   out("screen/unadjusted",eco_screen(ctx,d,vars))
 }
 if(part %in% c("all","ridge")){
   rr <- eco_ridge(ctx,d,vars,"Poisson")
   save_group(rr,c("coefficients","performance","lambdas","curve"),"ridge")
   save_group(rr$cv,c("predictions","metrics","folds"),"ridge")
 }
}
