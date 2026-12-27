# Summaries on the original outcome scale. Each CV repeat pools all test folds.
summarize_brt <- function(){
 rows <- contributions <- curves <- params <- list()
 for(oc in c("NAPR","Human")) for(sc in c("primary","temperature")){
   getfile <- function(id) result(paste0("brt/",sc,"_",oc,"_",id))
   key <- paste(sc,oc)
   params[[key]] <- data.frame(scenario=sc,getfile("settings"))
   labels <- if(sc=="primary") c("cv","lopo","fixed","common30","without_jiangxi") else "cv"
   for(label in labels){
     f <- getfile(paste0(if(label=="common30") "fixed" else label,"_predictions"))
     if(label=="common30") f <- subset(f,province_code!=36)
     for(i in unique(f$repeat_id)){
       z <- f[f$repeat_id==i,]
       stopifnot(!anyDuplicated(z$province_code),nrow(z)==if(label %in% c("common30","without_jiangxi"))30 else 31)
       for(m in c("BRT","Training_mean")){
         metrics <- brt_metrics(z$actual,if(m=="BRT")z$prediction else z$training_mean,z$training_mean)
         if(label=="lopo" && m=="Training_mean") metrics$Pearson_R <- NA_real_
         rows[[length(rows)+1L]] <- data.frame(outcome=oc,scenario=sc,design=label,model=m,repeat_id=i,metrics)
       }
     }
   }
   if(sc=="primary") for(label in c("cv","fixed","without_jiangxi")){
     prefix <- if(label=="without_jiangxi") "without_jiangxi_" else ""
     f <- getfile(paste0(prefix,"contributions"))
     q <- getfile(paste0(label,"_importance"))
     for(v in f$variable){
        z <- q[q$variable==v,]
        vals <- z$relative_contribution
        contributions[[length(contributions)+1L]] <- data.frame(outcome=oc,design=label,
          variable=v,full=f$relative_contribution[f$variable==v],median=median(vals,na.rm=TRUE),
          q1=quantile(vals,.25,na.rm=TRUE),q3=quantile(vals,.75,na.rm=TRUE),
          ranked_first=sum(z$rank==1,na.rm=TRUE),fits=nrow(z))
     }
     grid <- getfile(paste0(prefix,"pdp"))
     dr <- getfile(paste0(label,"_curves"))
     band <- t(vapply(seq_len(nrow(grid)),function(i){
       z <- dr$pdp[dr$variable==grid$variable[i] & dr$x==grid$x[i]]
       c(quantile(z,c(.25,.5,.75),na.rm=TRUE,names=FALSE),sum(is.finite(z)))
     },numeric(4)))
     colnames(band) <- c("q1","median","q3","supported")
     curves[[paste(oc,label)]] <- data.frame(design=label,grid[c("outcome","variable","x","pdp")],band)
   }
 }
 scores <- do.call(rbind,rows)
 out("brt/repeats",scores)
 out("brt/parameters",do.call(rbind,params))
 out("brt/importance",do.call(rbind,contributions))
 out("brt/curves",do.call(rbind,curves))
 long <- tidyr::pivot_longer(scores,cols=c("Predictive_R2","RMSE","MAE","Skill_vs_training_mean","Pearson_R"))
 out("brt/performance",long |> dplyr::group_by(outcome,scenario,design,model,name) |>
    dplyr::summarise(median=median(value),Q1=quantile(value,.25,na.rm=TRUE),
      Q3=quantile(value,.75,na.rm=TRUE),.groups="drop"))
}
