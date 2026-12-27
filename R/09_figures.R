# Analytical plots from saved estimates. Map panels use R/10_maps.R.
source("R/00_common.R")
options(digits=7)
library(ggplot2)
library(patchwork)
library(tidyr)
source("R/03_models.R")
dir.create("results/figures",showWarnings=FALSE,recursive=TRUE)
saveplot <- function(id,g,w=10,h=6){
  message(id)
  ggsave(paste0("results/figures/Figure_",id,".pdf"),g,
         width=w,height=h,device=grDevices::cairo_pdf,bg="white")
}
cols <- c("#17629A","#DB672D","#168878","#9B578A")
theme_set(theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),
  legend.position="bottom",axis.title=element_text(colour="#152B45"),plot.tag=element_text(face="bold")))
labels <- variable_labels()
series <- result("descriptive/regional_months")
series$date <- as.Date(series$date)
months <- result("descriptive/subtype_months")
months$date <- as.Date(months$date)
palette <- c(H5N6="#332288",H9N2="#44AA99",H5N1="#CC6677",H7N9="#AA4499",H3N8="#DDCC77",
             H10N3="#88CCEE",H10N5="#999933",H7N4="#882255",H10N8="#777777")
timeaxis <- function() scale_x_date(date_breaks="6 months",date_labels="%b %Y",expand=expansion(add=18))
fac <- max(series$flua_pct)/max(series$human_cases)
g <- ggplot(series,aes(date,colour=region))+
  geom_col(aes(y=human_cases*fac,fill=region),position="dodge",width=23,alpha=.48,colour=NA)+
  geom_line(aes(y=flua_pct),linewidth=.7)+scale_colour_manual(values=cols)+scale_fill_manual(values=cols)+
  scale_y_continuous("FluA NAPR (%)",sec.axis=sec_axis(~./fac,name="Human cases"))+timeaxis()+labs(x=NULL)
h <- ggplot(months,aes(date,factor(subtype,levels=rev(names(palette))),fill=human_cases))+
  geom_tile(width=28)+scale_fill_gradient(low="#F2F6FA",high="#064273")+
  timeaxis()+labs(x=NULL,y=NULL,fill="Cases")
saveplot("1",(g/h)+plot_annotation(tag_levels="A"),13,7)
long <- pivot_longer(series,c(h5_pct,h7_pct,h9_pct),names_to="Subtype")
long$Subtype <- toupper(sub("_pct","",long$Subtype))
saveplot("S1",ggplot(long,aes(date,value,colour=region))+geom_line()+facet_wrap(~Subtype,ncol=1)+
 scale_colour_manual(values=cols)+timeaxis()+labs(x=NULL,y="NAPR (%)"),13,8)
st <- result("descriptive/subtypes")
q <- result("descriptive/provincial")
pr <- pivot_longer(q,all_of(names(palette)),names_to="subtype")
pr$Province <- factor(pr$Province,levels=q$Province[order(q$Cases)])
g <- ggplot(st,aes(subtype,full_period,fill=subtype))+geom_col()+geom_text(aes(label=full_period),vjust=-.3)+
 scale_fill_manual(values=palette)+guides(fill="none")+labs(x=NULL,y="Human cases")
h <- ggplot(pr,aes(value,Province,fill=subtype))+geom_col()+scale_fill_manual(values=palette)+labs(x="Human cases",y=NULL)
saveplot("S2",(g/h)+plot_layout(heights=c(1,3))+plot_annotation(tag_levels="A"),10,11)
saveplot("S4",ggplot(d,aes(NAPR,Incidence_10M))+geom_smooth(method="lm",formula=y~x,se=FALSE,
 colour="grey40",linetype=2)+geom_point(aes(colour=region),size=3)+scale_colour_manual(values=cols)+
 labs(x="Environmental NAPR (%)",y="Reported cases per 10 million person-years"))
m <- as.data.frame(as.table(cor(d[vars],method="spearman")))
saveplot("S7",ggplot(m,aes(Var1,Var2,fill=Freq))+geom_tile()+geom_text(aes(label=sprintf("%.2f",Freq)),size=3)+
 scale_fill_gradient2(low="#629CC5",mid="white",high="#E38C79",limits=c(-1,1))+
 scale_x_discrete(labels=labels)+scale_y_discrete(labels=labels)+labs(x=NULL,y=NULL,fill="Spearman rho")+
 theme(axis.text.x=element_text(angle=50,hjust=1)),11,9)
saveplot("S8",ggplot(result("lasso/frequency"),aes(selection_fraction*100,variable,fill=rule))+
 geom_col(position="dodge")+scale_y_discrete(labels=labels)+scale_fill_manual(values=cols)+
 facet_wrap(~outcome)+labs(x="Selection frequency (%)",y=NULL))
saveplot("S9",ggplot(result("lasso/curve"),aes(log_lambda,loss))+
 geom_ribbon(aes(ymin=loss-SE,ymax=loss+SE),fill="#D6E7F6")+geom_line()+
 geom_vline(aes(xintercept=log(lambda_min)),colour=cols[1])+geom_vline(aes(xintercept=log(lambda_1se)),colour=cols[2])+
 facet_wrap(~outcome,scales="free")+labs(x="Log penalty",y="Cross-validation loss"))
for(i in 1:2){
  oc <- c("NAPR","Cases")[i]
  x <- subset(result("ridge/coefficients"),outcome==oc)
  saveplot(paste0("S",9+i),ggplot(x,aes(beta_per_full_sample_SD,variable,colour=rule))+
    geom_vline(xintercept=0,linetype=2)+geom_point(size=3)+scale_colour_manual(values=cols)+
    scale_y_discrete(labels=labels)+labs(x="Coefficient per SD",y=NULL))
  x <- subset(result("models/all_intervals"),outcome==oc)
  saveplot(paste0("S",11+i),ggplot(x,aes(effect,variable,colour=model))+
    geom_vline(xintercept=i-1,linetype=2)+geom_pointrange(aes(xmin=HC3_low,xmax=HC3_high),
    position=position_dodge(width=.4),orientation="y")+scale_y_discrete(labels=labels)+
    scale_colour_manual(values=cols)+labs(x=c("Coefficient per SD (95% HC3 CI)","Rate ratio per SD (95% HC3 CI)")[i],y=NULL))
  x <- subset(result("ridge/curve"),outcome==oc)
  g <- ggplot(x,aes(log(lambda),loss_mean))+geom_line()+geom_errorbar(aes(ymin=loss_mean-loss_SE,ymax=loss_mean+loss_SE),width=.1)+
    geom_vline(xintercept=log(x$lambda[x$chosen_min]),colour=cols[1])+
    geom_vline(xintercept=log(x$lambda[x$chosen_1se]),colour=cols[2])+labs(x="Log penalty",y="Cross-validation loss")
  x <- subset(result("ridge/metrics"),outcome==oc)
  h <- ggplot(pivot_longer(x,c(Predictive_R2,RMSE,MAE)),aes(model,value))+geom_boxplot(outlier.shape=NA)+
    geom_point(colour=cols[1])+facet_wrap(~name,scales="free_y")+labs(x=NULL,y=NULL)+
    theme(axis.text.x=element_text(angle=35,hjust=1))
  saveplot(paste0("S",13+i),(g/h)+plot_annotation(tag_levels="A"),12,9)
}
imp <- subset(result("brt/importance"),design=="cv")
curves <- result("brt/curves")
panels <- list()
for(oc in c("NAPR","Human")){
  u <- subset(imp,outcome==oc)
  row <- list(ggplot(u,aes(full,variable))+geom_col(fill=cols[1])+
    scale_y_discrete(labels=labels)+labs(y=NULL,x="Relative contribution (%)"))
  for(v in u$variable){
    z <- subset(curves,outcome==oc & variable==v & design=="cv")
    row[[length(row)+1]] <- ggplot(z,aes(x,pdp))+geom_ribbon(aes(ymin=q1,ymax=q3),fill="#CDE3F6")+
      geom_line()+geom_line(aes(y=median),colour="#B22C29",linetype=2)+
      geom_vline(xintercept=quantile(d[[v]],c(.1,.9)),linetype=3)+
      geom_rug(data=data.frame(x=d[[v]]),aes(x=x),inherit.aes=FALSE,sides="b")+
      labs(x=labels[[v]],y=if(oc=="NAPR")"NAPR (%)" else "Cases per 10 million person-years")
  }
  panels[[oc]] <- wrap_plots(row,nrow=1,widths=c(1.35,rep(1,nrow(u))))+
     plot_annotation(title=if(oc=="NAPR") "A   Environmental NAPR" else "B   Human incidence")
}
saveplot("5",wrap_elements(full=panels$NAPR)/wrap_elements(full=panels$Human),16,8)
x <- subset(result("brt/repeats"),scenario=="primary" & design=="cv")
long <- pivot_longer(x,c(Predictive_R2,RMSE,MAE))
saveplot("S16",ggplot(long,aes(model,value,colour=model))+
 geom_hline(data=subset(long,name=="Predictive_R2"),aes(yintercept=0),linetype=3)+
 geom_boxplot(outlier.shape=NA)+geom_point()+facet_wrap(outcome~name,ncol=3,scales="free_y")+
 scale_colour_manual(values=cols)+labs(x=NULL,y=NULL)+guides(colour="none"),12,7)
z <- subset(curves,outcome=="NAPR" & design!="cv")
saveplot("S17",ggplot(z,aes(x,pdp,colour=design,fill=design))+
 geom_ribbon(aes(ymin=q1,ymax=q3),colour=NA,alpha=.18,na.rm=TRUE)+geom_line(na.rm=TRUE)+
 geom_line(aes(y=median),linetype=2,na.rm=TRUE)+facet_wrap(~variable,scales="free_x",labeller=as_labeller(labels))+
 scale_fill_manual(values=cols)+scale_colour_manual(values=cols)+labs(x=NULL,y="NAPR (%)"))
z <- as.matrix(result("clusters/standardized")[,-1])
rownames(z) <- d$Province
tree <- hclust(dist(z),method="ward.D2")
cairo_pdf("results/figures/Figure_S18.pdf",width=12,height=7)
par(mar=c(7,4,1,1))
plot(tree,hang=-1,main="",xlab="",sub="",ylab="Ward.D2 merge height",cex=.85)
rect.hclust(tree,k=4,border=c("#128977","#B97B27","#80962F","#9674BE")[unique(cutree(tree,4)[tree$order])])
dev.off()
z <- result("clusters/omissions")
saveplot("S19",ggplot(z,aes(ARI,reorder(scenario,ARI),colour=scenario=="Shanghai"))+
 geom_point(size=3)+scale_colour_manual(values=cols)+guides(colour="none")+
 labs(y="Omitted province",x="Adjusted Rand index"),9,9)
