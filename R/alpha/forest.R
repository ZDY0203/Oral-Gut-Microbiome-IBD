# Meng et al., Fig. 6b: point estimates with 95% confidence limits.
# Adapted to the study's ordered project and cohort labels.
ggplot(data,aes(x=feature)) +
    geom_errorbar(aes(ymin=ci_lb,ymax=ci_ub),width=.4,linewidth=.3) +
    geom_point(aes(y=estimate,fill=enriched),shape=21,size=3) +
    scale_fill_manual(values=c(IBD="#fee722",HC="#5f7dbe")) +
    geom_hline(yintercept=0,linetype="longdash",linewidth=.3) +
    labs(x="",y="estimate +/- CI (95%)") + theme_pubr() +
    theme(aspect.ratio=1/3.6,line=element_blank(),
          axis.text=element_text(size=10,colour="black"),
          axis.text.x=element_text(angle=90,hjust=1,vjust=.5),
          axis.ticks.length=unit(1,"mm"),axis.ticks=element_line(linewidth=.3,colour="black"),
          panel.background=element_blank(),legend.position="right",
          panel.border=element_rect(linewidth=.8,colour="black",fill="transparent"))
