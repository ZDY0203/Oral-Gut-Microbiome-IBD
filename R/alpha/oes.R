b=Tsv('08f')
s=Tsv("08")[comparison=="IBD" & scope=="Adult core"]
stopifnot(nrow(b)==10,nrow(s)==4,sum(b$N,na.rm=TRUE)==1132,abs(b$beta[10]-s$estimate[1])<1e-10,all(is.finite(s$estimate)))
b=b[1:9]
lst=list(forest(b,b$row_label,'Within cohorts','Difference in log10-transformed OES (95% CI)'),forest(s,sprintf('%s (%d cohorts)',s$stage,s$k),'Random-effects estimates','Difference in log10-transformed OES (95% CI)'))
save_panel((wrap_plots(lst,ncol=1,heights=c(1.9,1))+plot_annotation(tag_levels='A'))&theme(plot.tag=element_text(size=11,face="bold"),axis.text.y=element_text(size=9.5),axis.text.x=element_text(size=9.5),axis.title.x=element_text(size=9.5,margin=margin(t=6))),13,180)
