  chart=build_stage_violin(w,'mean',c('Shannon','Simpson','Genera (5k)')[j],TRUE)
  chart$layers=list()
  p[[length(p)+1]]=chart+geom_segment(aes(x=low,xend=high,yend=stage),linewidth=.6)+geom_point(shape=21,size=2.7)+geom_point(aes(x=country_mean),shape=4,size=2,position=position_nudge(y=.14))+labs(y=NULL,title=sprintf('%s (n = %d)',tools::toTitleCase(ss),n))+theme(plot.title=element_text(size=9),axis.text=element_text(size=7))
