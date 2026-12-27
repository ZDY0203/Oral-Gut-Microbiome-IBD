# Marginal boxes and central scatter, following Zheng et al., Fig. 1c.
# Use the study's BH-adjusted labels instead of recomputing tests in ggplot.
margin_plot <- function(data, column, palette, annotations, top) {
    p <- ggplot(data,aes(x=group,y=.data[[column]],fill=group)) +
        geom_boxplot(width=.62, outlier.shape=NA, linewidth=.3) +
        scale_fill_manual(values=palette,drop=FALSE) +
        scale_color_manual(values=unname(palette)) + theme_bw() +
        theme(axis.title.x=element_blank(),axis.title.y=element_blank(),
              legend.position="none",panel.border=element_rect(fill=NA,colour="black",linewidth=1.4))
    if (top) {
        p <- p + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
                       axis.text.y=element_text(size=15,colour="black"))
    } else {
        p <- p + theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),
                       axis.text.x=element_text(size=15,colour="black",angle=60,hjust=1,vjust=1))
    }
    p <- p + ggpubr::stat_pvalue_manual(annotations,label="significance",
        xmin="group1",xmax="group2",y.position="y.position",tip.length=.018,
        bracket.size=.25,size=1.85,hide.ns=FALSE,inherit.aes=FALSE,coord.flip=top) +
        theme(panel.grid=element_blank(),panel.background=element_rect(colour="black",fill="transparent"),
              strip.background=element_rect(colour="black"))
    if (top) p <- p + coord_flip(clip="on")
    p
}
