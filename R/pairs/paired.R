# Biological pairing is a data property, not a claim of strain transmission.
# Panels follow the group distribution design of Jang et al.
sg <- fread("tables/paired_singapore.tsv")
tests <- Tsv("07a")
perm <- Tsv("07b")
stopifnot(nrow(sg)==61L,sum(sg$Group=="Control")==20L,sum(sg$Group=="CD")==41L)
fmt <- function(x) formatC(x,digits=3,format="f")
sg_plot <- function(metric,title,axis,pair=FALSE) {
    value <- if(pair) sg$shared_gut_abundance_pct - sg$mismatched_mean else sg[[metric]]
    data <- data.frame(Group=factor(sg$Group,levels=c("Control","CD")),value=value)
    span <- max(diff(range(value)),.02)
    p <- ggpubr::ggviolin(data,x="Group",y="value",fill="Group",
        palette=c("#75ca9d","#eaa4a4"),add="boxplot",
        add.params=list(fill="white",alpha=.5),trim=TRUE)
    if(!pair) {
        idx <- match(metric,tests[["metric"]])
        stopifnot(length(idx)==1,!is.na(idx))
        test <- tests[idx]
        note <- data.frame(group1="Control",group2="CD",y.position=max(value)+.18*span,
                           label=paste0("P = ",fmt(test$p),"; FDR = ",fmt(test$FDR)))
        p <- p + ggpubr::stat_pvalue_manual(note,label="label",tip.length=.015,
                    bracket.size=.3,label.size=2.5,hide.ns=FALSE)
    } else p <- p + geom_blank()
    p <- p + theme(axis.title.x=element_blank(),axis.title.y=element_blank(),legend.position="none") +
        labs(title=title,y=axis,x=NULL) +
        geom_point(position=position_jitter(width=.07,height=0,seed=20261016),alpha=.35,size=.65) +
        scale_x_discrete(labels=c(Control="Control\nn = 20",CD="CD\nn = 41"))
    if(pair) {
        note <- data.frame(Group=factor(perm$Group,levels=c("Control","CD")),
                           y=max(value)+.16*span,
                           label=paste0("P = ",fmt(perm$p),"\nFDR = ",fmt(perm$FDR)))
        p <- p + geom_hline(yintercept=0,linetype="dashed",linewidth=.3,colour="#666666") +
            geom_text(data=note,aes(x=Group,y=y,label=label),inherit.aes=FALSE,size=2.9)
    }
    p + sty + theme(axis.text=element_text(size=7),axis.title=element_text(size=7.5),
                    legend.position="none") + scale_y_continuous(expand=expansion(mult=c(.05,.3)))
}
pC <- sg_plot("shared_species_n","Shared species (number)","Number of shared species")
pD <- sg_plot("shared_gut_abundance_pct","Shared species in stool (%)","Relative abundance (%)")
pE <- sg_plot("oral_gut_similarity","Similarity (1 - Bray-Curtis)","1 - Bray-Curtis dissimilarity")
pF <- sg_plot(NULL,"Own minus mismatched (pp)","Shared stool abundance difference (pp)",TRUE)
save_panel(group(list(pC,pD,pE,pF),2)&theme(axis.text=element_text(size=9),
           axis.title=element_text(size=9.2),plot.title=element_text(size=9.5)),14,164)

# Re-create diagonal versus off-diagonal comparisons using the strict 18 pairs.
it <- fread("tables/paired_italy.tsv")
setorder(it,stool,mouth)
n <- 18L
stopifnot(identical(it$stool,rep(1:n,each=n)),identical(it$mouth,rep(1:n,n)))
set.seed(20261205)
draws <- replicate(9999,sample.int(n))
metrics <- c("shared_species_n","shared_gut_abundance_pct","oral_gut_similarity")
plots <- list()
for(j in seq_along(metrics)){
    mat <- matrix(it[[metrics[j]]],n,n)
    own <- diag(mat)
    wrong <- (colSums(mat)-own)/(n-1)
    obs <- mean(own)
    null <- apply(draws,2,function(i) mean(mat[cbind(i,seq_len(n))]))
    pv <- min(1,2*min((1+sum(null>=obs-1e-12))/10000,(1+sum(null<=obs+1e-12))/10000))
    expected <- Tsv("26")[scope=="strict18" & metric==metrics[j]]
    stopifnot(nrow(expected)==1, abs(pv-expected$p)<1e-10, abs(obs-expected$own_mean)<1e-10,
              abs(mean(wrong)-expected$other_mean)<1e-10)
    md <- data.table(id=rep(seq_len(n),2),stage=rep(c("Own","Other"),each=n),value=c(own,wrong))
    stage_colors <- c(Own="#1B9E77",Other="#969EAC")
    pl <- vio(md,"value",c("Species count","Stool abundance (%)","1 - Bray-Curtis")[j],TRUE)
    pl$layers[[1]]$stat_params$trim <- TRUE
    plots[[j]] <- pl + geom_point(position=position_jitter(height=.1,width=0,seed=61),size=1.1,alpha=.7) +
        labs(y=NULL,title=c("Shared species","Shared species in stool","Community similarity")[j],
             subtitle=sprintf("Permutation P = %.3f; BH q = %.3f",pv,expected$q)) +
        theme(plot.title=element_text(size=10,face="bold"),plot.subtitle=element_text(size=8))
}
save_panel(group(plots,1)&theme(axis.text=element_text(size=9),axis.title=element_text(size=9),
           plot.subtitle=element_text(size=9)),15,190)
