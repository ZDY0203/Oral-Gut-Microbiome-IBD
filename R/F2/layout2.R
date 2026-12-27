ROOT <- '@PROJECT@/analysis/manuscript_all_used_2026-12-05'
BASE <- '@PROJECT@'
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(ggpubr);library(aplot);library(sf);library(rnaturalearth);library(patchwork);library(scales);library(ragg);library(svglite)})
root<-ROOT;source_dir<-file.path(ROOT,'source_data');log_dir<-'@PROJECT@/analysis/manuscript_all_used_2026-12-05/logs'
statistics_dir<-file.path(ROOT,'analysis/figure1_16s/statistics_control_uc_cd')
read_stat<-function(n)fread(file.path(statistics_dir,paste0('Figure1_',n)))
alpha<-read_stat('EF_Control_UC_CD_alpha_long.tsv')
alpha_tests<-read_stat('E_Control_UC_CD_overall_tests.tsv')
alpha_pairwise<-read_stat('E_Control_UC_CD_pairwise_tests.tsv')
alpha_anova<-read_stat('F_Control_UC_CD_lme_anova.tsv')
alpha_stage_tests<-read_stat('F_Control_UC_CD_stage_tests.tsv')
alpha_stage_pairwise<-read_stat('F_Control_UC_CD_pairwise_tests.tsv')
axis_variance<-read_stat('GH_Control_UC_CD_axis_variance.tsv')
permanova<-data.table(site=character(),scope=character(),term=character())
figure2_permanova<-fread(file.path(ROOT,'statistics/Figure2E_PERMANOVA.tsv'))
stage_levels <- c("Stage 1", "Stage 2", "Stage 3")
disease_levels <- c("Control", "UC", "CD")
site_levels <- c("oral", "gut")
metric_levels <- c("Shannon", "Simpson", "Observed genera")

stage_colors <- c(
  "Stage 1" = "#159D82",
  "Stage 2" = "#E47700",
  "Stage 3" = "#7770B3"
)
disease_colors <- c(
  "Control" = "#8799A3",
  "UC" = "#4E79A7",
  "CD" = "#D87559"
)
effect_colors <- c(
  "Stage" = "#159D82",
  "Disease" = "#D87559",
  "Amplicon region" = "#4E79A7",
  "Oral niche" = "#E3A62F",
  "Project" = "#7770B3"
)

site_label <- function(x) factor(x, levels = site_levels, labels = c("Oral", "Gut"))
metric_label <- function(x) {
  y <- as.character(x)
  y[y == "shannon"] <- "Shannon"
  y[y == "simpson"] <- "Simpson"
  y[y %in% c("observed_genera_rarefied_5000", "Observed genera (5k)")] <- "Observed genera"
  factor(y, levels = metric_levels)
}
format_p <- function(x) {
  ifelse(
    is.na(x), "NA",
    ifelse(x < 0.001, format(x, scientific = TRUE, digits = 2), sprintf("%.3f", x))
  )
}
format_q_label <- function(p, q) {
  compact <- function(x) {
    ifelse(
      is.na(x), "NA",
      ifelse(x < 0.001, "<0.001", ifelse(x < 0.01, sprintf("%.3f", x), sprintf("%.2f", x)))
    )
  }
  paste0("P", compact(p), "; FDR", compact(q))
}

theme_pub <- function(base_size = 6.4) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.30, colour = "#303030"),
      axis.ticks = element_line(linewidth = 0.28, colour = "#303030"),
      axis.ticks.length = unit(1.1, "mm"),
      axis.text = element_text(size = base_size - 0.45, colour = "#202124"),
      axis.title = element_text(size = base_size, colour = "#202124"),
      legend.title = element_text(size = base_size - 0.25),
      legend.text = element_text(size = base_size - 0.55),
      legend.key.height = unit(2.5, "mm"),
      legend.key.width = unit(3.1, "mm"),
      strip.background = element_rect(fill = "#F3F4F4", colour = "#A7ACAE", linewidth = 0.28),
      strip.text = element_text(size = base_size - 0.25, face = "bold"),
      plot.title = element_text(size = 7.2, face = "bold", margin = margin(b = 1.2)),
      plot.subtitle = element_blank(),
      plot.margin = margin(3, 4, 3, 3),
      panel.spacing = unit(2.2, "mm")
    )
}

alpha[, `:=`(
  stage = factor(as.character(stage), levels = stage_levels),
  disease_group = factor(as.character(disease_group), levels = disease_levels),
  site_label = site_label(site),
  metric = metric_label(metric)
)]
alpha_tests[, `:=`(site_label = site_label(site), metric = metric_label(metric))]
alpha_pairwise[, `:=`(site_label = site_label(site), metric = metric_label(metric))]
alpha_stage_tests[, `:=`(
  site_label = site_label(site), metric = metric_label(metric),
  stage = factor(stage, levels = stage_levels)
)]
alpha_stage_pairwise[, `:=`(
  site_label = site_label(site), metric = metric_label(metric),
  stage = factor(stage, levels = stage_levels)
)]

# E/F: one shared implementation of Zheng et al. Nature Medicine 2024
# official "Alpha diversity" script: ggviolin + internal boxplot. Precomputed
# Wilcoxon P values and BH FDR values replace the original star-only labels.
reference_alpha_pairs <- list(
  c("UC", "CD"), c("CD", "Control"), c("UC", "Control")
)

prepare_alpha_annotations <- function(data, pairwise_table, facet_variable = NULL) {
  if (!nrow(pairwise_table)) return(data.frame())
  pairwise_table <- copy(pairwise_table)
  keep_pair <- vapply(
    seq_len(nrow(pairwise_table)),
    function(i) any(vapply(
      reference_alpha_pairs,
      function(pair) setequal(pair, c(pairwise_table$group1[i], pairwise_table$group2[i])),
      logical(1)
    )),
    logical(1)
  )
  pairwise_table <- pairwise_table[keep_pair]
  if (!nrow(pairwise_table)) return(data.frame())
  pairwise_table[, label := fcase(p_fdr<.001,'***',p_fdr<.01,'**',p_fdr<.05,'*',default='ns')]
  if (is.null(facet_variable)) {
    y_max <- max(data$value, na.rm = TRUE)
    y_range <- diff(range(data$value, na.rm = TRUE))
    step <- max(y_range * 0.22, abs(y_max) * 0.04, 0.025)
    pairwise_table[, y.position := y_max + seq_len(.N) * step]
  } else {
    maxima <- data[, .(
      y_max = max(value, na.rm = TRUE),
      y_range = diff(range(value, na.rm = TRUE))
    ), by = facet_variable]
    pairwise_table <- merge(pairwise_table, maxima, by = facet_variable, all.x = TRUE)
    pairwise_table[, annotation_rank := seq_len(.N), by = facet_variable]
    pairwise_table[, y.position := y_max + annotation_rank * pmax(y_range * 0.22, abs(y_max) * 0.04, 0.025)]
  }
  as.data.frame(pairwise_table)
}

naturemed_alpha_panel <- function(
    data, panel_title, pairwise_table, overall_table, facet_stage = FALSE,
    show_pairwise = TRUE) {
  data <- droplevels(as.data.frame(data))
  groups <- disease_levels[disease_levels %in% as.character(unique(data$disease_group))]
  data$disease_group <- factor(data$disease_group, levels = groups)
  compact_stat <- function(x) {
    ifelse(
      is.na(x), "=NA",
      ifelse(x < 0.001, "<0.001", paste0("=", sprintf("%.3f", x)))
    )
  }
  overall_table <- copy(overall_table)
  overall_subtitle <- NULL
  if (nrow(overall_table)) {
    overall_table[, test_prefix := fifelse(
      test == "Wilcoxon rank-sum", "Wilcoxon P", "K-W P"
    )]
    overall_table[, stat_label := paste0(
      test_prefix, compact_stat(p), "; BH-FDR", compact_stat(p_fdr)
    )]
  }
  plot <- ggpubr::ggviolin(
    data, x = "disease_group", y = "value",
    add = "boxplot", fill = "disease_group",
    palette = unname(disease_colors[groups]), trim = TRUE, alpha = 0.34
  )
  if (facet_stage) {
    if (nrow(overall_table)) {
      overall_table[, facet_label := paste0(
        stage,
        "\n", test_prefix, compact_stat(p),
        "\nBH-FDR", compact_stat(p_fdr)
      )]
      facet_labels <- setNames(
        paste0(stage_levels, "\nNo comparison"), stage_levels
      )
      facet_labels[as.character(overall_table$stage)] <- as.character(overall_table$stage)
      plot <- plot + facet_wrap(
        ~stage, nrow = 1, scales = "free_y",
        labeller = labeller(stage = as_labeller(facet_labels, default = label_value))
      )
    } else {
      plot <- plot + facet_wrap(~stage, nrow = 1, scales = "free_y")
    }
    annotations <- prepare_alpha_annotations(
      as.data.table(data), pairwise_table, facet_variable = "stage"
    )
  } else {
    if (nrow(overall_table)) overall_subtitle <- overall_table$stat_label[1L]
    annotations <- prepare_alpha_annotations(as.data.table(data), pairwise_table)
  }
  if (show_pairwise && nrow(annotations)) {
    plot <- plot + ggpubr::stat_pvalue_manual(
      annotations, label = "label", xmin = "group1", xmax = "group2",
      y.position = "y.position", bracket.size = 0.26, tip.length = 0.008,
      size = 1.85
    )
  }
  plot +
    labs(title = panel_title, subtitle = NULL, x = NULL, y = NULL) +
    theme_pub(5.7) +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      panel.background = element_rect(colour = "black", fill = "transparent"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
      axis.text.x = element_text(angle = 24, hjust = 1, size = 5.0),
      plot.title = element_text(size = 6.1, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(
        size = 5.0, hjust = 0.5, colour = "#303030", margin = margin(b = 1.5)
      ),
      strip.text = element_text(size = 5.0, face = "bold", lineheight = 0.95),
      strip.background = element_rect(fill = "#F1F3F3", colour = "#B8BDBE", linewidth = 0.25)
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, ifelse(show_pairwise, 0.16, 0.06))))
}

e_plots <- list()
for (site_value in levels(alpha$site_label)) {
  for (metric_value in levels(alpha$metric)) {
    subset_data <- alpha[site_label == site_value & metric == metric_value]
    subset_pairwise <- alpha_pairwise[site_label == site_value & metric == metric_value]
    subset_overall <- alpha_tests[site_label == site_value & metric == metric_value]
    e_plots[[length(e_plots) + 1L]] <- naturemed_alpha_panel(
      subset_data,
      paste(site_value, metric_value, sep = " | "),
      subset_pairwise, subset_overall, facet_stage = FALSE, show_pairwise = TRUE
    )
  }
}
p_e <- wrap_plots(e_plots, ncol = 3) +
  plot_annotation(
    title = "Alpha diversity across disease groups",
    theme = theme(plot.title = element_text(
      family = "sans", size = 7.2, face = "bold", margin = margin(l = 18)
    ))
  )

# F uses exactly the same Nature Medicine geometry as E and only introduces
# Stage 1-3 facets. This avoids mixing violin/box plots with mean +/- SE plots.
alpha_anova[, `:=`(site_label = site_label(site), metric = metric_label(metric))]
f_plots <- list()
for (site_value in levels(alpha$site_label)) {
  for (metric_value in metric_levels) {
    subset_data <- alpha[site_label == site_value & metric == metric_value]
    subset_pairwise <- alpha_stage_pairwise[site_label == site_value & metric == metric_value]
    subset_overall <- alpha_stage_tests[site_label == site_value & metric == metric_value]
    f_plots[[length(f_plots) + 1L]] <- naturemed_alpha_panel(
      subset_data, paste(site_value, metric_value, sep = " | "),
      subset_pairwise, subset_overall, facet_stage = TRUE, show_pairwise = TRUE
    )
  }
}
p_f <- wrap_plots(f_plots, ncol = 3) +
  plot_annotation(
    title = "Stage-stratified disease differences in alpha diversity",
    theme = theme(plot.title = element_text(
      family = "sans", size = 7.2, face = "bold", margin = margin(l = 18)
    ))
  )
p_f_oral <- wrap_plots(f_plots[1:3], ncol = 3)
p_f_gut <- wrap_plots(f_plots[4:6], ncol = 3)
# Former Figure 3A. This panel belongs with community-level alpha/beta ecology,
# so the split manuscript layout now presents it as Figure 2E. The values are
# marginal one-factor PERMANOVA R2 estimates and are not additive.
permanova_e <- copy(figure2_permanova)
permanova_e[, site_label := factor(
  site,
  levels = c("oral", "gut"),
  labels = c(
    paste0("Oral 16S\n(n = ", unique(n[site == "oral"]), ")"),
    paste0("Gut 16S\n(n = ", unique(n[site == "gut"]), ")")
  )
)]
permanova_e[, factor_label := factor(
  factor_label,
  levels = rev(unique(permanova_e[order(factor_order)]$factor_label))
)]
permanova_e[, cell_label := fifelse(
  is.finite(r2),
  paste0(sprintf("%.1f%%", 100 * r2), "\n", significance),
  "n/a"
)]
permanova_e[variable == "stage" & is.finite(r2), cell_label := paste0(cell_label, "\u2020")]
permanova_e_max <- max(permanova_e$r2, na.rm = TRUE)

p_i <- ggplot(permanova_e, aes(site_label, factor_label, fill = r2)) +
  geom_tile(colour = "white", linewidth = 0.75) +
  geom_text(aes(label = cell_label), family = "sans", size = 2.35, lineheight = 0.86) +
  scale_fill_gradient(
    name = expression(PERMANOVA~R^2),
    low = "#F2F2F2", high = "#333333",
    limits = c(0, permanova_e_max), na.value = "white",
    labels = percent_format(accuracy = 1),
    guide = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = unit(42, "mm"), barheight = unit(2.4, "mm")
    )
  ) +
  labs(
    x = NULL, y = NULL,
    title = "Variance attributable to biological and study-design factors"
  ) +
  theme_bw(base_size = 7.2, base_family = "sans") +
  theme(
    panel.grid = element_blank(), panel.border = element_blank(),
    axis.text.x = element_text(face = "bold", size = 6.8),
    axis.text.y = element_text(size = 6.6),
    axis.ticks = element_blank(), legend.position = "top",
    legend.title = element_text(face = "bold", size = 6.5),
    legend.text = element_text(size = 6.0),
    plot.title = element_text(face = "bold", size = 7.2, hjust = 0, margin = margin(l = 18, b = 2)),
    plot.margin = margin(3, 6, 3, 6)
  )

p_i<-p_i+scale_fill_viridis_c(option='D',limits=c(0,permanova_e_max),na.value='white',name=expression(PERMANOVA~R^2),labels=percent_format(accuracy=1),guide=guide_colorbar(title.position='top',title.hjust=.5,barwidth=unit(42,'mm'),barheight=unit(2.4,'mm')))+labs(title='Variance associated with biological and study-design factors')
p_i$layers[[2]]$mapping$colour<-aes(colour=I(ifelse(is.na(r2)|r2>=permanova_e_max*.6,'#202124','white')))$colour
for (nm in c('p_e','p_f','p_i')) assign(nm,get(nm)+labs(title=NULL,subtitle=NULL,caption=NULL))
AA <- patchwork::wrap_plots(e_plots,ncol=3);BB<-patchwork::wrap_plots(f_plots,ncol=3);EE<-p_i + theme(axis.text.y=element_text(size=5.6),axis.text.x=element_text(size=6.2))
dir.create("audit",showWarnings=FALSE)
source("margins.R")
statdir<-file.path(ROOT,'analysis/figure1_16s/statistics_control_uc_cd')
coordfile<-file.path(statdir,'Figure1_GH_Control_UC_CD_MDS_coordinates.tsv')
testfile<-file.path(statdir,'Figure1_GH_Control_UC_CD_axis_pairwise_tests.tsv')
varfile<-file.path(statdir,'Figure1_GH_Control_UC_CD_axis_variance.tsv')
raw_mds<-fread(coordfile)
tests<-fread(testfile)
axis_variance<-fread(varfile)
stopifnot(nrow(tests)==24,uniqueN(raw_mds$canonical_id)==5036)
stopifnot(all(abs(tests[,p.adjust(p,'BH'),by=.(site,scope,axis)]$V1-tests$p_fdr)<1e-14))
tests[,significance:=fcase(p_fdr<.001,'***',p_fdr<.01,'**',p_fdr<.05,'*',default='ns')]
tests[,figure_panel:=ifelse(scope=='disease_MDS_axes','C','D')]
tests[,display_axis:=ifelse(axis=='MDS1','PCoA1 (top)','PCoA2 (right)')]
fwrite(tests,'source_data/Figure2_CD_all24_pairwise_tests.tsv',sep='\t')

# Central panel adapted from the archived Zheng Fig. 1c composition.
naturemed_pcoa_panel <- function (data, site_value, grouping, group_levels, palette, 
    tests, permanova_row, panel_title, p2, p3) 
{
    data <- as.data.frame(data)
    data$group <- factor(as.character(data[[grouping]]), levels = group_levels)
    data <- data[!is.na(data$group), , drop = FALSE]
    present <- group_levels[group_levels %in% as.character(unique(data$group))]
    data$group <- droplevels(data$group)
    x_percent <- axis_variance[site == site_value & axis == "MDS1", 
        percent][1L]
    y_percent <- axis_variance[site == site_value & axis == "MDS2", 
        percent][1L]
    x_lim <- panel_x_lim
    y_lim <- range(data$MDS2, na.rm = TRUE) * 1.25
    center <- ggpubr::ggscatter(data, x = "MDS1", y = "MDS2", 
        color = "group", size = 0.75, palette = unname(palette[present]), 
        mean.point = TRUE, mean.point.size = 2.2, xlab = sprintf("PCoA1 (%.1f%%)", 
            x_percent), ylab = sprintf("PCoA2 (%.1f%%)", y_percent), 
        ggtheme = theme_bw(), alpha = 0.34) + scale_x_continuous(limits = x_lim, 
        expand = c(0, 0)) + scale_y_continuous(limits = y_lim, 
        expand = c(0, 0)) + labs(title = panel_title, colour = NULL) + 
        guides(colour = "none") + theme_pub(5.5) + theme(panel.grid = element_blank(), 
        panel.border = element_rect(fill = NA, colour = "black", 
            linewidth = 0.4), legend.position = "none", legend.direction = "horizontal", 
        legend.key.width = unit(3, "mm"), plot.title = element_text(size = 6.2, 
            face = "bold", hjust = 0.5))
    top <- p2
    right <- p3
    center %>% insert_top(top, height = 0.34) %>% insert_right(right, 
        width = 0.3)
}
annotation_rows<-list()
make_annotations<-function(d,t,axis_name,groups,lims) {
  z<-copy(t[axis==axis_name]);z[,span:=abs(match(group1,groups)-match(group2,groups))]
  setorderv(z,c('span','group1','group2'))
  whisker<-max(vapply(split(d[[axis_name]],d$group),function(v) boxplot.stats(v)$stats[5],numeric(1)))
  room<-lims[2]-whisker
  stopifnot(is.finite(room),room>0)
  if(axis_name=='MDS1') {
    z[,y.position:=whisker+room*c(.23,.49,.75)]
    z[,annotation_layout:='beyond_whiskers_inside_top_boxplot']
  } else {
    z[,y.position:=whisker+room*c(.22,.49,.77)]
    z[,annotation_layout:='above_whiskers_inside_right_boxplot']
  }
  z[,max_whisker:=whisker]
  z[,plot_limit:=lims[2]]
  annotation_rows[[length(annotation_rows)+1L]]<<-z
  as.data.frame(z)
}

make_site<-function(s,scope_value) {
  d<-as.data.frame(raw_mds[site==s])
  grouping<-if(scope_value=='disease_MDS_axes') 'disease_group' else 'stage'
  groups<-if(grouping=='stage') stage_levels else disease_levels
  panel_palette<<-if(grouping=='stage') stage_colors else disease_colors
  d$group<-factor(d[[grouping]],levels=groups)
  d$PCoA1<-d$MDS1;d$PCoA2<-d$MDS2
  pcoa_result1<<-d
  x_lim<-range(d$MDS1)*1.25;y_lim<-range(d$MDS2)*1.25
  # Reserve display space for all three comparisons, with the same horizontal
  # limits on the scatter and top boxplot. Coordinates and tests stay frozen.
  x_lim[2]<-max(x_lim[2],max(d$MDS1)+diff(x_lim)*.38)
  panel_x_lim<<-x_lim
  t<-tests[site==s & scope==scope_value]
  annotation1<<-make_annotations(d,t,'MDS1',groups,x_lim)
  annotation2<<-make_annotations(d,t,'MDS2',groups,y_lim)
  p2 <- margin_plot(d,"PCoA1",panel_palette,annotation1,TRUE)
  p3 <- margin_plot(d,"PCoA2",panel_palette,annotation2,FALSE)
  p2 <- p2+scale_y_continuous(limits=x_lim,expand=c(0,0))+
    theme(text=element_text(family='sans',size=5.2),axis.text.y=element_text(size=5.2,color='black'),
      axis.text.x=element_blank(),axis.ticks.x=element_blank(),
      axis.title=element_blank(),panel.border=element_rect(fill=NA,color='black',linewidth=.4),
      plot.margin=margin(1,1,1,1),legend.position='none')
  p3 <- p3+scale_y_continuous(limits=y_lim,expand=c(0,0))+
    theme(text=element_text(family='sans',size=5.2),axis.text.x=element_text(size=5,angle=60,hjust=1),
      axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.title=element_blank(),
      panel.border=element_rect(fill=NA,color='black',linewidth=.4),
      plot.margin=margin(1,1,1,1),legend.position='none')
  naturemed_pcoa_panel(d,s,grouping,groups,panel_palette,t,data.table(),
    paste(ifelse(s=='oral','Oral','Gut'),'|',ifelse(grouping=='stage','Epidemiological stages','Disease groups')),p2,p3)
}

library(cowplot)
frame <- function(p,tag) {
 ggdraw()+draw_plot(as_grob(p),x=.012,y=0,width=.976,height=.93)+
 draw_label(tag,x=.006,y=.995,hjust=0,vjust=1,size=10,fontface='bold')
}

PC<-function(scope){
 plots<-lapply(c('oral','gut'),make_site,scope_value=scope)
 aplot::plot_list(gglist=unname(plots),ncol=1,output='patchwork')
}
CC<-PC('disease_MDS_axes')
DD<-PC('stage_MDS_axes')
toprow<-plot_grid(frame(AA,'A'),frame(EE,'E'),rel_widths=c(.62,.38))
bottom<-plot_grid(frame(CC,'C'),frame(DD,'D'))
note<-ggdraw()+draw_label('BH-adjusted P:  * < 0.05;  ** < 0.01;  *** < 0.001;  ns, not significant.',size=6.6)
whole<-plot_grid(toprow,frame(BB,'B'),bottom,note,ncol=1,rel_heights=c(0.224,0.274,0.482,0.020))
svglite::svglite('figures/Figure2.svg',width=185/25.4,height=247/25.4)
print(whole);dev.off()
fwrite(rbindlist(annotation_rows),'audit/ALL_24_DRAWN_ANNOTATIONS.tsv',sep='	')
