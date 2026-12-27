options(stringsAsFactors=FALSE)
B <- "@PROJECT@"
BASE <- B
.libPaths(c(file.path(B,"tools/R_library_r441"),file.path(B,"tools/R_library"),.Library,"@PROJECT@/tools/R_legacy",.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(cowplot);library(patchwork)
 library(sf);library(rnaturalearth);library(scales);library(svglite);library(digest)})
ROOT <- normalizePath(".", winslash = "/")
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

save_plot <- function(plot, stem, width_mm, height_mm, dpi = 600) {
  width <- width_mm / 25.4
  height <- height_mm / 25.4
  svglite(paste0(stem, ".svg"), width = width, height = height)
  print(plot)
  dev.off()
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height, family = "sans")
  print(plot)
  dev.off()
  agg_png(
    paste0(stem, ".png"), width = width, height = height,
    units = "in", res = 400, background = "white"
  )
  print(plot)
  dev.off()
  agg_tiff(
    paste0(stem, ".tiff"), width = width, height = height,
    units = "in", res = dpi, compression = "lzw", background = "white"
  )
  print(plot)
  dev.off()
}
source_dir<-file.path(ROOT,'source_data');log_dir<-file.path(ROOT,'logs')

# T02 already aggregates records. Sum n, never treat each group as one assay.
study_runs <- fread("summary/T02.tsv")
stopifnot(sum(study_runs$n)==9592L, uniqueN(study_runs$country)==25L,
          study_runs[modality=="Gut shotgun",sum(n)]==4015L)
study_runs[, ':='(stage=factor(stage,levels=stage_levels),
                  phenotype=factor(phenotype,levels=c(disease_levels,"IBD")),
                  modality=factor(modality,levels=c("Oral 16S","Gut 16S","Oral shotgun","Gut shotgun")),
                  map_country=country)]
key <- function(d) paste(d$stage, d$modality, d$phenotype)
label_order <- fread("summary/segment_order.tsv")
stopifnot(!anyNA(study_runs), all(study_runs$n>0), !anyDuplicated(key(label_order)),
          setequal(key(study_runs), key(label_order)))
study_runs <- study_runs[order(match(key(study_runs),key(label_order)))]
country_stage <- unique(study_runs[,.(country,map_country,stage)])
country_modality <- merge(CJ(country=unique(study_runs$country),modality=levels(study_runs$modality)),
                          country_stage[,.(country,stage)],by="country")
country_modality <- merge(country_modality,study_runs[,.(samples=sum(n)),by=.(country,modality)],
                          by=c("country","modality"),all.x=TRUE)
country_modality[is.na(samples),samples:=0L]
country_modality[,modality:=factor(modality,levels=levels(study_runs$modality))]
stage_modality_totals <- study_runs[,.(samples=sum(n)),by=.(stage,modality)]
stage_modality <- stage_modality_totals
phenotype <- study_runs[,.(samples=sum(n)),by=.(stage,modality,phenotype)]
phenotype[,':='(total=sum(samples),proportion=samples/sum(samples)),by=.(stage,modality)]
phenotype[,segment_label:=fifelse(proportion>=0.08,percent(proportion,accuracy=1),"")]
phenotype_totals <- unique(phenotype[,.(stage,modality,total)])
# Use the frozen plotting expressions from the same two historical sources.
# A: Maghini et al. Nature 2025 Figure 1a map grammar.
world <- ne_countries(scale = "medium", type = "map_units", returnclass = "sf")
world$map_country <- as.character(world$admin)
map_data <- merge(world, country_stage, by = "map_country", all.x = TRUE, sort = FALSE)
missing_map <- setdiff(country_stage$country, map_data[!is.na(map_data$stage), ]$country)
fwrite(data.table(country = missing_map), file.path(log_dir, "Figure1_A_unmatched_countries.tsv"), sep = "\t")
if (length(missing_map)) stop("Countries not matched to map: ", paste(missing_map, collapse = "; "))
stage_n <- country_stage[, .N, by = stage]
stage_legend <- setNames(paste0(stage_n$stage, " (", stage_n$N, ")"), stage_n$stage)

p_a <- ggplot(map_data) +
  geom_sf(fill = "#ECEEEF", colour = "white", linewidth = 0.07) +
  geom_sf(data = map_data[!is.na(map_data$stage), ], aes(fill = stage), colour = "white", linewidth = 0.13) +
  coord_sf(crs = "+proj=eqearth +wktext", expand = FALSE) +
  scale_fill_manual(values = stage_colors, breaks = stage_levels, labels = stage_legend, drop = FALSE, name = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  labs(title = "Countries included across three IBD epidemiological stages") +
  theme_void(base_family = "sans", base_size = 6.4) +
  theme(
    plot.title = element_text(size = 7.8, face = "bold", margin = margin(b = 2.2)),
    plot.subtitle = element_blank(),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.key.width = unit(4.2, "mm"), legend.key.height = unit(2.4, "mm"),
    legend.text = element_text(size = 5.7), plot.margin = margin(3, 4, 3, 3)
  )

# B: HMC Cell 2025 sample-coverage tile and direct-label grammar.
country_order <- country_modality[, .(total = sum(samples)), by = .(stage, country)][
  order(stage, -total, country), paste0(sub("Stage ", "S", stage), "  ", country)
]
country_modality[, country_stage := factor(
  paste0(sub("Stage ", "S", stage), "  ", country), levels = rev(country_order)
)]
country_modality[, label := fifelse(samples > 0, comma(samples), "")]

p_b <- ggplot(country_modality, aes(modality, country_stage, fill = samples)) +
  geom_tile(colour = "white", linewidth = 0.20) +
  geom_text(aes(label = label, colour = samples >= 180), size = 1.55, family = "sans") +
  scale_fill_gradientn(
    colours = c("#F4F6F6", "#CFDDDE", "#8DAFB2", "#4E8589", "#24575A"),
    trans = pseudo_log_trans(sigma = 1), breaks = c(0, 10, 100, 1000), labels = comma,
    name = "Samples"
  ) +
  scale_colour_manual(values = c("FALSE" = "#202124", "TRUE" = "white"), guide = "none") +
  scale_y_discrete(drop = FALSE, expand = expansion(add = 0)) +
  labs(title = "Country-level cohort coverage", x = NULL, y = NULL) +
  theme_pub(5.9) +
  theme(
    panel.grid = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(size = 5.5), axis.text.y = element_text(size = 5.0),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.key.width = unit(8, "mm"), plot.margin = margin(3, 4, 3, 5),
    plot.title = element_text(margin = margin(b = 1.2, l = 7))
  )

# C/D: HMC Cell 2025 identity-bar, direct-label, and composition grammar.
p_c <- ggplot(stage_modality, aes(stage, samples, fill = stage)) +
  geom_bar(stat = "identity", width = 0.66, colour = "#4A4A4A", linewidth = 0.28) +
  geom_text(
    data = stage_modality_totals,
    aes(stage, samples, label = comma(samples)),
    inherit.aes = FALSE, vjust = -0.25, size = 1.75, family = "sans"
  ) +
  facet_wrap(~modality, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = stage_colors, guide = "none", drop = FALSE) +
  scale_x_discrete(labels = c("S1", "S2", "S3")) +
  scale_y_continuous(labels = label_number(scale_cut = cut_short_scale()), expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Sample records by stage and modality", x = NULL, y = "Samples") +
  theme_pub(6.0) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.title.y = element_text(margin = margin(r = 1)),
    legend.position = "top", legend.direction = "horizontal"
  )

p_d <- ggplot(phenotype, aes(stage, proportion, fill = phenotype)) +
  geom_bar(stat = "identity", width = 0.66, colour = "white", linewidth = 0.18) +
  geom_text(
    aes(label = segment_label), position = position_stack(vjust = 0.5),
    colour = "white", size = 1.45, family = "sans"
  ) +
  geom_text(
    data = phenotype_totals, aes(stage, 1.035, label = paste0("n=", comma(total))),
    inherit.aes = FALSE, size = 1.48, family = "sans", colour = "#303030"
  ) +
  facet_wrap(~modality, nrow = 2) +
  scale_fill_manual(values = disease_colors, breaks = disease_levels, drop = FALSE, name = NULL) +
  scale_x_discrete(labels = c("S1", "S2", "S3")) +
  scale_y_continuous(labels = percent_format(accuracy = 25), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.12), clip = "off") +
  labs(title = "Phenotype composition of included records", x = NULL, y = "Composition") +
  theme_pub(6.0) +
  theme(
    legend.position = "top", legend.direction = "horizontal",
    panel.grid.major.x = element_blank(), axis.title.y = element_text(margin = margin(r = 1))
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))
p_a<-p_a+labs(title='Countries represented in collected resources')
p_b<-p_b+scale_fill_gradientn(colours=c('#F4F6F6',viridisLite::viridis(256)),values=c(0,seq(.01,1,length.out=256)),
 trans=pseudo_log_trans(sigma=1),breaks=c(0,10,100,1000),labels=comma,name='Records')+
 scale_colour_manual(values=c('FALSE'='white','TRUE'='#202124'),guide='none')+
 labs(title='Country-level resource coverage')
country_modality[,dark_text:=samples==0|samples>=180]
p_b$data<-country_modality
p_b$layers[[2]]$mapping$colour<-aes(colour=dark_text)$colour
p_c$data<-stage_modality_totals
p_c<-p_c+labs(title='Collected sample records',y='Records')+
 scale_x_discrete(drop=FALSE,labels=setNames(c('S1','S2','S3'),stage_levels))
p_d<-p_d+labs(title='Phenotype composition')+
 scale_fill_manual(values=c(disease_colors,IBD='#AB8EBA'),breaks=c(disease_levels,'IBD'),
 labels=c('Control / reference','UC','CD','IBD (unspecified)'),drop=FALSE,name=NULL)+
 theme(legend.text=element_text(size=4.9))

p_a <- p_a+labs(title=NULL,subtitle=NULL,caption=NULL)
p_b <- p_b+labs(title=NULL,subtitle=NULL,caption=NULL)
p_c <- p_c+labs(title=NULL,subtitle=NULL,caption=NULL)
p_d <- p_d+labs(title=NULL,subtitle=NULL,caption=NULL)
p_c<-p_c+labs(y='Assay records')
sf1<-p_b$scales$get_scales('fill');sf1$name<-'Records'
row <- plot_grid(p_a,p_c,p_d,nrow=1,rel_widths=c(1.05,1,1.14),labels=c("A","B","C"))
whole <- plot_grid(row,plot_grid(p_b,labels="D"),ncol=1,rel_heights=c(0.34,0.66))
svglite("figures/Figure1.svg",width=185/25.4,height=247/25.4,bg="white")
print(whole)
invisible(dev.off())
for (n in c("country_stage","country_modality","stage_modality_totals","phenotype","phenotype_totals")) {
 fwrite(as.data.table(get(n)),sprintf("source_data/Figure1_plot_%s.tsv",n),sep="\t",na="NA")
}
