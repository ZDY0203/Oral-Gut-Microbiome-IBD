options(stringsAsFactors=FALSE,scipen=999)
base="@PROJECT@"
.libPaths(unique(c(file.path(base,"tools/R_library"),file.path(base,"tools/R_library_r441"),.libPaths())))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(digest);library(cowplot);library(patchwork);library(stringr);library(svglite);library(jsonlite)})
freeze=file.path(base,"analysis/manuscript_local_freeze_2026-12-05")
prev=readLines(file.path(freeze,'06_draw_function.R'),encoding='UTF-8')
# Execute the archived loader, provenance checks, palette and draw_paths adaptation.
start_dict <- grep("^dict <- fread", prev)
stopifnot(length(start_dict)==1L)
eval(parse(text=prev[seq_len(start_dict-1L)]))
# C and D have a separate, revised display roster. Do not reuse the older AB dictionary.
dict <- fread("source_data/Figure6_E_display.tsv")[,.(pathway_id=pathway, label, met_func)]
pr=read_json(Sys.getenv("F6_SOURCE_RECORD"))
stopifnot(pr$sha256==digest(file=author,algo="sha256"))
f4=file.path(panels, "species.R")
r4=parse(f4,encoding='UTF-8')
expr4=function(key){
 z=Filter(function(z)is.call(z)&&length(z)>2&&identical(z[[2]],as.name(key))&&identical(z[[1]],as.name('<-')),as.list(r4))[[1]]
 writeLines(deparse(z,width.cutoff=300),paste0('references/source_',key,'.R'))
 z[[3]]
}
rev='../Figure7_eligibility_v10_10/results'
gettab=function(n)fread(file.path(rev,paste0(n,'.tsv')))
a=gettab('precision_abundance');b=gettab('precision_share');tot=gettab('community_matched282')
sel=fread("source_data/display_rank.tsv")
ord=sel[!is.na(selection),pathway]
stopifnot(length(ord)==14, !anyDuplicated(dict$pathway_id), setequal(dict$pathway_id,ord),
          !anyNA(dict), all(nzchar(dict$met_func)), all(ord %in% a$pathway), all(ord %in% b$pathway))
short=c("HISDEG-PWY"="L-histidine degradation I","PWY-7111"="Pyruvate to isobutanol (engineered)","VALSYN-PWY"="L-valine biosynthesis","PWY-6151"="S-adenosyl-L-methionine cycle I","PWY0-1586"="Peptidoglycan maturation (meso-DAP)","PWY-6122"="AIR biosynthesis II","PWY-6277"="AIR biosynthesis superpathway","PWY-7663"="Gondoate biosynthesis (anaerobic)","COA-PWY-1"="Coenzyme A biosynthesis II","PWY-5100"="Pyruvate to acetate and lactate II","GLYCOGENSYNTH-PWY"="Glycogen biosynthesis I","PWY0-862"="(5Z)-dodec-5-enoate biosynthesis","PWY-5973"="cis-Vaccenate biosynthesis","GLUCOSE1PMETAB-PWY"="Glucose and glucose-1-P degradation")
stopifnot(setequal(ord,names(short)))
dict[pathway_id%in%ord,label:=short[pathway_id]]
heading <- function(letter,title) {
 lab <- if(letter=="E") "Normalized contribution" else "Within-pathway share"
 ggdraw()+draw_label(letter_map[[letter]],x=.008,y=.5,hjust=0,size=11,fontface="bold")+draw_label(lab,x=.08,y=.5,hjust=0,size=7.6,fontface="bold")
}
as_author=function(x)x[,.(pathway,mean_case,mean_control,diff=estimate/100,fdr=qvalue,case="IBD",case_lab="IBD vs Control")]
# Preserve Zhai 5C, including both geom_col layers and the q stars.
pc=suppressMessages(draw_paths(as_author(a),ord,"E","","IBD mean (%)","Difference (pp)",TRUE,ord))
pd=suppressMessages(draw_paths(as_author(b),ord,"F","","IBD mean share (%)","Difference (pp)",TRUE,ord))
used=unique(fread("source_data/Figure6_E_display.tsv")$met_func)
cat("Palette:",used,"\n")
labs0=c("Coenzyme-A-Biosynthesis"="Coenzyme A","Sugars-Degradation"="Sugar degradation","Proteinogenic-Amino-Acid-Biosynthesis"="Proteinogenic amino acids","Other categories"="Other","Purine-Nucleotide-Biosynthesis"="Purine nucleotides","Cell-Wall-Biosynthesis"="Cell wall","Fermentation-to-Alcohols"="Alcohol fermentation","Fatty-acid-biosynthesis"="Fatty acids","Polysaccharides-Biosynthesis"="Polysaccharides","Amino-Acid-Biosynthesis"="Amino acids","Other-Amino-Acid-Biosynthesis"="Other amino acids","Polysaccharide Degradation"="Polysaccharide degradation")
labs0=labs0[names(labs0)%in%used]
stopifnot(setequal(names(labs0),used),length(used)<=10)
leg=ggdraw()
xx=c(.04,.235,.392,.622,.762)
for(i in seq_along(labs0)){
 x=xx[1+(i-1)%%5]; y=if(i<=5).74 else .30
 leg=leg+draw_label(" ",x=x,y=y)+annotate("point",x=x,y=y,shape=15,colour=met_cols[[names(labs0)[i]]],size=2.1)+draw_label(unname(labs0[i]),x=x+.012,y=y,hjust=0,size=6.15)
}
leg=leg+draw_label("* BH-adjusted P < 0.05",x=.985,y=.30,hjust=1,size=6.25)
save2=function(obj,path,w=185,h=247){
 svglite(paste0(path,'.svg'),width=w/25.4,height=h/25.4,bg="white")
 print(obj);invisible(dev.off())
 cairo_pdf(paste0(path,'.pdf'),width=w/25.4,height=h/25.4,bg='white',family='Arial')
 print(obj);invisible(dev.off())
}
both=plot_grid(pc,pd,nrow=1)
cd=ggdraw()+draw_plot(plot_grid(both,leg,ncol=1,rel_heights=c(216,27)),.008,.008,.984,.984)
save2(cd,'Figures/Figure7CD',185,87.5)
write_json(list(commit=pr$commit,component=author,pathways_sha256=pr$sha256,species_sha256=digest(file=f4,algo='sha256'),panels=provenance,keys=list(C='E',D='F'),selection='pooled top eight plus next two positive discoveries per matched community context',supplement='Zhai 4J pval_hm_sp2 and mean_hm_sp2: S15 / S19; 5C p_right: S20'),"references/figure_sources.json",pretty=TRUE,auto_unbox=TRUE)
source('code/03_supp.R')
writeLines(capture.output(sessionInfo()),'qa/R_figures.txt')
