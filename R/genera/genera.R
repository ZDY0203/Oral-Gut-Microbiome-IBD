source('code/core.R')
a9='../Results_v10_9/code/Figure_S5.R'
v9=snippet(a9,'^original=','^legend=paste')
t05=file.path(ts,'Data_S3/T05.tsv')
t19=file.path(ts,'Data_S3/T19a.tsv')
home=ref; ref=file.path(home,'diversity.R')
v9=sub('subtitle=detail','subtitle=NULL',v9,fixed=TRUE)
v9=sub('size=2.12','size=2.49',v9,fixed=TRUE)
v9=sub('size=7.1','size=8.1',v9,fixed=TRUE)
v9=sub('size=6.6','size=7.7',v9,fixed=TRUE)
v9=sub('strip.text=element_text(size=7,','strip.text=element_text(size=8,',v9,fixed=TRUE)
v9[sub('^ +','',v9) %like% '^title=paste0']=' title=paste0(tag,"   ",ss,if(metric=="S")": same direction and q < 0.05" else ": same direction")'
v9=sub('qa/Figure_S5_labels','source/Figure_S9_labels',v9,fixed=T)
run(v9)
ref=home
save_panel(layout,9,158)
f='../Results_2_v10_4/code/03_figures.R'
run(snippet(f,'^author=function','^oldtab='))
run(snippet(f,'^sea=','^wrap='))
run(snippet(f,'^pan=function','^# S10:'))
# Use the same inclusion filters as the archived study script; the current tables use capitalized site names.
oldtab=function(id,num=3) {d=Tsv(sub('^T','',id));if('site'%in%names(d))d[,site:=tolower(site)];d}
newtab=oldtab
s=snippet(f,'^all=oldtab\\("T19a"\\)','^grid20=')
s=sub('checks/S20_', 'source/S10_',s,fixed=TRUE)
s=sub('size=7.7','size=8.3',s,fixed=TRUE)
s=sub('size=7.9','size=8.6',s,fixed=TRUE)
s=sub('1.8,1.8),oob','1.8,1.8),breaks=c(-1.8,-.9,0,.9,1.8),oob',s,fixed=TRUE)
run(s)
top=amat('oral','A   Oral   |   15 genus contrasts')
bottom=amat('gut','B   Gut   |   19 genus contrasts')
leg=cowplot::get_legend(top+theme(legend.position='bottom',legend.title=element_text(size=9),legend.text=element_text(size=8.5))+
 guides(fill=guide_colourbar(title='Standardized CLR difference',title.position='top',title.hjust=.5,barwidth=unit(70,'mm'),barheight=unit(3,'mm'))))
stopifnot(!is.null(leg))
for(ss in c("oral","gut")){
 now=fread(paste0("source/S10_",ss,"_cells.tsv"))
 before=fread(paste0("../Results_2_v10_4/checks/S20_",ss,"_cells.tsv"))
 stopifnot(isTRUE(all.equal(now[,.(genus,contrast,model,estimate,q,label)],before[,.(genus,contrast,model,estimate,q,label)],tolerance=1e-11)))
}
save_panel(plot_grid(top,bottom,leg,ncol=1,rel_heights=c(17.5,21.5,2.8)),10,205)
# Original country-pair distribution layers, with current labels and colors.
