options(device=function(...)grDevices::pdf(NULL),scipen=999)
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(cowplot);library(patchwork);library(grid);library(scales)})
setDTthreads(2)
v="../Results_v10_10"
ts=file.path(v,"Tables/TSV")
ref="../../../../R/components"
ana="../../.."
Tsv=function(t) {
 f=list.files(ts,pattern=paste0("^T",t,"\\.tsv$"),recursive=TRUE,full.names=TRUE)
 stopifnot(length(f)==1);fread(f,na.strings=c("NA",""),encoding="UTF-8")
}
lines=function(f) readLines(f,encoding="UTF-8",warn=FALSE)
snippet=function(f,start,until=NULL) {
 a=lines(f)
 idx=grep(start,a)[1]; stopifnot(!is.na(idx))
 end=if(is.null(until))length(a) else grep(until,a)[1]-1
 stopifnot(end>=idx)
 a[idx:end]
}
run=function(x)eval(parse(text=x),envir=parent.frame())
original=function(script,obj){
 a=as.list(parse(file.path(ref,script),encoding="UTF-8"))
 z=Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(obj)),a)
 stopifnot(length(z)>=1)
 writeLines(deparse(z[[1]],width.cutoff=450),paste0("refs/",obj,".R"))
 z[[1]][[3]]
}
save_panel=function(x,n,h=172,w=180) {
 for(fmt in c("svg","pdf")){
  f=sprintf("panels/S%02d.%s",n,fmt)
  if(fmt=="svg")svglite::svglite(f,width=w/25.4,height=h/25.4,bg="white")
  else grDevices::cairo_pdf(f,width=w/25.4,height=h/25.4,bg="white",family="Arial",fallback_resolution=500)
  print(x)
  dev.off()
 }
 message("Rendered S",n)
}
