# Draw Figs. 1-5 and S1-S15 from the result tables.
# Usage: Rscript --vanilla run_all.R --tables DIR --panel FILE --new DIR --out DIR [--only 1,S3] [--synthetic]
#   --tables     archived result tables        --panel  data/panel.csv
#   --new        added_*.csv and plot_*.csv    --out    PDF, SVG, PNG and gray PNG of each figure
#   --synthetic  prints SYNTHETIC on every figure (use it with invented tables)
# Needs R packages svglite and ragg, the Arial font, and python3 with PyMuPDF and Pillow.
library(grid)
script=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if(!file.exists(script))script=gsub("~+~"," ",script,fixed=TRUE)
root=dirname(normalizePath(script,mustWork=TRUE))
here=function(...)file.path(root,...)
a=commandArgs(TRUE)
arg=function(k){i=match(paste0("--",k),a);stopifnot(!is.na(i),i<length(a));a[i+1]}
out=arg("out");dir.create(out,recursive=T,showWarnings=F)
syn="--synthetic"%in%a
# Quartz draws the PDF on macOS, as in the paper. Other systems use cairo, which we have not tested.
pdf_device=function(path,w,h)if(Sys.info()[["sysname"]]=="Darwin")quartz(type="pdf",file=path,width=w,height=h,family="Arial",bg="white") else cairo_pdf(path,width=w,height=h,family="Arial",bg="white")
allids=c(as.character(1:5),paste0("S",1:15))
ids=if("--only"%in%a)strsplit(arg("only"),",")[[1]] else allids
stopifnot(all(ids%in%allids))
source(here("config/style.R"))
source(here("R/common.R"))
for(f in list.files(here("R"),"^fig",full.names=T))source(f)
logs=list()
for(i in ids){
 fig=i;idx=match(i,allids)
 s=readD("samples","all");id=s$id;lab=s$label
 p=readD("parameters","all")
 q=unlist(p[c("quota_low","quota_mid","quota_high")],use.names=F)
 ys=c(.89,.92,rep(1,18))[idx];crop=if(syn)0 else 4
 H=if(idx<=5)c(165,175,158,171,140)[idx]-crop else 200-crop
 file=file.path(out,paste0("Fig",i))
 draw=get(paste0("fig",i))()
 if(idx>5)H=attr(draw,"height")-crop
 stopifnot(length(H)==1,H<=200)
 for(ext in c("pdf","svg","png")){
 path=paste0(file,".",ext)
 w=173.8/25.4;h=H/25.4
 switch(ext,pdf=pdf_device(path,w,h),
 svg=svglite::svglite(path,width=w,height=h),
 png=ragg::agg_png(path,width=w,height=h,units="in",res=600,background="white"))
 grid.newpage()
 if(syn)txt(87,2.2,"SYNTHETIC",7,F,"center")
 draw()
 dev.off()
 }
 stopifnot(system2("python3",c(shQuote(here("R/export.py")),shQuote(file)))==0)
}
stopifnot(system2("python3",shQuote(c(here("R/layout.py"),file.path(out,"layout.txt"),file.path(out,paste0("Fig",ids)))))==0)
source(here("R/trace.R"))
write.csv(trace_labels(do.call(rbind,logs)),file.path(out,"plotted_values.csv"),row.names=F)
