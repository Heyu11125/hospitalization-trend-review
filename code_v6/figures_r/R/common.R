readD=function(k,panel,cols=NULL,filter=function(d)rep(TRUE,nrow(d)),na=character()){
 folder=if(k%in%c("parameters","samples","protocol"))here("config") else arg(if(k=="panel")"panel" else if(grepl("^(plot|added)_",k))"new" else "tables")
 path=if(k=="panel"&&!dir.exists(folder))folder else file.path(folder,paste0(k,".csv"))
 if(!file.exists(path)&&file.exists(paste0(path,".gz")))path=paste0(path,".gz")
 raw=read.csv(path,colClasses="character",check.names=F)
 d=type.convert(raw,as.is=T,na.strings=c("","NA","NaN"),tryLogical=F)
 ix=which(filter(d));stopifnot(length(ix)>0)
 if(is.null(cols))cols=names(d) else cols=strsplit(cols," ")[[1]]
 d=d[ix,cols,drop=F]
 if(k=="added_fixed_quota_rules"&&fig==4)panel=letters[match(d$sample,id)]
 if(k=="daily")panel="c"
 if(k=="plot_net_corrections")stopifnot(nrow(d)==if(panel=="a")14 else 2)
 stopifnot(!anyNA(d[setdiff(cols,na)]))
 for(n in cols)logs[[length(logs)+1]]<<-data.frame(figure=fig,panel=panel,displayed=paste(k,n),source=basename(path),row_condition=Reduce(paste,c(list(paste0("data_row=",ix)),lapply(intersect(cols,c("sample","budget","k","group","step","stream","transition","id")),function(key)paste0(key,"=",d[[key]])))),column=n,raw_value=raw[[n]][ix])
 d
}
one=function(d){stopifnot(nrow(d)==1);d}
near=function(x,y)stopifnot(all(abs(x-y)<1e-6))
quota=function(panel){
 d=readD("added_fixed_quota_rules",panel,paste(c("sample","budget","n","slots",unlist(lapply(c("R","D","P","C"),function(k)paste0(k,c("_err","_fp","_fn")))),"C_P","C_P_lo","C_P_hi"),collapse=" "),
   function(d)d$sample%in%id & suppressWarnings(as.numeric(d$budget))%in%seq(0,100,5))
 # observed makes the whole column character. Restore numeric ordering after filtering.
 d$budget=as.numeric(d$budget)
 stopifnot(d$n>0,d$C_P_lo<=d$C_P_hi)
 for(k in c("R","D","P","C")){
 e=d[[paste0(k,"_err")]];near(e,d[[paste0(k,"_fp")]]+d[[paste0(k,"_fn")]])
 j=d$budget%in%c(0,100);near(e[j],d$P_err[j]);stopifnot(e>=0,e<=d$n+1e-6)
 }
 near(d$C_P,100*(d$C_err-d$P_err)/d$n)
 lapply(id,function(z){u=d[d$sample==z,];u=u[order(u$budget),];stopifnot(length(unique(u$n))==1,nrow(u)==21,u$budget==seq(0,100,5));u})
}
X=function(x)unit(x,"mm")
Y=function(y)unit(1,"npc")-X(y*ys-crop)
txt=function(x,y,t,size=7,b=F,j="left",co=ink,rot=0)grid.text(t,X(x),Y(y),hjust=match(j,c("left","center","right"))/2-.5,vjust=.5,rot=rot,gp=gpar(fontfamily="Arial",fontsize=size,fontface=ifelse(b,2,1),col=co))
mid=function(x,y,t,...)txt(x,y,t,...,j="center")
titleF=function(x,y,a,t){txt(x,y,a,9,T);txt(x+4,y,t,8,T)}
ln=function(x,y,u,v,col=pale,l=.6,t=1)grid.segments(X(x),Y(y),X(u),Y(v),gp=gpar(col=col,lwd=l,lty=t))
boxF=function(x,y,w,h,col=wash)grid.rect(X(x),Y(y),X(w),X(h*ys),just=c("left","top"),gp=gpar(fill=col,col=NA))
pt=function(x,y,k=NULL,r=2,col=ink,shape=16){
 if(!is.null(k)){col=style[k,"col"];shape=style[k,"shape"]}
 grid.points(X(x),Y(y),pch=shape,size=X(r),gp=gpar(col=col,lwd=.65))
}
scaleF=function(d,x,w){a=range(0,d);if(diff(a)==0)a=c(-1,1);function(z)x+w*(z-a[1])/diff(a)}
ticks=function(d,n=4){a=range(0,d);if(diff(a)==0)a=c(-1,1);v=pretty(a,n);v[v>=a[1]&v<=a[2]]}
num=function(v)format(round(v,2),trim=T,scientific=F)
fmt=function(v,n=0)gsub("-","−",formatC(round(v,n)+0,format="f",digits=n,big.mark=","))
tick=function(v)gsub("-","−",format(v,trim=T,scientific=F,big.mark=","))
pathF=function(x,y,col=ink,l=1,t=1)grid.lines(X(x),Y(y),gp=gpar(col=col,lwd=l,lty=t))
poly=function(x,y,col)grid.polygon(X(x),Y(y),gp=gpar(col=NA,fill=col))
band=function(x,a,b,col)poly(c(x,rev(x)),c(a,rev(b)),col)
arr=function(x,y,u,v,col=mut,l=.8)grid.segments(X(x),Y(y),X(u),Y(v),arrow=arrow(type="closed",length=X(1.45)),gp=gpar(col=col,fill=col,lwd=l))
ec=function(x)ifelse(abs(x-round(x))<1e-8,fmt(x),fmt(x,1))
