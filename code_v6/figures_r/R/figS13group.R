figS13=function(){
 codes=c("now","day3","day7","declines","ratio0","ratio3","closest")
 names7=c("Day 0","Day 3","Day 7","Decline-first (P)","Ratio 0","Ratio 3","Closest-first (C)")
 fills=c(slateDays,light("P"),ratioGold,light("C"))
 W=72;H=59
 xx=function(r)W*(log2(r)+2)/4
 yy=function(d)H*(1-d/.04)
 # Clip each affine loss surface against the others before transforming r.
 region=function(m,i){
   if(i>1 && any(apply(m[seq_len(i-1),,drop=FALSE],1,function(v)all(v==m[i,]))))return(NULL)
   z=cbind(c(.25,4,4,.25),c(0,0,.04,.04))
   for(k in seq_len(nrow(m))){
     f=drop(cbind(1,z)%*%(m[i,]-m[k,]))
     a=NULL
     for(u in seq_len(nrow(z))){
       v=if(u==1)nrow(z) else u-1
       if((f[v]>0)!=(f[u]>0))a=rbind(a,z[v,]+(z[u,]-z[v,])*f[v]/(f[v]-f[u]))
       if(f[u]<=0)a=rbind(a,z[u,])
     }
     if(length(a)<6)return(NULL)
     z=a
   }
   t=(0:95)/96
   path=do.call(rbind,lapply(seq_len(nrow(z)),function(j)
      outer(1-t,z[j,])+outer(t,z[j%%nrow(z)+1,])))
   cbind(xx(path[,1]),yy(path[,2]))
 }
 panels=lapply(1:4,function(j){
   a=letters[j];tag=id[j+2]
   keep=function(d)d$menu=="plus_closest"&d$sample==tag
   d=readD("S24_maps",a,"sample n miss_cost day_cost best includes_zero lo hi",keep)
   u=readD("S24_components",a,"sample rule FP FN total_days",keep)
   d=d[order(d$day_cost,d$miss_cost),]
   r=d$miss_cost;dc=d$day_cost
   stopifnot(nrow(d)==81^2,length(unique(d$n))==1,d$n>0,d$n==round(d$n),
     length(unique(r))==81,length(unique(dc))==81,!anyDuplicated(cbind(r,dc)),
     d$best%in%codes,d$lo<=d$hi,d$includes_zero==as.integer(d$lo<=1e-12&d$hi>=-1e-12),
     !anyDuplicated(u$rule),all(codes%in%u$rule))
   near(range(r),c(.25,4));near(range(dc),c(0,.04))
   ref=which(abs(r-p$benchmark_r)<=1e-8+1e-5*p$benchmark_r &
             abs(dc-p$benchmark_delay)<=1e-8+1e-5*p$benchmark_delay)
   stopifnot(length(ref)==1)
   m=as.matrix(u[match(codes,u$rule),c("FP","FN","total_days")])
   loss=cbind(1,r,dc)%*%t(m)
   low=apply(loss,1,min)
   stopifnot(is.finite(m),m>=0,loss[cbind(seq_along(r),match(d$best,codes))]-low<=1e-5+1e-5*abs(low))
   counts=tabulate(match(d$best,codes),7)
   win=which.max(counts)
   share=paste0(names7[win]," leads at ",fmt(100*counts[win]/nrow(d),1),"%")
   logs[[length(logs)+1]]<<-data.frame(figure=fig,panel=a,displayed=share,
     source="S24_maps.csv.gz",row_condition=paste(tag,"plus_closest"),column="max count(best) / rows",
     raw_value=paste(paste(codes,counts,sep="="),collapse=" "))
   ix=seq(1,81,2)
   dots=as.vector(matrix(seq_along(r),81)[ix,ix])
   dots=dots[d$includes_zero[dots]==1]
   list(n=d$n[1],share=share,win=win,counts=counts,m=m,
     regions=lapply(1:7,function(i)region(m,i)),bx=xx(r[ref]),by=yy(dc[ref]),
     zero=d$includes_zero[ref],dx=xx(r[dots]),dy=yy(dc[dots]))
 })
 # A box is inside a winning region iff all four corners satisfy every inequality.
 positions=function(z){
   g=expand.grid(x=seq(0,W,.5),y=seq(0,H,.5))
   out=list()
   for(i in order(z$counts)){
     if(!z$counts[i])next
     delta=sweep(z$m,2,z$m[i,])
     for(label in unique(c(names7[i],c("0","3","7","P","R0","R3","C")[i]))){
       w=convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily="Arial",fontsize=7))),"mm",valueOnly=T)/2+.85
       h=1.8
       margin=function(s){
         x=g$x;y=g$y
         ok=x>w+s & x<W-w-s & y>h+s & y<H-h-s &
            (abs(x-z$bx)>w+2+s | abs(y-z$by)>h+2+s)
         for(l in out)ok=ok & (abs(x-l$x)>w+l$w+s | abs(y-l$y)>2*h+s)
         for(k in 1:7){
           v=delta[k,]
           ok=ok & v[1]+v[2]*2^(4*(x-sign(v[2])*(w+s))/W-2)+
              v[3]*.04*(1-(y+sign(v[3])*(h+s))/H)>=-1e-10
         }
         which(ok)
       }
       ix=margin(0)
       if(length(ix))break
     }
     if(!length(ix)){
       warning("S13: region too thin for a direct label, see key for ",names7[i])
       next
     }
     for(s in seq(.5,30,.5)){
       better=margin(s)
       if(!length(better))break
       ix=better
     }
     k=ix[which.min((g$x[ix]-mean(g$x[ix]))^2+(g$y[ix]-mean(g$y[ix]))^2)]
     out[[length(out)+1]]=list(x=g$x[k],y=g$y[k],w=w,label=label,i=i)
   }
   out
 }
 structure(function(){
   for(j in 1:4){
     z=panels[[j]];x=12+87*((j-1)%%2);y=19+78*((j-1)%/%2)
     titleF(x-10,y-11,letters[j],paste0(lab[j+2],"   ·   n = ",fmt(z$n)))
     txt(x-6,y-5,z$share,co=switch(as.character(z$win),"4"=dark("P"),"7"=dark("C"),ink))
     txt(x+W,y-5,paste("At diamond:",if(z$zero)"includes zero" else "excludes zero"),j="right",co=mut)
     for(i in 1:7){
       a=z$regions[[i]]
       if(!is.null(a))poly(x+a[,1],y+a[,2],fills[i])
     }
     for(a in z$regions)if(!is.null(a)){
       a=rbind(a,a[1,]);pathF(x+a[,1],y+a[,2],mut,.48)
     }
     labs=positions(z)
     keep=abs(z$dx-z$bx)+abs(z$dy-z$by)>2
     for(l in labs)keep=keep & (abs(z$dx-l$x)>l$w | abs(z$dy-l$y)>1.8)
     if(any(keep))grid.circle(X(x+z$dx[keep]),Y(y+z$dy[keep]),r=X(.17),gp=gpar(fill="#243E4EB0",col=NA))
     for(l in labs)mid(x+l$x,y+l$y,l$label,co=if(l$i==3)"white" else ink)
     pathF(x+z$bx+c(0,1.5,0,-1.5,0),y+z$by+c(-1.5,0,1.5,0,-1.5),ink,1.15)
     for(k in 0:4){
       tx=x+W*k/4;ty=y+H*(1-k/4)
       ln(tx,y+H,tx,y+H+1,mut);mid(tx,y+H+3.4,tick(2^(k-2)),co=mut)
       ln(x-1,ty,x,ty,mut);txt(x-1.6,ty,fmt(k/100,2),j="right",co=mut)
     }
     if(j%%2)mid(x-9.5,y+H/2,"Daily delay cost",rot=90)
   }
   mid(87,165,"Cost of a missed decline relative to a false decline (r)")
   for(i in 1:7){
     x=c(4,23,42,61,91,112,134)[i]
     boxF(x,169.5,4,3,fills[i]);txt(x+5,171,names7[i])
   }
   mid(87,177,paste0("Open diamond: r = ",num(p$benchmark_r),", daily delay cost = ",fmt(p$benchmark_delay,2),
     "     ·     Dots: paired 95% block interval includes zero     ·     Ratio: rolling adjustment by day"),co=mut)
 },height=181)
}
