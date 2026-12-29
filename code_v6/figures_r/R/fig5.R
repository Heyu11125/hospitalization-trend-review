fig5=function(){
 a=readD("plot_net_corrections","a","sample group net_per_100 lo hi",function(d)d$panel=="a",c("lo","hi"))
 b=readD("plot_net_corrections","b","sample group budget slots exchanged fix_fn fix_fp new net",function(d)d$panel=="b"&d$sample==id[5]&d$budget==q[1])
 stopifnot(nrow(b)==2,length(unique(b$exchanged))==1,length(unique(b$slots))==1,b$exchanged<=b$slots,b$exchanged>=0,b$new>=0,b$fix_fp>=0,b$fix_fn>=0,all(a$lo<=a$hi,na.rm=T))
 near(b$net,b$fix_fn+b$fix_fp-b$new)
 v=na.omit(unlist(a[3:5]))
 function(){
 titleF(2,8,"a","Net corrections per 100 rechecks")
 txt(126,8,"95% block interval",j="right",co=mut)
 sx=scaleF(v,36,90)
 for(t in ticks(v,6)){
 ln(sx(t),14,sx(t),69,if(t==0)mut else pale,if(t==0).85 else .5)
 mid(sx(t),72,tick(t),co=mut)
 }
 for(i in 1:7){
 y=10+i*8;txt(2,y,lab[i])
 d=a[a$sample==id[i],];stopifnot(nrow(d)==2,setequal(d$group,c("declines","others")))
 d=d[match(c("declines","others"),d$group),]
 xx=sx(d$net_per_100);yy=y+c(-1.3,1.3)
 ln(xx[1],yy[1],xx[2],yy[2],"#A7BCC6",1.1)
 for(j in 1:2){
 z=d[j,];co=c(ink,"#547F90")[j]
 if(complete.cases(z)){
 u=sx(c(z$lo,z$hi));ln(u[1],yy[j],u[2],yy[j],co,.85)
 ln(u,yy[j]-.8,u,yy[j]+.8,co,.85)
 }
 grid.points(X(xx[j]),Y(yy[j]),pch=c(21,23)[j],size=X(2.15),gp=gpar(col=co,fill=if(j==1)ink else "white",lwd=.9))
 tx=c(142,164)[j];txt(tx,y,fmt(z$net_per_100,2),j="right",co=co)
 if(!complete.cases(z))txt(tx+.4,y,"*",co=co)
 }
 }
 pt(129,11,r=2,shape=16);txt(131,11,"Initial declines")
 pt(151,11,r=2,shape=5,col="#547F90");txt(153,11,"Other reports",co="#547F90")
 if(anyNA(a))txt(171,72,"* Interval omitted",j="right",co=mut)
 titleF(2,79,"b",paste0(lab[5]," at a ",q[1],"% quota"))
 mid(88,91,paste(ec(b$slots[1]),"slots   ·  ",ec(b$exchanged[1]),"exchanged"),co=mut)
 d=b[match(c("out","in"),b$group),]
 sy=scaleF(c(-d$new,d$fix_fp+d$fix_fn),126,-32)
 for(t in ticks(c(-d$new,d$fix_fp+d$fix_fn),4)){
 ln(14,sy(t),28,sy(t),if(t==0)mut else pale)
 txt(12,sy(t),tick(t),j="right",co=mut)
 }
 mid(3,110,"Expected count",rot=90)
 arr(73,87,103,87)
 for(j in 1:2){
 x=c(52,124)[j];z=d[j,];key=c("P","C")[j]
 boxF(x-18,84,36,6,light(key));mid(x,87,c("Dropped from P","Added by C")[j],co=dark(key))
 vals=c(z$fix_fn,z$fix_fp,z$new);start=c(0,z$fix_fn,0);end=start+vals*c(1,1,-1)
 for(k in 1:3){
 u=sy(start[k]);v1=sy(end[k]);fill=c(light("missed"),light("false"),"#DCE3E7")[k]
 boxF(x-10,min(u,v1),20,abs(u-v1),fill)
 if(vals[k]>0)ln(x-10,v1,x+10,v1,c(dark("missed"),dark("false"),mut)[k],1)
 if(!vals[k])next
 label=ec(vals[k]*if(k==3)-1 else 1)
 if(abs(u-v1)>3.6){
 mid(x,(u+v1)/2,label)
 if(k<3)pt(x-8,(u+v1)/2,c("missed","false")[k],1.8)
 }else{
 yt=if(k==2)min(sy(0)-6,(u+v1)/2) else sy(0)+c(-2,0,3)[k]
 ln(x-10,(u+v1)/2,x-14,yt,mut)
 txt(x-15,yt,label,j="right",co=c(dark("missed"),dark("false"),mut)[k])
 }
 }
 ny=sy(z$net);tx=if(j==1)66 else 110
 ln(tx,ny,tx,132,mut);pt(tx,ny,key,2.7)
 txt(tx+if(j==1)3 else -3,ny+if(j==1)-2 else 2,paste("Net",ec(z$net)),j=if(j==1)"left"else "right",co=dark(key))
 }
 for(k in 1:3){
 x=c(56,103,149)[k];boxF(x,77.5,4,3,c(light("missed"),light("false"),"#DCE3E7")[k])
 if(k<3)pt(x+2,79,c("missed","false")[k],1.7)
 txt(x+6,79,c("Missed declines recovered","False declines withdrawn","New errors")[k])
 }
 ln(66,132,110,132,mut)
 mid(88,136,paste("Net C − P =",ec(diff(d$net))))
 }
}
