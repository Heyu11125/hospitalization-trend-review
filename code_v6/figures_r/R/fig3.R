fig3=function(){
 ii=c(3,5,6)
 a=readD("transitions","a","sample transition gain relative0 relative3",function(d)d$gain==1&d$transition%in%c("correct_fp","correct_fn")&d$sample%in%id[ii],c("relative0","relative3"))
 b=readD("revisions","b","sample n lower_x same_x higher_x",function(d)d$events=="all"&d$sample%in%id[1:6])
 near(b$n,b$lower_x+b$same_x+b$higher_x)
 stopifnot(b$n>0,b$lower_x>=0,b$same_x>=0,b$higher_x>=0,a$transition%in%c("correct_fp","correct_fn"),sum(!complete.cases(a))==2,a$sample[!complete.cases(a)]==id[6])
 if(!syn){
 totals=readD("primary","a","sample correct_fp correct_fn",function(d)d$L==4&d$sample%in%id[ii])
 for(i in ii){
 u=one(totals[totals$sample==id[i],])
 near(c(u$correct_fp,u$correct_fn),as.numeric(table(factor(a$transition[a$sample==id[i]],levels=c("correct_fp","correct_fn")))))
 }
 }
 tr=function(x)asinh(x/.038)
 stopifnot(abs(na.omit(a$relative0))<=1,abs(na.omit(a$relative3))<=1)
 function(){
 titleF(2,8,"a","Corrected reports")
 txt(171,8,"White outlines mark group medians",j="right",co=mut)
 mid(3,42,"Signed distance at day 3",rot=90)
 v=c(-1,-.2,-.05,0,.05,.2,1)
 for(j in 1:3){
 i=ii[j];x=15+54*(j-1)
 mid(x+22.5,15,lab[i])
 sx=scaleF(tr(v),x,45);sy=scaleF(tr(v),65,-45)
 boxF(x,20,22.5,22.5,"#E1F3EE");boxF(x+22.5,42.5,22.5,22.5,"#F6EAF6")
 for(t in v){
 u=sx(tr(t));w=sy(tr(t));col=if(t==0)mut else pale
 if(j==1&&t!=0){ln(if(t>0)x else x+22.5,w,if(t>0)x+22.5 else x+45,w,col);ln(u,if(t<0)20 else 42.5,u,if(t<0)42.5 else 65,col)}else{ln(x,w,x+45,w,col);ln(u,20,u,65,col)}
 if(j==1)txt(x-1.5,w,tick(t),j="right",co=mut)
 if(abs(t)!=.05)mid(u,68.5,tick(t),co=mut)}
 if(j==1){mid(x+33.75,28,"False decline",co=dark("false"));mid(x+33.75,31.5,"withdrawn",co=dark("false"))
 mid(x+11.25,53.5,"Missed decline",co=dark("missed"));mid(x+11.25,57,"recovered",co=dark("missed"))
 arr(x+36,34,x+23.2,34,dark("false"));arr(x+9,51,x+21.8,51,dark("missed"))}
 d=a[a$sample==id[i],];stopifnot(nrow(d)>0)
 for(m in c(F,T))for(k in 1:2){
 z=d[complete.cases(d)&d$transition==c("correct_fp","correct_fn")[k],4:5]
 if(!nrow(z))next
 if(m)z=as.data.frame(lapply(z,median))
 u=sx(tr(z[[1]]));w=sy(tr(z[[2]]));key=c("false","missed")[k]
 grid.points(X(u),Y(w),pch=c(22,24)[k],size=X(if(m)3.4 else 1.45),gp=gpar(col=if(m)"white"else adjustcolor(dark(key),.67),fill=adjustcolor(dark(key),if(m)1 else .34),lwd=if(m)1.2 else .35))
 }
 mid(x+22.5,73,paste(fmt(sum(complete.cases(d))),"of",fmt(nrow(d)),"shown"),co=mut)
 }
 mid(91,78,"Signed distance at day 0")
 titleF(2,86,"b","Change in the current-week count")
 txt(171,86,paste(sum(!complete.cases(a)),"Swiss 0/0 pairs excluded from distances only"),j="right",co=mut)
 m=max(b$lower_x/b$n+.5*b$same_x/b$n,b$higher_x/b$n+.5*b$same_x/b$n)
 w=58/m;center=103
 mid(c(57,103,149),93,c("Lower","Unchanged","Higher"))
 arr(49,93,37,93);arr(157,93,169,93)
 for(i in 1:6){
 y=94+9*i;txt(2,y,lab[i]);z=one(b[b$sample==id[i],]);cnt=unlist(z[3:5]);width=w*cnt/z$n
 left=center-width[2]/2-width[1];xx=left+c(0,cumsum(width)[1:2])
 boxF(xx,y-2.45,width,4.9,c("#365666","#E2EBEF","#86AFBC"))
 for(k in 1:3){
 u=xx[k]+width[k]/2
 if(k==2&&width[k]<9){mid(center,y-5.1,fmt(cnt[k]));ln(center,y-3.6,center,y-2.5,mut);next}
 if(k!=2&&width[k]<9)u=if(k==1)left-4.8 else left+w+4.8
 mid(u,y,fmt(cnt[k]),co=if(k==1&&width[k]>=9)"white" else ink)
 }
 }
 ln(38,154,38+w/4,154,ink,1.2);txt(40+w/4,154,"25% of region-weeks",co=mut)
 }
}
