fig2=function(){
 a=readD("primary","a,b","sample L n gain correct_fp correct_fn fp0 fn0 new_fp new_fn fp3 fn3 day0 day3",function(d)d$L==4&d$sample%in%id[1:6])
 stopifnot(nrow(a)==6,setequal(a$sample,id[1:6]))
 a=a[match(id[1:6],a$sample),]
 near(a$day0,a$fp0+a$fn0);near(a$day3,a$fp3+a$fn3)
 near(a$fp3,a$fp0-a$correct_fp+a$new_fp);near(a$fn3,a$fn0-a$correct_fn+a$new_fn)
 f=one(readD("S30_paired","b","stream corrected fixed_miss total_false total_misses",function(d)d$stream=="influenza"))
 stopifnot(f$fixed_miss<=f$corrected,f$fixed_miss<=f$total_misses,f$corrected-f$fixed_miss<=f$total_false)
 r=quota("a,b");pr=readD("protocol","a")
 stopifnot(nrow(pr)==6,pr$step==1:6,r[[7]]$n[1]==a$n[5])
 groups=list(1:4,5,6,7)
 win=sapply(groups,function(g){
 diff=Reduce("+",lapply(r[g],function(d)(d$C_err-d$P_err)[d$budget%in%q]))
 ifelse(abs(diff)<1e-8,"=",ifelse(diff<0,"C","P"))
 })
 cnt=rbind(colSums(a[1:4,5:6]),as.matrix(a[5:6,5:6]),c(f$corrected-f$fixed_miss,f$fixed_miss))
 stopifnot(cnt>=0)
 function(){
 titleF(2,7,"a","The weekly recheck loop")
 txt(171,7,"Past releases, read as of each date",j="right",co=mut)
 cx=87;cy=73;rad=45
 for(i in 1:6){
 angle=(-120+60*(i-1))*pi/180
 t=seq(angle+.24,angle+pi/3-.365,length.out=60)
 shade=c("#B8D1DE","#B8D1DE","#B8D1DE","#7DA5B9","#507B91","#284F66")[i]
 poly(cx+c((rad+2)*cos(t),(rad-2)*cos(rev(t))),cy+c((rad+2)*sin(t),(rad-2)*sin(rev(t))),shade)
 h=tail(t,1);w=h+.085
 poly(cx+c((rad+3.4)*cos(h),rad*cos(w),(rad-3.4)*cos(h)),cy+c((rad+3.4)*sin(h),rad*sin(w),(rad-3.4)*sin(h)),shade)
 x=cx+rad*cos(angle);y=cy+rad*sin(angle)
 grid.circle(X(x),Y(y),X(10),gp=gpar(fill="white",col=shade,lwd=1.4))
 if(i==3||i==6)ln(if(i==3)147 else 27,50,x,62,mut)
 if(i%in%c(1,4)){
 boxF(x-5,y-4,4,9,accent);boxF(x+1,y-2,4,7,"#91AEBB")
 if(i==4){boxF(x+1,y-5,4,2.7,ink)}
 ln(x-7,y-3.1,x+6,y-3.1,ink,1,2)
 }
 if(i==2)for(j in 1:2){
 k=c("P","C")[j];u=y-7.5+5*j;txt(x-8,u,k,co=dark(k))
 pt(x-3+0:3*2.8,rep(u,4),r=2.3,col=dark(k),shape=if(j==1)c(15,15,1,1)else c(1,15,1,15))
 }
 if(i==3){
 boxF(x-7,y-3,7,6,"#D2E4ED");pt(x+c(-5,-2,2,5),rep(y,4),r=2.3)
 ln(x,y-5,x,y+5,ink,1.5);arr(x+1,y+3,x+7,y+3)
 }
 if(i==5)for(u in c(-1,1))for(v in c(-1,1)){
 b1=x+u*3;b2=y+v*3;boxF(b1-2.8,b2-2.8,5.6,5.6,if(u==v)accent else wash)
 if(u==v)pathF(b1+c(-1.6,-.5,1.6),b2+c(0,1,-1),"white",1.2)else mid(b1,b2,"×")
 }
 if(i==6){
 for(j in 1:2){k=c("P","C")[j];pt(x-5,y-6+j*4,k,3);ln(x-3,y-6+j*4,x+1,y,mut)}
 arr(x+1,y,x+6,y);ln(x+6,y-3,x+6,y+3,ink)
 }
 u=c(57,117,149,117,57,24)[i];v=c(13,13,40,125,125,40)[i]
 label=paste0(pr$title[i],"  ·  ",pr$when[i])
 left=max(3,u-1.24*nchar(label)*.51-1.5)
 grid.circle(X(left),Y(v),X(1.85),gp=gpar(fill=accent,col=NA));mid(left,v,pr$step[i],co="white")
 mid(u+1.6,v,label,7,T)
 mid(u,v+4,pr$action[i],co=mut);mid(u,v+8,paste("Check:",pr$check[i]),co=accent)
 }
 for(j in 1:3){
 y=cy+(j-2)*14
 mid(cx,y-2,paste(c("Germany","United States","Switzerland")[j],s$period[c(1,5,6)[j]],sep="   ·   "),7,F)
 mid(cx,y+2,c("COVID-19","COVID-19 and influenza","COVID-19")[j])
 mid(cx,y+6,paste(fmt(sum(a$n[groups[[j]]])),"region-weeks",if(j==2)"each"else ""),co=mut)
 }
 mid(c(28,71,114),153,c("0%","50%","100%"),co=mut)
 titleF(2,140,"b","Corrections after rechecking every report")
 txt(171,140,paste0("Gain across six COVID-19 samples: ",paste(fmt(range(a$gain),2),collapse=" to ")," pp"),j="right")
 for(j in 1:2){
 k=c("false","missed")[j];x=c(29,77)[j];pt(x,147,k,2.5)
 txt(x+3,147,c("False declines withdrawn","Missed declines recovered")[j],co=dark(k))
 }
 mid(149,146,"Fewer errors by quota");mid(c(134,149,164),151,paste0(q,"%"),co=mut)
 for(i in 1:4){
 y=151+i*8.5;txt(2,y,c("Germany","US COVID-19","Switzerland","US influenza")[i])
 tot=sum(cnt[i,]);w=86*cnt[i,]/max(tot,1)
 if(!tot)mid(74,y,"No corrections")
 for(j in 1:2)if(tot){
 k=c("false","missed")[j];x=if(j==1)28 else 114-w[2]
 boxF(x,y-3,w[j],6,light(k));ln(x,y+3,x+w[j],y+3,dark(k),1)
 if(w[j]>18)pt(x+w[j]/2-6,y,k,1.8)
 if(j==2&&all(w>0))ln(x,y-3,x,y+3,"white",1.2)
 if(j==2&&w[j]<12){pt(116,y,k,2);txt(118,y,fmt(cnt[i,j]),co=dark(k))}
 else mid(if(w[j]>10)x+w[j]/2 else 25,y,fmt(cnt[i,j]),co=ink)
 }
 for(j in 1:3){
 k=win[j,i];x=119+15*j
 boxF(x-7,y-3,14,6,if(k=="=")wash else light(k))
 if(k!="=")pt(x-2,y,k,2)
 mid(x+1.5,y,k)
 }
 }
 }
}
