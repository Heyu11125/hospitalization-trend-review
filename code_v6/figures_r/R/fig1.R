fig1=function(){
 z=one(readD("panel","a,b","region week_end first_release X0 Z0 X3 Z3 XR ZR",function(d)as.character(d$region)%in%c("3","03")&d$week_end=="2025-01-19"))
 d=readD("daily","c","sample k risk risk_lo risk_hi",function(d)d$sample%in%id[1:6]&d$k%in%p$first_day:p$last_day)
 stopifnot(d$risk_lo<=d$risk_hi,d$risk>=0,d$risk<=100)
 end=as.Date(z$week_end);start=as.Date(z$first_release)
 date=function(x)paste(as.integer(format(x,"%d")),month.abb[as.integer(format(x,"%m"))])
 A=c(z$Z0,z$Z3,z$ZR);B=c(z$X0,z$X3,z$XR)
 stopifnot(A>=0,B>=0)
 function(){
 titleF(2,8,"a",paste("Lower Saxony",format(end,"%Y"),"  /  Two weekly counts"))
 dt=function(t)6+as.numeric(t-end+13)*3.02
 for(j in 1:2){
 v=end-7*(2-j);x=dt(v);u=dt(v+p$age);y=15+6*(j-1)
 boxF(dt(v-6:0)-1.4,26,2.8,4,c("#506E80","#9DC1CE")[j])
 mid(x-9,34,paste(date(v-6),"–",date(v)))
 ln(x,25,x,y,mut);arr(x,y,u,y);ln(u,y,u,28,mut)
 mid((x+u)/2,y-2.4,paste(p$age,"days from",c("previous","current")[j],"week end"),co=mut)
 mid(u,33,date(v+p$age))
 pt(u,28,r=2.4,shape=18)
 }
 ln(dt(end)+2,28,dt(end+p$age),28,mut)
 for(j in 1:2){
 v=start+(j-1)*p$recheck_day;x=dt(v);u=x+c(10,21)[j]
 pt(x,28,r=2.3);ln(x,29,u,32,mut)
 mid(u,35,paste0("Day ",c(0,p$recheck_day)[j],"  ·  ",date(v)))
 }
 mid(156,38,"Reference readings",co=mut)
 txt(3,44,"Paired counts",8,T)
 txt(29,44,"Z   Previous week");txt(55,44,"X   Current week")
 ln(82,44,87,44,accent,1.1,2);txt(89,44,"0.9Z")
 cut=A*p$ratio_cut
 rng=range(A,B,cut);pad=max(1,diff(rng))*.15
 sy=function(v)83-32*(v-rng[1]+pad)/(diff(rng)+2*pad)
 for(t in pretty(rng,4))if(sy(t)>=51&&sy(t)<=83){
 ln(10,sy(t),12,sy(t),mut);txt(8,sy(t),tick(t),j="right",co=mut)}
 for(j in 1:3){
 x=c(24,52,80)[j];d1=sy(A[j]);d2=sy(B[j]);h=sy(cut[j])
 boxF(x-10,h,20,84-h,"#E0EDF1")
 ln(x,d1,x,d2,mut,1.4);ln(x-10,h,x+10,h,accent,1.2,2)
 pt(x,d1,shape=15,r=2.3,col=mut);pt(x,d2,r=2.5)
 txt(x-2,d1,paste("Z",fmt(A[j])),j="right")
 txt(x+2,d2+if(abs(d2-h)<2)if(d2>=h)2 else -2 else 0,paste("X",fmt(B[j])))
 mid(x,88,c("Day 0","Day 3","Reference")[j])
 yes=10*B[j]<=9*A[j]
 boxF(x-10,91,20,5,if(yes)accent else wash)
 mid(x,93.5,if(yes)"Decline"else "No decline",co=if(yes)"white"else ink)
 }
 titleF(102,44,"b","Updating both counts")
 xx=range(A);xx=xx+c(-1,1)*max(1,diff(xx))*.28
 yy=range(B,xx*.9);yy=yy+c(-1,1)*max(1,diff(yy))*.16
 sx=function(v)112+(v-xx[1])/diff(xx)*56
 sy=function(v)86-(v-yy[1])/diff(yy)*35
 poly(c(112,168,168,112),c(86,86,sy(.9*rev(xx))),"#E0EDF1")
 ln(112,sy(.9*xx[1]),168,sy(.9*xx[2]),accent,1,2)
 for(t in pretty(xx,4))if(t>=xx[1]&&t<=xx[2])mid(sx(t),89,tick(t),co=mut)
 for(t in pretty(yy,4))if(t>=yy[1]&&t<=yy[2])txt(111,sy(t),tick(t),j="right",co=mut)
 mid(103,69,"Current count X",rot=90);mid(140,94,"Previous count Z")
 ln(112,51,112,86,mut);ln(112,86,168,86,mut)
 u=sx(A);v=sy(B)
 for(k in 1:2){
 dx=u[k+1]-u[k];dy=v[k+1]-v[k];L=sqrt(dx^2+dy^2)
 if(L>3)arr(u[k],v[k],u[k]+dx*(1-1.4/L),v[k]+dy*(1-1.4/L),ink,1)
 }
 pathF(c(u[1],u[1],u[2]),c(v[1],v[2],v[2]),mut,.85,3)
 pt(u,v,r=c(2,2.6,3),shape=c(15,16,18));pt(u[1],v[2],shape=1,r=2.6)
 txt(u[1]+2.7,v[1],"Day 0");mid(u[3],v[3]-4,"Reference")
 mid(u[2]+3,v[2]+5,"Day 3")
 txt(114,84,"X only");ln(118,82,u[1],v[2]+1.5,mut)
 txt(168,49,"X = 0.9Z",j="right",co=accent)
 gap=B[2]-cut[2];s=max(.25,abs(gap))
 boxF(145,68,24,17,"white")
 mid(157,70,"Day 3 detail")
  zx=function(v)157+(v-A[2])*9/s
 zy=function(v)76.5-(v-cut[2])*3/s
 zz=A[2]+c(-1,1)*s
 band(zx(zz),zy(.9*zz),c(80.5,80.5),"#E0EDF1")
 pathF(zx(zz),zy(.9*zz),accent,1,2)
 pt(zx(A[2]),zy(B[2]),r=2)
 mid(157,83,paste("X − 0.9Z =",fmt(gap,1)))
 titleF(2,103,"c","Daily disagreement (%)")
 txt(171,103,"95% block interval",j="right",co=mut)
 lim=unlist(d[3:5])
 for(i in 1:6){
 x=11+55*((i-1)%%3);y=110+35*((i-1)%/%3)
 mid(x+22,y,lab[i])
 sy=scaleF(lim,y+28,-18)
 u=d[d$sample==id[i],];stopifnot(nrow(u)==8,setequal(u$k,0:7))
 u=u[order(u$k),];xx=x+44*u$k/7;h=u$k%in%c(p$first_day,p$recheck_day)
 for(t in ticks(lim,3)){ln(x,sy(t),x+44,sy(t));txt(x-2,sy(t),tick(t),j="right",co=mut)}
 band(xx,sy(u$risk_lo),sy(u$risk_hi),"#CFE1E8")
 ln(xx[h],y+7.5,xx[h],sy(u$risk[h]),mut,.6,3)
 pathF(xx,sy(u$risk),accent,1.15)
 pt(xx,sy(u$risk),r=ifelse(h,2.55,1.45))
 mid(xx[h],y+5.5,paste0(fmt(u$risk[h],1),"%"))
 if(i>3)mid(xx,y+31.5,u$k,co=mut)
 }
 mid(87,182,"Days since first complete reading")
 }
}
