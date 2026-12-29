S4n=function(x){
 stopifnot(length(unique(x))==1,x>0,x==floor(x))
 fmt(x[1])
}
S4axis=function(x,w,y,h,v,n=4,labels=TRUE){
 sy=scaleF(v,y,-h)
 a=ticks(v,n)
 for(t in a){
  ln(x,sy(t),x+w,sy(t),if(t==0)mut else pale,if(t==0).85 else .55)
  if(labels)txt(x-1.4,sy(t),tick(a)[a==t],j="right",co=mut)
 }
 sy
}
figS4=function(){
 ids=id[1:6]
 z=readD("S23_log_ratio","a","sample day n median mean mean_lo mean_hi",function(d)d$sample%in%ids)
 d=readD("S23_distances","b","sample distance",function(d)d$sample%in%ids)
 b=readD("S23_boundary","b","sample ratio_known near",function(d)d$sample%in%ids)
 edges=seq_len(p$bin_count-1)*p$bin_step
 stopifnot(z$mean_lo<=z$mean_hi,z$median>=0,z$mean>=0,d$distance>0)
 counts=lapply(ids,function(s){
  v=d$distance[d$sample==s]
  # Positive distances, round half up to ten decimal places before right-closed binning.
  bins=findInterval(floor(v*1e10+.5)/1e10,edges,left.open=TRUE)+1
  cnt=tabulate(bins,nbins=p$bin_count)
  r=one(b[b$sample==s,])
  stopifnot(sum(cnt)==r$ratio_known,cnt[1]==r$near,sum(cnt)>0)
  cnt
 })
 shares=lapply(counts,function(v)100*v/sum(v))
 lim=range(z$mean_lo,z$mean_hi,z$mean,z$median,0)*1.05
 top=max(unlist(shares))*1.05
 structure(function(){
  titleF(1,8,"a","Absolute error in the log ratio")
  boxF(68,6.5,9,3,light("D"));ln(68,8,77,8,accent,1.1);pt(72.5,8,col=accent)
  txt(79,8,"Mean with 95% block interval")
  ln(133,8,142,8,ink,.85,2);pt(137.5,8,r=1.9,col=ink,shape=5);txt(144,8,"Median")
  mid(92,66,"Days since first availability")
  titleF(1,74,"b",paste("Withdrawn false declines   ·   Mature ratio minus",fmt(p$ratio_cut,2)))
  boxF(100,72.5,2.6,3,dark("false"));txt(104,74,"First bin / all withdrawals with a defined ratio")
  mid(2.4,103,"Share (%)",rot=90)
  for(i in 1:6){
   u=z[z$sample==ids[i],];u=u[order(u$day),]
   stopifnot(nrow(u)==4,u$day==c(0,1,3,7))
   x=13+(i-1)*27;w=23;cx=x+w/2
   nm=strsplit(lab[i],", ")[[1]]
   mid(cx,14,nm[1]);if(length(nm)>1)mid(cx,17.5,nm[2])
   mid(cx,21,paste("n =",S4n(u$n)),co=mut)
   sy=S4axis(x,w,57,32,lim,4,i==1)
   xx=x+.7+(w-1.4)*u$day/7
   band(xx,sy(u$mean_lo),sy(u$mean_hi),light("D"))
   pathF(xx,sy(u$mean),accent,1.1);pt(xx,sy(u$mean),col=accent)
   pathF(xx,sy(u$median),ink,.85,2);pt(xx,sy(u$median),r=1.9,col=ink,shape=5)
   for(j in 1:4)mid(xx[j],60.5,u$day[j],co=mut)
   v=counts[[i]]
   mid(cx,80,paste(fmt(v[1]),"/",fmt(sum(v))),co=dark("false"))
   by=S4axis(x,w,120,36,top,4,i==1)
   bw=w/length(v)
   for(j in seq_along(v)){
    yy=by(shares[[i]][j])
    boxF(x+(j-1)*bw+.12,yy,bw-.24,120-yy,if(j==1)dark("false") else light("false"))
   }
   txt(x,124,paste0("(0, ",fmt(edges[1],2),"]"),co=mut)
   txt(x+w,124,paste0(">",fmt(max(edges),2)),co=mut,j="right")
  }
  mid(92,130,paste("Distance from threshold   ·   Bin width",fmt(p$bin_step,2)))
 },height=134)
}

figS5=function(){
 ai=c(5,7,6);bi=c(3,5,6)
 a=readD("S34_profile","a","sample support age n offset",function(d)d$support=="complete3"&d$age>=3&d$sample%in%id[ai])
 b=readD("S33_daily","b","sample k current",function(d)d$sample%in%id[bi])
 r=readD("S33_references","c","sample reference base_all kept_all retention_all",function(d)d$sample%in%id[1:6])
 refs=c(as.character(sort(unique(as.numeric(r$reference[r$reference!="last"])))),"last")
 stopifnot(length(refs)==5,nrow(r)==30,r$base_all>0,r$kept_all>=0,r$kept_all<=r$base_all,
  r$base_all==floor(r$base_all),r$kept_all==floor(r$kept_all),
  abs(r$retention_all-100*r$kept_all/r$base_all)<=.0001+1e-5*abs(r$retention_all))
 loss=1-r$kept_all/r$base_all
 ramp=colorRamp(retentionScale)
 fill=function(v)rgb(ramp(pmin(1,pmax(0,v/.10))),maxColorValue=255)
 foreground=function(col){
  s=col2rgb(col)/255
  L=sum(c(.2126,.7152,.0722)*ifelse(s<=.04045,s/12.92,((s+.055)/1.055)^2.4))
  if((1.05/(L+.05))>((L+.05)/.05))"white" else "black"
 }
 structure(function(){
  titleF(1,8,"a",paste0("Deviation from the age-",p$age," total (%)"))
  txt(172,8,"Vertical scales differ across series",j="right",co=mut)
  for(i in 1:3){
   x=12+57*(i-1);w=45
   u=a[a$sample==id[ai[i]],];u=u[order(u$age),]
   stopifnot(!anyDuplicated(u$age),max(u$age)==p$age)
   mid(x+w/2,14,lab[ai[i]])
   mid(x+w/2,18,paste(S4n(u$n),if(i==3)"canton-days" else "state-days"),co=mut)
   sy=S4axis(x,w,51,29,range(u$offset,0)*1.08,3)
   xx=function(t)x+w*(t-3)/(p$age-3)
   pathF(xx(u$age),sy(u$offset),accent,1.05);pt(xx(u$age),sy(u$offset),col=accent,r=1.8)
   for(t in intersect(c(3,7,14,21,28,p$age),u$age))mid(xx(t),55,t,co=mut)
  }
  mid(90,60,"Days since admission")
  titleF(1,68,"b","Deviation of current weekly totals from reference (%)")
  sy=S4axis(13,117,103,30,range(0,b$current)*1.1,4)
  xx=function(t)13+117*t/p$last_day
  for(t in 0:p$last_day)mid(xx(t),107,t,co=mut)
  mid(72,112,"Days since first joint availability")
  cols=c(ink,accent,auxiliary[["Swiss"]]);sh=c(17,16,15)
  ends=numeric(3)
  for(i in 1:3){
   u=b[b$sample==id[bi[i]],];u=u[order(u$k),]
   stopifnot(nrow(u)==p$last_day+1,u$k==0:p$last_day)
   pathF(xx(u$k),sy(u$current),cols[i],1.05,if(i==3)2 else 1)
   pt(xx(u$k),sy(u$current),col=cols[i],shape=sh[i])
   ends[i]=sy(tail(u$current,1))
  }
  # Keep leaders in vertical order even if the three series converge.
  ix=order(ends)
  yy=cummax(sort(ends)-c(0,5,10))+c(0,5,10)
  yy=yy-max(0,max(yy)-103)
  for(j in 1:3){
   i=ix[j];ln(131,ends[i],137,yy[j],cols[i],.65)
   txt(138,yy[j],lab[bi[i]],co=cols[i])
  }
  titleF(1,120,"c","Day 3 corrections retained / original corrections")
  txt(95,120,"Retention",co=mut)
  txt(121,120,"≤90%",j="right",co=mut)
  boxF(123+0:79*.45,118.65,.62,2.7,fill(seq(.10,0,length.out=80)))
  txt(161,120,"100%",co=mut)
  mid(90,126,"Equal age (days)");mid(159,126,"Single date")
  for(j in 1:5){
   x=37+(j-1)*26.5+if(j==5)3 else 0
   mid(x+13,130,if(j==5)"Cutoff" else refs[j],co=mut)
   for(i in 1:6){
    k=which(r$sample==id[i]&r$reference==refs[j]);stopifnot(length(k)==1)
    y=136+7*(i-1)
    if(j==1)txt(35,y,lab[i],j="right")
    col=fill(loss[k]);boxF(x,y-3.25,26,6.5,col)
    mid(x+13,y,paste0(fmt(r$kept_all[k]),"/",fmt(r$base_all[k])),co=foreground(col))
   }
  }
 },height=177)
}

figS6=function(){
 ids=id[c(5,7)]
 days=c("Mon","Tue","Wed","Thu","Fri","Sat","Sun")
 ci=function(keys)paste(unlist(lapply(keys,function(k)paste0(k,c("","_lo","_hi")))),collapse=" ")
 keys=c("covid_net","flu_net","covid_share","flu_share","gap_share")
 u=readD("S32_shift","a",paste("sample L start end n",ci("net")),function(d)d$L==4&d$sample%in%ids)
 v=readD("S32_endings","bcd",paste("L h draws weekday n",ci(keys)),
  function(d)d$L==4&d$h==10&d$draws=="original"&d$weekday%in%days)
 stopifnot(nrow(v)==7,setequal(v$weekday,days),u$end-u$start==3)
 v=v[match(days,v$weekday),]
 shifts=lapply(ids,function(s){
  d=u[u$sample==s,];d=d[order(d$start),]
  stopifnot(nrow(d)>1,!anyDuplicated(d$start))
  d
 })
 stopifnot(identical(shifts[[1]]$start,shifts[[2]]$start))
 labs=c("Gain by window start (pp)","Gain by week ending (pp)",
        "Recovered misses / all corrections (%)","Share difference (pp)   ·   COVID-19 minus influenza")
 cols=c(accent,auxiliary[["influenza"]],ink)
 mark=function(x,y,i){
  if(i==2)grid.points(X(x),Y(y),pch=23,size=X(2),gp=gpar(fill="white",col=cols[i],lwd=.85))
  else pt(x,y,col=cols[i],shape=c(16,5,17)[i],r=2)
 }
 structure(function(){
  for(j in 1:4){
   left=1+86*((j-1)%%2);x=left+12;y=8+69*((j-1)%/%2)
   titleF(left,y,letters[j],labs[j])
   txt(left+4,y+5,if(j==1)paste(S4n(u$n),"matched state-weeks per indicator") else paste(S4n(v$n),"matched state-weeks per ending"),co=mut)
   w=70;bottom=y+51
   if(j>1)boxF(x+50,y+10,20,41,wash)
   if(j==1){
    z=shifts[[1]];labels=paste0(z$start,"–",z$end);rng=unlist(u[c("net","net_lo","net_hi")])
   }else{
    labels=days;ks=keys[list(1:2,3:4,5)[[j-1]]]
    rng=unlist(v[strsplit(ci(ks)," ")[[1]]])
   }
   sy=S4axis(x,w,bottom,41,range(rng,0)*1.06)
   xx=x+(seq_along(labels)-.5)*w/length(labels)
   for(k in seq_along(labels))mid(xx[k],bottom+4,labels[k],co=mut)
   if(j==1)mid(x+w/2,bottom+9,"Days since first availability")
   for(i in if(j==4)3 else 1:2){
    d=if(j==1)shifts[[i]] else v
    key=if(j==1)"net" else if(j==4)"gap_share" else ks[i]
    xp=xx+c(-1.2,1.2,0)[i]
    yy=sy(d[[key]]);lo=sy(d[[paste0(key,"_lo")]]);hi=sy(d[[paste0(key,"_hi")]])
    stopifnot(lo>=hi)
    if(j==1)pathF(xp,yy,cols[i],.85,i)
    ln(xp,lo,xp,hi,cols[i],.85)
    for(t in list(lo,hi))ln(xp-.65,t,xp+.65,t,cols[i],.85)
    mark(xp,yy,i)
   }
  }
  for(i in 1:2){
   x=c(95,123)[i];ln(x-4,68,x+4,68,cols[i],.9,i);mark(x,68,i)
   txt(x+6,68,lab[c(5,7)[i]])
  }
  ln(147,66,147,70,ink,.85)
  for(t in c(66,70))ln(146.3,t,147.7,t,ink,.85)
  txt(149,68,"95% block interval")
 },height=136)
}
