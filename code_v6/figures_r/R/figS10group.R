# S10: pair group yields, follow the exchanged slots, then compare costs and ranks.
S10tag=function(file,key,label){
 for(i in seq_along(logs)){
  r=logs[[i]]
  if(r$figure[1]==fig && r$source[1]==paste0(file,".csv")&&r$column[1]%in%key){
   r$displayed=paste(r$displayed,label)
   logs[[i]]<<-r
  }
 }
}
S10rows=function(d,key,levels){
 stopifnot(nrow(d)==length(levels),setequal(d[[key]],levels))
 d[match(levels,d[[key]]),,drop=FALSE]
}
S10axis=function(v,x,w,y,b,n=4){
 f=scaleF(v,x,w)
 for(t in ticks(v,n)){
  ln(f(t),y,f(t),b,if(t==0)mut else pale,if(t==0).85 else .5)
  mid(f(t),b+3.4,tick(t),co=mut)
 }
 f
}
S10vertical=function(v,x,w,y,b,n=4){
 f=scaleF(v,b,y-b)
 for(t in ticks(v,n)){
  ln(x,f(t),x+w,f(t),if(t==0)mut else pale)
  txt(x-1.8,f(t),tick(t),j="right",co=mut)
 }
 f
}
figS10=function(){
 ids=id[1:6]
 a=readD("directions","a","sample initial reviews yield_per_100 yield_per_100_lo yield_per_100_hi",
  function(d)d$sample%in%ids & d$initial%in%c("decline","other"),c("yield_per_100_lo","yield_per_100_hi"))
 totals=readD("primary","a","sample L n",function(d)d$sample%in%ids & d$L==4)
 totals=S10rows(totals,"sample",ids)
 stopifnot(a$reviews>=0,all(a$yield_per_100_lo<=a$yield_per_100_hi,na.rm=T))
 groups=lapply(seq_along(ids),function(i){
  z=S10rows(a[a$sample==ids[i],],"initial",c("decline","other"))
  near(sum(z$reviews),totals$n[i]);z
 })
 kinds=c("common_reviews","lost_reviews","gained_reviews")
 e=S10rows(readD("exchange","b","sample kind slots net",function(d)d$sample==id[5]&d$kind%in%kinds),"kind",kinds)
 near(e$slots[2],e$slots[3]);total=sum(e$slots[1:2]);stopifnot(e$slots>=0)
 al=one(readD("allocation","c","sample L budget flag_fn near_fn flag_fp near_fp",function(d)d$sample==id[5]&d$L==4&d$budget=="observed"))
 z=readD("cost","c","sample fp_cost near_flag",function(d)d$sample==id[5])
 z=z[order(z$fp_cost),];w=z$fp_cost;loss=z$near_flag
 stopifnot(length(w)>=2,diff(w)>0,w>=0)
 den=al$near_fp-al$flag_fp
 ratio=if(den!=0)(al$flag_fn-al$near_fn)/den else NA_real_
 # The synthetic cost and allocation tables can have different roots.
 slope=diff(range(loss))/diff(range(w))*sign(tail(loss,1)-loss[1])
 root=if(slope!=0)w[1]-loss[1]/slope else NA_real_
 same=is.finite(root)&&is.finite(ratio)&&abs(root-ratio)<1e-5
 S10tag("exchange","slots",paste("common + lost =",ec(total)))
 S10tag("exchange","net",paste("gained minus lost =",ec(e$net[3]-e$net[2])))
 S10tag("allocation",c("flag_fn","near_fn","near_fp","flag_fp"),paste("(flag_fn-near_fn)/(near_fp-flag_fp) =",ratio))
 S10tag("cost",c("fp_cost","near_flag"),paste("linear loss zero =",root))
 methods=c("relative_symmetric","relative_previous","absolute")
 d=readD("other_rankings","d","sample method minus_flag",function(d)d$sample%in%ids&d$method%in%methods)
 ranks=lapply(ids,function(k)S10rows(d[d$sample==k,],"method",methods)$minus_flag)
 structure(function(){
  titleF(2,8,"a","Net corrections per 100 rechecks")
  txt(123,8,"95% block interval",j="right",co=mut)
  if(anyNA(a))txt(77,8,"* No interval",co=mut)
  txt(2,14,"n = initial declines / other reports",co=mut)
  co=c(ink,"#547F90")
  for(j in 1:2){
   x=c(129,151)[j];pt(x,14,r=2,col=co[j],shape=c(16,5)[j])
   txt(x+2,14,c("Initial declines","Other reports")[j],co=co[j])
  }
  sx=S10axis(na.omit(unlist(a[4:6])),39,84,17,66,6)
  for(i in 1:6){
   y=21+(i-1)*8.2;u=groups[[i]]
   txt(2,y-1.45,lab[i]);txt(2,y+1.55,paste("n =",paste(fmt(u$reviews),collapse=" / ")),co=mut)
   xx=sx(u$yield_per_100);yy=y+c(-1.3,1.3)
   ln(xx[1],yy[1],xx[2],yy[2],"#A7BCC6",1.1)
   for(j in 1:2){
    r=u[j,];x=c(142,164)[j]
    if(complete.cases(r)){
     ends=sx(c(r$yield_per_100_lo,r$yield_per_100_hi))
     ln(ends[1],yy[j],ends[2],yy[j],co[j],.85)
     ln(ends,yy[j]-.8,ends,yy[j]+.8,co[j],.85)
    }else txt(x+.4,y,"*",co=co[j])
    grid.points(X(xx[j]),Y(yy[j]),pch=c(21,23)[j],size=X(2.15),gp=gpar(col=co[j],fill=if(j==1)ink else "white",lwd=.9))
    txt(x,y,fmt(r$yield_per_100,2),j="right",co=co[j])
   }
  }
  titleF(2,76,"b",paste(lab[5]," · ",ec(total),"slots per rule"))
  txt(171,76,paste("Net corrections, C − P =",ec(e$net[3]-e$net[2])),j="right")
  split=if(total>0)134*e$slots[1]/total else 0
  for(j in 1:2){
   y=83+12*(j-1);k=c("P","C")[j]
   txt(2,y,c("Decline-first (P)","Closest-first (C)")[j],co=dark(k))
   if(total>0){
    boxF(35,y-2.4,split,4.8,"#DBE3EA")
    boxF(35+split,y-2.4,134-split,4.8,dark(k))
   }
   for(h in 1:2){
    r=if(h==1)1 else j+1
    x=35+max(31,min(36,split/2))+67*(h-1)
    mid(x,y+5.1,paste(c("Kept","Removed","Added")[r],ec(e$slots[r]),"slots  · ",ec(e$net[r]),"net corrections"),co=if(h==1)mut else dark(k))
   }
  }
  titleF(2,108,"c",paste(lab[5],"loss by relative cost"))
  titleF(84,108,"d","Sensitivity to the ranking distance")
  mid(43,114,if(same)paste("Equal loss at w =",fmt(ratio,2)) else if(is.finite(ratio))paste("Allocation w =",fmt(ratio,2),"  ·  Curve zero =",if(is.finite(root))fmt(root,2) else "none") else "No unique allocation threshold",co=mut)
  fx=scaleF(w,16,59)
  cut=if(is.finite(root))max(min(w),min(max(w),root)) else min(w)
  for(pair in list(c(min(w),cut),c(cut,max(w)))){
   val=loss[1]+slope*(mean(pair)-w[1])
   if(diff(pair)>0&&val!=0)boxF(fx(pair[1]),120,diff(fx(pair)),44,light(if(val<0)"C" else "P"))
  }
  fy=S10vertical(loss,16,59,120,164)
  if(is.finite(root)&&root>=min(w)&&root<=max(w))ln(fx(root),120,fx(root),164,mut,.75,2)
  pathF(fx(w),fy(loss),ink,1);pt(fx(w),fy(loss),r=1.9,shape=18)
  for(t in ticks(w,5))mid(fx(t),167.4,tick(t),co=mut)
  mid(3,142,"C − P loss per 100 observations",rot=90)
  mid(45,173,"False decline cost / missed decline cost (w)")
  for(j in 1:2){
   k=c("C","P")[j];x=13+34*(j-1)
   boxF(x,177,5,3,light(k));txt(x+7,178.5,paste(c("Negative favors","Positive favors")[j],k),co=dark(k))
  }
  cc=c(ink,"#547F90",mut);sh=c(18,16,2)
  for(j in 1:3){
   x=c(89,120,148)[j];pt(x,114,r=2,col=cc[j],shape=sh[j])
   txt(x+2.5,114,c("Symmetric","Previous","Absolute")[j],co=cc[j])
  }
  sx=S10axis(d$minus_flag,115,53,120,164)
  for(i in 1:6){
   y=124+(i-1)*7.2;txt(84,y,lab[i])
   xx=sx(ranks[[i]]);yy=y+c(-1.65,0,1.65)
   ord=order(xx);pathF(xx[ord],yy[ord],"#A7BCC6",1)
   for(j in 1:3)pt(xx[j],yy[j],r=2.05,col=cc[j],shape=sh[j])
  }
  mid(140,173,"Closest-first minus decline-first (pp)")
  mid(140,178.5,"Negative favors closest-first",co=mut)
 },height=183)
}

# S11: calibration and disagreement on the same three series.
figS11=function(){
 sel=c(3,5,6);ids=id[sel]
 a=readD("S35_calibration","a","sample bin metric predicted observed n observed_lo observed_hi",
  function(d)d$metric=="correction"&d$sample%in%ids,c("observed_lo","observed_hi"))
 stopifnot(a$bin%in%0:6,!anyDuplicated(a[c("sample","bin")]),a$n>0,
  a$predicted>=0,a$predicted<=1,a$observed>=0,a$observed<=1,
  all(a$observed_lo<=a$observed_hi,na.rm=T))
 b=readD("S35_policy","b","sample L budget n random declines closest model_errors",
  function(d)d$sample%in%ids&d$L==4&d$budget%in%q)
 u=readD("plot_quota_curves","b","sample budget rule error_pct",
  function(d)d$sample%in%ids&d$rule=="P"&d$budget%in%q)
 stopifnot(b$n>0)
 curves=lapply(ids,function(k){
  v=S10rows(b[b$sample==k,],"budget",q)
  r=S10rows(u[u$sample==k,],"budget",q)
  m=cbind(v$random/v$n,v$declines/v$n,r$error_pct/100,v$closest/v$n,v$model_errors/v$n)*100
  stopifnot(m>=0,m<=100);m
 })
 for(key in c("random","declines","closest","model_errors"))
  S10tag("S35_policy",key,paste("/ n x 100 =",100*b[[key]]/b$n))
 # Original diameter in PDF points, converted to mm and bounded below.
 radius=function(n)pmax(1.2,(2.7+.42*n^.25)*25.4/72)/2
 area=function(x,y,n)grid.circle(X(x),Y(y),r=X(radius(n)),gp=gpar(fill=ink,col=NA))
 cols=c(dark("R"),dark("D"),dark("P"),dark("C"),ink)
 shapes=c(style[c("R","D","P","C"),"shape"],15)
 mark=function(x,y,i)pt(x,y,r=c(2,2,2.3,2.5,2)[i],col=cols[i],shape=shapes[i])
 structure(function(){
  titleF(2,8,"a","Calibration of the probability of correction")
  ln(75,8,83,8,mut,.7,2);txt(85,8,"Perfect calibration",co=mut)
  txt(171,8,"95% block interval",j="right",co=mut)
  mid(3,45,"Observed fraction",rot=90)
  mid(91,77,"Mean predicted probability")
  txt(2,84,"Bin n, low to high",co=mut)
  txt(2,90,"Diameter by fourth root of n   ·   minimum 1.2 mm",co=mut)
  ns=sort(unique(a$n));examples=ns[unique(round(seq(1,length(ns),length.out=3)))]
  for(h in seq_along(examples)){
   x=43+22*h;area(x,90,examples[h]);txt(x+2.5,90,paste("n =",fmt(examples[h])))
  }
  if(anyNA(a))txt(171,89,"* Interval unavailable",j="right",co=mut)
  titleF(2,98,"b","Disagreement at three fixed quotas")
  for(i in 1:5){
   x=c(4,29,77,109,142)[i];mark(x,105,i)
   txt(x+2.5,105,c("Random (R)","Decline-first with random order (D)","Decline-first (P)","Closest-first (C)","Fitted score")[i],co=cols[i])
  }
  mid(3,136,"Disagreement (%)",rot=90);mid(91,165,"Quota group")
  for(j in 1:3){
   x=16+(j-1)*54;w=45
   mid(x+w/2,15,lab[sel[j]],b=T);mid(x+w/2,112,lab[sel[j]],b=T)
   fx=function(t)x+t*w
   fy=scaleF(na.omit(c(1,a$observed_lo,a$observed_hi)),68,-46)
   for(t in seq(0,1,.25)){
    ln(x,fy(t),x+w,fy(t),pale,.5)
    if(j==1)txt(x-2,fy(t),fmt(t,2),j="right",co=mut)
    mid(fx(t),72,fmt(t,2),co=mut)
   }
   ln(x,fy(0),x+w,fy(1),mut,.7,2)
   v=a[a$sample==ids[j],];stopifnot(nrow(v)>0)
   v=v[order(v$n,decreasing=T),];xx=fx(v$predicted)
   ok=complete.cases(v)
   if(any(ok)){
    lo=fy(v$observed_lo[ok]);hi=fy(v$observed_hi[ok]);xx1=xx[ok]
    ln(xx1,lo,xx1,hi,accent,.85)
    for(y in list(lo,hi))ln(xx1-1,y,xx1+1,y,accent,.85)
   }
   grid.circle(X(xx),Y(fy(v$observed)),r=X(radius(v$n)+.19),gp=gpar(fill="white",col=NA))
   area(xx,fy(v$observed),v$n)
   counts=rep("0",7);counts[v$bin+1]=paste0(fmt(v$n),ifelse(ok,"","*"))
   if(sum(nchar(counts))<=27){
    mid(x+w/2,82.8,paste(counts,collapse=" / "),size=6.5,co=mut)
   }else{
    mid(x+w/2,81.2,paste(counts[1:4],collapse=" / "),size=6.5,co=mut)
    mid(x+w/2,84.4,paste(counts[5:7],collapse=" / "),size=6.5,co=mut)
   }
   sy=scaleF(unlist(curves),156,-39)
   xx=x+w*(seq_along(q)-.5)/length(q)
   boxF(xx-3.8,116,7.6,40,wash)
   for(t in ticks(unlist(curves),5)){
    ln(x,sy(t),x+w,sy(t),pale,.5)
    if(j==1)txt(x-2,sy(t),tick(t),j="right",co=mut)
   }
   for(h in 1:3)mid(xx[h],160,paste0(q[h],"%"),co=mut)
   for(i in 1:5)pathF(xx+(i-3)*1.1,sy(curves[[j]][,i]),cols[i],.62,3)
   for(i in 1:5)pt(xx+(i-3)*1.1,sy(curves[[j]][,i]),r=c(1.35,1.45,1.45,1.8,1.45)[i],col=cols[i],shape=shapes[i])
  }
 },height=169)
}

# S12: time profiles above two aligned, zero-referenced comparisons.
figS12=function(){
 ids=id[3:4]
 w=readD("S38_windows","a","sample window end gain gain_lo gain_hi",function(d)d$sample%in%ids)
 w$end=as.Date(w$end);win=sort(unique(w$window))
 stopifnot(length(win)==2,win>0,!anyNA(w$end),!anyDuplicated(w[c("sample","window","end")]),w$gain_lo<=w$gain_hi)
 w=w[order(w$end),];dates=sort(unique(w$end))
 weeks=as.integer(diff(range(dates)))%/%7+min(win)
 S10tag("S38_windows","end",paste(format(w$end[order(as.integer(rownames(w)))],"%Y-%m"),"span plus shortest window =",weeks))
 regions=S10rows(readD("primary","a","sample L regions",function(d)d$sample%in%ids&d$L==4),"sample",ids)
 z=readD("S34_initial_distance","b","sample group lower upper n yield_pp",function(d)d$sample%in%id&d$group=="all","upper")
 s=readD("S34_swaps","c","sample group n yield_pp",function(d)d$sample%in%id&d$group%in%c("in","out"))
 stopifnot(z$n>=0,s$n>=0)
 bands=lapply(id,function(k){
  r=z[z$sample==k,];r=r[order(r$lower),]
  stopifnot(nrow(r)==3,diff(r$lower)>0);near(r$upper[1:2],r$lower[2:3]);r
 })
 for(r in bands)near(r$lower,bands[[1]]$lower)
 swaps=lapply(id,function(k){
  r=S10rows(s[s$sample==k,],"group",c("in","out"));near(r$n[1],r$n[2]);r
 })
 cuts=tick(bands[[1]]$upper[1:2])
 labels=c(paste0("≤ ",cuts[1]),paste(">",cuts[1],"to",cuts[2]),paste(">",cuts[2]))
 shade=c(ink,"#547F90","#90B5C4")
 dot=function(x,y,h)pt(x,y,r=2.1,col=shade[h],shape=c(16,15,17)[h])
 structure(function(){
  titleF(2,8,"a",paste("Rolling reductions in disagreement over",fmt(weeks),"later German weeks"))
  txt(171,8,"95% block interval",j="right",co=mut)
  mid(3,39,"Reduction (pp)",rot=90)
  for(j in 1:2){
   x=16+82*(j-1)
   mid(x+34,15,paste(lab[j+2]," · ",fmt(regions$regions[j]),"states"),b=T)
   fx=function(t)x+68*as.numeric(t-min(dates))/as.numeric(max(dates)-min(dates))
   fy=S10vertical(c(w$gain,w$gain_lo,w$gain_hi),x,68,21,58,5)
   for(layer in 1:2)for(h in 1:2){
    v=w[w$sample==ids[j]&w$window==win[h],]
    stopifnot(nrow(v)>1)
    co=c(ink,"#547F90")[h]
    if(layer==1)band(fx(v$end),fy(v$gain_lo),fy(v$gain_hi),adjustcolor(co,alpha.f=.14))
    else pathF(fx(v$end),fy(v$gain),co,1,h)
   }
   for(t in unique(round(seq(1,length(dates),length.out=5))))
    mid(fx(dates[t]),62,format(dates[t],"%Y-%m"),co=mut)
   ln(14+32*(j-1),68,22+32*(j-1),68,c(ink,"#547F90")[j],1,j)
   txt(24+32*(j-1),68,paste(fmt(win[j]),"weeks"))
  }
  txt(171,68,"Window ending month",j="right",co=mut)
  titleF(2,77,"b","Net corrections by distance at first reading")
  titleF(99,77,"c","Net corrections in exchanged slots")
  for(h in 1:3){
   x=c(4,25,56)[h];dot(x,84,h);txt(x+2.5,84,labels[h])
  }
  txt(94,84,"Band n",j="right",co=mut)
  pt(102,84,"C");txt(104,84,"Added by C",co=dark("C"))
  pt(125,84,"P");txt(127,84,"Removed from P",co=dark("P"))
  txt(171,84,"Slots",j="right",co=mut)
  for(i in seq(2,6,2))boxF(2,88+(i-1)*11,170,11,wash)
  fx=S10axis(z$yield_pp,33,45,88,165)
  gx=S10axis(s$yield_pp,102,50,88,165)
  for(i in 1:7){
   y=93.5+11*(i-1);txt(2,y,lab[i]);v=bands[[i]]
   for(h in 1:3){
    yy=y+(h-2)*3.2
    dot(fx(v$yield_pp[h]),yy,h)
    txt(94,yy,ec(v$n[h]),j="right",co=shade[min(h,2)])
   }
   u=swaps[[i]];xx=gx(u$yield_pp)
   yy=y+if(abs(diff(xx))<2)c(-1.25,1.25) else c(0,0)
   ln(xx[1],yy[1],xx[2],yy[2],"#A7BCC6",1.35)
   for(h in 1:2)pt(xx[h],yy[h],c("C","P")[h],2.35)
   txt(171,y,ec(u$n[1]),j="right",co=mut)
  }
  mid(55,174,"Net corrections per 100 records in the band")
  mid(128,174,"Net corrections per 100 exchanged slots")
 },height=178)
}
