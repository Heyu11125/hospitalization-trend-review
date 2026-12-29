# Return rows in the specified plotting order, requiring a bijection.
S14order=function(d,key,want){
 stopifnot(!anyDuplicated(key),setequal(key,want))
 d[match(want,key),,drop=FALSE]
}
S14axis=function(v,x,w,top,bottom,absolute=FALSE,include0=TRUE){
 a=range(if(include0)0,v)
 stopifnot(all(is.finite(a)))
 if(diff(a)==0)a=a+c(-1,1)
 t=pretty(a,4)
 bounds=if(absolute)a else range(t)
 if(absolute)t=t[t>=a[1]&t<=a[2]]
 f=function(z)x+w*(z-bounds[1])/diff(bounds)
 for(i in seq_along(t)){
  u=f(t[i])
  ln(u,if(absolute&&t[i]!=0)bottom-1 else top,u,bottom,if(t[i]==0)mut else pale,if(t[i]==0).85 else .45)
  mid(u,bottom+3,tick(if(absolute)abs(t) else t)[i],co=mut)
 }
 f
}
S14ci=function(f,y,v,lo,hi,col,shape=16,lt=1){
 ln(f(lo),y,f(hi),y,col,.95,lt)
 for(u in f(c(lo,hi)))ln(u,y-.8,u,y+.8,col,.75)
 pt(f(v),y,r=2.1,col=col,shape=shape)
}
S14derived=function(panel,source,condition,formula,raw,value){
 logs[[length(logs)+1]]<<-data.frame(figure=fig,panel=panel,displayed=paste(formula,"=",value),
  source=paste0(source,".csv"),row_condition=condition,column=formula,raw_value=raw)
}
figS14=function(){
 methods=c("raw","fixed","rolling","base","delphi")
 days=c(p$first_day,p$recheck_day)
 models=lapply(3:4,function(i){
  d=readD("models",letters[i-2],"sample day method fp fn errors n",
   function(d)d$sample==id[i]&d$method%in%methods&d$day%in%days)
  stopifnot(length(unique(d$n))==1,d$n>0,d$fp>=0,d$fn>=0,d$fp+d$fn==d$errors,d$errors<=d$n)
  S14order(d,paste(d$method,d$day),paste(rep(methods,each=2),days))
 })
 m=c("first","same_day","third","ensemble")
 z=readD("S25_hub","c","subset method weeks n risk risk_lo risk_hi",function(d)d$subset=="all"&d$method%in%m)
 z=S14order(z,z$method,m)
 calendar=seq(as.Date(p$hub_start),as.Date(p$hub_end),by="day")
 ns=sum(as.POSIXlt(calendar)$wday==0)
 stopifnot(length(unique(z$weeks))==1,z$weeks>0,z$weeks<=ns,z$n>0,length(unique(z$n))==1,z$risk_lo<=z$risk_hi)
 u=readD("S29_results","d","sample subset method k n fp_change fn_change",
  function(d)d$sample%in%id[3:6]&d$subset=="matched"&d$method=="rolling"&d$k==3)
 u=S14order(u,u$sample,id[3:6])
 stopifnot(u$n>0,abs(u$fp_change)<=u$n,abs(u$fn_change)<=u$n)
 S14derived("c","parameters","record=1","Sundays from hub_start through hub_end",paste(p$hub_start,p$hub_end),ns)
 delta=100*cbind(u$fp_change,u$fn_change)/u$n
 for(k in c("fp_change","fn_change"))
  S14derived("d","S29_results",paste(u$sample,"matched rolling k=3"),paste("100 *",k,"/ n"),paste(u[[k]],u$n),100*u[[k]]/u$n)
 structure(function(){
  keys=c("false","missed")
  for(j in 1:2){
   x=1+(j-1)*87
   d=models[[j]]
   titleF(x,8,letters[j],paste0(lab[j+2],"   ·   n = ",fmt(d$n[1])))
   for(k in 1:2){
    xx=x+5+(k-1)*39
    boxF(xx,12,3,2.6,light(keys[k]))
    boxF(xx+3.4,12,3,2.6,dark(keys[k]))
    txt(xx+8,13.3,c("False decline","Missed decline")[k],co=dark(keys[k]))
   }
   v=100*cbind(-d$fp,d$fn)/d$n
   pad=max(0,max(nchar(ec(c(d$fp,d$fn))))-3)*1.5
   f=S14axis(v,x+24+pad,53-2*pad,17,72,TRUE)
   for(h in 1:5){
    y=22.5+(h-1)*11
    txt(x,y,c("Raw","Fixed ratio","Rolling ratio","Baseline","Delphi-RF")[h])
    for(l in 1:2)for(k in 1:2){
     i=2*h-2+l
     yy=y+(l-1.5)*4
     end=f(v[i,k])
     co=if(l==1)light(keys[k]) else dark(keys[k])
     boxF(min(end,f(0)),yy-1.7,abs(end-f(0)),3.4,co)
     txt(end+if(k==1)-.9 else .9,yy,ec(if(k==1)d$fp[i] else d$fn[i]),j=if(k==1)"right" else "left",co=dark(keys[k]))
    }
   }
   mid(x+50,80,"Errors per 100 state-weeks")
  }
  boxF(49,85,4,2.6,pale);txt(55,86.3,"Day 0 (upper)")
  boxF(95,85,4,2.6,mut);txt(101,86.3,"Day 3 (lower)")
  titleF(1,94,"c","Earlier German ensemble")
  txt(5,99.0,paste(p$hub_start,"to",p$hub_end,"  · ",z$weeks[1],"of",ns,"Sundays"),co=mut)
  txt(5,104.0,paste0("95% block intervals   ·   n = ",fmt(z$n[1])),co=mut)
  titleF(88,94,"d","Day 3 error rates   ·   rolling ratio minus raw")
  txt(92,99.0,"Positive values indicate more errors",co=mut)
  for(k in 1:2){
   x=93+34*(k-1)
   pt(x,104.0,keys[k]);txt(x+3,104.0,c("False decline","Missed decline")[k],co=dark(keys[k]))
  }
  f=S14axis(c(z$risk,z$risk_lo,z$risk_hi),22,59,108.0,146.0)
  g=S14axis(delta,127,42,108.0,146.0)
  for(i in 1:4){
   y=112.75+(i-1)*9.5
   txt(2,y,c("Day 0","Same day","Day 3","Ensemble")[i])
   S14ci(f,y,z$risk[i],z$risk_lo[i],z$risk_hi[i],accent)
   txt(89,y-1.7,lab[i+2]);txt(89,y+1.7,paste("n =",fmt(u$n[i])),co=mut)
   for(k in 1:2)pt(g(delta[i,k]),y+(k-1.5)*3,keys[k],2.3)
  }
  mid(51,154.0,"Disagreement (%)");mid(148,154.0,"Change (pp)")
 },height=158.0)
}

figS15=function(){
 kinds=c("next_week","disjoint_week","adult_ICU_census")
 labels=c("Next week","Separate weeks","Adult intensive care")
 r=readD("primary","a","sample L day0_pct day3_pct n declines",function(d)d$L==4&d$sample%in%id[1:6])
 r=S14order(r,r$sample,id[1:6])[3,]
 stopifnot(r$n>0,r$declines>=0,r$declines<=r$n)
 ix=rep(1:6,c(3,3,3,3,2,2))
 jx=sequence(c(3,3,3,3,2,2))
 want=paste(id[ix],kinds[jx])
 z=readD("S21_anchors","abc","sample endpoint n agreement_0 agreement_3 always_negative_agree agreement_change agreement_change_lo agreement_change_hi ppv_change ppv_change_lo ppv_change_hi",
  function(d)paste(d$sample,d$endpoint)%in%want)
 z=S14order(z,paste(z$sample,z$endpoint),want)
 stopifnot(z$n>0,z$always_negative_agree>=0,z$always_negative_agree<=z$n,
  z$agreement_change_lo<=z$agreement_change_hi,z$ppv_change_lo<=z$ppv_change_hi)
 h=z[ix==3,]
 v=rbind(c(100-r$day0_pct,100-r$day3_pct,100*(1-r$declines/r$n)),
  cbind(h$agreement_0,h$agreement_3,100*h$always_negative_agree/h$n))
 stopifnot(v>=0,v<=100)
 S14derived("a","primary",paste(r$sample,"L=4"),"100 * (1 - declines / n)",paste(r$declines,r$n),v[1,3])
 S14derived("a","S21_anchors",paste(h$sample,h$endpoint),"100 * always_negative_agree / n",paste(h$always_negative_agree,h$n),v[-1,3])
 structure(function(){
  titleF(1,8,"a",paste("Agreement   ·  ",lab[3]))
  marker=function(x,y,k){
   if(k==1)boxF(x-.7,y-.7,1.4,1.4,"white")
   pt(x,y,r=2.35,col=c(mut,ink,accent)[k],shape=c(0,16,4)[k])
  }
  for(k in 1:3){
   x=c(85,104,123)[k]
   marker(x,8,k);txt(x+3,8,c("Day 0","Day 3","Always no decline")[k])
  }
  f=S14axis(v,47,122,13,49,include0=FALSE)
  for(i in 1:4){
   y=17.5+9*(i-1)
   txt(2,y,c("Mature reference",labels)[i])
   txt(43,y,paste("n =",fmt(c(r$n,h$n)[i])),j="right",co=mut)
   x=f(v[i,])
   dy=if(abs(x[1]-x[2])<2.3)1.1 else 0
   ln(x[1],y-.65-dy,x[2],y-.65+dy,accent,1.2)
   marker(x[1],y-.65-dy,1);marker(x[2],y-.65+dy,2);marker(x[3],y+2.15,3)
  }
  mid(108,57,"Agreement (%)")
  cols=c(ink,auxiliary[["separate"]],"#50788C");sh=c(16,5,17)
  for(k in 1:3){
   x=c(5,39,79)[k]
   pt(x,64,r=2.1,col=cols[k],shape=sh[k]);txt(x+3,64,labels[k])
  }
  txt(171,64,"95% four-week block intervals",j="right",co=mut)
  for(i in 1:6){
   y=81+11*(i-1)
   if(i%%2==1)boxF(1,y-5.5,171,11)
   txt(2,y,lab[i])
  }
  for(j in 1:2){
   x=c(34,106)[j]
   titleF(x-3,71,letters[j+1],c("Agreement   ·   all eligible pairs","PPV   ·   declared declines at each reading")[j])
   key=c("agreement_change","ppv_change")[j]
   a=z[[key]];lo=z[[paste0(key,"_lo")]];hi=z[[paste0(key,"_hi")]]
   g=S14axis(c(a,lo,hi),x,63,75.5,141.5)
   for(i in seq_along(ix)){
    k=jx[i];y=81+11*(ix[i]-1)+3*(k-if(ix[i]<=4)2 else 1.5)
    S14ci(g,y,a[i],lo[i],hi[i],cols[k],sh[k],if(k==2)2 else 1)
   }
   mid(x+31.5,150,"Day 3 minus day 0 (pp)")
  }
 },height=154)
}
