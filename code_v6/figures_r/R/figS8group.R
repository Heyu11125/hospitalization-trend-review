S8order=function(d,key,values){
 stopifnot(nrow(d)==length(values),setequal(d[[key]],values))
 d[match(values,d[[key]]),,drop=FALSE]
}
S8primary=function(cols)S8order(readD("primary","a",paste("sample L",cols),
 function(d)d$sample%in%id[1:6]&d$L==4),"sample",id[1:6])
S8tag=function(src,key,sel,label){
 for(i in seq_along(logs)){
  z=logs[[i]]
  if(z$figure[1]==fig && z$source[1]%in%paste0(src,c(".csv",".csv.gz")) && z$column[1]==key){
   ix=if(is.function(sel))sel(z) else sel
   logs[[i]]$displayed[ix]<<-paste(z$displayed[ix],label)
  }
 }
}
figS8=function(){
 pr=S8primary("weeks regions n gain")
 wk=p$week_first:p$week_last
 tr=readD("transitions","a","sample region week_end iso_week transition gain",
  function(d)d$sample%in%id[c(1,3)]&d$iso_week%in%wk)
 yr=as.integer(substr(tr$week_end,1,4));years=sort(unique(yr))
 stopifnot(length(years)==3,!anyNA(yr))
 s=readD("season","b","sample year n day0 day3 gain gain_lo gain_hi",
  function(d)d$sample%in%id[1:4]&d$year%in%years)
 stopifnot(nrow(s)==6,abs(100*(s$day0-s$day3)/s$n-s$gain)<.001,s$gain_lo<=s$gain_hi)
 lines=lapply(1:2,function(i)S8order(s[s$sample%in%id[c(i,i+2)],],"year",years))
 abb=strsplit("SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH"," ")[[1]]
 states=sort(unique(as.integer(tr$region)))
 stopifnot(length(states)==pr$regions[1],states%in%seq_along(abb))
 code=c(stable_correct=1,correct_fp=2,correct_fn=2,stable_fp=3,stable_fn=3,new_fp=4,new_fn=4)
 tiles=lapply(1:3,function(i){
  ix=yr==years[i];u=tr[ix,];v=code[u$transition];r=lines[[1]][i,]
  row=match(as.integer(u$region),states);col=match(u$iso_week,wk)
  stopifnot(!anyNA(v),!anyDuplicated(data.frame(row,col)),length(v)==length(states)*length(wk),
   u$gain==c(0,1,0,-1)[v],r$n==length(v),r$day0==sum(v%in%c(2,3)),r$day3==sum(v%in%c(3,4)))
  label=paste(years[i]," · ",fmt(sum(v==2)),"corrected,",fmt(sum(v==4)),"new")
  S8tag("transitions","gain",ix,label)
  list(row=row,col=col,v=v,label=label)
 })
 strata=c("0","1–9","10–29","30–49","50+")
 sz=S8order(readD("size","c","sample stratum n gain gain_lo gain_hi",
  function(d)d$sample==id[3]&d$stratum%in%strata),"stratum",strata)
 stopifnot(sum(sz$n)==pr$n[3],sz$gain_lo<=sz$gain_hi)
 terms=c("opportunity","fraction","new_errors")
 per=readD("period","d","sample term pp",function(d)d$sample==id[1]&d$term%in%terms)
 S8tag("period","pp",TRUE,paste(per$term,"change",fmt(-per$pp,2)))
 val=c(pr$gain[1],-S8order(per,"term",terms)$pp,pr$gain[3])
 base=c(0,cumsum(val[1:3]),0);top=base+val
 stopifnot(abs(top[4]-top[5])<.0001)
 later=paste0(years[2],"–",years[3])
 structure(function(){
  titleF(1,8,"a","German development states by calendar week")
  fill=c("#E7EEF1","#759FAB",ink,"white")
  tile=function(x,y,w,h,v){
   boxF(x,y,w,h,fill[v])
   j=v==4
   if(any(j))grid.rect(X(x[j]+w/2),Y(y[j]+h/2),X(w-.22),X(h-.22),
    gp=gpar(fill=NA,col=ink,lwd=.95))
  }
  for(j in 1:4){
   x=c(72,99,123,150)[j];tile(x,6.8,2.6,2.4,j)
   txt(x+3.7,8,c("Correct twice","Corrected","Wrong twice","New error")[j])
  }
  txt(7,16+(seq_along(states)-.5)*2.8,abb[states],j="right",co=mut)
  for(i in 1:3){
   x=9+55*(i-1);u=tiles[[i]];w=52/length(wk)
   mid(x+26,13,u$label)
   tile(x+w*(u$col-1),16+2.8*(u$row-1),w-.13,2.65,u$v)
   k=c(1,seq(5,length(wk),5));mid(x+w*(k-.5),52.5,wk[k],co=mut)
  }
  titleF(1,59,"b",paste0("Gain in weeks ",min(wk),"–",max(wk)," (pp)"))
  titleF(84,59,"c","Gain by initial previous-week count (pp)")
  txt(88,65,paste(later,"development  · ",pr$weeks[3],"weeks"),co=mut)
  axisY=function(d,x,w,b,h){
   f=scaleF(d,b,-h);t=ticks(d)
   ln(x,f(t),x+w,f(t),ifelse(t==0,mut,pale))
   txt(x-1.5,f(t),tick(t),j="right",co=mut)
   f
  }
  plotCI=function(d,x,f,i){
   co=c(accent,ink)[i];a=f(d$gain_lo);b=f(d$gain_hi)
   if(length(x)==3)pathF(x,f(d$gain),co,1,c(1,2)[i])
   ln(x,a,x,b,co,.85)
   for(y in list(a,b))ln(x-1,y,x+1,y,co,.85)
   pt(x,f(d$gain),r=2.1,col=co,shape=c(16,5)[i])
  }
  f=axisY(unlist(s[c("gain_lo","gain","gain_hi")]),11,67,100,30)
  x=c(16,44.5,73)
  for(i in 1:2){
   a=c(11,48)[i];co=c(accent,ink)[i]
   ln(a,65,a+7,65,co,1,i);pt(a+3.5,65,r=2.1,col=co,shape=c(16,5)[i])
   txt(a+9,65,paste(c("Development","Held out")[i],paste0("(",pr$regions[i],")")))
   plotCI(lines[[i]],x+c(-1.4,1.4)[i],f,i)
  }
  mid(x,104,years,co=mut)
  f=axisY(unlist(sz[c("gain_lo","gain","gain_hi")]),95,76,100,30)
  x=seq(102,164,length.out=5);plotCI(sz,x,f,1)
  mid(x,104,strata);mid(x,108,paste0("n = ",fmt(sz$n)),co=mut)
  txt(11,108,"95% four-week block intervals in b and c",co=mut)
  titleF(1,115,"d",paste("Change in development gain (pp)  · ",later,"minus",years[1]))
  f=axisY(c(base,top),11,2,146,23)
  x=seq(27,155,32)
  ln(x[1:4]+10,f(top[1:4]),x[2:5]-10,f(top[1:4]),mut,.55,2)
  boxF(x-10,f(pmax(base,top)),20,abs(f(base)-f(top)),c(accent,ifelse(val[2:4]<0,"#A9C4CC",ink),accent))
  mid(x,f(pmax(base,top))-2.6,paste0(ifelse(1:5%in%2:4&val>0,"+",""),fmt(val,2)))
  mid(x,151,c(years[1],"Initial false declines","Fraction corrected","New errors",later))
 },height=155)
}

figS9=function(){
 r=S8primary("fp0 fn0 correct_fp correct_fn new_fp new_fn fp3 fn3 day0 day3 n")[5,]
 keys=c("flag_all","flag_random","near_flag")
 cols=paste("sample L budget initial all n random flag near random_fp random_fn flag_fp flag_fn near_fp near_fn",
  paste(as.vector(outer(keys,c("","_lo","_hi"),paste0)),collapse=" "))
 d=S8order(readD("allocation","bcde",cols,
  function(d)d$budget=="observed"&d$L==4&d$sample%in%id[1:6]),"sample",id[1:6])
 u=d[5,]
 pair=one(readD("S30_paired","a","stream total_false total_misses corrected fixed_miss",function(d)d$stream=="covid"))
 stopifnot(r$day0==r$fp0+r$fn0,r$day0==u$initial,r$day3==r$fp3+r$fn3,r$day3==u$all,r$n==u$n,
  pair$total_false==r$fp0,pair$total_misses==r$fn0,pair$corrected==r$correct_fp+r$correct_fn,pair$fixed_miss==r$correct_fn)
 flow=rbind(c(r$fp0,-r$correct_fp,r$fp0-r$correct_fp,r$new_fp,r$fp3),
            c(r$fn0,-r$correct_fn,r$fn0-r$correct_fn,r$new_fn,r$fn3))
 stopifnot(flow[,3]+flow[,4]==flow[,5],flow[,-2]>=0,flow[,2]<=0)
 stages=c("Day 0","Corrected","Persisting","New errors","Day 3")
 signed=function(x)paste0(ifelse(seq_along(x)==4,"+",""),ec(x))
 for(k in c("fp0","fn0","correct_fp","correct_fn","new_fp","new_fn","fp3","fn3"))
  S8tag("primary",k,function(z)grepl(paste0("sample=",id[5],"( |$)"),z$row_condition),
   paste(paste(stages,signed(flow[1,]),signed(flow[2,]),signed(colSums(flow))),collapse=" | "))
 fp=c(r$fp0,u$random_fp,u$flag_fp,u$near_fp,r$fp3)
 fn=c(r$fn0,u$random_fn,u$flag_fn,u$near_fn,r$fn3)
 total=c(u$initial,u$random,u$flag,u$near,u$all);near(fp+fn,total)
 stopifnot(fp>=0,fn>=0,d$n>0)
 for(k in keys)stopifnot(d[[paste0(k,"_lo")]]<=d[[paste0(k,"_hi")]])
 lim=max(abs(unlist(d[grep("^(flag_all|flag_random|near_flag)",names(d))])))
 if(lim==0)lim=1
 structure(function(){
  titleF(1,8,"a",paste(lab[5],"errors from day 0 to day 3"))
  fill=c(light("false"),light("missed"));edge=c(dark("false"),dark("missed"))
  bar=function(x,y,w,h,i){
   boxF(x,y,w,h,fill[i])
   if(i==2)for(j in seq_along(x)){
    z=seq(.95,w[j]+h[j],by=1.45)
    ln(x[j]+pmax(0,z-h[j]),y[j]+pmin(z,h[j]),x[j]+pmin(w[j],z),y[j]+pmax(z-w[j],0),edge[i],.42)
   }
  }
  for(i in 1:2){
   a=c(113,143)[i];bar(a,6.6,5,2.8,i);txt(a+6.5,8,c("False decline","Missed decline")[i])
  }
  x=seq(26,154,32)
  f=scaleF(flow[,-2],47,-30)
  for(t in ticks(flow[,-2])){
   txt(9,f(t),tick(t),j="right",co=mut);ln(10,f(t),12,f(t),mut)
  }
  for(i in 1:2){
   v=flow[i,];base=c(0,v[1],0,v[3],0);top=base+v
   a=x+c(-5.4,5.4)[i];y=f(pmax(base,top))
   bar(a-4.8,y,rep(9.6,5),abs(f(top)-f(base)),i)
   ln(a-4.8,y,a+4.8,y,edge[i],.8)
   mid(a,y-2.5,signed(v),co=edge[i])
  }
  ln(13,47,168,47,mut)
  mid(x,51,stages);mid(x,55.5,signed(colSums(flow)),co=mut);txt(1,55.5,"Total",co=mut)
  for(a in x[-5])arr(a+10,51,a+21,51)
  titleF(1,63,"b",paste(lab[5],"errors by recheck rule"))
  txt(172,63,"False / missed = total",j="right",co=mut)
  y=seq(69,101,8);x=36
  labels=paste(ec(fp),"/",ec(fn),"=",ec(total))
  width=max(vapply(labels,function(z)convertWidth(grobWidth(textGrob(z,gp=gpar(fontfamily="Arial",fontsize=7))),"mm",valueOnly=TRUE),numeric(1)))
  stopifnot(width<80)
  g=scaleF(total,0,133-width)
  txt(1,y,c("No recheck","Random (R)","Decline-first (P)","Closest-first (C)","All reports"))
  bar(rep(x,5),y-2.3,g(fp),rep(4.6,5),1)
  bar(x+g(fp),y-2.3,g(fn),rep(4.6,5),2)
  txt(x+g(total)+2,y,labels)
  t=ticks(total,5);mid(x+g(t),107,tick(t),co=mut)
  for(j in 1:3){
   a=35+(j-1)*46;k=keys[j]
   titleF(a,115,letters[j+2],c("P minus all reports","P minus R","C minus P")[j])
   mid(a+20,120,if(j==1)"Different workloads" else "Same slots",co=mut)
   yy=seq(127,167,8)
   if(j==1)txt(1,yy,lab[1:6])
   g=scaleF(c(-lim,lim),a+1,38)
   ln(g(0),123.5,g(0),170.5,mut,.8)
   lo=g(d[[paste0(k,"_lo")]]);hi=g(d[[paste0(k,"_hi")]])
   rule=if(j==3)"C" else "P"
   ln(lo,yy,hi,yy,dark(rule),.9)
   for(z in list(lo,hi))ln(z,yy-.9,z,yy+.9,dark(rule),.9)
   pt(g(d[[k]]),yy,rule,r=2.2)
   t=ticks(c(-lim,lim),3);mid(g(t),174,tick(t),co=mut)
  }
  mid(87,181,"Error difference per 100 region-weeks  ·  Paired 95% block intervals  ·  Negative values favor the first rule")
 },height=185)
}
