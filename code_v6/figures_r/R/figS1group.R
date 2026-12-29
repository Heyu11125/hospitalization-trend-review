S1ci=function(d,k)as.matrix(d[paste0(k,c("","_lo","_hi"))])
S1axis=function(v,x,w,top,bottom,n=4){
 stopifnot(all(is.finite(v)))
 sx=scaleF(v,x,w)
 for(t in ticks(v,n)){
 ln(sx(t),top,sx(t),bottom,if(t==0)mut else pale)
 mid(sx(t),bottom+3.4,tick(t),co=mut)
 }
 sx
}
S1dot=function(sx,y,r,h=1){
 stopifnot(r[2]<=r[3])
 col=c(ink,"#537D8F")[h];u=sx(r[2:3])
 ln(u[1],y,u[2],y,col,1);ln(u,y-.85,u,y+.85,col,.8)
 grid.points(X(sx(r[1])),Y(y),pch=c(21,23)[h],size=X(2),gp=gpar(fill=if(h==1)ink else "white",col=col,lwd=.85))
}
S1week=function(){
 d=readD("S30_weekly","a","stream week_end withdrawn fixed_misses",function(d)d$stream%in%c("covid","influenza"))
 n=one(readD("primary","a","sample regions weeks",function(d)d$sample==id[5]&d$L==4))
 stopifnot(nrow(d)==2*n$weeks,length(unique(d$week_end))==n$weeks,!anyDuplicated(d[1:2]),d$withdrawn>=0,d$fixed_misses>=0)
 list(d=d,n=n)
}
figS1=function(){
 streams=c("covid","influenza","covid_minus_influenza")
 metrics=paste0("balanced_",c("covid","flu","gap"))
 u=readD("S30_paired","abc","stream total_false total_misses corrected fixed_miss misses_among_initial_errors misses_among_initial_errors_lo misses_among_initial_errors_hi misses_among_corrections misses_among_corrections_lo misses_among_corrections_hi",function(d)d$stream%in%streams,c("total_false","total_misses","corrected","fixed_miss"))
 v=readD("S30_composition","bc","metric percent percent_lo percent_hi",function(d)d$L==4&d$metric%in%metrics)
 stopifnot(nrow(u)==3,nrow(v)==3,setequal(u$stream,streams),setequal(v$metric,metrics))
 u=u[match(streams,u$stream),];v=v[match(metrics,v$metric),]
 w=S1week()$d
 nn=cbind(u$total_false,u$total_misses)[1:2,];cc=cbind(u$corrected-u$fixed_miss,u$fixed_miss)[1:2,]
 stopifnot(nn>=cc,cc>=0,nn==floor(nn),cc==floor(cc))
 for(j in 1:2)near(cc[j,],colSums(w[w$stream==streams[j],3:4]))
 rr=list(S1ci(u,"misses_among_initial_errors"),S1ci(u,"misses_among_corrections"),S1ci(v,"percent"))
 ncol=p$symbols
 nr=pmax(1,ceiling(apply(nn,2,max)/ncol));step=min(2.25,100/sum(nr))
 base=39+sum(nr)*step
 structure(function(){
 titleF(2,8,"a","Initial errors by outcome")
 txt(171,8,"Filled symbols show corrections. Open symbols show persistent errors.",j="right",co=mut)
 for(j in 1:2){
 x=5+85*(j-1)
 txt(x,16,lab[c(5,7)[j]],8,T)
 txt(x+79,16,"Corrected / initial",j="right",co=mut)
 for(k in 1:2){
 y=22+if(k==1)0 else nr[1]*step+6
 key=c("false","missed")[k]
 n=nn[j,k];m=cc[j,k];z=seq_len(n)-1
 if(n)grid.points(X(x+z%%ncol*2.22),Y(y+z%/%ncol*step),pch=c(22,24)[k],size=X(min(1.94,step*.93)),gp=gpar(fill=ifelse(z<m,dark(key),"white"),col=dark(key),lwd=.7))
 txt(x+59,y+1,c("False declines","Missed declines")[k],co=dark(key))
 txt(x+59,y+5,paste(fmt(m),"/",fmt(n)))
 }
 }
 txt(3,base-5,"One symbol per initial error. New errors are excluded.",co=mut)
 titleF(2,base,"b","Missed declines (%)")
 titleF(104,base,"c","COVID-19 minus influenza (pp)")
 for(h in 1:2){x=40+29*(h-1);pt(x,base+6,r=2,shape=c(16,5)[h],col=c(ink,"#537D8F")[h]);txt(x+3,base+6,c("US COVID-19","US influenza")[h])}
 txt(171,base+6,"95% block intervals",co=mut,j="right")
 for(k in 1:2){
 sx=S1axis(if(k==1)c(0,100)else unlist(lapply(rr,function(z)z[3,])),c(39,111)[k],c(57,55)[k],base+10,base+37)
 for(i in 1:3){
 y=base+5+9*i
 if(k==1){
 txt(2,y,c("Initial errors","Corrections","Corrections, equal mix")[i])
 for(h in 1:2)S1dot(sx,y+(h-1.5)*3,rr[[i]][h,],h)
 }else S1dot(sx,y,rr[[i]][3,])
 }}
 },height=base+44)
}
figS2=function(){
 a=S1week();d=a$d
 mx=max(1,d$withdrawn,d$fixed_misses);step=ceiling(mx/2)
 structure(function(){
 txt(2,8,paste("Weekly corrections in",a$n$regions,"US states over",a$n$weeks,"weeks"),8,T)
 for(k in 1:2){
 key=c("false","missed")[k];x=84+44*(k-1)
 pt(x,8,key,2.3);txt(x+3,8,c("False declines withdrawn","Missed declines recovered")[k],co=dark(key))
 }
 mid(3,48,"Number of corrections",rot=90)
 for(j in 1:2){
 u=d[d$stream==c("covid","influenza")[j],];u=u[order(u$week_end),]
 x=12+81*(j-1);dx=76/nrow(u);xx=x+dx*(seq_len(nrow(u))-.5)
 mid(x+38,16,lab[c(5,7)[j]],8,T)
 sy=function(v)48-v*13/step
 for(t in (-2:2)*step){ln(x,sy(t),x+76,sy(t),if(!t)ink else pale);txt(x-1,sy(t),abs(t),j="right",co=mut)}
 for(k in 1:2){
 key=c("false","missed")[k];h=sy(if(k==1)u$withdrawn else -u$fixed_misses)
 boxF(xx-.42*dx,pmin(h,48),dx*.84,abs(h-48),dark(key))
 }
 dates=as.Date(u$week_end);month=as.integer(format(dates,"%m"))
 for(m in unique(month))mid(mean(xx[month==m]),78,month.abb[m],6.5,co=mut)
 mid(x+38,84,paste("Week ending in",format(dates[1],"%Y")))
 }
 },height=88)
}
S3heat=function(x,y,w,h,m,cols,div=FALSE,split=FALSE,border=0){
 stopifnot(all(is.finite(m)))
 lim=max(1,ceiling(max(abs(m))))
 gap=if(split)2 else 0;dx=(w-2*gap)/ncol(m);dy=h/nrow(m)
 pal=if(div)colorRampPalette(c(dark("C"),light("C"),"#F7F9FB",light("P"),dark("P")))(201) else colorRampPalette(c("#F2F7FA","#9DC6D2","#164359"))(201)
 for(j in seq_len(ncol(m))){
 u=x+(j-1)*dx+gap*((j-1)%/%3)
 mid(u+dx/2,y-3,cols[j],co=mut)
 for(i in seq_len(nrow(m))){
 v=y+(i-1)*dy;t=m[i,j]
 co=pal[1+round(if(div)100*(1+t/lim) else 200*max(0,t)/lim)]
 boxF(u+.12,v+.12,dx-.24,dy-.24,co)
 mid(u+dx/2,v+dy/2,fmt(t,1),6.8,co=if(sum(col2rgb(co)*c(.3,.59,.11))<145)"white"else ink)
 }
 if(j==border)pathF(u+c(0,dx,dx,0,0),y+c(0,0,h,h,0),ink,1.35)
 }
}
figS3=function(){
 data=lapply(1:2,function(j){
 age=c("reference","age")[j];key=c("gain","near_flag")[j]
 z=readD(c("sensitivity","policy_grid")[j],letters[j],paste("sample threshold n",age,key),function(d)d$sample%in%id[1:6]&d[[age]]!="same")
 z[[age]]=as.numeric(z[[age]])
 z=z[order(match(z$sample,id),z[[age]],z$threshold),]
 stopifnot(nrow(z)==54,!anyDuplicated(z[c(1,2,4)]),length(unique(z[[age]]))==3,length(unique(z$threshold))==3,all(tapply(z$n,z$sample,function(x)length(unique(x))==1)))
 z
 })
 structure(function(){
 for(j in 1:2){
 y=8+68*(j-1);z=data[[j]]
 titleF(2,y,letters[j],c("Day 0 minus day 3 disagreement (pp)","Closest-first (C) minus Decline-first (P) (pp)")[j])
 txt(171,y,c("Positive values favor day 3","Negative favors C     ·     Positive favors P")[j],j="right",co=mut)
 mid(38,y+9,"n",co=mut)
 mid(42+((128-4)/6)+0:2*((128-4)/3+2),y+5,paste("Day",unique(z[[4]])))
 ix=which(z[[4]][1:9]==p$age&z$threshold[1:9]==p$threshold);stopifnot(length(ix)==1)
 S3heat(42,y+13,128,45,matrix(z[[5]],6,byrow=T),paste0(z$threshold[1:9],"%"),j==2,T,ix)
 yy=y+13+7.5*(1:6-.5);txt(2,yy,lab[1:6]);txt(40,yy,fmt(z$n[seq(1,54,9)]),j="right",co=mut)
 }
 txt(2,140,"Outlined column: primary setting. In b, slots equal the number of initial declines at each threshold.",co=mut)
 },height=144)
}
figS7=function(){
 a=readD("primary","a","sample L current current_lo current_hi previous previous_lo previous_hi",function(d)d$L==4&d$sample%in%id[1:6])
 b=readD("weekday","b","sample n original original_lo original_hi aligned aligned_lo aligned_hi",function(d)d$sample%in%id[1:6])
 days=c("Mon","Tue","Wed","Thu","Fri","Sat","Sun")
 w=readD("week_endings","cd","sample weekday gain near_flag",function(d)d$sample%in%id[1:6]&d$weekday%in%days)
 stopifnot(nrow(a)==6,nrow(b)==6,setequal(a$sample,id[1:6]),setequal(b$sample,id[1:6]),nrow(w)==42,!anyDuplicated(w[1:2]))
 w=w[order(match(w$sample,id),match(w$weekday,days)),]
 structure(function(){
 yy=20+8*(1:6)
 txt(2,yy,lab[1:6]);txt(2,111+8*(1:6),lab[1:6])
 for(j in 1:2){
 d=if(j==1)a else b
 d=d[match(id[1:6],d$sample),]
 x=if(j==1)36 else 115
 titleF(if(j==1)2 else 96,8,letters[j],c("Contributions to gain (pp)","Gain on eligible schedules (pp)")[j])
 sx=S1axis(unlist(d[3:8]),x,55,24,72)
 for(h in 1:2){
 u=x+(h-1)*28
 pt(u,16,r=2,shape=c(16,5)[h],col=c(ink,"#537D8F")[h])
 txt(u+3,16,c("Current week","Previous week","First pair","Tuesday–Friday")[(j-1)*2+h])
 for(i in 1:6)S1dot(sx,yy[i]+(h-1.5)*3,unlist(d[i,3:5+(h-1)*3]),h)
 }
 if(j==2){mid(101,20,"n",co=mut);txt(104,yy,fmt(d$n),j="right",co=mut)}
 x=34+70*(j-1)
 titleF(x,88,letters[j+2],c("Gain by week ending (pp)","C minus P by week ending (pp)")[j])
 txt(x,95,c("Positive values favor day 3","Negative values favor C")[j],co=mut)
 S3heat(x,115,67,48,matrix(w[[j+2]],6,byrow=T),days,j==2)
 }
 txt(2,16,"95% block intervals",co=mut)
 txt(2,104,"Each column represents the weekday on which the reporting week ends. Panel d uses one slot per initial decline.",co=mut)
 },height=167)
}
