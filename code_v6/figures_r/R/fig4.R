fig4=function(){
 a=quota("a-g")
 rules=c("R","D","C","P")
 e=lapply(a,function(d)100*as.matrix(d[paste0(rules,"_err")])/d$n)
 lim=unlist(e);delta=unlist(lapply(a,function(d)c(d$C_P,d$C_P_hi,d$C_P_lo)))
 function(){
 span=max(abs(delta),.01)
 for(i in 1:7){
 x=14+40.5*((i-1)%%4);y=9+80*((i-1)%/%4)
 if(i%in%c(1,5)){mid(2.5,y+21,"Disagreement (%)",rot=90);mid(2.5,y+53,"C − P (pp)",rot=90)}
 titleF(x-6,y,letters[i],lab[i])
 d=a[[i]];xx=x+.35*d$budget;h=d$budget%in%q
 top=max(e[[i]],.01)*1.06
 sy=scaleF(top,y+37,-31);dy=scaleF(c(-span,span),y+64,-21)
 for(v in ticks(top,3)){ln(x,sy(v),x+35,sy(v));txt(x-1,sy(v),tick(v),j="right",co=mut)}
 for(t in signif(c(-span*.58,0,span*.58),1)){
 if(t==0)ln(x,dy(0),x+35,dy(0),mut,.8)
 txt(x-1,dy(t),tick(t),j="right",co=mut)
 }
 ln(xx[h],y+5,xx[h],y+37,"#B9C9CE",.6);ln(xx[h],y+43,xx[h],y+64,"#B9C9CE",.6)
 z=sy(e[[i]])
 for(j in 1:20){
 ix=j:(j+1);v=d$C_P[ix];u=xx[ix];b=z[ix,3];c0=z[ix,4]
 fill=function(t)light(if(t<0)"C"else "P")
 if(prod(v)<0){
 f=v[1]/(v[1]-v[2]);m=u[1]+diff(u)*f;n=b[1]+diff(b)*f
 for(k in 1:2)poly(c(u[k],m,u[k]),c(b[k],n,c0[k]),fill(v[k]))
 }else band(u,b,c0,fill(sum(v)))
 }
 for(k in c(1,2,4,3)){
 key=rules[k]
 pathF(xx,z[,k],dark(key),c(.7,.75,1.25,1.35)[k],c(3,2,2,1)[k])
 pt(xx,z[,k],key,ifelse(h,if(k==3)2.95 else 2.35,if(k==3)1.85 else 1.45))
 }
 band(xx,dy(d$C_P_lo),dy(d$C_P_hi),"#CCDCE499")
 ln(xx,dy(d$C_P_lo),xx,dy(d$C_P_hi),"#8197A3",.52)
 pathF(xx,dy(d$C_P),ink,.95);pt(xx,dy(d$C_P),r=ifelse(h,2.55,1.45))
 mid(x+17.5,y+40.5,"Favors P",co=dark("P"))
 mid(x+17.5,y+67,"Favors C",co=dark("C"))
 mid(x+.35*c(0,q,100),y+71,c(0,q,100),co=mut)
 }
 mid(86,167,"Quota (% of reports)")
 x=135;y=89
 txt(x,y,"Disagreement (%)",8,T)
 for(k in 1:4){
 u=y+7*k;key=c("P","C","D","R")[k]
 ln(x,u,x+7,u,dark(key),if(k<3)1.4 else .8,c(1,2,2,3)[k]);pt(x+3.5,u,key,2.3)
 txt(x+9,u,c("Decline-first (P)","Closest-first (C)","Decline-first with","Random (R)")[k])
 if(k==3)txt(x+9,u+3.1,"random order (D)")
 }
 txt(x,y+35,"Fill marks fewer errors")
 for(k in 1:2){key=c("P","C")[k];boxF(x+19*(k-1),y+38,5,3,light(key));txt(x+6+19*(k-1),y+39.5,paste(key,"lower"))}
 txt(x,y+48,"C − P (pp)",8,T)
 boxF(x,y+52,7,3,"#DCE7EC");ln(x,y+53.5,x+7,y+53.5,ink)
 txt(x+9,y+53.5,"95% block interval")
 txt(x,y+61,"Quota (% of reports)",8,T)
 txt(x,y+67,"Larger points at 25%, 50%")
 txt(x,y+70.5,"and 75% of reports.")
 }
}
