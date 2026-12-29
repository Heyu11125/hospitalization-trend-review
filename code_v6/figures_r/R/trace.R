# Append derived labels to source cells without losing original row numbers.
trace_labels=function(d){
 for(i in unique(d$figure)){
 sel=which(d$figure==i)
 rows=function(src,key)sel[d$source[sel]==paste0(src,".csv")&d$column[sel]==key]
 tag=function(ix,v)d$displayed[ix]<<-v
 if(i==1){
 z=function(k)as.numeric(d$raw_value[rows("panel",k)])
 for(k in c("0","3","R")){
 val=if(10*z(paste0("X",k))<=9*z(paste0("Z",k)))"Decline" else "No decline"
 for(n in c("X","Z"))tag(rows("panel",paste0(n,k)),paste(n,k,val))
 }
 for(k in c("X3","Z3")){
 ix=rows("panel",k)
 tag(ix,paste(d$displayed[ix],"Day 3 detail X - 0.9Z =",fmt(z("X3")-.9*z("Z3"),1)))
 }
 tag(rows("panel","week_end"),"two week ranges and reference dates (week end + age)")
 tag(rows("panel","first_release"),"day 0 and day 3 dates")
 }
 if(i==2){
 for(k in c("correct_fp","correct_fn","n","gain")){
 ix=rows("primary",k);v=as.numeric(d$raw_value[ix])
 tag(ix,if(k=="gain")paste("gain range",paste(range(v),collapse=" to ")) else paste(k,c(rep(sum(v[1:4]),4),v[5:6])))
 }
 ix=rows("S30_paired","fixed_miss")
 tag(ix,paste("recovered",d$raw_value[ix],"withdrawn",as.numeric(d$raw_value[rows("S30_paired","corrected")])-as.numeric(d$raw_value[ix])))
 u=rows("added_fixed_quota_rules","P_err");v=rows("added_fixed_quota_rules","C_err")
 g=paste(ifelse(grepl("sample=(seen|unseen|later_)",d$row_condition[u]),"Germany",sub(".*sample=([^ ]+).*","\\1",d$row_condition[u])),sub(".*budget=","",d$row_condition[u]))
 delta=ave(as.numeric(d$raw_value[v])-as.numeric(d$raw_value[u]),g,FUN=sum)
 for(ix in list(u,v))tag(ix,paste("C-P error count",g,delta,ifelse(abs(delta)<1e-8,"=",ifelse(delta<0,"C","P"))))
 }
 if(i==3){
 for(k in c("relative0","relative3")){
 ix=rows("transitions",k);g=sub(".*sample=","",d$row_condition[ix])
 x=as.numeric(d$raw_value[ix]);ok=complete.cases(as.numeric(d$raw_value[rows("transitions","relative0")]),as.numeric(d$raw_value[rows("transitions","relative3")]))
 tag(ix,ifelse(ok,paste(k,"point and group median",ave(ifelse(ok,x,NA),g,FUN=function(z)median(z,na.rm=T))),"undefined pair"))
 }
 for(k in c("lower_x","same_x","higher_x")){
 ix=rows("revisions",k);tag(ix,paste(k,"count and share (%)",100*as.numeric(d$raw_value[ix])/as.numeric(d$raw_value[rows("revisions","n")])))
 }
 }
 if(i==5){
 ix=rows("plot_net_corrections","net")
 v=as.numeric(d$raw_value[ix])
 tag(ix,paste("net",v,"net C - P =",ec(v[grepl("group=in",d$row_condition[ix])]-v[grepl("group=out",d$row_condition[ix])])))
 }
 if(i==4)for(k in c("R","D","P","C")){
 ix=rows("added_fixed_quota_rules",paste0(k,"_err"))
 tag(ix,paste(k,"disagreement (%)",100*as.numeric(d$raw_value[ix])/as.numeric(d$raw_value[rows("added_fixed_quota_rules","n")])))
 }
 }
 d
}
