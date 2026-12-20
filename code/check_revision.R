# Separate base-R reconstruction from the portable panels. No network or Python calls.
args=commandArgs(trailingOnly=TRUE)
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
setwd(args[1]); out=list()
readx=function(f) read.csv(f,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding='UTF-8',colClasses=c(region='character'))
tablex=function(n)read.csv(paste0("tables/",n,".csv"),check.names=FALSE)
ck=function(n,a,b,tol=1e-7){
  a=as.numeric(a);b=as.numeric(b)
  stopifnot(length(a)==length(b),length(a)>0,identical(is.na(a),is.na(b)))
  err=max(c(abs(a-b),0),na.rm=TRUE)
  if(err>tol)stop(paste(n,err))
  out[[length(out)+1L]]<<-data.frame(check=n,comparisons=length(a),max_abs=err)
}
sorter=function(x)x[order(x$week_end,x$region),]
d=function(x,z,h=10)as.integer(z>0&100*x<=(100-h)*z)
f=readx('data/panel.csv')
flu=readx('data/revision/flu_daily.csv');flu$sample='HHS_flu_2022'
labels=c('seen','unseen','later_seen','later_unseen','HHS2022','CH21all','HHS_flu_2022')
dat=function(tag)sorter(if(tag=='HHS_flu_2022')flu else f[f$sample==tag,])
wts=as.matrix(read.csv(file.path(args[2],"HHS2022_4.csv")))
wc=readx("data/week_endings.csv")
wf=readx("data/revision/flu_endings.csv")
ct=tablex('S32_endings')
for(i in 0:6){
    co=sorter(subset(wc,sample=='HHS2022'&wd==i)); fl=sorter(subset(wf,wd==i))
    stopifnot(nrow(co)==2550,all(co$region==fl$region),all(co$first_release==fl$first_release),all(co$end==fl$end))
    for(h0 in c(5,10,15)){
        comp=function(y,a,b){
            cc=(a!=y&b==y)
            m=tapply(y*cc,co$week_end,sum)
            n=tapply(cc,co$week_end,sum)
            share=100*as.vector(wts[,-1]%*%m)/as.vector(wts[,-1]%*%n)
            list(gain=100*mean((a!=y)-(b!=y)),share=c(100*sum(m)/sum(n),share))
        }
        x=with(co,comp(d(xr,zr,h0),d(x,z,h0),d(xb,zb,h0)))
        y=with(fl,comp(d(XR,ZR,h0),d(X0,Z0,h0),d(X3,Z3,h0)))
        q=subset(ct,weekday==c("Mon","Tue","Wed","Thu","Fri","Sat","Sun")[i+1]&h==h0&L==4&draws=='original')
        u=x$share-y$share
        ck('S32 paired calendar effects and limits',c(x$gain,y$gain,u[1],quantile(u[-1],c(.025,.975))),c(q$covid_net,q$flu_net,q$gap_share,q$gap_share_lo,q$gap_share_hi))
    }
}
snap=readx("data/revision/later_readings.csv")
late=tablex('S33_references');daily=tablex('S33_daily');sched=tablex('S32_shift')
for(tag in labels){
    h=dat(tag)
    y=d(h$XR,h$ZR);a=d(h$X0,h$Z0);b=d(h$X3,h$Z3)
    err=sapply(0:7,function(k)d(h[[paste0("X",k)]],h[[paste0("Z",k)]])!=y)
    ck('S33 daily counts',colSums(err),daily$errors[daily$sample==tag])
    if(tag %in% labels[c(5,7)]) {
        v=tapply(err[,1]-err[,4],h$week_end,sum)
        for(k in 0:4){
            u=tapply(err[,k+1]-err[,k+4],h$week_end,sum)
            q=subset(sched,sample==tag&start==k&L==4)
            bdiff=wts%*%(v-u)/26
            ck('S32 starting day',c(sum(u)/26,sum(v-u)/26,quantile(bdiff,c(.025,.975))),c(q$net,q$loss_of_gain,q$loss_of_gain_lo,q$loss_of_gain_hi))
        }
    }
    if(tag==labels[7])next
    z=sorter(snap[snap$sample==tag,])
    stopifnot(all(h$region==z$region),all(h$week_end==z$week_end))
    for(ag in c('60','90','120','180','last')){
        r=d(z[[paste0('X',ag)]],z[[paste0('Z',ag)]])
        ok=complete.cases(z[,paste0(c('X','Z'),ag)])
        q=subset(late,sample==tag&reference==ag)
        m=ok&a!=y&b==y
        ck('S33 later classification and retained corrections',c(sum(ok),sum(a[ok]!=r[ok]),sum(b[ok]!=r[ok]),sum(r[ok]!=y[ok]),sum(m),sum(b[m]==r[m])),c(q$n,q$day0,q$day3,q$changed,q$base_all,q$kept_all))
    }
}
# Independently optimize summed penalized likelihood using BFGS. Predictions are compared with tolerance.
base=readx('data/revision/de_fit.csv')
val=readx('data/external/validation.csv')
features=function(z){
   den=10*z$X0+9*z$Z0
   signed=ifelse(den==0,0,(10*z$X0-9*z$Z0)/den)
   cbind(d(z$X0,z$Z0),signed,ifelse(den==0,1,abs(signed)),log1p(z$X0+z$Z0),as.numeric(z$Z0==0),pmin(2,as.numeric(as.Date(z$first_release)-as.Date(z$week_end))))
}
mat=features(base);mu=colMeans(mat);s=sqrt(colMeans(sweep(mat,2,mu)^2));s[s==0]=1
design=function(z)cbind(1,scale(features(z),center=mu,scale=s))
response=function(z){
 y=d(z$XR,z$ZR);a=d(z$X0,z$Z0);b=d(z$X3,z$Z3)
 cbind(a!=y&b==y,a==y&b!=y,a==b)*1
}
soft=function(x){e=exp(cbind(x,0));e/rowSums(e)}
fit=function(x,Y,off,lambda){
    p=ncol(x)
    loss=function(v){
        P=soft(x%*%matrix(v,p,2)+off)
        -sum(log(P)*Y)+sum(lambda*v^2)/2
    }
    score=function(v){
        P=soft(x%*%matrix(v,p,2)+off)
        as.vector(crossprod(x,(P-Y)[,1:2]))+lambda*v
    }
    z=optim(rep(0,p*2),loss,score,method='BFGS',control=list(reltol=1e-14,maxit=2000))
    stopifnot(z$convergence==0)
    matrix(z$par,p,2)
}
beta=fit(design(base),response(base),0,c(1e-6,rep(1,6)))
offset=fit(matrix(1,nrow(val),1),response(val),design(val)%*%beta,1)
beta[1,]=beta[1,]+offset
co=tablex('S35_fit');co=co[co$model=='ridge',]
ck('S35 refit beta with offsets',beta,c(co$correct+co$offset_correct,co$new_error+co$offset_new),1e-4)
pred=readx('tables/S35_predictions.csv')
pol=tablex('S35_policy')
bs=tablex('S35_scores')
for(tag in labels){
   h=dat(tag);pr=sorter(pred[pred$sample==tag,]);Y=response(h)
   P=soft(design(h)%*%beta)
   ck('S35 independently refitted probabilities',P[,1:2],c(pr$p_correct,pr$p_new),1e-5)
   ck('S35 Brier',mean(rowSums((P-Y)^2)),bs$brier_model[bs$sample==tag],1e-5)
   ck('S35 realized net',pr$actual_net,Y[,1]-Y[,2])
   for(k in c('observed','25','50','75')){
     w=pr[[paste0('selection_',k)]]
     q=subset(pol,sample==tag&budget==k&L==4)
     ea=d(h$X0,h$Z0)!=d(h$XR,h$ZR)
     ck('S35 allocation',c(sum(w),sum(ea-w*pr$actual_net)),c(q$slots,q$model_errors))
     if(k=='observed')ck('S35 quota by date',tapply(w,h$week_end,sum),tapply(d(h$X0,h$Z0),h$week_end,sum))
   }
}
daily=readx("data/revision/admission_dates.csv")
prof=tablex("S34_profile")
for(j in seq_len(nrow(prof))){
  row=prof[j,];f0=daily[daily$sample==row$sample,]
  if(row$support=='complete3')f0=f0[complete.cases(f0[,paste0('a',c(3:7,10,14,21,28,40))]),]
  g=f0[complete.cases(f0[,paste0('a',c(row$age,40))]),]
  ck('S34 daily profiles',c(nrow(g),sum(g[[paste0('a',row$age)]]),sum(g$a40)),c(row$n,row$at_age,row$at_40))
}
cm=tablex("S36_common");adj=readx('data/external/official.csv')
e=readx('data/estimates.csv')
for(tag in labels[3:4]){
  h=dat(tag)
  off=sorter(adj[adj$k==3&adj$region%in%h$region,]);valid=which(off$valid==1)
  stopifnot(all(h$region==off$region),all(h$week_end==off$week_end))
  yy=d(h$XR,h$ZR)
  for(k0 in c(0,3)){
    m=sorter(e[e$k==k0&e$sample==tag,])
    stopifnot(all(h$region==m$region),all(h$week_end==m$week_end))
    for(lab in c('raw','base','delphi','rolling','official')){
       if(k0==0&&lab=='official')next
       q=subset(cm,sample==tag&method==lab&k==k0)
       call0=if(lab=='raw')d(h[[paste0("X",k0)]],h[[paste0("Z",k0)]]) else if(lab=='official')d(off$officialX,off$officialZ) else d(m[[paste0(lab,'_X')]],m[[paste0(lab,'_Z')]])
       no=call0[valid]!=yy[valid]
       ck('S36 common sample',c(length(valid),sum(no),sum(no*yy[valid]),mean(no)+.02*k0),c(q$n,q$errors,q$fn,q$loss))
    }
  }
}
diag0=tablex('S37_diagnostic')
ck('S37 agreement',diag0$accuracy,(diag0$tp+diag0$tn)/diag0$n)
ck('S37 kappa',diag0$kappa,with(diag0,2*(tp*tn-fp*fn)/((tp+fn)*(tn+fn)+(tp+fp)*(tn+fp))))
stab=tablex('S38_stability')
ck('S38 shares',aggregate(share~sample+menu+method,stab,sum)$share,rep(1,108))
rounds=tablex('S39_rounds')
weekly=readx('data/revision/weekly_observed.csv')
for(i in seq_len(nrow(rounds))){
 q=rounds[i,]
 u=weekly[weekly$rank==q$rank&(q$sample=='all'|weekly$all_A==1),]
 ck('S39 weekly counts',c(nrow(u),sum(d(u$X,u$Z)!=d(u$X_ref,u$Z_ref))),c(q$n,q$errors))
}
z=do.call(rbind,out)
report=merge(aggregate(comparisons~check,z,sum),aggregate(max_abs~check,z,max),by='check')
write.csv(report,'editorial/R_revision.csv',row.names=FALSE)
cat('Independent numerical checks:',sum(report$comparisons),'quantities in',nrow(report),'groups. Maximum difference:',max(report$max_abs),'\n')
