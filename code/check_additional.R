# Separate implementation of supplementary endpoints and checks of the reported decision rules.
# Run through python code/verify.py --R. Base R, no external packages.
args <- commandArgs(trailingOnly=TRUE)
if (.Platform$OS.type=="windows") invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
setwd(args[1])
csv<-function(file)read.csv(file,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding='UTF-8',colClasses=c(region='character'))
readt<-function(n)read.csv(paste0('tables/',n,'.csv'),stringsAsFactors=FALSE,check.names=FALSE)
flag<-function(x,z)ifelse(is.na(x)|is.na(z),NA_integer_,as.integer(z>0 & 10*x<=9*z+1e-10))
x<-csv('data/panel.csv')
icu<-csv('data/external/icu.csv')
flu<-csv('data/external/flu_panel.csv')
ans<-readt('S21_anchors')
M<-readt('S22_weeks')
P<-readt('S23_log_ratio')
B<-readt('S23_boundary')
D<-readt('S26_split')
R<-readt('S29_results')
V<-csv('tables/S29_factors.csv')
Q<-readt('S31_staged')
ledger<-list()
check<-function(where,x,y,tol=1e-7){
    x<-as.numeric(x);y<-as.numeric(y)
    stopifnot(length(x)==length(y),length(x)>0,all(is.finite(x)),all(is.finite(y)))
    error<-max(abs(x-y))
    if(error>tol)stop(paste(where,error,paste(head(x),collapse=','),paste(head(y),collapse=',')))
    ledger[[length(ledger)+1L]]<<-data.frame(analysis=where,n=length(x),error=error)
}
getw<-function(s,k=4)as.matrix(read.csv(file.path(args[2],paste0(s,'_',k,'.csv')),check.names=FALSE))
ci<-function(v)quantile(v,c(.025,.975),na.rm=TRUE,names=FALSE)
week<-function(v,dt)as.numeric(rowsum(as.numeric(v),dt,reorder=TRUE))
wp<-function(u,den,d,w)as.numeric(w%*%week(u,d))/as.numeric(w%*%week(den,d))
gather<-function(a,names)unlist(a[,names,drop=FALSE],use.names=FALSE)
adjust<-function(x,z,s){
    den<-10*x+9*z
    d<-ifelse(den>0,abs(10*x-9*z)/den,1)
    f<-rank(d,ties.method='min')
    l<-rank(d,ties.method='max')
    pmax(0,pmin(1,(s+1-f)/(l+1-f)))
}
for (tag in unique(x$sample)) {
    f<-subset(x,sample==tag)
    f<-f[order(f$week_end,f$region),]
    w<-getw(tag)
    n<-nrow(f);dt<-f$week_end
    y<-flag(f$XR,f$ZR);a<-flag(f$X0,f$Z0);b<-flag(f$X3,f$Z3)
    g<-abs(y-a)-abs(y-b)
    keys<-paste(f$region,dt)
    for(k in which(ans$sample==tag)){
        tmp<-ans[k,];z<-tmp$endpoint
        if(z=='adult_ICU_census'){
            j<-match(keys,paste(icu$region,icu$week_end))
            stopifnot(all(!is.na(j)))
            yy<-flag(icu$icuX[j],icu$icuZ[j])
        }else{
            nextweek<-match(paste(f$region,as.Date(dt)+7),keys)
            second<-match(paste(f$region,as.Date(dt)+14),keys)
            stopifnot(all(f$ZR[nextweek]==f$XR,na.rm=TRUE))
            yy<-if(z=='next_week')flag(f$XR[nextweek],f$XR) else flag(f$XR[second],f$XR[nextweek])
        }
        keep<-!is.na(yy)
        check('S21 denominator',c(sum(keep),sum(yy[keep]),sum(yy[keep]==0)),gather(tmp,c('n','positive','always_negative_agree')))
        for(t in c('0','3','ref')){
            est<-switch(t,'0'=a,'3'=b,'ref'=y)
            check('S21 confusion',c(sum(est[keep]==yy[keep]),sum(est[keep]),sum(est[keep]*yy[keep])),gather(tmp,paste0(c('agree_count_','declared_','true_positive_'),t)))
        }
        gain<-as.integer(yy==b)-as.integer(yy==a)
        gain[!keep]<-0
        check('S21 interval',100*c(sum(gain)/sum(keep),ci(wp(gain,keep,dt,w))),gather(tmp,c('agreement_change','agreement_change_lo','agreement_change_hi')))
        ppa<-wp(ifelse(keep,a*yy,0),a*keep,dt,w)
        ppb<-wp(ifelse(keep,b*yy,0),b*keep,dt,w)
        check('S21 PPV interval',100*ci(ppb-ppa),gather(tmp,c('ppv_change_lo','ppv_change_hi')))
    }
    u<-week(g,dt);j<-subset(M,sample==tag)
    check('S22 weeks',c(sum(u>0),sum(u<0),sum(u==0),binom.test(sum(u>0),sum(u!=0))$p.value),gather(j,c('improved','worsened','unchanged','sign_two_sided')))
    weekly<-u/as.numeric(table(dt)); N<-length(u); nr<-length(unique(f$region))
    C<-weekly-mean(weekly)
    L<-outer(seq_len(N),seq_len(N),function(a,b)pmax(1-abs(a-b)/4,0))
    check('S22 uncertainty',100*c(mean(weekly),sd(weekly)/sqrt(N)*sqrt((n-1)/(n-nr)),sqrt(as.numeric(crossprod(C,L%*%C)))/N),
            gather(j,c('coefficient_pp','week_cluster_se_pp','bartlett_lag3_se_pp')))
    yrq<-paste(format(as.Date(dt),'%Y'),quarters(as.Date(dt)))
    loo<-function(key)range(sapply(unique(key),function(i)100*mean(g[key!=i])))
    check('S22 omissions',c(loo(f$region),loo(yrq)),gather(j,c('low_without_region','high_without_region','low_without_quarter','high_without_quarter')))
    ok<-apply(f[,grep('^[XZ][0137R]$',names(f))],1,min)>0
    for(k in c(0,1,3,7)){
        obs<-subset(P,sample==tag & day==k)
        d<-abs(log(f[[paste0('X',k)]][ok])-log(f[[paste0('Z',k)]][ok])-log(f$XR[ok])+log(f$ZR[ok]))
        e<-rep(0,n);e[ok]<-d
        check('S23 errors',c(length(d),mean(d),median(d),ci(wp(e,ok,dt,w))),gather(obs,c('n','mean','median','mean_lo','mean_hi')))
    }
    band<-f$ZR>0 & 20*f$XR>=17*f$ZR & 20*f$XR<=19*f$ZR
    outside<-f$ZR>0 & !band
    check('S23 threshold',c(sum(a==1 & b==0 & y==0 & band),sum(outside),mean(g[outside])*100),gather(subset(B,sample==tag),c('near','eligible_outside','gain_outside')))
    if(tag=='later_seen'){
        series<-list(gain=g,unchanged=(f$X0==f$X3 & f$Z0==f$Z3),small=f$Z0<10,relative_change=abs(f$X3-f$X0)/pmax(1,f$X0))
        for(k in seq_len(nrow(D))){
            obs<-D[k,]
            yv<-100*week(series[[obs$metric]],dt)/nr
            u<-seq(obs$minimum,N-obs$minimum)
            stat<-(cumsum(yv)[u]-mean(yv)*u)^2*N/(u*(N-u))
            j<-u[which.max(stat)]
            check('S26 split',c(j,mean(head(yv,j)),mean(tail(yv,N-j)),max(stat)/sum((yv-mean(yv))^2)),gather(obs,c('n_pre','early','late','sse_fraction')))
            stopifnot(obs$first_after==sort(unique(dt))[j+1L])
        }
    }
    vv<-subset(V,sample==tag)
    vv<-vv[match(keys,paste(vv$region,vv$week_end)),]
    valid<-vv$eligible_week==1
    for(i in which(R$sample==tag & R$subset=='matched')){
        r<-R[i,]
        col<-paste0(r$method,r$k)
        cl<-switch(r$method,raw=if(r$k==0)a else b,flag(vv[[paste0(col,'_X')]],vv[[paste0(col,'_Z')]]))
        check('S29 matched',c(sum(valid),sum(cl[valid]>y[valid]),sum(cl[valid]<y[valid]),min(vv$min_dates[valid])),gather(r,c('n','fp','fn','min_support')))
    }
    pc<-subset(Q,sample==tag)
    ids<-split(which(a==1),dt[a==1])
    budgets<-diff(c(0,floor(cumsum(lengths(ids))*pc$q+.5)))
    e1<-abs(flag(f$X1,f$Z1)-y)
    nerr<-c()
    for(day in 0:1){
        result<-ifelse(a==1,e1,abs(a-y))
        for(k in seq_along(ids)){
            ii<-ids[[k]]
            z<-adjust(f[[paste0('X',day)]][ii],f[[paste0('Z',day)]][ii],budgets[k])
            result[ii]<-result[ii]+z*(abs(b[ii]-y[ii])-e1[ii])
        }
        nerr<-c(nerr,sum(result))
    }
    check('S31 allocation',c(sum(a)+2*sum(budgets),nerr,sum(a==1 & f$X0==f$X1 & f$Z0==f$Z1)),gather(pc,c('days','one_step','two_step','unchanged_declines')))
}

# Re-evaluate all decision-map surfaces from three components, independently of the Python ranking.
cells<-read.csv(gzfile('tables/S24_maps.csv.gz'),stringsAsFactors=FALSE)
components<-readt('S24_components')
stopifnot(nrow(cells)==6*3*81*81)
for(tag in unique(cells$sample))for(menu_id in unique(cells$menu)){
    d<-subset(cells,sample==tag&menu==menu_id)
    m<-subset(components,sample==tag&menu==menu_id)
    stopifnot(nrow(d)==6561,all(d$n==m$n[1]))
    cost<-cbind(1,d$miss_cost,d$day_cost)%*%t(as.matrix(m[,c('FP','FN','total_days')]))/m$n[1]
    first<-match(d$best,m$rule);second<-match(d$second,m$rule)
    stopifnot(all(first!=second))
    lower<-cost[cbind(seq_len(nrow(d)),first)]
    nextv<-cost[cbind(seq_len(nrow(d)),second)]
    check('S24 lowest',max(abs(lower-apply(cost,1,min))),0)
    cost[cbind(seq_len(nrow(d)),first)]<-Inf
    check('S24 second',max(abs(nextv-apply(cost,1,min))),0)
    check('S24 pricing',c(max(abs(d$loss-lower)),max(abs(d$difference-nextv+lower))),c(0,0))
    stopifnot(all(d$includes_zero==as.integer(d$lo<=1e-12 & d$hi>=-1e-12)))
}
h<-csv('data/external/kit_panel.csv')
hub<-readt('S25_hub')
for(i in seq_len(nrow(hub))){
    r<-hub[i,];f<-if(r$subset=='all')h else subset(h,wait==0)
    y<-flag(f$XR,f$ZR)
    cl<-switch(r$method,first=flag(f$X0,f$Z0),same_day=flag(f$rawX,f$rawZ),third=flag(f$X3,f$Z3),ensemble=flag(f$kitX,f$kitZ))
    check('S25 ensemble',c(length(y),sum(cl>y),sum(cl<y),sum(cl!=y)),gather(r,c('n','fp','fn','errors')))
}
p<-readt('S28_family')
check('S28 tail',p$p_boot,(p$tail_count+1)/(p$pp_B+1))
check('S28 Holm',p$p_holm,p.adjust(p$p_boot,'holm'))
check('S28 BH',p$q_BH,p.adjust(p$p_boot,'BH'))
cov<-subset(x,sample=='HHS2022')
cov<-cov[order(cov$region,cov$week_end),];flu<-flu[order(flu$region,flu$week_end),]
stopifnot(all(cov$week_end==flu$week_end),all(cov$region==flu$region),all(cov$first_release==flu$first_release))
paired<-readt('S30_paired')
decomp<-readt('S30_composition')
for(k in c(2,4,8)){
    W<-rbind(1,getw('HHS2022',k))
    rates<-function(f){
        a<-flag(f$X0,f$Z0);b<-flag(f$X3,f$Z3);y<-flag(f$XR,f$ZR)
        fp<-a>y;fn<-a<y;c<-b==y;fix<-(a!=y)&c
        dt<-f$week_end
        list(p=wp(fn,fn|fp,dt,W),u=wp(fn & c,fn,dt,W),v=wp(fp & c,fp,dt,W),
              raw=wp(fix & fn,fix,dt,W),gain=wp(abs(a-y)-abs(b-y),rep(1,length(a)),dt,W))
    }
    a<-rates(cov);b<-rates(flu)
    F<-function(p,v)1/(1+(1/p-1)*v$v/v$u)
    mix<-.5*(a$raw-F(b$p,a)+F(a$p,b)-b$raw)
    obs<-a$raw-b$raw
    d<-list(observed_gap=obs,mix_contribution=mix,rate_contribution=obs-mix,balanced_covid=F(.5,a),balanced_flu=F(.5,b),balanced_gap=F(.5,a)-F(.5,b))
    for(nm in names(d)){
        q<-subset(decomp,metric==nm & L==k)
        check('S30 decomposition',100*c(d[[nm]][1],ci(d[[nm]][-1])),gather(q,c('percent','percent_lo','percent_hi')))
    }
    if(k==4){
        g<-a$gain-b$gain
        check('S30 paired gain',100*c(g[1],ci(g[-1])),gather(paired[3,],c('gain','gain_lo','gain_hi')))
    }
}
# Day-specific official estimates and sample support, using the new RKI extraction.
z<-csv('data/external/official.csv')
v<-readt('official_matched')
for(i in seq_len(nrow(v))){
    r<-v[i,]
    f<-subset(x,sample==r$sample)
    src<-subset(z,k==r$day)
    key<-paste(f$region,f$week_end)
    src<-src[match(key,paste(src$region,src$week_end)),]
    stopifnot(all(src$published<=src$asof),all(src$rawX==f[[paste0('X',r$day)]]),all(src$rawZ==f[[paste0('Z',r$day)]]))
    ok<-is.finite(src$officialX)&is.finite(src$officialZ)
    q<-subset(V,sample==r$sample)
    q<-q[match(key,paste(q$region,q$week_end)),]
    y<-flag(f$XR,f$ZR)
    cl<-switch(r$method,official=flag(src$officialX,src$officialZ),raw=flag(src$rawX,src$rawZ),rolling=q$rolling3)
    check('RKI paired',c(sum(ok),sum(cl[ok]>y[ok]),sum(cl[ok]<y[ok])),gather(r,c('n','fp','fn')))
    if(r$method=='rolling'){
        delta<-ifelse(ok,abs(y-cl)-abs(y-flag(src$officialX,src$officialZ)),0)
        check('RKI interval',100*ci(wp(delta,ok,f$week_end,getw(r$sample))),gather(r,c('vs_official_lo','vs_official_hi')))
    }
}

out<-do.call(rbind,ledger)
z<-merge(aggregate(n~analysis,out,sum),aggregate(error~analysis,out,max))
write.csv(z,'editorial/R_followup.csv',row.names=FALSE)
cat('Separate supplemental checks passed for',sum(out$n),'quantities across',nrow(z),'categories and all',nrow(cells),'decision cells.\n')
