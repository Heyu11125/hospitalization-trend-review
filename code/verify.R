# Separate implementation of the descriptive contrasts in base R.
# Called by verify.py. The third argument is a temporary directory containing
# the uncompressed calendars exported from blocks.npz.
args <- commandArgs(trailingOnly=TRUE)
if (.Platform$OS.type=="windows") invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
setwd(args[1])
read <- function(f)read.csv(f,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding='UTF-8')
df <- read('data/panel.csv')
pri <- read('tables/primary.csv')
alloc <- read('tables/allocation.csv')
curves <- read('tables/capacity.csv')
ends <- read('data/week_endings.csv')
endpoint <- read('tables/week_endings.csv')
models <- read('tables/models.csv')
est <- read('data/estimates.csv')
flag <- function(x,z) (z>0 & 10*x<=9*z+1e-12)*1L
sel <- function(s,k) {
  pos <- rank(s,ties.method='min')
  last <- rank(s,ties.method='max')
  pmin(1,pmax(0,(k-pos+1)/(last-pos+1)))
}
score <- function(x,z,dd,quota){
  a <- flag(x,z)
  den <- 10*x+9*z
  dist <- ifelse(den==0,1,abs(10*x-9*z)/den)
  groups <- split(seq_along(a),dd)
  m <- lengths(groups)
  if(quota<0)Ks <- vapply(groups,function(idx)sum(a[idx]),numeric(1)) else
    Ks <- diff(c(0,floor(cumsum(m)*quota/100+.5)))
  pr <- matrix(NA_real_,nrow=length(dd),ncol=3)
  for(j in seq_along(groups)){
    i <- groups[[j]]
    k <- Ks[j]
    pr[i,1] <- k/m[j]
    pr[i,2] <- sel(-a[i],k)
    pr[i,3] <- sel(dist[i],k)
    stopifnot(all(abs(colSums(pr[i,,drop=FALSE])-k)<1e-9))
  }
  pr
}
nc <- 0L
check <- function(actual,expected){
  stopifnot(length(actual)==length(expected),length(expected)>0,all(is.finite(actual)),all(is.finite(expected)))
  if(max(abs(actual-expected))>1e-7) stop(paste('Mismatch',paste(actual,collapse=','),paste(expected,collapse=',')))
  nc <<- nc+length(actual)
}
logs <- list()
for(s in unique(df$sample)){
  q <- df[df$sample==s,]
  a <- flag(q$X0,q$Z0)
  b <- flag(q$X3,q$Z3)
  y <- flag(q$XR,q$ZR)
  ea <- abs(a-y)
  eb <- abs(b-y)
  g <- ea-eb
  scale <- nrow(q)
  group <- paste(q$week_end,q$first_release)
  probs <- score(q$X0,q$Z0,group,-1)
  err <- ea-probs*g
  stopifnot(all(probs[,2]==a))
  for(L in c(2,4,8)){
    pre <- pri[pri$sample==s & pri$L==L,]
    W <- as.matrix(read(file.path(args[2],paste0(s,'_',L,'.csv'))))
    stopifnot(nrow(W)==2000,ncol(W)==length(unique(q$week_end)),all(rowSums(W)==ncol(W)))
    interval <- function(d){
      h <- rowsum(d,q$week_end,reorder=TRUE)
      as.numeric(quantile(100*(W%*%h)/length(d),probs=c(.025,.975),type=7))
    }
    check(c(sum(ea),sum(eb),sum(g==1 & y==0),sum(g==1 & y==1),sum(g==-1 & y==0),sum(g==-1 & y==1)),
          unlist(pre[c('day0','day3','correct_fp','correct_fn','new_fp','new_fn')]))
    check(interval(g),unlist(pre[c('gain_lo','gain_hi')]))
    tab <- alloc[alloc$sample==s & alloc$L==L & alloc$budget=='observed',]
    check(colSums(err),unlist(tab[c('random','flag','near')]))
    check(interval(err[,2]-err[,1]),unlist(tab[c('flag_random_lo','flag_random_hi')]))
    check(interval(err[,3]-err[,2]),unlist(tab[c('near_flag_lo','near_flag_hi')]))
  }
  for(k in seq(0,100,by=5)){
    selk <- score(q$X0,q$Z0,group,k)
    er <- ea-selk*g
    tab <- curves[curves$sample==s & curves$capacity==k,]
    check(100*colMeans(er),unlist(tab[c('random','flag','near')]))
    check(sum(selk[,2]),tab$slots)
  }
  for(k in 0:6){
    zz <- ends[ends$sample==s & ends$wd==k,]
    stopifnot(!anyNA(zz))
    ref <- flag(zz$xr,zz$zr)
    dif <- abs(flag(zz$x,zz$z)-ref)-abs(flag(zz$xb,zz$zb)-ref)
    pr <- score(zz$x,zz$z,paste(zz$week_end,zz$first_release),-1)
    ep <- endpoint[endpoint$sample==s & endpoint$weekday==c('Mon','Tue','Wed','Thu','Fri','Sat','Sun')[k+1],]
    check(c(100*mean(dif),100*mean(dif*(pr[,2]-pr[,3])),sum(dif==1 & ref==0),sum(dif==1 & ref==1)),
          unlist(ep[c('gain','near_flag','correct_fp','correct_fn')]))
  }
  if(s %in% models$sample){
    for(k in c(0,3)){
      v <- est[est$sample==s & est$k==k,]
      idx <- match(paste(q$week_end,as.integer(q$region)),paste(v$week_end,as.integer(v$region)))
      stopifnot(!anyNA(idx))
      for(md in c('base','fixed','rolling','delphi')){
        cl <- flag(v[[paste0(md,'_X')]][idx],v[[paste0(md,'_Z')]][idx])
        tab <- models[models$sample==s & models$day==k & models$method==md,]
        check(c(sum(cl>y),sum(cl<y)),unlist(tab[c('fp','fn')]))
      }
    }
  }
  logs[[s]] <- data.frame(sample=s,n=nrow(q),day0=sum(ea),day3=sum(eb),flag_errors=sum(err[,2]),
                        near_errors=sum(err[,3]),random_expected=sum(err[,1]),cumulative_checks=nc)
}
write.csv(do.call(rbind,logs),file='editorial/R_checks.csv',row.names=FALSE)
cat('R cross-check passed for',nc,'quantities.\n')
