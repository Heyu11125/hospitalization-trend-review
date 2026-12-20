# Comparison of three annual fits at a common information cutoff.
# Working directory only contains the input tables prepared by annual_models.py.
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(baselinenowcast);library(DelphiRF)})
stopifnot(as.character(packageVersion("baselinenowcast"))=="0.2.2.1000",
          as.character(packageVersion("DelphiRF"))=="0.0.0.9001")
options(digits=16,warn=1)
raw <- read.csv('daily.csv',na.strings=c("","NA"))
grid <- read.csv('score.csv')
grid$region <- sprintf("%02d", grid$region)
grid$reference_date <- as.Date(grid$reference_date)
grid$report_date <- as.Date(grid$report_date)
terms <- c(7,14,21)
feed <- list()
for(r in 1:16){
  x <- raw[raw$region==r,];v <- as.matrix(x[,3:ncol(x)])
  z <- data.frame(ref=rep(as.Date(x$date),each=ncol(v)),lag=rep(0:40,nrow(x)),value=c(t(v)))
  z <- z[!is.na(z$value),]
  y <- data_preprocessing(z,value_col="value",refd_col="ref",lag_col="lag",ref_lag=40,
      lagged_term_list=terms,temporal_resol="daily",value_type="count",smoothed=TRUE,
      real_reference_dates_only=TRUE,log1p_scale=1)
  y$region <- sprintf("%02d",r)
  feed[[r]] <- y[as.POSIXlt(y$reference_date)$wday==0 & y$lag<=14,]
  cat("Features prepared for",r,"\n")
}
tr <- as.data.frame(dplyr::bind_rows(feed))
pk <- function(date,region,lag)paste(date,region,lag,sep="/")
id <- pk(tr$reference_date,tr$region,tr$lag)
stopifnot(!anyDuplicated(id))
test <- tr[match(pk(grid$reference_date,grid$region,grid$age),id),,drop=FALSE]
stopifnot(all(test$value_raw==grid$value),all(test$report_date==grid$report_date))
for(nm in grep("target",names(test),value=TRUE))test[[nm]][] <- NA
grid$delphi <- grid$base <- grid$ratio <- NA_real_
for(yr in c(2025,2026)){
  cutoff <- paste0(yr-1,"-12-31")
  mat <- read.csv(paste0('train',yr,'.csv'))
  mat$region <- sprintf('%02d',mat$region)
  train <- tr[paste(tr$region,tr$reference_date)%in%paste(mat$region,mat$date),]
  stopifnot(all(as.character(train$target_date)<=cutoff), !any(train$region %in% c("02","06","09","15")))
  train <- add_weights_related(train,create_weight_anchors(train,as.Date(cutoff),by="region"))
  tx <- as.matrix(mat[,3:ncol(mat)])
  stopifnot(all(tx>=0),all(as.Date(mat$date)+40<=as.Date(cutoff)),length(unique(mat$region))==12)
  tri <- cbind(tx[,1],tx[,-1]-tx[,-ncol(tx)])
  tm <- as_reporting_triangle(tri,reference_dates=as.Date("1900-01-01")+seq_len(nrow(tri))-1L)
  p <- as.numeric(estimate_delay(tm))
  stopifnot(abs(sum(p)-1)<1e-9,all(cumsum(p)>0))
  use <- grid$year==yr
  cache_dir <- paste0("cache_",yr)
  dir.create(cache_dir)
  for(a in sort(unique(grid$age[use]))){
    j <- which(use & grid$age==a)
    g <- matrix(NA_real_,length(j)+1L,41)
    g[1,] <- tri[1,];g[-1,seq_len(a+1)] <- 0;g[-1,1] <- grid$value[j]
    now <- apply_delay(as_reporting_triangle(g,reference_dates=as.Date("1900-01-01")+seq_len(nrow(g))-1L),p)
    grid$base[j] <- rowSums(as.matrix(now))[-1]
    # One shared training set for the pooled and the partially pooled multipliers.
    A <- tx[,a+1]; M <- tx[,41]
    for (r in unique(grid$region[j])){
      ix <- j[grid$region[j]==r];sel <- mat$region==r
      grid$ratio[ix] <- grid$value[ix]*(sum(M[sel])+26*mean(M))/(sum(A[sel])+26*mean(A))
    }
    fit <- data_filteration(a,train,lag_pad=1)
    tst <- test[j,,drop=FALSE]
    stopifnot(min(tst$report_date)>as.Date(cutoff))
    out <- revision_forecast(train_data=fit,test_data=tst,taus=.5,smoothed_target=TRUE,
      lagged_term_list=terms,temporal_resol="daily",test_lag_group=paste0("age",a),geo="DEdev",
      lambda=.1,gamma=.1,model_save_dir=cache_dir,model_backend="quantreg",log1p_scale=1,
      training_end_date=cutoff,training_days=as.integer(as.Date(cutoff)-min(fit$reference_date))+1L)
    stopifnot(nrow(out)==length(j),all(tst$reference_date==out$reference_date),
              all(tst$report_date==out$report_date),all(is.finite(out$predicted_tau0.5)))
    grid$delphi[j] <- out$predicted_tau0.5
    cat(yr,"age",a,"training trajectories",nrow(mat),"records",length(j),"\n")
  }
}
stopifnot(all(is.finite(grid$base)),all(is.finite(grid$ratio)),all(is.finite(grid$delphi)))
write.csv(grid,"annual_predictions.csv",row.names=FALSE,na="")

# Per-reading re-estimation. Use identical complete trajectories in both rules.
history <- read.csv("paths.csv",na.strings=c("","NA"))
history <- history[!history$region%in%c(2,6,9,15),]
history$date <- as.Date(history$date)
grid <- read.csv("score.csv")
grid$report_date <- as.Date(grid$report_date)
grid$base <- grid$ratio <- grid$n <- NA_real_
for (dd in sort(unique(as.character(grid$report_date)))){
  d <- as.Date(dd)
  mat <- history[history$date>=d-222 & history$date<=d-41 & as.POSIXlt(history$date)$wday!=0,]
  ok <- table(mat$date[complete.cases(mat)])
  mat <- mat[mat$date%in%as.Date(names(ok)[ok==12]),]
  mat <- mat[order(mat$date,mat$region),]
  tx <- as.matrix(mat[,3:ncol(mat)])
  stopifnot(nrow(tx)>0,all(tx>=0),all(mat$date+40<d))
  tri <- cbind(tx[,1],tx[,-1]-tx[,-ncol(tx)])
  tm <- as_reporting_triangle(tri,reference_dates=as.Date("1900-01-01")+seq_len(nrow(tri))-1L)
  p <- as.numeric(estimate_delay(tm))
  stopifnot(abs(sum(p)-1)<1e-9,all(cumsum(p)>0))
  use <- grid$report_date==d
  grid$n[use] <- nrow(tx)
  for (a in unique(grid$age[use])){
    j <- which(use & grid$age==a)
    g <- matrix(NA_real_,length(j)+1L,41)
    g[1,] <- tri[1,];g[-1,seq_len(a+1)] <- 0;g[-1,1] <- grid$value[j]
    now <- apply_delay(as_reporting_triangle(g,reference_dates=as.Date("1900-01-01")+seq_len(nrow(g))-1L),p)
    grid$base[j] <- rowSums(as.matrix(now))[-1]
    A <- tx[,a+1]; M <- tx[,41]
    for (r in unique(grid$region[j])){
      ix <- j[grid$region[j]==r];sel <- mat$region==r
      grid$ratio[ix] <- grid$value[ix]*(sum(M[sel])+26*mean(M))/(sum(A[sel])+26*mean(A))
    }
  }
}
stopifnot(all(is.finite(grid$base)),all(is.finite(grid$ratio)))
write.csv(grid,"refreshed_predictions.csv",row.names=FALSE,na="")
cat("Updated the delay distribution and ratio on",length(unique(grid$report_date)),"dates.\n")
