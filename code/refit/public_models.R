# Use unmodified R package entry points. Pooling, sample restrictions and export are study-specific.
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
srcdir <- dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)))
home <- normalizePath(file.path(srcdir,".."),winslash="/");setwd(home)
.libPaths(c(normalizePath("../../tmp/IDM-work/Rlib"),.libPaths()))
suppressPackageStartupMessages({library(baselinenowcast);library(DelphiRF)})
options(digits=16,warn=1)
stopifnot(as.character(packageVersion("baselinenowcast"))=="0.2.2.1000",
          as.character(packageVersion("DelphiRF"))=="0.0.0.9001")
savecsv <- function(v,p)write.csv(v,file.path("S14",p),row.names=FALSE,na="",fileEncoding="UTF-8")
dat <- read.csv("S14/inputs.csv",fileEncoding="UTF-8-BOM")
mat <- read.csv("S14/mature.csv",fileEncoding="UTF-8-BOM")
dat$region <- sprintf("%02d",dat$region)
app <- dat[dat$sample!="train",]
grid <- do.call(rbind,lapply(c(0,3),function(k)do.call(rbind,lapply(c("X","Z"),function(side){
  shift <- if(side=="X")0 else 7
  data.frame(sample=app$sample,region=app$region,week_end=app$week_end,
             reference_date=as.Date(app$week_end)-shift,report_date=as.Date(app$first_release)+k,
             k=k,side=side,age=app$lag+k+shift,value=app[[paste0(side,k)]])
}))))
stopifnot(all(grid$value>=0), all(grid$age==as.numeric(grid$report_date-grid$reference_date)))
# Complete, eligible Sunday trajectories, pooled over the development states. Position
# in this matrix is an index, not a second calendar. estimate_delay uses the column sums.
baseout <- list()
grid$base <- NA_real_
grid$delphi <- NA_real_
for (phase in c("validation","test")){
  select <- if(phase=="validation") mat$sample=="train" else rep(TRUE,nrow(mat))
  tx <- as.matrix(mat[select,4:ncol(mat)])
  stopifnot(all(tx>=0))
  tri <- cbind(tx[,1],tx[,-1]-tx[,-ncol(tx)])
  tm <- as_reporting_triangle(tri, reference_dates=as.Date("1900-01-01")+seq_len(nrow(tri))-1L)
  p <- as.numeric(estimate_delay(tm))
  stopifnot(abs(sum(p)-1)<1e-9,all(cumsum(p)>0))
  baseout[[phase]] <- data.frame(fit=phase,n=nrow(tx),age=0:40,pmf=p,cdf=cumsum(p))
  use <- (grid$sample=="validation")== (phase=="validation")
  # Given a fixed PMF, apply_delay uses only the observed sum before the first missing cell.
  # Rows within each age have equal right truncation. A complete row acts as a harmless anchor.
  for (a in unique(grid$age[use])){
    j <- which(use & grid$age==a)
    g <- matrix(NA_real_,length(j)+1L,41)
    g[1,] <- tri[1,]
    g[-1,seq_len(a+1)] <- 0
    g[-1,1] <- grid$value[j]
    now <- apply_delay(as_reporting_triangle(g,reference_dates=as.Date("1900-01-01")+seq_len(nrow(g))-1L),p)
    grid$base[j] <- rowSums(as.matrix(now))[-1]
  }
}
stopifnot(all(is.finite(grid$base)))
savecsv(do.call(rbind,baseout),"base_delay.csv")
savecsv(grid,"base_forecast.csv")
cat("baselinenowcast",nrow(grid),"points\n")
# DelphiRF. Transform daily versions of rolling counts, with no additional moving average.
raw <- read.csv(gzfile('S14/daily_input.csv.gz'),na.strings=c("","NA"))
feed <- list();audit <- list()
terms <- c(7,14,21)
pre <- function(z){
  data_preprocessing(z,value_col="value",refd_col="ref",lag_col="lag",ref_lag=40,
      lagged_term_list=terms,temporal_resol="daily",value_type="count",smoothed=TRUE,
      real_reference_dates_only=TRUE,log1p_scale=1)
}
for(r in 1:16){
  key <- paste0("../../tmp/IDM-work/input_",unname(tools::md5sum('S14/daily_input.csv.gz')),"_",r,".rds")
  use_cache <- "--reuse-checked" %in% commandArgs(trailingOnly=TRUE)
  if(use_cache && file.exists(key)){
     cached <- readRDS(key)
     feed[[r]] <- cached$feed
     audit <- c(audit,cached$audit)
     next
  }
  x <- raw[raw$region==r,];v <- as.matrix(x[,3:ncol(x)])
  z <- data.frame(ref=rep(as.Date(x$date),each=ncol(v)),lag=rep(0:40,nrow(x)),value=c(t(v)))
  z <- z[!is.na(z$value),]
  y <- pre(z)
  y$region <- sprintf("%02d",r)
  y <- y[as.POSIXlt(y$reference_date)$wday==0 & y$lag<=14,]
  cols <- unique(c(create_params_list(y,terms,"daily"),"log_value_raw","log_value_7dav"))
  # Verify that deleting all releases after several real-time origins yields the same predictors.
  for (dd in c("2024-06-16","2025-05-07","2026-09-14")){
     moment <- as.Date(dd)
     z1 <- z[z$ref+z$lag<=moment & z$ref>=moment-120,]
     y1 <- pre(z1)
     a <- y[y$report_date==moment,c("reference_date",cols)]
     b <- y1[y1$report_date==moment,];b <- b[match(a$reference_date,b$reference_date),c("reference_date",cols)]
     stopifnot(nrow(a)>0, isTRUE(all.equal(as.matrix(a[,cols]),as.matrix(b[,cols]),tolerance=1e-9,check.attributes=FALSE)))
     audit[[length(audit)+1]] <- data.frame(region=sprintf("%02d",r),cut=dd,n=nrow(a),features=length(cols),mismatches=0)
  }
  feed[[r]] <- y
  saveRDS(list(feed=y,audit=tail(audit,3)),key)
  cat("Delphi inputs verified",r,nrow(y),"\n")
}
savecsv(do.call(rbind,audit),"delphi_cutoff_checks.csv")
tr <- as.data.frame(dplyr::bind_rows(feed))
pk <- function(date,region,lag)paste(date,region,lag,sep="/")
id <- pk(tr$reference_date,tr$region,tr$lag)
stopifnot(!anyDuplicated(id))
test <- tr[match(pk(grid$reference_date,grid$region,grid$age),id),,drop=FALSE]
stopifnot(all(test$value_raw==grid$value), all(test$report_date==grid$report_date))
targetcols <- grep("target",names(test),value=TRUE)
for(nm in targetcols)test[[nm]][] <- NA
fitlog <- list()
cache_dir <- "../../tmp/IDM-work/delphi"
if(!dir.exists(cache_dir))dir.create(cache_dir,recursive=TRUE)
for(phase in c("validation","test")){
  good <- if(phase=="validation")dat$sample=="train" else dat$sample %in% c("train","validation")
  cutoff <- if(phase=="validation")"2023-07-14" else "2024-03-29"
  train <- tr[paste(tr$region,tr$reference_date)%in%paste(dat$region[good],dat$week_end[good]),]
  stopifnot(all(as.character(train$target_date)<=cutoff), !any(train$region %in% c("02","06","09","15")))
  train <- add_weights_related(train,create_weight_anchors(train,as.Date(cutoff),by="region"))
  use <- (grid$sample=="validation")==(phase=="validation")
  for(a in sort(unique(grid$age[use]))){
    # Default one-day lag padding. Pool only development states with known labels.
    fit <- data_filteration(a,train,lag_pad=1)
    j <- which(use & grid$age==a);tst <- test[j,,drop=FALSE]
    stopifnot(min(tst$report_date)>as.Date(cutoff))
    out <- revision_forecast(train_data=fit,test_data=tst,taus=.5,smoothed_target=TRUE,
      lagged_term_list=terms,temporal_resol="daily",test_lag_group=paste0("age",a),geo="DEdev",
      lambda=.1,gamma=.1,model_save_dir=cache_dir,model_backend="quantreg",log1p_scale=1,
      training_end_date=cutoff,training_days=as.integer(as.Date(cutoff)-min(fit$reference_date))+1L)
    stopifnot(nrow(out)==length(j),all(tst$reference_date==out$reference_date),
              all(tst$report_date==out$report_date),all(is.finite(out$predicted_tau0.5)))
    grid$delphi[j] <- out$predicted_tau0.5
    fitlog[[length(fitlog)+1]]<-data.frame(fit=phase,age=a,eligible=nrow(fit),complete=sum(complete.cases(fit[,unique(c(create_params_list(fit,terms,"daily"),"value_slope_diff","value_7dav_diff","log_value_target_7dav","log_value_7dav"))])),cutoff=cutoff,scored=length(j))
    cat("DelphiRF",phase,"age",a,"rows",length(j),"\n")
  }
}
stopifnot(all(is.finite(grid$delphi)))
savecsv(grid,"package_predictions.csv")
savecsv(do.call(rbind,fitlog),"delphi_fit_counts.csv")
writeLines(capture.output(sessionInfo()),"checks/Rversions.txt")
