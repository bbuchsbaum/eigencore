# Real roots on the boundary of a conjugate-closed wanted set. Both
# real roots are individually very accurate. One of them belongs outside.
suppressPackageStartupMessages({library(Matrix);library(eigencore)})
source("benchmarks/check-sparse-sets.R",local=TRUE)
out <- commandArgs(TRUE)[1L]
stopifnot(!file.exists(out),dirname(find.package("eigencore"))==normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"),sessionInfo()$BLAS,"\n")
ns <- asNamespace("eigencore")
one <- function(d) {
  set.seed(d$seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  n <- d$n
  k <- d$k
  h <- (k-1L) %/% 2L
  r <- k-2L*h
  # The contested pair is real, with opposite signs. The next four
  # dimensions are conjugate pairs. Two other real roots close the window.
  gap <- switch(d$style,near=runif(1L,2e-5,8e-5),tight=1e-7,wide=.008)
  a <- d$sgn * c(if(r==2L)1.09,1,-1+gap,.977,-.898)
  if (length(a)%%2L) a <- c(a,.346)
  m <- (n-length(a))/2L
  top <- seq(1.065,1.013,length.out=h)*exp(1i*runif(h,.3,2.7))
  inner <- c(.987,.981)*exp(1i*c(.73,2.26))
  outer <- c(.967,.958,.944)*exp(1i*c(2.3,.9,1.7))
  z <- c(top,inner,outer,runif(m-h-5L,.14,.86)*exp(1i*runif(m-h-5L,.12,3)))
  roots <- c(a,z,Conj(z))
  wanted <- roots[order(Mod(roots),decreasing=TRUE)[seq_len(k)]]
  U <- blocks(exp(1i*runif(n/2L,.15,1.4)))[,sample.int(n)]
  D <- Diagonal(x=exp(runif(n,-log(d$cond)/2,log(d$cond)/2)))
  L <- D %*% U
  A <- L %*% bdiag(Diagonal(x=a),blocks(z)) %*% t(U) %*% Diagonal(x=1/diag(D))
  s <- 2^d$power
  op <- as_operator(A*s)
  B <- ns$arnoldi_certificate_operator(op)
  certify <- function(values,vectors) ns$certify_general_eigen_operator(B,values,vectors,tol=1e-8)
  prepare <- function(omit) {
    idx <- seq_len(r)
    if(omit) idx[r] <- r+1L
    cp <- length(a)+2L*seq_len(h)
    W <- as.matrix(L[,cp-1L])-1i*as.matrix(L[,cp])
    V <- cbind(as.matrix(L[,idx,drop=FALSE]),W,Conj(W))
    list(values=s*c(a[idx],top,Conj(top)),vectors=sweep(V,2,sqrt(colSums(Mod(V)^2)),"/"))
  }
  error <- function(values) {
    x <- values/s
    if(length(x)!=k || any(!is.finite(x))) return(Inf)
    errs <- numeric(k)
    for(i in seq_len(k)) {
      dist <- Mod(x-wanted[i])
      j <- which.min(dist)
      errs[i] <- dist[j]
      x <- x[-j]
    }
    max(errs)
  }
  residual <- function(values,vectors) {
    y <- as.matrix(A%*%Re(vectors))+1i*as.matrix(A%*%Im(vectors))
    max(sqrt(colSums(Mod(y-sweep(vectors,2,values/s,"*"))^2)) /
        ((norm(A,"I")+Mod(values/s))*sqrt(colSums(Mod(vectors)^2))))
  }
  right <- prepare(FALSE)
  wrong <- prepare(TRUE)
  stopifnot(error(right$values)==0,error(wrong$values)>.01,
      do.call(residual,right)<1e-12,do.call(residual,wrong)<1e-12,
      do.call(certify,wrong)$passed,do.call(certify,right)$passed)
  run <- function(task) {
    passed <- function(...) list(passed=FALSE)
    input <- if(task=="valid") right else wrong
    saved <- .Random.seed
    fit <- do.call(ns$nonsym_completeness_check,
        c(list(op=op),input,list(target=largest_magnitude(),tol=1e-8,
          certify_fn=if(task=="repair") certify else passed,screen_width=36L,
          start_steps=ns$sparse_magnitude_start_steps(n,k,quick=d$quick))))
    stopifnot(identical(.Random.seed,saved))
    w <- fit$record$boundary_window
    data.frame(d,task,gap,passed=fit$status%in%c("probed","repaired"),status=fit$status,
       resolved=isTRUE(w$resolved),outside=isTRUE(w$outside_checked),err=error(fit$values),
       residual=residual(fit$values,fit$vectors))
  }
  do.call(rbind,lapply(c("omit","repair","valid"),run))
}
cases <- expand.grid(k=7:12,n=c(520L,1074L,2048L),style=c("near","tight","wide"),
            cond=c(1,3,40),quick=c(FALSE,TRUE),stringsAsFactors=FALSE)
i <- seq_len(nrow(cases))
cases$seed <- 10325771L + 307L*i
cases$power <- c(0L,-63L,63L)[1L+(i+i%/%7)%%3L]
cases$sgn <- ifelse((i+i%/%13L)%%2L,1,-1)
for(j in i) {
  x <- one(cases[j,])
  write.table(x,out,sep=",",row.names=FALSE,append=j!=1L,col.names=j==1L)
  if(j%%27L==0)cat(j, "completed\n")
}
x <- read.csv(out)
print(with(x,table(task,status)))
print(with(subset(x,task=="valid"),table(style,resolved)))
print(subset(x,passed & (err>1e-8 | residual>1e-8 | task=="omit")))
stopifnot(nrow(x)==3L*nrow(cases),!anyNA(x),
     all(x$err[x$passed]<1e-8),all(x$residual[x$passed]<1e-8),
     !any(x$passed[x$task=="omit"]), all(!x$resolved | x$outside),
     !any(x$status[x$task=="valid"]=="failed"),
     any(x$resolved & x$task=="valid"),any(x$passed & x$task=="repair"))
