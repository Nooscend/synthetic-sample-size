# Base R counterpart of run.py. Same model and scenario grid; different RNG.
# Run from this folder: Rscript replicate.R
set.seed(20261225)
B <- 200000L; n <- 20L; z <- qnorm(.975)
C <- matrix(rnorm(B*n), nrow=n); T <- matrix(rnorm(B*n), nrow=n)
cm <- colMeans(C); tm <- colMeans(T); base <- tm-cm
rows <- list()
report <- function(label,M,b,x,se,v) {
  se <- rep_len(se,B); v <- rep_len(v,B)
  for (theta in c(0,.5)) {
    est <- x+theta
    p <- mean(est>z*se); cov <- mean(abs(est-theta)<=z*se)
    mean_bias <- -b*M/(n+M)
    exact <- mean(pnorm((z*se-theta-mean_bias)/sqrt(v),lower.tail=FALSE))
    exactcov <- mean(pnorm((z*se-mean_bias)/sqrt(v))-
                     pnorm((-z*se-mean_bias)/sqrt(v)))
    mc <- sqrt(p*(1-p)/B); mcCov <- sqrt(cov*(1-cov)/B)
    stopifnot(abs(p-exact)<5.5*mc+1/B,abs(cov-exactcov)<5.5*mcCov+1/B)
    rows[[length(rows)+1L]] <<- data.frame(method=label,extra_rows=M,
      external_shift=b,theta=theta,trials=B,bias=mean(est-theta),
      empirical_sd=sd(est),mean_se=mean(se),rmse=sqrt(mean((est-theta)^2)),
      rejection=p,rejection_mcse=mc,coverage=cov,coverage_mcse=mcCov,
      exact_rejection=exact,exact_coverage=exactcov)
  }
}
report("Concurrent only",0,0,base,sqrt(2/n),2/n)
report("Exact copies, naive",200,0,base,sqrt(1/n+1/(n+200)),2/n)
report("Exact copies, correct",200,0,base,sqrt(2/n),2/n)
for (M in c(100,1000)) {
  counts <- rmultinom(B,M,rep(1/n,n)); w <- (counts+1)/(M+n)
  stopifnot(max(abs(colSums(w)-1))<1e-12)
  aug <- tm-colSums(C*w); v <- 1/n+colSums(w*w)
  stopifnot(abs(mean(v)-(2/n+M*(1-1/n)/(M+n)^2))<1e-4)
  report("Resampled, naive",M,0,aug,sqrt(1/n+1/(n+M)),v)
  report("Resampled, conditional SE",M,0,aug,sqrt(v),v)
  rm(counts,w,v,aug)
}
M <- 100; ext <- rnorm(B,sd=1/sqrt(M))
for (b in c(-.5,-.25,0,.25,.5)) {
  contrast <- tm-(n*cm+M*(ext+b))/(n+M); v <- 1/n+1/(n+M)
  report("Independent external, pooled",M,b,contrast,sqrt(v),v)
}
write.csv(do.call(rbind,rows),"results_R.csv",row.names=FALSE)
print(sessionInfo())
