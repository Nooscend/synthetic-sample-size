# Base R counterpart of supplement.py; independent R RNG. Run with Rscript supplement.R.
set.seed(2026122502)
B <- 200000L; n <- 20L; z <- qnorm(.975)
C <- matrix(rnorm(B*n),nrow=n); T <- matrix(rnorm(B*n),nrow=n)
cm <- colMeans(C);tm <- colMeans(T);rows <- list()
report <- function(method,M,contrast,se,critical,v=NULL){
  se <- rep_len(se,B)
  for(theta in c(0,.5)){
    est <- contrast+theta
    p <- mean(est>critical*se);cov <- mean(abs(est-theta)<=critical*se)
    exact <- if(is.null(v)) NA_real_ else mean(pnorm((critical*se-theta)/sqrt(v),lower.tail=FALSE))
    exact_cov <- if(is.null(v)) NA_real_ else mean(2*pnorm(critical*se/sqrt(v))-1)
    mcse <- sqrt(p*(1-p)/B); mc_cov <- sqrt(cov*(1-cov)/B)
    if(!is.null(v)) stopifnot(abs(p-exact)<5.5*mcse+1/B,abs(cov-exact_cov)<5.5*mc_cov+1/B)
    rows[[length(rows)+1L]] <<- data.frame(method=method,extra_rows=M,theta=theta,trials=B,
      bias=mean(contrast),empirical_sd=sd(contrast),mean_se=mean(se),rmse=sqrt(mean(contrast^2)),
      rejection=p,rejection_mcse=mcse,coverage=cov,coverage_mcse=mc_cov,
      exact_rejection=exact,exact_coverage=exact_cov)
  }
}
M <- 200
counts <- rmultinom(B,M,rep(1/n,n)); w <- (counts+1)/(M+n)
aug <- tm-colSums(C*w);v <- 1/n+colSums(w*w)
stopifnot(abs(mean(v)-(2/n+M*(1-1/n)/(M+n)^2))<1e-4)
report("Resampled, naive",M,aug,sqrt(1/n+1/(n+M)),z,v)
report("Resampled, conditional SE",M,aug,sqrt(v),z,v)
naive_t <- function(M,counts,name){
  ccount <- counts+1; total <- n+M; wc <- ccount/total; ac <- colSums(wc*C)
  ss_c <- colSums(ccount*sweep(C,2,ac,"-")^2)
  ss_t <- colSums(sweep(T,2,tm,"-")^2)
  df <- n+total-2; sp2 <- (ss_t+ss_c)/df
  se <- sqrt(sp2*(1/n+1/total))
  report(name,M,tm-ac,se,qt(.975,df))
}
naive_t(0,matrix(0L,n,B),"Estimated SD, concurrent only")
naive_t(200,matrix(10L,n,B),"Estimated SD, exact copies naive")
naive_t(1000,rmultinom(B,1000,rep(1/n,n)),"Estimated SD, resampled naive")
write.csv(do.call(rbind,rows),"supplement_results_R.csv",row.names=FALSE)
print(sessionInfo())
