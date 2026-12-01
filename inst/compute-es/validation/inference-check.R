library(mars)
set.seed(9132026)
B <- 4000
ans <- list()
for(N in c(30,200)) {
  dat <- t(replicate(B, {
    z <- rnorm(N); x <- .5*z+sqrt(.75)*rnorm(N); y <- .4*x+.6*z+rnorm(N)
    fit <- lm.fit(cbind(1,x,z),y)
    R2 <- 1-sum(fit$residuals^2)/sum((y-mean(y))^2)
    xr <- lm.fit(cbind(1,z),x)$residuals
    yr <- lm.fit(cbind(1,z),y)$residuals
    c(pc=cor(xr,yr),sp=cor(xr,y),R2=R2)
  }))
  dat <- as.data.frame(dat)
  for(metric in c('PCOR','ZPCOR','SPCOR','ZSPCOR')) {
    rr <- if(metric %in% c('PCOR','ZPCOR')) 'pc' else 'sp'
    truth <- if(rr=='pc') .4*sqrt(.75)/sqrt(1+.16*.75) else .4*sqrt(.75)/sqrt(1.76)
    if(startsWith(metric,'Z')) truth <- atanh(truth)
    fit <- compute_es(dat,measure=metric,design='ordinary_regression',input='correlation',r=rr,n_total=N,predictors=2,r_squared=R2)
    ans[[length(ans)+1]] <- data.frame(metric,N,variance_ratio=mean(fit$data$vi)/var(fit$data$yi),coverage=mean(fit$data$ci_lb<=truth & fit$data$ci_ub>=truth))
  }
}
print(do.call(rbind,ans),row.names=FALSE)

# Exact binomial enumeration of Wilson interval coverage (not Wald weights).
n <- 30; x <- 0:n; ph <- x/n; z <- qnorm(.975)
center <- (ph+z^2/(2*n))/(1+z^2/n)
half <- z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/(1+z^2/n)
for(p in c(.01,.1,.5)) {
  coverage <- sum(dbinom(x,n,p)*(center-half<=p & center+half>=p))
  cat("Wilson n=30 p=",p," exact coverage=",coverage,"\n")
}
