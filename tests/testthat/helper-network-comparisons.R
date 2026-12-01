network_comparison_triangle <- function() data.frame(
  s=1:18,a=rep(c('A','A','B'),6),b=rep(c('B','C','C'),6),
  g=rep(c(.2,.8,.2),6)+rep(c(-.2,0,.2,-.1,.1,0),each=3),v=.04)

network_comparison_components <- function() data.frame(
  s=1:18,a=rep(c('P','P','P','A','B','A'),3),
  b=rep(c('A','B','A+B','A+B','A+B','B'),3),
  g=rep(c(.3,.5,1.2,.9,.7,.2),3)+rep(c(-.4,0,.4),each=6),v=.04)

network_comparison_gaussian_sucra <- function(m) {
  p <- stats::pnorm(m$league_table/m$league_table_se)
  diag(p) <- NA_real_
  100*rowMeans(p,na.rm=TRUE)
}

network_comparison_rank_mcse <- function(r,nsim) {
  P <- r$rank_probability
  ranks <- seq_len(ncol(P)); mu <- as.numeric(P%*%ranks)
  variance <- rowSums(sweep(P,2,ranks^2,'*'))-mu^2
  stats::setNames(100*sqrt(pmax(variance,0)/nsim)/(ncol(P)-1),rownames(P))
}
