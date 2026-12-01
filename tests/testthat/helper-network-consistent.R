consistent_fixture <- function() {
  data.frame(id=as.character(1:12), s=rep(1:6,each=2),
    a="A", b=rep(c("B","C"),6),
    g=c(.2,.5,.4,.9,-.1,.3,.7,.8,.3,.6,.1,.4),v=.04)
}
consistent_fit <- function(d,...) network_meta_coherent(d,"s","a","b","g","v",observation_id="id",diagnostics=FALSE,assume_independent=TRUE,...)

