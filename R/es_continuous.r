# MD and single-reference SD standardization, after arm reconstruction.
es_compute_continuous <- function(row, out, correction, variance_method, conf_level) {
  fail <- function(status,message) { out$status <- status; out$message <- message; out }
  delta <- row$m1-row$m2
  if(!is.finite(delta)) return(fail("numerical_failure","Mean contrast overflowed."))
  s <- c(out$sd1_used,out$sd2_used); n <- c(row$n1,row$n2)
  if(row$measure == "MD") {
    yi <- delta
    out$yi <- yi
    # Divide before squaring to avoid avoidable overflow.
    vi <- sum((s/sqrt(n))^2)
    out$J <- 1
  } else {
    if(!row$reference_group %in% c(1,2)) return(fail("invalid_input","reference_group must be 1 or 2."))
    ref <- row$reference_group; other <- 3-ref
    nu <- n[ref]-1
    if(s[ref] <= 0) return(fail("invalid_input","Reference arm SD must be strictly positive."))
    d <- delta/s[ref]
    if(!is.finite(d)) return(fail("numerical_failure","Glass standardization overflowed."))
    out$d <- d; out$df <- nu
    if(nu <= 1 && correction != "none")
      return(fail("correction_unavailable","Reference df <= 1: a finite-mean bias correction is unavailable; uncorrected delta is retained in d."))
    J <- switch(correction,none=1,hedges_exact=es_hedges_J(nu),hedges_approx=1-3/(4*nu-1))
    yi <- J*d
    if(any(!is.finite(c(d,J,yi)))) return(fail("numerical_failure","Glass standardization overflowed."))
    out$yi <- yi; out$J <- J
    if(nu <= 2) return(fail("variance_unavailable","Reference df <= 2: normal-theory Glass variance is not finite; point estimate only."))
    vi <- switch(variance_method,
      JOINT_DELTA=J^2*sum((s/s[ref]/sqrt(n))^2)+yi^2/(2*nu),
      HET=(s[other]/s[ref])^2/(n[other]-1)+1/nu+yi^2/(2*nu),
      LS=sum(1/n)+yi^2/(2*n[ref]),
      J2_LS=J^2*(sum(1/n)+d^2/(2*n[ref])))
  }
  if(!is.finite(vi) || vi <= 0) return(fail("variance_unavailable","Calculation did not produce a positive finite variance."))
  se <- sqrt(vi)
  ci <- yi+c(-1,1)*stats::qnorm((1+conf_level)/2)*se
  if(any(!is.finite(ci))) return(fail("numerical_failure","Confidence interval overflowed."))
  out[c("yi","vi","sei","ci_lb","ci_ub")] <- list(yi,vi,se,ci[1],ci[2])
  out
}
