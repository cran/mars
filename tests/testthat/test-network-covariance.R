test_that("named sampling matrices align by observation and study", {
  d <- data.frame(id = letters[1:4], s = c("s2", "s1", "s2", "s1"),
                  a = c("A", "A", "A", "B"), b = c("B", "B", "C", "C"),
                  g = c(.2, .3, .5, .1), v = rep(.04, 4))
  S <- diag(.04, 4); S[1,3] <- S[3,1] <- .01
  dimnames(S) <- list(d$id, d$id)
  fit <- function(d, S) network_meta(d, "s", "a", "b", "g", "v", model_type="wls",
                                    observation_id="id", sampling_covariance=S)
  f <- fit(d, S)
  expect_equal(f$basic_effects, fit(d[c(3,2,4,1),], S)$basic_effects)
  blocks <- lapply(split(d$id, d$s), function(ii) S[ii,ii,drop=FALSE])
  expect_equal(f$basic_effects, fit(d, blocks)$basic_effects)
  D <- diag(c(-1,1,-1,1)); r <- d; r$a[c(1,3)] <- d$b[c(1,3)]; r$b[c(1,3)] <- d$a[c(1,3)]
  r$g <- as.numeric(D %*% d$g); SS <- D %*% S %*% D; dimnames(SS) <- dimnames(S)
  expect_equal(f$basic_effects, fit(r, SS)$basic_effects)
  expect_error(fit(d, unname(S)), "names")
  d$id[2] <- d$id[1]; expect_error(fit(d, S), "unique")
})
