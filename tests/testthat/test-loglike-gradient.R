fd_grad <- function(f, p, eps = 1e-6) {
  g <- numeric(length(p))
  for (i in seq_along(p)) {
    pp <- p
    pm <- p
    pp[i] <- pp[i] + eps
    pm[i] <- pm[i] - eps
    g[i] <- (f(pp) - f(pm)) / (2 * eps)
  }
  g
}

test_that("grad_loglikef matches finite differences for UN (MLE)", {
  set.seed(1)

  nStudy <- 8L
  q <- 3L
  StudyID <- rep(seq_len(nStudy), each = q)
  yID <- split(rep(seq_len(q), nStudy), StudyID)
  X_design <- replicate(nStudy, diag(q), simplify = FALSE)
  mu <- c(0.1, -0.2, 0.15)

  mk_spd <- function(q) {
    A <- matrix(rnorm(q * q, sd = 0.05), q, q)
    S <- crossprod(A)
    diag(S) <- diag(S) + 0.1
    S
  }

  Ss <- replicate(nStudy, mk_spd(q), simplify = FALSE)
  effect_size <- lapply(seq_len(nStudy), function(i)
    as.numeric(X_design[[i]] %*% mu + rnorm(q, sd = 0.2)))
  effect_name <- unlist(effect_size)

  q_f <- q
  q_r <- q
  params <- params_helper(q_f = q_f, q_r = q_r, structure = "UN")[["params"]]
  params[1:q_f] <- c(0.05, -0.1, 0.02)

  f <- function(p) {
    loglikef(params = p, X = NULL, effect_name = effect_name, q_f = q_f, q_r = q_r,
             yID = yID, Ss = Ss, nStudy = nStudy, StudyID = StudyID,
             effect_size = effect_size, X_design = X_design,
             estimation_method = "MLE", structure = "UN")
  }

  g <- grad_loglikef(params = params, X = NULL, effect_name = effect_name, q_f = q_f, q_r = q_r,
                     yID = yID, Ss = Ss, nStudy = nStudy, StudyID = StudyID,
                     effect_size = effect_size, X_design = X_design,
                     estimation_method = "MLE", structure = "UN")
  gn <- fd_grad(f, params)

  expect_lt(max(abs(g - gn)), 1e-5)
})
