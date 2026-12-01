network_fd_gradient <- function(fn, p) {
  vapply(seq_along(p), function(j) {
    plus <- minus <- p
    plus[j] <- plus[j] + 1e-6
    minus[j] <- minus[j] - 1e-6
    (fn(plus) - fn(minus)) / 2e-6
  }, numeric(1))
}

test_that("mixed-size comparison blocks have the correct REML gradient", {
  ids <- list(1L, c(1L, 2L), 2L, c(2L, 3L), 3L)
  H <- lapply(ids, function(i) diag(3)[i, , drop = FALSE])
  S <- lapply(ids, function(i) {
    z <- diag(.07, length(i)); attr(z, "observation_local") <- TRUE; z
  })
  y <- list(.2, c(.3, .6), .4, c(.7, -.1), .1)
  a <- list(X = NULL, effect_name = unlist(y), q_f = 3, q_r = 3,
            yID = ids, Ss = S, nStudy = 5, StudyID = rep(1:5, lengths(ids)),
            effect_size = y, X_design = H, structure = "DIAG2")
  p <- c(.1, .3, 0, .12)
  for (method in c("MLE", "REML")) {
    a$estimation_method <- method
    fn <- function(p) do.call(loglikef, c(list(params = p), a))
    g <- do.call(grad_loglikef, c(list(params = p), a))
    expect_equal(g, network_fd_gradient(fn, p), tolerance = 1e-5)
  }
})

test_that("both multilevel objectives use X transpose V inverse X for singleton studies", {
  H <- list(matrix(c(1, 0), 1), rbind(c(0, 1), c(-1, 1)), matrix(c(1, 0), 1))
  y <- list(.3, c(.6, .2), .4)
  S <- lapply(y, function(x) diag(.08, length(x)))
  Z <- lapply(y, function(x) list(matrix(1, length(x), 1), diag(length(x))))
  D <- lapply(Z, function(z) lapply(z, tcrossprod))
  ids <- lapply(y, seq_along)
  p <- c(.2, .5, .03, .06)
  Xfull <- do.call(rbind, H)
  objective <- function(p, method) {
    V <- as.matrix(Matrix::bdiag(lapply(seq_along(S), function(i)
      S[[i]] + p[3] * D[[i]][[1]] + p[4] * D[[i]][[2]])))
    r <- unlist(y) - Xfull %*% p[1:2]
    val <- as.numeric(determinant(V, logarithm = TRUE)$modulus + crossprod(r, solve(V, r)))
    if (method == "REML") val <- val + as.numeric(determinant(crossprod(Xfull, solve(V, Xfull)), logarithm = TRUE)$modulus)
    val
  }
  for (method in c("MLE", "REML")) {
    # X is deliberately not the fitted design; X_design defines the mean.
    a <- list(X = NULL, effect_size = y, Ss = S, nStudy = 3,
              X_design = H, q_f = 2, q_r = 2, yID = ids, estimation_method = method)
    for (variant in c("mixed", "mixed_V")) {
      aa <- if (variant == "mixed") c(a, list(Z = NULL, D_blocks = D, StudyID = rep(1:3, lengths(y)), structure = "multilevel")) else c(a, list(Zbig = Z))
      fn <- function(p) do.call(get(paste0("loglikef_", variant)), c(list(params = p), aa))
      g <- do.call(get(paste0("grad_loglikef_", variant)), c(list(params = p), aa))
      expect_equal(fn(p), objective(p, method), tolerance = 1e-9)
      expect_equal(g, network_fd_gradient(fn, p), tolerance = 1e-5)
    }
  }
})
