tau_signed_result <- function(A, B, version = "revised", adjust = TRUE,
                              correction = "none") {
  dat <- data.frame(study = 1, id = 1, y = c(A, B),
                    phase = rep(c("A", "B"), c(length(A), length(B))))
  tau_u_computation(dat, "study", "id", "y", "phase",
                    version = version, baseline_trend_adjust = adjust,
                    variance_correction = correction)
}

test_that("signed variances match fixed benchmarks and preserve estimates", {
  # Each row: A, B, signed P, signed Q, empirical numerator variance,
  # phase null numerator variance, baseline null numerator variance.
  cases <- list(
    list(1:3, 4:6, 9, 3, 0, 21, 11 / 3),
    list(c(1, 3, 2), c(2, 4), 3, 1, 41 / 5, 12, 11 / 3),
    list(c(2, 3, 3, 4), c(5, 6, 6, 7), 16, 5, 1, 48, 26 / 3),
    list(rep(2, 3), rep(2, 3), 0, 0, 0, 21, 11 / 3)
  )
  for (x in cases) {
    m <- length(x[[1]]); n <- length(x[[2]])
    # Independent fixed empirical phase contributions for these fixtures.
    empirical_phase <- if (identical(x[[1]], c(1, 3, 2))) 21 / 5 else 0
    for (version in c("revised", "original")) {
      for (adjust in c(TRUE, FALSE)) {
        d <- m * n + if (adjust && version == "original") choose(m, 2) else 0
        out <- tau_signed_result(x[[1]], x[[2]], version, adjust)
        expect_equal(out$Tau_U, (x[[3]] - adjust * x[[4]]) / d)
        expect_equal(out$v1, (if (adjust) x[[5]] else empirical_phase) / d^2)
        expect_equal(out$v2, x[[6]] / d^2)
        expect_equal(out$v3, (x[[6]] + adjust * x[[7]]) / d^2)
        expect_equal(out$variance_multiplier, 1)
      }
    }
  }
  expect_equal(tau_signed_result(1:3, 4:6)$v2, 7 / 27)
  expect_equal(tau_signed_result(1:3, 4:6)$v3, 74 / 243)
  expect_equal(tau_signed_result(1:3, 4:6, "original")$v2, 7 / 48)
  expect_equal(tau_signed_result(1:3, 4:6, "original")$v3, 37 / 216)
})

test_that("all multipliers operate downstream of corrected base variances", {
  for (version in c("revised", "original")) {
    for (adjust in c(TRUE, FALSE)) {
      base <- tau_signed_result(c(1, 3, 2), c(2, 4), version, adjust)
      rho <- cor(c(1, 3, 2, 2), c(3, 2, 2, 4))
      ar <- max(1 + 2 * sum((1 - (1:4) / 5) * rho^(1:4)),
                .Machine$double.eps)
      factors <- c(none = 1, small_sample = 5 / 4,
                   autocorrelation = ar, both = ar * 5 / 4)
      for (correction in names(factors)) {
        out <- tau_signed_result(c(1, 3, 2), c(2, 4), version, adjust, correction)
        expect_equal(out$variance_multiplier, unname(factors[correction]))
        expect_equal(out[c("v1", "v2", "v3")],
                     base[c("v1", "v2", "v3")] * unname(factors[correction]))
        expect_equal(out$Tau_U, base$Tau_U)
      }
    }
  }
})

test_that("exhaustive strict orderings reproduce the null variance", {
  permutations <- function(x) {
    if (length(x) == 1L) return(matrix(x, nrow = 1L))
    do.call(rbind, lapply(seq_along(x), function(i) {
      cbind(x[i], permutations(x[-i]))
    }))
  }
  population_variance <- function(x) mean((x - mean(x))^2)
  for (sizes in list(c(3, 3), c(3, 2), c(4, 2))) {
    m <- sizes[1]; n <- sizes[2]
    ranks <- permutations(seq_len(m + n))
    expect_equal(nrow(ranks), factorial(m + n))
    P <- Q <- numeric(nrow(ranks))
    for (i in seq_len(nrow(ranks))) {
      A <- ranks[i, seq_len(m)]
      B <- ranks[i, m + seq_len(n)]
      P[i] <- sum(vapply(B, function(b) sum(sign(b - A)), numeric(1)))
      pairs <- combn(seq_len(m), 2)
      Q[i] <- sum(sign(A[pairs[2, ]] - A[pairs[1, ]]))
    }
    expect_equal(mean(P), 0)
    expect_equal(mean(Q), 0)
    expect_equal(mean((P - mean(P)) * (Q - mean(Q))), 0)
    for (version in c("revised", "original")) {
      for (adjust in c(TRUE, FALSE)) {
        d <- m * n + if (adjust && version == "original") choose(m, 2) else 0
        # Exercise the exported function for every ordering in one grouped call.
        dat <- data.frame(study = 1, id = rep(seq_len(nrow(ranks)), each = m + n),
                          y = as.vector(t(ranks)),
                          phase = rep(rep(c("A", "B"), c(m, n)), nrow(ranks)))
        out <- tau_u_computation(dat, "study", "id", "y", "phase",
                                 version = version, baseline_trend_adjust = adjust)
        out <- out[order(out$id), ]
        expect_equal(out$Tau_U, (P - adjust * Q) / d)
        expect_equal(out$v2, rep(population_variance(P / d), nrow(ranks)))
        expect_equal(out$v3, rep(population_variance((P - adjust * Q) / d), nrow(ranks)))
      }
    }
  }
})
