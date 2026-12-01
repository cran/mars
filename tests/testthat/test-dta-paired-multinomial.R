test_that("paired multinomial study likelihood agrees with independent integration", {
  par <- c(.6, 1, .7, -1, -.6, .4)
  counts <- matrix(c(2, 1, 0, 1, 0, 1, 1, 2), 4)
  cells <- c("pp", "pn", "np", "nn")
  key <- data.frame(study_id = "s", stratum = c("diseased", "non_diseased"))
  raw <- cbind(key, setNames(as.data.frame(t(counts)), cells))
  probs <- function(p, u) {
    eta <- c(sum(p) + 2 * u, p[1] + u, p[2] + u, 0)
    w <- exp(eta - max(eta))
    w / sum(w)
  }
  prob <- cbind(key, setNames(as.data.frame(rbind(probs(par[1:3], 0),
                                                probs(par[4:6], 0))), cells))
  constants <- sum(lfactorial(colSums(counts))) - sum(lfactorial(counts))
  grid <- dta_normal_grid(19L)
  fixed <- dta_paired_multinomial_study(par, counts, matrix(0, 2, 2), grid)
  expect_equal(fixed + constants, dta_paired_loglik(raw, prob)$log_likelihood)

  # Integrate the two independent random shifts with adaptive one-dimensional integration.
  sd <- c(.4, .65)
  integrated <- vapply(1:2, function(j) {
    p <- par[3L * (j - 1L) + 1:3]
    integrate(function(z) dnorm(z) * vapply(z, function(u)
      dmultinom(counts[, j], prob = probs(p, sd[j] * u)), numeric(1)),
      -Inf, Inf, rel.tol = 1e-11)$value
  }, numeric(1))
  observed <- dta_paired_multinomial_study(par, counts, diag(sd), grid) + constants
  expect_equal(observed, sum(log(integrated)), tolerance = 1e-8)
})

test_that("paired marginal logits and gradients respect endpoint orientation", {
  par <- c(.6, 1, .7, -1, -.6, .4)
  margins <- dta_paired_margins(par)
  p <- exp(dta_paired_log_prob(par[1:3]))
  q <- exp(dta_paired_log_prob(par[4:6]))
  expect_equal(plogis(margins$logits), c(sum(p[1:2]), sum(q[3:4]),
                                        sum(p[c(1, 3)]), sum(q[c(2, 4)])))
  h <- 1e-5
  gradient <- vapply(seq_along(par), function(i) {
    delta <- diag(length(par))[, i] * h
    (dta_paired_margins(par + delta)$logits - dta_paired_margins(par - delta)$logits) / (2 * h)
  }, numeric(4))
  expect_equal(margins$gradient, gradient, tolerance = 1e-8)
})

paired_multinomial_fixture <- function() {
  n <- 19L
  z <- qnorm(ppoints(n))
  do.call(rbind, lapply(seq_len(n), function(i) {
    shift <- c(.55 * z[i], .15 * z[i] + .4 * z[1L + ((i - 1L) * 7L) %% n])
    a <- c(.6, -1) + shift
    b <- c(1, -.6) + shift
    weights <- exp(cbind(a + b + c(.7, .4), a, b, 0))
    counts <- round(180 * weights / rowSums(weights))
    data.frame(study_id = i, stratum = c("diseased", "non_diseased"),
               pp = counts[, 1], pn = counts[, 2], np = counts[, 3], nn = counts[, 4])
  }))
}

test_that("multinomial paired pooling uses sparse counts and reports paired contrasts", {
  d <- paired_multinomial_fixture()
  d$nn[1] <- 0
  f <- mars_dta_paired(d, tests = c("A", "B"), family = "multinomial", quadrature = 7)
  expect_s3_class(f, "mars_dta_paired")
  expect_identical(f$fit$estimation_method, "MLE")
  expect_equal(f$fit$optim_values$convergence, 0L)
  expect_equal(f$joint_counts$nn[1], 0)
  expect_identical(f$zero_cell, "none")
  expect_true(is.finite(f$fit$log_likelihood))
  expect_true(all(abs(log(f$association$odds_ratio) - c(.7, .4)) < .2))
  expect_identical(rownames(f$tau), c("diseased", "non_diseased"))

  s <- summary(f)
  expect_output(print(s), "multinomial MLE")
  expect_true(all(s$pooled$lower < s$pooled$estimate & s$pooled$upper > s$pooled$estimate))
  expect_equal(s$contrasts$difference, s$pooled$estimate[3:4] - s$pooled$estimate[1:2])
  V <- f$fit$vcov
  odds_se <- sqrt(diag(V)[1:2] + diag(V)[3:4] - 2 * V[cbind(1:2, 3:4)])
  expect_equal(log(s$contrasts$odds_ratio_upper / s$contrasts$odds_ratio), qnorm(.975) * odds_se)

  swapped <- mars_dta_paired(d[nrow(d):1, ], pn = "np", np = "pn", tests = c("B", "A"),
                             family = "multinomial", quadrature = 7)
  t <- summary(swapped)$contrasts
  expect_equal(t$difference, -s$contrasts$difference, tolerance = 2e-4)
  expect_equal(t$odds_ratio, 1 / s$contrasts$odds_ratio, tolerance = 2e-4)
  expect_equal(swapped$fit$log_likelihood, f$fit$log_likelihood, tolerance = 1e-7)
})

test_that("paired multinomial options and globally absent cells are diagnosed", {
  d <- paired_multinomial_fixture()
  expect_error(mars_dta_paired(d, family = "multinomial", zero_cell = "add_half"), "require.*none")
  expect_error(mars_dta_paired(d, family = "multinomial", estimation_method = "REML"), "require.*MLE")
  expect_error(mars_dta_paired(d, family = "multinomial", quadrature = 2), "integer from 3 to 35")
  expect_error(mars_dta_paired(d, quadrature = 7), "only to multinomial")
  expect_error(mars_dta_paired(transform(d, pn = 0), family = "multinomial"), "Each joint outcome")
})
