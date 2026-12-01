test_that("OS(identity) returns identity", {
  expect_equal(OS(diag(3)), diag(3))
})

test_that("olkin_siotani variants agree when all studies have same correlation matrix", {
  R <- matrix(c(
    1.0, 0.2, 0.3,
    0.2, 1.0, 0.4,
    0.3, 0.4, 1.0
  ), nrow = 3, byrow = TRUE)

  simple <- olkin_siotani(data = list(R, R), n = c(100, 100), type = "simple")
  average <- olkin_siotani(data = list(R, R), n = c(100, 100), type = "average")
  weighted <- olkin_siotani(data = list(R, R), n = c(100, 100), type = "weighted")

  expect_length(simple, 2)
  expect_equal(dim(simple[[1]]), c(3, 3))

  expect_equal(simple[[1]], average[[1]], tolerance = 1e-12)
  expect_equal(simple[[1]], weighted[[1]], tolerance = 1e-12)
  expect_equal(simple[[2]], simple[[1]], tolerance = 1e-12)
})

test_that("OS handles exchangeable structure without indexing artifacts", {
  n_vars <- 5
  kk <- matrix(0.5, nrow = n_vars, ncol = n_vars)
  diag(kk) <- 1

  out <- OS(kk)

  expect_equal(dim(out), c(10, 10))
  expect_false(anyNA(out))
  expect_true(isSymmetric(out))
  expect_false(any(out[upper.tri(out)] == 0))
})

test_that("OS matches direct pairwise computation for n > 5", {
  n_vars <- 6
  kk <- matrix(0.5, nrow = n_vars, ncol = n_vars)
  diag(kk) <- 1

  pairs <- t(combn(n_vars, 2))
  pp <- nrow(pairs)
  expected <- matrix(0, nrow = pp, ncol = pp)

  for (i in seq_len(pp)) {
    s <- pairs[i, 1]
    t <- pairs[i, 2]
    for (j in i:pp) {
      u <- pairs[j, 1]
      v <- pairs[j, 2]

      x <- 0.5 * kk[s, t] * kk[u, v] *
        ((kk[s, u])^2 + (kk[s, v])^2 + (kk[t, u])^2 + (kk[t, v])^2) +
        kk[s, u] * kk[t, v] + kk[s, v] * kk[t, u]

      y <- kk[s, t] * kk[s, u] * kk[s, v] +
        kk[t, s] * kk[t, u] * kk[t, v] +
        kk[u, s] * kk[u, t] * kk[u, v] +
        kk[v, s] * kk[v, t] * kk[v, u]

      expected[i, j] <- x - y
      expected[j, i] <- expected[i, j]
    }
  }

  expect_equal(OS(kk), expected, tolerance = 1e-12)
})
