paired_loglik_fixture <- function() {
  joint <- data.frame(study_id = c("B", "A", "B", "A"),
                      stratum = rep(c("non_diseased", "diseased"), each = 2),
                      pp = c(1, 0, 2, 0), pn = c(0, 1, 1, 2),
                      np = c(0, 1, 0, 1), nn = c(2, 2, 1, 0))
  probabilities <- data.frame(study_id = joint$study_id, stratum = joint$stratum,
                              pp = c(.25, 0, .5, .125), pn = c(0, .25, .25, .5),
                              np = c(0, .25, 0, .25), nn = c(.75, .5, .25, .125))
  list(joint = joint, probabilities = probabilities)
}

test_that("paired multinomial log likelihood matches hand calculations by stratum", {
  d <- paired_loglik_fixture()
  out <- dta_paired_loglik(d$joint, d$probabilities[4:1, ])
  diseased <- log(c(12 * .5^2 * .25 * .25, 3 * .5^2 * .25))
  non_diseased <- log(c(3 * .25 * .75^2, 12 * .25 * .25 * .5^2))
  expect_equal(out$by_study, data.frame(study_id = c("B", "A"), diseased,
                                       non_diseased, log_likelihood = diseased + non_diseased))
  expect_equal(out$log_likelihood, sum(diseased + non_diseased))

  # Swapping test order interchanges the two discordant cells.
  swap <- function(x) transform(x, pn = np, np = pn)
  expect_equal(dta_paired_loglik(swap(d$joint), swap(d$probabilities)), out)
  d$probabilities[3, c("pp", "np")] <- c(0, .5)
  impossible <- dta_paired_loglik(d$joint, d$probabilities)
  expect_equal(impossible$by_study$diseased, c(-Inf, diseased[2]))
  expect_equal(impossible$log_likelihood, -Inf)
})

test_that("paired likelihood uses unadjusted counts from the effect helper", {
  joint <- data.frame(study_id = "s", stratum = c("diseased", "non_diseased"),
                      pp = c(0, 1), pn = c(0, 1), np = c(2, 0), nn = c(1, 2))
  prepared <- dta_paired_effects(joint, zero_cell = "add_half")
  expect_equal(prepared$joint_counts$added, c(.5, 0))
  prob <- transform(joint, pp = c(0, .25), pn = c(0, .25),
                    np = c(.75, 0), nn = c(.25, .5))
  out <- dta_paired_loglik(prepared$joint_counts, prob)
  expect_equal(out, dta_paired_loglik(joint, prob))
  expect_equal(out$by_study$diseased, log(3 * .75^2 * .25))
  prob$nn[1] <- prob$nn[1] + 1e-9
  expect_equal(dta_paired_loglik(joint, prob), out, tolerance = 1e-8)
})

test_that("paired likelihood validates count and probability rows", {
  d <- paired_loglik_fixture()
  p <- d$probabilities
  x <- d$joint
  expect_error(dta_paired_loglik(x[-1, ], p), "exactly one row")
  expect_error(dta_paired_loglik(x, p[c(1, 1, 3, 4), ]), "exactly one row")
  expect_error(dta_paired_loglik(x, transform(p, study_id = "unknown")), "exactly one row")
  expect_error(dta_paired_loglik(x, transform(p, stratum = NA_character_)), "strata must")
  expect_error(dta_paired_loglik(transform(x, pn = -.5), p), "nonnegative integers")
  expect_error(dta_paired_loglik(transform(x, pn = NA_real_), p), "finite numeric")
  expect_error(dta_paired_loglik(transform(x, pp = 0, pn = 0, np = 0, nn = 0), p),
               "positive finite count total")
  expect_error(dta_paired_loglik(x, transform(p, pp = .25)), "sum to one")
  expect_error(dta_paired_loglik(x, transform(p, pp = -.01)), "between zero and one")
})
