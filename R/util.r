var_cov <- function(data) {
  as.matrix(Matrix::bdiag(data))
}

"%ni%" <- Negate("%in%")

missing_data <- function(data) {

  -1 * which(is.na(data))

}

seq_length_ncol <- function(xx) seq_len(ncol(as.matrix(xx)))

tau_matrix <- function(rho, tau2) {

  rho_matrix <- lower_vector_to_symmetric(rho)
  diag(rho_matrix) <- 1

  tau_mat <- diag(sqrt(tau2))

  tau_mat %*% rho_matrix %*% tau_mat

}

# Identify and subset matrix
matrix_subset <- function(matrix, variables) {

  match_column <- colnames(matrix) %in% variables
  match_row <- rownames(matrix) %in% variables

  matrix[match_row, match_column]

}

# format model coefficients
format_coefficients <- function(coefficients) {

  coef_names <- lapply(coefficients, names)
  coef_names <- lapply(coef_names, format_coef_names)

  coefs <- lapply(seq_along(coefficients), function(xx)
    cbind(coef_names[[xx]], estimate = coefficients[[xx]]))

  coefs
}

format_coef_names <- function(names) {

  names_coef <- data.frame(trimws(
    do.call('rbind', strsplit(names, "->"))),
    stringsAsFactors = FALSE)

  names(names_coef) <- c("predictor", "outcome")

  names_coef
}


parse_formula <- function(formula) {

    outcome <- as.character(formula)[2]

    fixed <- as.formula(paste0("~", gsub("^\\s+|\\s+$", "", gsub("\\+\\s*(\\s+|\\++)\\(.*?\\)", "", as.character(formula)[3]))), env = environment(formula))
    attr(fixed, "mars_resample_design") <- attr(formula, "mars_resample_design", exact = TRUE)

    randomeffect <- gsub("^\\s+|\\s+$", "", unlist(regmatches(as.character(formula)[3],
                                                              gregexpr("(\\+|\\s+)\\(.*?\\)", as.character(formula)[3]))))

    list(outcome = outcome,
         fixed = fixed,
         randomeffect = randomeffect)
}

parse_randomeffect <- function(random_formula) {
  out <- list()
  for(xx in seq_along(random_formula)) {
    parts <- strsplit(random_formula[[xx]], "\\|")[[1]]
    fixed_part <- trimws(gsub("^\\(", "", parts[1]))
    cluster_part <- trimws(gsub("\\)", "", parts[2]))
    cluster_id_vars <- trimws(unlist(strsplit(cluster_part, "/")))
    for(cl in cluster_id_vars) {
      out[[length(out) + 1L]] <- stats::as.formula(paste0("~", fixed_part, "|", cl))
    }
  }
  out
}
parse_randomname <- function(random_formula) {
  cluster_id_vars <- gsub("^\\s+|\\s+$", "", gsub("\\)", "", unlist(lapply(seq_along(random_formula), function(xx) strsplit(random_formula, "\\|")[[xx]][2]))))
  if(any(grepl("/", cluster_id_vars))) {
    cluster_id_vars <- unlist(strsplit(cluster_id_vars, "/"))
  }

  cluster_id_vars
}

#' @importFrom stats model.matrix
#' @param random_formula Random-effects formula specification.
#' @param data Data frame used to build the model matrices.
#' @noRd
Z_mat_helper <- function(random_formula, data) {
  random_equation <- unlist(lapply(seq_along(random_formula),  function(xx)
    as.formula(paste("~", gsub("\\s+\\|\\s+.+$", "", as.character(random_formula[[xx]])[2])))))
  Z_mat <- lapply(seq_along(random_equation), function(xx)
    model.matrix(random_equation[[xx]], data = data))

  sum(unlist(lapply(Z_mat, ncol)))
}

Z_matrix <- function(random_formula, data) {

  ids <- unlist(lapply(seq_along(random_formula),  function(xx)
    gsub("^.\\s+\\|\\s+", "", as.character(random_formula[[xx]])[2])))

  random_equation <- unlist(lapply(seq_along(random_formula),  function(xx)
    as.formula(paste("~", gsub("\\s+\\|\\s+.+$", "", as.character(random_formula[[xx]])[2])))))

  data_ids <- data[ids]

  num_ids1 <- length(unique(data_ids[, 1]))
  num_ids2 <- length(unique(data_ids[, 2]))

  if(num_ids1 < num_ids2) {
    num_group <- unlist(lapply(split(data_ids, f = data_ids[,1]), nrow))
  } else {
    num_group <- unlist(lapply(split(data_ids, f = data_ids[,2]), nrow))
  }


  Z_mat <- lapply(seq_along(random_equation), function(xx)
    model.matrix(random_equation[[xx]], data = data))

  cumulative_groups <- cumsum(num_group)
  cumulative_start <- c(1, cumulative_groups[1:(length(cumulative_groups)-1)]+1)

  if(num_ids1 < num_ids2) {
    Z_calc_big <- lapply(seq_along(num_group), function(xx)
      as.matrix(Z_mat[[1]][cumulative_start[xx]:cumulative_groups[xx],])
    )

    Z_calc_small <- lapply(seq_along(num_group), function(xx)
      lapply(seq_len(num_group[xx]), function(zz)
        as.matrix(Z_mat[[2]][(cumulative_start[xx]+zz-1), ])
      )
    )
    lapply(seq_along(num_group), function(xx)
      c(list(Z_calc_big[xx]),
        Z_calc_small[xx])
    )
  } else {
    Z_calc_big <- lapply(seq_along(num_group), function(xx)
      as.matrix(Z_mat[[2]][cumulative_start[xx]:cumulative_groups[xx],])
    )

    Z_calc_small <- lapply(seq_along(num_group), function(xx)
      lapply(seq_len(num_group[xx]), function(zz)
        as.matrix(Z_mat[[1]][(cumulative_start[xx]+zz-1), ])
      )
    )
    lapply(seq_along(num_group), function(xx)
      c(list(Z_calc_big[xx]),
        Z_calc_small[xx])
    )
  }

}
Z_matrix_structured_general <- function(random_formula, data) {
  ids <- sapply(random_formula, function(f) {
    strsplit(as.character(f)[[2]], "\\|")[[1]][2] |> trimws()
  })

  formulas <- lapply(random_formula, function(f) {
    fixed <- strsplit(as.character(f)[[2]], "\\|")[[1]][1] |> trimws()
    as.formula(paste0("~", fixed))
  })

  Z_matrices <- lapply(formulas, model.matrix, data = data)

  build_nested <- function(rows, level) {
    group_var <- ids[level]
    group_vals <- data[rows, group_var]
    groups <- split(rows, group_vals)

    lapply(names(groups), function(gid) {
      idx <- groups[[gid]]
      Z <- Z_matrices[[level]][idx, , drop = FALSE]

      # Start this unit's structure with current level
      n_levels <- length(ids)
      result <- vector("list", n_levels - level + 1)
      names(result) <- paste0("level", level:n_levels)
      result[[1]] <- list(Z)  # current level matrix, wrapped

      if (level < n_levels) {
        children <- build_nested(idx, level + 1)
        # Merge child structures into result
        for (child in children) {
          for (j in seq_along(child)) {
            result[[j + 1]] <- c(result[[j + 1]], child[[j]])
          }
        }
      }

      result
    })
  }

  build_nested(seq_len(nrow(data)), level = 1)
}
Z_calc <- function(data, start, end, group) {
  if(group == 1) {
    as.matrix(data[[group]][start:end,])
  } else {
    as.matrix(data[[group]][start:start,])
  }

}

# Tau_params is the parameter list/vector you used to call Tau[[j]] before
build_Tau_list <- function(Z, Tau_params) {
  lapply(seq_along(Z), function(i) {

    # sum over j, but keep sparse/block-diagonal matrices until the end
    Tau_i <- Reduce(`+`, lapply(seq_along(Tau_params), function(j) {

      # blockdiag over blocks k within study i, component j
      Matrix::bdiag(lapply(Z[[i]][[j]], function(x) {
        xx <- as.matrix(x)  # ensure base matrix for %*%
        xx %*% Tau_params[[j]] %*% t(xx)
      }))

    }))

    as.matrix(Tau_i)  # same as your original output type
  })
}
# Precompute block-diagonal Z matrices once:
# Zbig[[i]][[j]] is the block-diagonal (or stacked) Z for study i, component j
precompute_Zbig <- function(Z) {
  lapply(seq_along(Z), function(i) {
    lapply(seq_along(Z[[i]]), function(j) {
      Matrix::bdiag(lapply(Z[[i]][[j]], function(x) as.matrix(x)))
    })
  })
}

precompute_D_blocks <- function(Z) {
  lapply(seq_along(Z), function(i) {
    lapply(seq_along(Z[[i]]), function(j) {
      as.matrix(Matrix::bdiag(lapply(Z[[i]][[j]], function(x) {
        xx <- as.matrix(x)
        xx %*% t(xx)
      })))
    })
  })
}


sum_list <- function(lst) {
  if (length(lst) == 0) return(0)
  res <- lst[[1]]
  if (length(lst) > 1) {
    for (i in 2:length(lst)) res <- res + lst[[i]]
  }
  res
}
# Returns list(logdet = log|A|, quad = x' A^{-1} x)
logdet_and_quad_chol <- function(A, x) {
  # chol() gives upper-triangular R with A = t(R) %*% R
  R <- chol(A)

  # log|A| = 2 * sum(log(diag(R)))
  logdet <- 2 * sum(log(diag(R)))

  # quad = x' A^{-1} x = || R^{-T} x ||^2
  # Solve t(R) %*% y = x, then quad = sum(y^2)
  y <- forwardsolve(t(R), x)
  quad <- sum(y * y)

  list(logdet = logdet, quad = quad)
}
safe_logdet_chol <- function(A, tol = 1e-12) {
  # Make sure we're numerically symmetric (doesn't change inputs; just stabilizes)
  A <- (A + t(A)) / 2

  # Try standard chol first (fastest when SPD)
  R <- tryCatch(chol(A), error = function(e) NULL)

  if (!is.null(R)) {
    return(2 * sum(log(diag(R))))
  }

  # Pivoted chol: handles PSD / near-PSD
  Rp <- chol(A, pivot = TRUE, tol = tol)
  d  <- diag(Rp)

  # effective rank = number of "meaningful" pivots
  r <- sum(d > tol * max(d, 1))

  # If rank deficient -> determinant 0 -> logdet = -Inf
  if (r < ncol(A)) return(-Inf)

  2 * sum(log(d[seq_len(r)]))
}
safe_logdet_chol_quiet <- function(A, tol = 1e-12) {
  A <- (A + t(A)) / 2  # numerical symmetrization

  R <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R)) {
    return(2 * sum(log(diag(R))))
  }

  Rp <- suppressWarnings(chol(A, pivot = TRUE, tol = tol))
  d  <- diag(Rp)

  # effective rank based on pivot magnitudes
  r <- sum(d > tol * max(d, 1))
  if (r < ncol(A)) return(-Inf)

  2 * sum(log(d[seq_len(r)]))
}

# Robust Cholesky for near-PD matrices during optimization loops.
safe_chol_factor <- function(A, jitter = 1e-8, maxit = 8L) {
  A <- (A + t(A)) / 2

  R <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R)) {
    return(list(R = R, ok = TRUE, jitter = 0))
  }

  scale_diag <- max(1, mean(abs(diag(A))), na.rm = TRUE)
  lambda <- jitter * scale_diag

  for (ii in seq_len(maxit)) {
    A_try <- A
    diag(A_try) <- diag(A_try) + lambda
    R <- tryCatch(chol(A_try), error = function(e) NULL)
    if (!is.null(R)) {
      return(list(R = R, ok = TRUE, jitter = lambda))
    }
    lambda <- lambda * 10
  }

  list(R = NULL, ok = FALSE, jitter = NA_real_)
}

invert_hessian_robust <- function(hessian, tol = 1e-8, scale = 1) {
  if (is.null(hessian)) {
    return(list(
      vcov = NULL,
      se = NULL,
      ok = FALSE,
      method = "none",
      message = "hessian is NULL"
    ))
  }

  H <- as.matrix(hessian)
  if (nrow(H) != ncol(H) || any(!is.finite(H))) {
    return(list(
      vcov = NULL,
      se = NULL,
      ok = FALSE,
      method = "none",
      message = "hessian is not a finite square matrix"
    ))
  }

  H <- (H + t(H)) / 2
  scale <- as.numeric(scale[1])
  if(!is.finite(scale) || scale <= 0) {
    scale <- 1
  }

  invalid <- function(message) list(vcov=NULL,se=rep(NA_real_,nrow(H)),
    ok=FALSE,method="none",scale=scale,message=message)
  if(any(diag(H) <= 0)) return(invalid("Hessian is not positive definite."))
  d <- sqrt(diag(H))
  normalized <- H / outer(d,d)
  ev <- eigen(normalized,symmetric=TRUE,only.values=TRUE)$values
  if(min(ev) <= .Machine$double.eps * nrow(H) * max(abs(ev)))
    return(invalid("Hessian is singular, indefinite, or numerically unidentified."))
  vcov <- tryCatch(chol2inv(chol(H)), error=function(e) NULL)
  if(is.null(vcov)) return(invalid("Hessian is not positive definite."))
  method <- "chol2inv"
  msg <- NULL

  vcov <- scale * vcov
  diag_v <- diag(vcov)
  se <- rep(NA_real_, length(diag_v))
  good <- is.finite(diag_v) & diag_v >= 0
  se[good] <- sqrt(diag_v[good])

  list(
    vcov = vcov,
    se = se,
    ok = TRUE,
    method = method,
    scale = scale,
    message = msg
  )
}




unique_names <- function(coefficients) {
  unique(c(coefficients[['predictor']], coefficients[['outcome']]))
}

# Horrible hack to keep CRAN happy and suppress NOTES about
# parts of the code that use non-standard evaluation.
# See:
# http://stackoverflow.com/questions/9439256/how-can-i-handle-r-cmd-check-no-visible-binding-for-global-variable-notes-when
# https://github.com/smbache/magrittr/issues/29
utils::globalVariables(c('lhs', 'model', 'model_out_random',
                         'op', 'rhs'))
