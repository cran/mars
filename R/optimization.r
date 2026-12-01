#' Find regression coefficients
#'
#' Deprecated. Use [model_fit()] for a model fitted to a single correlation
#' matrix or [path_model()] for a model fitted after meta-analytic synthesis.
#'
#' @param model_input Model input as a character string. Multiple models need
#'   to be on their own line. See details for specification.
#' @param R A correlation matrix, most likely this will be the average
#'   correlation matrix outputted from the metafor package.
#' @param ... Currently not used
#'
#' @return A vector of regression coefficient estimates.
#' @importFrom stats as.formula
#' @export
find_reg_coef <- function(model_input, R, ...) {
  .Deprecated(msg = "The find_reg_coef() helper is deprecated. See ?model_fit and ?path_model for supported workflows.")
  path_regression_coef(model_input, R, ...)
}

path_regression_coef <- function(model_input, R, ...) {

  if(length(grep("^\\s*#", model_input, value = TRUE)) == 0) {
    model_input <- trimws(unlist(strsplit(model_input, ".#")))[1]

    if(length(grep("~", unlist(strsplit(model_input, "")))) != 1) {
      stop("Please check the model again")
    }
    try(as.formula(model_input))

    names_r1122 <- trimws(unlist(strsplit(model_input, "~")))

    names_r22 <- names_r1122[1]
    if(length(grep("+", names_r1122[2]))>0){
      names_r11 =  trimws(unlist(strsplit(names_r1122[2], "[+]")))
    }else{
      names_r11 = names_r1122[2]
    }

    if(any(!(names_r11 %in% colnames(R))) | any(!(names_r22 %in% colnames(R)))) {
      stop("A variable in the model does not match with the variables in the correlation matrix")
    }

    R_new = R[c(names_r11, names_r22), c(names_r11, names_r22)]

    R11 = R_new[names_r11, names_r11]
    R12 = R_new[names_r11, names_r22]

    b = as.numeric(solve(R11) %*% R12) # might need  another function
    names(b) <- paste(names_r11, "->", names_r22)

    list(b)

  } else {
    NULL
  }
}



#' Mul R2
#'
#' Deprecated. Use [model_fit()] for a model fitted to a single correlation
#' matrix or [path_model()] for a model fitted after meta-analytic synthesis.
#'
#' @param model_input Model input as a character string. Multiple models need
#'   to be on their own line. Model syntax uses lavann like syntax, see details
#'   for more details about this syntax.
#' @param R A correlation matrix, most likely this will be the average
#'   correlation matrix outputted from the metafor package.
#'
#' @return A vector of names
#' @importFrom stats as.formula
#' @export
Mul_R2 <- function(model_input, R) {
  .Deprecated(msg = "The Mul_R2() helper is deprecated. See ?model_fit and ?path_model for supported workflows.")
  path_multiple_r2(model_input, R)
}

path_multiple_r2 <- function(model_input, R) {

  if(length(grep("^\\s*#", model_input, value=TRUE)) == 0){
    model_input = trimws(unlist(strsplit(model_input, ".#")))[1]

    if(length(grep("~", unlist(strsplit(model_input, "")))) != 1) {
      stop("Please check the model again")
    }
    try(as.formula(model_input))

    names_r1122 = trimws(unlist(strsplit(model_input, "~")))

    names_r22 = names_r1122[1]
    if(length(grep("+", names_r1122[2]))>0){
      names_r11 =  trimws(unlist(strsplit(names_r1122[2], "[+]")))
    }else{
      names_r11 = names_r1122[2]
    }

    if(any(!(names_r11 %in% colnames(R))) | any(!(names_r22 %in% colnames(R)))) {
      stop("A variable in the model does not match with the variables in the correlation matrix")
    }

    R_new = R[c(names_r11, names_r22), c(names_r11, names_r22)]

    R11 = R_new[names_r11, names_r11]
    R12 = R_new[names_r11, names_r22]

    mul_R2 = as.numeric(t(R12) %*% solve(R11) %*% R12) # might need  another function
    names(mul_R2) <- paste(names_r22)

    mul_R2

  } else {
    NULL
  }
}

#' Estimate Regression Coefficients from a Correlation Matrix
#'
#' Deprecated. Use [model_fit()] for a model fitted to a single correlation
#' matrix or [path_model()] for a model fitted after meta-analytic synthesis.
#'
#' @param model_input Model input as a character string. Multiple models need
#'   to be on their own line. Regression syntax uses a lavaan-like
#'   \code{outcome ~ predictor1 + predictor2} form.
#' @param R A named correlation matrix, typically the pooled correlation matrix
#'   extracted from a fitted \code{\link{mars}} object.
#'
#' @return A list of named vectors of standardized regression coefficients, one
#'   element per regression equation in \code{model_input}.
#' @details
#' Each regression line is parsed independently. For a statement such as
#' \code{y ~ x1 + x2}, the function reorders \code{R} into predictor and
#' outcome blocks and computes the standardized least-squares coefficients as
#' \eqn{R_{xx}^{-1} R_{xy}}. Blank lines and comment lines are ignored by the
#' lower-level model parser.
#'
#' @export
find_B <- function(model_input, R) {
  .Deprecated(msg = "The find_B() helper is deprecated. See ?model_fit and ?path_model for supported workflows.")
  path_equation_coefs(model_input, R)
}

path_equation_coefs <- function(model_input, R) {
  model_line <- trimws(unlist(strsplit(model_input, "\n")))

  model_line <- model_line[which(model_line != "")]

  Result <- sapply(seq_along(model_line), function(xx) {
    path_regression_coef(model_line[xx], R)
    })

  if(sum(sapply(Result, is.null)) > 0) {
    Result <- Result[-which(sapply(Result, is.null))]

    lapply(Result, unlist)

  } else {

    Result
  }

}


#' Build Implied Correlation Matrices for Observed Path Models
#'
#' Deprecated. Use [model_fit()] for a model fitted to a single correlation
#' matrix or [path_model()] for a model fitted after meta-analytic synthesis.
#'
#' @param model_input Model input as a character string. Multiple models need
#'   to be on their own line. Regression syntax uses a lavaan-like
#'   \code{outcome ~ predictor1 + predictor2} form.
#' @param R A named correlation matrix, typically the pooled correlation matrix
#'   extracted from a fitted \code{\link{mars}} object.
#'
#' @return A list containing the directed-effects matrix, residual covariance
#'   matrix, implied correlation matrix, multiple-\eqn{R^2} values, number of
#'   free parameters, and model degrees of freedom.
#' @details
#' This helper builds the RAM-style matrices used by observed-variable path
#' models. Directed paths are stored in \code{A_mat}; residual variances and
#' exogenous covariances are stored in \code{S_mat}; and the implied
#' correlation matrix is computed as
#' \eqn{(I - A)^{-1} S (I - A)^{-T}}.
#'
#' @export
c_mat_ft <- function(model_input, R) {
  .Deprecated(msg = "The c_mat_ft() helper is deprecated. See ?model_fit and ?path_model for supported workflows.")
  path_implied_matrices(model_input, R)
}

path_implied_matrices <- function(model_input, R) {
  A_mat <- matrix(0, nrow = nrow(R), ncol = ncol(R))
  colnames(A_mat) <- colnames(R)
  rownames(A_mat) <- rownames(R)

  path_coef <- path_equation_coefs(model_input, R)
  specified <- matrix(FALSE,nrow(R),ncol(R))

  for(j in seq_along(path_coef)) {
    for(i in seq_along(path_coef[[j]])) {
      A_names <- unlist(strsplit(names(path_coef[[j]][i]), ".->."))
      row <- match(A_names[2],rownames(R));col <- match(A_names[1],colnames(R))
      if(specified[row,col]) stop("Duplicate directed path.")
      specified[row,col] <- TRUE
      A_mat[A_names[2], A_names[1]] <- path_coef[[j]][i]
    }
  }
  remaining <- seq_len(nrow(R))
  while(length(remaining)) {
    roots <- remaining[rowSums(specified[remaining,remaining,drop=FALSE])==0]
    if(!length(roots)) stop("Descriptive regression fitting requires an acyclic path model.")
    remaining <- setdiff(remaining,roots)
  }

  S_mat <- matrix(0, nrow = nrow(R), ncol = ncol(R))
  colnames(S_mat) <- colnames(R)
  rownames(S_mat) <- rownames(R)
  diag(S_mat) <- 1

  exo <- unique(unlist(lapply(strsplit(unlist(lapply(path_coef, function(x) names(x))),
                                      ".->."), function(y) y[2])))

  ind <- setdiff(colnames(R), exo)

  for(i in seq_along(ind)) {
    for(j in seq_along(ind)) {
      S_mat[ind[i], ind[j]] <- R[ind[i], ind[j]]
    }
  }


  model_line <- trimws(unlist(strsplit(model_input, "\n")))

  model_line <- model_line[which(model_line != "")]

  R2 <- sapply(1:length(model_line), function(x) path_multiple_r2(model_line[x], R))

  if(is.list(R2)) {
    R2 <- unlist(R2)
  }

  for(h in 1:length(exo)) {
    S_mat[exo[h], exo[h]] <- 1 - R2[exo[h]]
  }

  names(R2) <- exo

  F_mat <- diag(nrow(R))
  colnames(F_mat) <- colnames(R)
  rownames(F_mat) <- rownames(R)

  I_R <- diag(nrow(R))

  C_mat <- F_mat %*% solve(I_R-A_mat) %*% S_mat %*% t(solve(I_R-A_mat)) %*% t(F_mat)


  if(any(diag(A_mat)!=0) || any(diag(S_mat)<0)) stop("Invalid recursive path model.")
  # Free covariance parameters include all variances, specified paths, and
  # covariances among exogenous variables, even when an estimate equals zero.
  num_freePar <- sum(lengths(path_coef))+ncol(R)+length(ind)*(length(ind)-1)/2
  df <- ncol(R)*(ncol(R)+1)/2 - num_freePar

  list(model_input = model_input,
       A_mat = A_mat,
       S_mat= S_mat,
       F_mat = F_mat,
       C_mat = C_mat,
       Mul_R2 = R2,
       num_freePar= num_freePar,
       df = df)
}

clean_model_lines <- function(model_input) {
  model_line <- trimws(unlist(strsplit(model_input, "\n")))
  model_line <- model_line[nzchar(model_line)]
  model_line[!grepl("^\\s*#", model_line)]
}

is_latent_model_syntax <- function(model_input) {
  model_line <- clean_model_lines(model_input)
  any(grepl("=~|~~", model_line))
}

split_rhs_terms <- function(rhs) {
  terms <- trimws(unlist(strsplit(rhs, "\\+")))
  terms[nzchar(terms)]
}

parse_sem_term <- function(term) {
  term <- trimws(term)
  if(!nzchar(term)) {
    stop("Model term is empty; please check the model syntax")
  }

  parsed <- regmatches(term, regexec("^([+-]?[0-9]*\\.?[0-9]+(?:[eE][+-]?[0-9]+)?)\\s*\\*\\s*(.+)$", term))[[1]]

  if(length(parsed) == 3) {
    value <- suppressWarnings(as.numeric(parsed[2]))
    variable <- trimws(parsed[3])

    if(!is.finite(value) || !nzchar(variable)) {
      stop("Unable to parse fixed parameter term: ", term)
    }

    list(variable = variable,
         free = FALSE,
         value = value,
         start = NA_real_)
  } else {
    list(variable = term,
         free = TRUE,
         value = NA_real_,
         start = NA_real_)
  }
}

append_sem_param <- function(container, entry) {
  container[[length(container) + 1]] <- entry
  container
}

pair_key <- function(i, j) {
  paste0(min(i, j), "::", max(i, j))
}

collect_sem_entries <- function(model_input) {
  model_line <- clean_model_lines(model_input)

  if(length(model_line) == 0) {
    stop("No model statements were found")
  }

  directed <- list()
  covar <- list()

  for(xx in seq_along(model_line)) {
    line <- model_line[xx]

    if(grepl("=~", line, fixed = TRUE)) {
      split_line <- strsplit(line, "=~", fixed = TRUE)[[1]]
      if(length(split_line) != 2) {
        stop("Unable to parse model line: ", line)
      }

      lhs <- trimws(split_line[1])
      rhs_terms <- split_rhs_terms(split_line[2])

      if(!nzchar(lhs) || length(rhs_terms) == 0) {
        stop("Unable to parse model line: ", line)
      }

      for(term in rhs_terms) {
        token <- parse_sem_term(term)
        directed <- append_sem_param(directed, list(
          from = lhs,
          to = token$variable,
          line_id = xx,
          is_measurement = TRUE,
          free = token$free,
          value = token$value,
          start = token$start
        ))
      }

    } else if(grepl("~~", line, fixed = TRUE)) {
      split_line <- strsplit(line, "~~", fixed = TRUE)[[1]]
      if(length(split_line) != 2) {
        stop("Unable to parse model line: ", line)
      }

      lhs <- trimws(split_line[1])
      rhs_terms <- split_rhs_terms(split_line[2])

      if(!nzchar(lhs) || length(rhs_terms) == 0) {
        stop("Unable to parse model line: ", line)
      }

      for(term in rhs_terms) {
        token <- parse_sem_term(term)
        covar <- append_sem_param(covar, list(
          lhs = lhs,
          rhs = token$variable,
          free = token$free,
          value = token$value,
          start = token$start
        ))
      }

    } else if(grepl("~", line, fixed = TRUE)) {
      split_line <- strsplit(line, "~", fixed = TRUE)[[1]]
      if(length(split_line) != 2) {
        stop("Unable to parse model line: ", line)
      }

      lhs <- trimws(split_line[1])
      rhs_terms <- split_rhs_terms(split_line[2])

      if(!nzchar(lhs) || length(rhs_terms) == 0) {
        stop("Unable to parse model line: ", line)
      }

      for(term in rhs_terms) {
        token <- parse_sem_term(term)
        directed <- append_sem_param(directed, list(
          from = token$variable,
          to = lhs,
          line_id = xx,
          is_measurement = FALSE,
          free = token$free,
          value = token$value,
          start = token$start
        ))
      }

    } else {
      stop("Unsupported model operator in line: ", line)
    }
  }

  list(directed = directed, covar = covar)
}

build_sem_spec <- function(model_input, R) {
  observed_names <- colnames(R)
  collected <- collect_sem_entries(model_input)

  directed <- if(length(collected$directed) == 0) {
    data.frame(from = character(), to = character(), line_id = integer(),
               is_measurement = logical(), free = logical(),
               value = numeric(), start = numeric(),
               stringsAsFactors = FALSE)
  } else {
    as.data.frame(do.call(rbind, lapply(collected$directed, as.data.frame)),
                  stringsAsFactors = FALSE)
  }

  covar <- if(length(collected$covar) == 0) {
    data.frame(lhs = character(), rhs = character(), free = logical(),
               value = numeric(), start = numeric(),
               stringsAsFactors = FALSE)
  } else {
    as.data.frame(do.call(rbind, lapply(collected$covar, as.data.frame)),
                  stringsAsFactors = FALSE)
  }

  if(nrow(directed) == 0) {
    stop("No directed paths were found in the model")
  }

  directed$line_id <- as.integer(directed$line_id)
  directed$is_measurement <- as.logical(directed$is_measurement)
  if(any(directed$from[directed$is_measurement] %in% observed_names))
    stop("Latent factor names must differ from observed variable names.")
  directed$free <- as.logical(directed$free)
  directed$value <- as.numeric(directed$value)
  directed$start <- as.numeric(directed$start)

  covar$free <- as.logical(covar$free)
  covar$value <- as.numeric(covar$value)
  covar$start <- as.numeric(covar$start)

  latent_names <- unique(c(
    directed$from[directed$is_measurement],
    setdiff(unique(c(directed$from, directed$to, covar$lhs, covar$rhs)), observed_names)
  ))
  node_names <- c(observed_names, setdiff(latent_names, observed_names))

  measurement_indicators <- unique(directed$to[directed$is_measurement])
  if(any(measurement_indicators %ni% observed_names)) {
    stop("Indicators in '=~' statements must be observed variables found in the correlation matrix")
  }

  for(lat in unique(directed$from[directed$is_measurement])) {
    idx <- which(directed$is_measurement & directed$from == lat)
    scaled_variance <- any(covar$lhs == lat & covar$rhs == lat &
                             !covar$free & is.finite(covar$value) & covar$value > 0)
    if(length(idx) > 0 && !any(!directed$free[idx] & directed$value[idx] != 0) &&
       !scaled_variance) {
      idx <- idx[directed$free[idx]]
      if(!length(idx)) stop("Latent factor has no nonzero scaling loading: ", lat)
      # Marker-variable scaling for latent factors when not explicitly provided.
      directed$free[idx[1]] <- FALSE
      directed$value[idx[1]] <- 1
    }
  }

  missing_nodes <- setdiff(unique(c(directed$from, directed$to, covar$lhs, covar$rhs)), node_names)
  if(length(missing_nodes) > 0) {
    stop("Model contains variables that cannot be resolved: ",
         paste(missing_nodes, collapse = ", "))
  }

  node_index <- stats::setNames(seq_along(node_names), node_names)
  n_nodes <- length(node_names)

  A_fixed <- matrix(0, nrow = n_nodes, ncol = n_nodes)
  S_fixed <- matrix(0, nrow = n_nodes, ncol = n_nodes)
  colnames(A_fixed) <- rownames(A_fixed) <- node_names
  colnames(S_fixed) <- rownames(S_fixed) <- node_names

  free_params <- list()
  used_A <- character()
  used_S <- character()

  add_free <- function(matrix_name, row, col, transform, start, label,
                       op, lhs, rhs, from, to, line_id, is_directed) {
    free_params[[length(free_params) + 1]] <<- data.frame(
      matrix = matrix_name,
      row = row,
      col = col,
      transform = transform,
      start = start,
      label = label,
      op = op,
      lhs = lhs,
      rhs = rhs,
      from = from,
      to = to,
      line_id = line_id,
      is_directed = is_directed,
      stringsAsFactors = FALSE
    )
  }

  directed_table <- directed
  directed_table$row <- integer(nrow(directed_table))
  directed_table$col <- integer(nrow(directed_table))
  directed_table$label <- character(nrow(directed_table))
  directed_table$free_index <- NA_integer_

  for(ii in seq_len(nrow(directed))) {
    r <- node_index[directed$to[ii]]
    c <- node_index[directed$from[ii]]
    key <- paste0(r, "::", c)

    if(key %in% used_A) {
      stop("Duplicate directed path specified: ", directed$from[ii], " -> ", directed$to[ii])
    }
    used_A <- c(used_A, key)

    directed_table$row[ii] <- r
    directed_table$col[ii] <- c
    directed_table$label[ii] <- paste(directed$from[ii], "->", directed$to[ii])

    if(directed$free[ii]) {
      start_val <- ifelse(is.na(directed$start[ii]),
                          ifelse(directed$is_measurement[ii], 0.7, 0.2),
                          directed$start[ii])
      add_free(
        matrix_name = "A",
        row = r,
        col = c,
        transform = "identity",
        start = start_val,
        label = directed_table$label[ii],
        op = ifelse(directed$is_measurement[ii], "=~", "~"),
        lhs = directed$to[ii],
        rhs = directed$from[ii],
        from = directed$from[ii],
        to = directed$to[ii],
        line_id = directed$line_id[ii],
        is_directed = TRUE
      )
    } else {
      A_fixed[r, c] <- directed$value[ii]
    }
  }

  if(length(free_params) > 0) {
    free_df <- do.call(rbind, free_params)
  } else {
    free_df <- data.frame(
      matrix = character(), row = integer(), col = integer(),
      transform = character(), start = numeric(), label = character(),
      op = character(), lhs = character(), rhs = character(),
      from = character(), to = character(), line_id = integer(),
      is_directed = logical(), stringsAsFactors = FALSE
    )
  }

  if(nrow(free_df) > 0) {
    for(ii in seq_len(nrow(directed_table))) {
      idx <- which(
        free_df$matrix == "A" &
          free_df$row == directed_table$row[ii] &
          free_df$col == directed_table$col[ii]
      )
      if(length(idx) == 1) {
        directed_table$free_index[ii] <- idx
      }
    }
  }

  explicit_var_nodes <- character()

  add_s_parameter <- function(lhs, rhs, free, value, start, from_auto = FALSE) {
    r <- node_index[lhs]
    c <- node_index[rhs]
    key <- pair_key(r, c)

    if(key %in% used_S) {
      if(from_auto) {
        return(invisible(NULL))
      }
      stop("Duplicate covariance/variance specification: ", lhs, " ~~ ", rhs)
    }
    used_S <<- c(used_S, key)

    if(r == c) {
      explicit_var_nodes <<- c(explicit_var_nodes, lhs)
    }

    if(free) {
      if(is.na(start)) {
        if(r == c) {
          start <- if(lhs %in% observed_names) log(0.5) else log(1)
        } else {
          start <- 0
        }
      }
      free_df <<- rbind(free_df, data.frame(
        matrix = "S",
        row = r,
        col = c,
        transform = ifelse(r == c, "exp", "identity"),
        start = start,
        label = paste(lhs, "~~", rhs),
        op = "~~",
        lhs = lhs,
        rhs = rhs,
        from = NA_character_,
        to = NA_character_,
        line_id = NA_integer_,
        is_directed = FALSE,
        stringsAsFactors = FALSE
      ))
    } else {
      if(r == c && (!is.finite(value) || value < 0)) {
        stop("Fixed variances must be finite and nonnegative")
      }
      S_fixed[r, c] <<- value
      S_fixed[c, r] <<- value
    }
  }

  if(nrow(covar) > 0) {
    for(ii in seq_len(nrow(covar))) {
      add_s_parameter(
        lhs = covar$lhs[ii],
        rhs = covar$rhs[ii],
        free = covar$free[ii],
        value = covar$value[ii],
        start = covar$start[ii],
        from_auto = FALSE
      )
    }
  }

  for(node in node_names) {
    if(node %ni% explicit_var_nodes) {
      add_s_parameter(
        lhs = node,
        rhs = node,
        free = TRUE,
        value = NA_real_,
        start = NA_real_,
        from_auto = TRUE
      )
    }
  }

  incoming_nodes <- unique(directed$to)
  exogenous_nodes <- setdiff(node_names, incoming_nodes)

  if(length(exogenous_nodes) > 1) {
    exo_pairs <- utils::combn(exogenous_nodes, 2)
    for(ii in seq_len(ncol(exo_pairs))) {
      add_s_parameter(
        lhs = exo_pairs[1, ii],
        rhs = exo_pairs[2, ii],
        free = TRUE,
        value = NA_real_,
        start = 0,
        from_auto = TRUE
      )
    }
  }

  list(
    model_input = model_input,
    observed_names = observed_names,
    node_names = node_names,
    node_index = node_index,
    observed_idx = seq_along(observed_names),
    A_fixed = A_fixed,
    S_fixed = S_fixed,
    free_params = free_df,
    directed_table = directed_table
  )
}

build_sem_matrices <- function(params, spec) {
  A_mat <- spec$A_fixed
  S_mat <- spec$S_fixed

  if(nrow(spec$free_params) > 0) {
    for(ii in seq_len(nrow(spec$free_params))) {
      row <- spec$free_params$row[ii]
      col <- spec$free_params$col[ii]
      transform <- spec$free_params$transform[ii]

      value <- if(transform == "exp") exp(params[ii]) else params[ii]

      if(spec$free_params$matrix[ii] == "A") {
        A_mat[row, col] <- value
      } else {
        S_mat[row, col] <- value
        S_mat[col, row] <- value
      }
    }
  }

  list(A_mat = A_mat, S_mat = S_mat)
}

implied_covariance_sem <- function(A_mat, S_mat, observed_idx) {
  I_mat <- diag(nrow(A_mat))
  inv_part <- tryCatch(solve(I_mat - A_mat), error = function(e) NULL)
  if(is.null(inv_part)) {
    return(NULL)
  }

  sigma_all <- inv_part %*% S_mat %*% t(inv_part)
  sigma_all <- (sigma_all + t(sigma_all)) / 2
  sigma_all[observed_idx, observed_idx, drop = FALSE]
}

model_fit_latent <- function(model_input, R, N) {
  if(!is.numeric(N) || length(N) != 1L || !is.finite(N) || N <= 1)
    stop("N must be a finite number greater than one")
  spec <- build_sem_spec(model_input = model_input, R = R)
  R <- (R + t(R)) / 2
  p <- ncol(R)

  chol_R <- sem_strict_chol(R)
  if(!chol_R$ok) {
    stop("The observed correlation matrix is not positive definite")
  }

  logdet_R <- 2 * sum(log(diag(chol_R$R)))
  n_free <- nrow(spec$free_params)

  objective <- function(params) {
    matrices <- build_sem_matrices(params, spec)
    SigmaHat <- implied_covariance_sem(
      A_mat = matrices$A_mat,
      S_mat = matrices$S_mat,
      observed_idx = spec$observed_idx
    )

    if(is.null(SigmaHat) || any(!is.finite(SigmaHat))) {
      return(1e12)
    }

    chol_sigma <- sem_strict_chol(SigmaHat)
    if(!chol_sigma$ok) {
      return(1e12)
    }

    inv_sigma <- chol2inv(chol_sigma$R)
    logdet_sigma <- 2 * sum(log(diag(chol_sigma$R)))
    fit <- logdet_sigma + sum(diag(R %*% inv_sigma)) - logdet_R - p

    if(!is.finite(fit)) {
      return(1e12)
    }

    fit
  }

  if(n_free > 0) {
    opt <- stats::optim(
      par = spec$free_params$start,
      fn = objective,
      method = "BFGS",
      hessian = TRUE,
      control = list(maxit = 2000)
    )
    params_hat <- opt$par
    convergence <- opt$convergence
    hessian <- opt$hessian
  } else {
    params_hat <- numeric(0)
    convergence <- 0
    hessian <- matrix(0, 0, 0)
  }

  if(convergence != 0) stop("SEM optimization did not converge (code ", convergence, ")")
  fit_value <- objective(params_hat)
  matrices_hat <- build_sem_matrices(params_hat, spec)
  SigmaHat <- implied_covariance_sem(
    A_mat = matrices_hat$A_mat,
    S_mat = matrices_hat$S_mat,
    observed_idx = spec$observed_idx
  )

  if(is.null(SigmaHat) || any(!is.finite(SigmaHat))) {
    stop("SEM optimization failed to produce a finite implied covariance matrix")
  }

  if(!is.finite(fit_value) || fit_value >= 1e11 ||
     !sem_strict_chol(SigmaHat)$ok || !sem_valid_covariance(matrices_hat$S_mat)) {
    stop("Inadmissible SEM solution: latent/residual covariance must be positive semidefinite and implied covariance positive definite")
  }
  jac <- sem_covariance_jacobian(params_hat, spec)
  if(n_free > 0 && sem_jacobian_rank(jac) < n_free) {
    stop("SEM model is locally unidentified: covariance Jacobian is rank deficient")
  }

  df_model <- p * (p + 1) / 2 - n_free
  Chi2 <- max((N - 1) * fit_value, 0)
  pvalue <- if(df_model > 0) {
    stats::pchisq(Chi2, df_model, lower.tail = FALSE)
  } else {
    NA_real_
  }

  SigmaNull <- diag(diag(R))
  chol_null <- safe_chol_factor(SigmaNull)
  inv_null <- chol2inv(chol_null$R)
  logdet_null <- 2 * sum(log(diag(chol_null$R)))
  fit_null <- logdet_null + sum(diag(R %*% inv_null)) - logdet_R - p

  Chi2Null <- max((N - 1) * fit_null, 0)
  dfNull <- p * (p + 1) / 2 - p

  lambda <- max(Chi2 - df_model, 0)
  lambdaNULL <- max(Chi2Null - dfNull, 0)

  CFI_raw <- if(lambdaNULL > 0) {
    1 - lambda / lambdaNULL
  } else {
    NA_real_
  }

  TLI_raw <- if(df_model > 0 && dfNull > 0 && lambdaNULL > 0) {
    1 - (lambda / df_model) / (lambdaNULL / dfNull)
  } else {
    NA_real_
  }

  RMSEA <- if(df_model > 0) {
    sqrt(max(Chi2 - df_model, 0) / ((N - 1) * df_model))
  } else {
    0
  }
  RMSEA_CI <- c(NA_real_, NA_real_)

  diff <- R - SigmaHat
  SRMR_raw <- sqrt(mean((diff[upper.tri(diff, diag = TRUE)])^2))

  fit_idx <- stabilize_fit_indices(
    CFI_raw = CFI_raw,
    TLI_raw = TLI_raw,
    RMSEA_raw = RMSEA,
    SRMR_raw = SRMR_raw
  )

  vcov_info <- invert_hessian_robust(hessian)
  vcov_free <- if(vcov_info$ok) 2 * vcov_info$vcov / (N - 1) else NULL

  directed_table <- spec$directed_table
  directed_table$estimate <- mapply(
    function(r, c) matrices_hat$A_mat[r, c],
    directed_table$row,
    directed_table$col
  )

  directed_cov <- matrix(NA_real_, nrow = nrow(directed_table), ncol = nrow(directed_table))
  if(!is.null(vcov_free) && nrow(vcov_free) > 0 && nrow(directed_table) > 0) {
    for(ii in seq_len(nrow(directed_table))) {
      for(jj in seq_len(nrow(directed_table))) {
        idx_i <- directed_table$free_index[ii]
        idx_j <- directed_table$free_index[jj]
        if(!is.na(idx_i) && !is.na(idx_j)) {
          directed_cov[ii, jj] <- vcov_free[idx_i, idx_j]
        }
      }
    }
  }

  path_coefficients <- lapply(split(seq_len(nrow(directed_table)), directed_table$line_id), function(idx) {
    coef <- directed_table$estimate[idx]
    names(coef) <- directed_table$label[idx]
    coef
  })

  list(
    path_coefficients = path_coefficients,
    directed_table = directed_table,
    directed_vcov = directed_cov,
    convergence = convergence,
    admissible = TRUE,
    identification_rank = sem_jacobian_rank(jac),
    Model = round(c(Chi2 = Chi2, df = df_model, pvalue = pvalue), 4),
    NullModel = c(Chi2Null = Chi2Null, dfNull = dfNull),
    CFI = fit_idx$CFI,
    TLI = fit_idx$TLI,
    RMSEA = fit_idx$RMSEA,
    RMSEA_CI = RMSEA_CI,
    SRMR = fit_idx$SRMR,
    fit_index_raw = fit_idx$raw,
    fit_index_flags = fit_idx$flags,
    A_mat = matrices_hat$A_mat,
    S_mat = matrices_hat$S_mat,
    C_mat = SigmaHat
  )
}

model_fit_observed <- function(model_input, R, method_null = "sem", N) {
  model_result <- path_implied_matrices(model_input, R)

  # Implied correlation matrix
  SigmaHat <-  model_result[['C_mat']]

  path_coef <- path_equation_coefs(model_result[['model_input']], R)

  # MLdisc
  MLdisc <- as.numeric(determinant(SigmaHat,logarithm=TRUE)$modulus) +
    sum(diag(R %*% chol2inv(chol(SigmaHat)))) -
    as.numeric(determinant(R,logarithm=TRUE)$modulus)-ncol(R)

  Chi2 <- max(MLdisc,0) * (N - 1)
  pvalue <- if(model_result$df>0) stats::pchisq(Chi2,model_result$df,lower.tail=FALSE) else NA_real_

  if (method_null == "sem"){
    # sem pacakge chi2Null method
    CC <- diag(diag(R))
    Chi2Null <- (N-1)*(sum(log(diag(R)))-as.numeric(determinant(R,logarithm=TRUE)$modulus))
  }

  dfNull <- ncol(R)*(ncol(R)+1)/2 - ncol(R)

  lambda <- max(Chi2 - model_result[['df']], 0)
  lambdaNULL <- max(Chi2Null - dfNull, 0)

  # CFI & TLI
  CFI_raw <- if(lambdaNULL > 0) 1 - lambda/lambdaNULL else NA_real_
  TLI_raw <- if(model_result[['df']] > 0 && dfNull > 0 && lambdaNULL > 0) {
    1 - (lambda/model_result[['df']])/(lambdaNULL/dfNull)
  } else {
    NA_real_
  }

  # RMSEA
  if(model_result[['df']] <= 0) {
    RMSEA <- NA_real_
    RMSEA_CI <- c(NA_real_, NA_real_)
  } else {
    RMSEA <- sqrt(lambda/((N-1)*model_result[['df']]))
    df <- model_result[['df']]
    max <- N
    tail <- (1 - 0.95)/2

    while (max > 1){
      res <- optimize(function(lam) (tail - pchisq( Chi2, df, ncp = lam))^2,
                      interval=c(0, max))

      if (is.na(res$objective) || res$objective < 0) {
        max <- 0
        warning("cannot find upper bound of RMSEA")
        break
      }
      if (sqrt(res$objective) < tail/100) {
        break
      }
      max <- max/2
    }

    lam_U <- if (max <= 1) NA else res$minimum
    max <- max(max, 1)
    while (max > 1){
      res <- optimize(function(lam) (1 - tail - pchisq(Chi2, df, ncp=lam))^2, interval=c(0, max))
      if (sqrt(res$objective) < tail/100) break
      max <- max/2
      if (is.na(res$objective) || res$objective < 0){
        max <- 0
        warning("cannot find lower bound of RMSEA")
        break
      }
    }
    lam_L <- if (max <= 1) NA else res$minimum
    RMSEA_U <- sqrt(lam_U/((N - (1))*df))
    RMSEA_L <- sqrt(lam_L/((N - (1))*df))

    RMSEA_CI = c(RMSEA_L, RMSEA_U)
  }

  #RMSEA_CI = c(sqrt(N/qchisq(0.975, N)),  sqrt(N/qchisq(0.025, N)))*RMSEA

  # SRMR
  diff <- R - SigmaHat

  uppder_diff <- diff[upper.tri(diff)]

  S_S <- matrix(nrow = nrow(R), ncol = ncol(R))

  for(i in 1:nrow(R)) {
    for(j in i:ncol(R)) {
      S_S[i,j] <- R[i,i]*R[j,j]
    }
  }
  uppder_S_S <- S_S[upper.tri(S_S)]

  SRMR_raw <- sqrt((sum((diag(diff)/ diag(R)^2)^2) +
                  sum((uppder_diff / uppder_S_S)^2)) / (ncol(R)*(ncol(R)+1)/2))

  fit_idx <- stabilize_fit_indices(
    CFI_raw = CFI_raw,
    TLI_raw = TLI_raw,
    RMSEA_raw = RMSEA,
    SRMR_raw = SRMR_raw
  )

  list(path_coefficients = path_coef,
       A_mat=model_result$A_mat,S_mat=model_result$S_mat,C_mat=SigmaHat,
       Model = round(c(Chi2 = Chi2 , df = model_result$df, pvalue =pvalue),4),
       NullModel = c(Chi2Null = Chi2Null, dfNull= dfNull),
       CFI = fit_idx$CFI,
       TLI= fit_idx$TLI,
       RMSEA = fit_idx$RMSEA,
       RMSEA_CI = RMSEA_CI,
       SRMR = fit_idx$SRMR,
       fit_index_raw = fit_idx$raw,
       fit_index_flags = fit_idx$flags)
}

stabilize_fit_indices <- function(CFI_raw, TLI_raw, RMSEA_raw, SRMR_raw) {
  clamp01 <- function(x) {
    if(!is.finite(x)) return(NA_real_)
    min(max(x, 0), 1)
  }

  out <- list(
    CFI = clamp01(CFI_raw),
    TLI = clamp01(TLI_raw),
    RMSEA = if(is.finite(RMSEA_raw)) max(RMSEA_raw, 0) else NA_real_,
    SRMR = clamp01(SRMR_raw),
    raw = c(CFI = CFI_raw, TLI = TLI_raw, RMSEA = RMSEA_raw, SRMR = SRMR_raw),
    flags = c(
      CFI_clipped = is.finite(CFI_raw) && (CFI_raw < 0 || CFI_raw > 1),
      TLI_clipped = is.finite(TLI_raw) && (TLI_raw < 0 || TLI_raw > 1),
      RMSEA_adjusted = is.finite(RMSEA_raw) && RMSEA_raw < 0,
      SRMR_clipped = is.finite(SRMR_raw) && (SRMR_raw < 0 || SRMR_raw > 1)
    )
  )
  out
}

# R: observed correlation matrix
# method_mat: "lavaan" or "Loehlin"
# method_null: "sem" or "sem_QA"
# N: Number of observation


#' Fit Path Models to a Correlation Matrix
#'
#' @param model_input Model input as a character string. Multiple models need
#'   to be on their own line. Regression paths use \code{~}, latent measurement
#'   paths use \code{=~}, and residual variances or covariances use \code{~~}.
#' @param R A named correlation matrix, typically the pooled correlation matrix
#'   extracted from a fitted \code{\link{mars}} object.
#' @param method_null Null-model method for observed-variable path models.
#'   Currently \code{"sem"} uses an independence model with all off-diagonal
#'   correlations set to zero.
#' @param N Sample size greater than one, used for single-sample normal-theory
#'   statistics and conditional covariance. These statistics do not account
#'   for meta-analytic synthesis; use \code{path_model()} for pooled matrices.
#'
#' @return A list containing path coefficients, chi-square fit statistics, CFI,
#'   TLI, RMSEA, SRMR, raw fit-index values, and flags indicating whether
#'   bounded display values were clipped.
#' @details
#' \code{model_fit()} chooses between two fitting paths based on the syntax in
#' \code{model_input}.
#' Numerical asymmetry below a relative tolerance of 1e-6 is symmetrized;
#' larger asymmetry and non-positive-definite input matrices are rejected.
#'
#' For observed-variable path models that use only \code{~}, coefficients are
#' computed algebraically from the supplied correlation matrix. For each
#' regression equation, standardized coefficients are
#' \eqn{R_{xx}^{-1}R_{xy}}. The implied residual covariance matrix is assembled
#' from the observed exogenous correlations and \eqn{1 - R^2} residual
#' variances, and model fit is evaluated with the normal-theory
#' discrepancy between the observed and implied correlation matrices. The
#' SEM-style null model is an independence model with the diagonal of
#' \code{R} retained.
#'
#' For latent-variable or covariance models using \code{=~} or \code{~~}, the
#' function builds RAM-style directed-effect (\code{A}) and residual covariance
#' (\code{S}) matrices and minimizes the normal-theory SEM discrepancy
#' \deqn{
#' F(\theta) = \log|\Sigma(\theta)| +
#'   \mathrm{tr}\{R\Sigma(\theta)^{-1}\} - \log|R| - p,
#' }
#' where \eqn{\Sigma(\theta)} is the model-implied correlation matrix for the
#' observed variables. Optimization is performed with
#' \code{\link[stats]{optim}} using \code{method = "BFGS"}, up to 2000
#' iterations, and a numerical Hessian is requested for downstream uncertainty
#' calculations. Variance parameters are optimized on the log scale to keep
#' them positive. Fixed parameters can be supplied as
#' \code{value * variable}; otherwise the first loading for each unscaled latent
#' factor is fixed to one for marker-variable identification.
#'
#' Chi-square statistics use \code{(N - 1) * F}. Incremental and residual fit
#' indices are derived from the fitted and null discrepancies. CFI, TLI, and
#' SRMR are bounded for display, with raw values returned in
#' \code{fit_index_raw} and clipping indicators returned in
#' \code{fit_index_flags}.
#' @export
#' @importFrom stats optim pchisq optimize
#' @examples
#' Br <-  matrix(c(1.00000000, -0.09773331, -0.1755029,  0.3186775,
#' -0.09773331,  1.00000000,  0.5271873, -0.4175596,
#' -0.17550292,  0.5271872,  1.0000000, -0.4006848,
#' 0.31867753, -0.41755963, -0.4006848,  1.0000000),
#' nrow = 4, byrow = TRUE)
#'
#' colnames(Br) <- c("Performance",  "Self_confidence",  "Cognitive", "Somatic" )
#'
#' rownames(Br) <- colnames(Br)
#'
#' ## Proposed path model
#' model <- "## Regression paths
#' Performance ~  Self_confidence  + Cognitive  + Somatic
#' Self_confidence ~ Cognitive + Somatic "
#'
#' N <- 573
#' model_fit(model_input = model, R = Br,
#'          method_null = "sem", N)
#' model_fit(model_input = model, R = Br,
#'          method_null = "sem", N )
model_fit <- function(model_input, R,
                     #method_mat  = "loehlin",
                     method_null = "sem",
                     N) {
  if(!identical(method_null,"sem")) stop("method_null must be 'sem'.")
  if(!is.numeric(N) || length(N)!=1L || !is.finite(N) || N<=1)
    stop("N must be a finite number greater than one.")
  if(!is.matrix(R) || !is.numeric(R) || nrow(R)!=ncol(R) || any(!is.finite(R)) ||
     is.null(colnames(R)) || anyDuplicated(colnames(R)) ||
     !identical(rownames(R),colnames(R)) ||
     max(abs(R-t(R)))>1e-6*max(1,max(abs(R))) || !sem_strict_chol(R)$ok)
    stop("Supply a named symmetric positive-definite matrix.")
  R <- (R+t(R))/2
  if(!sem_strict_chol(R)$ok) stop("The symmetrized input matrix must be positive definite.")
  if(is_latent_model_syntax(model_input)) {
    model_fit_latent(model_input = model_input, R = R, N = N)
  } else {
    model_fit_observed(model_input = model_input, R = R,
                       method_null = method_null, N = N)
  }
}

# Strict checks here deliberately avoid the jitter used by general numerical helpers.
sem_strict_chol <- function(x) {
  z <- tryCatch(chol(x), error = function(e) NULL)
  list(ok = !is.null(z), R = z)
}

sem_valid_covariance <- function(x, tol = 1e-8) {
  if(!is.matrix(x) || nrow(x) != ncol(x) || any(!is.finite(x))) return(FALSE)
  variances <- diag(x)
  if(any(variances < 0)) return(FALSE)
  zero <- variances == 0
  if(any(zero) && any(x[zero, , drop = FALSE] != 0)) return(FALSE)
  if(all(zero)) return(TRUE)
  # Standardize so tiny factor variances cannot hide impossible correlations
  # beneath an absolute eigenvalue tolerance set by larger residual variances.
  positive <- !zero
  correlation <- x[positive, positive, drop = FALSE] /
    outer(sqrt(variances[positive]), sqrt(variances[positive]))
  ev <- eigen((correlation + t(correlation))/2, symmetric = TRUE, only.values = TRUE)$values
  min(ev) >= -tol
}

sem_covariance_jacobian <- function(params, spec) {
  evaluate <- function(par) {
    m <- build_sem_matrices(par, spec)
    z <- implied_covariance_sem(m$A_mat, m$S_mat, spec$observed_idx)
    z[lower.tri(z, diag = TRUE)]
  }
  if(!length(params)) return(matrix(numeric(), length(evaluate(params)), 0))
  vapply(seq_along(params), function(j) {
    h <- 1e-5 * max(1, abs(params[j]))
    hi <- lo <- params
    hi[j] <- hi[j] + h
    lo[j] <- lo[j] - h
    (evaluate(hi) - evaluate(lo))/(2*h)
  }, numeric(length(evaluate(params))))
}

sem_jacobian_rank <- function(jac) {
  if(!ncol(jac)) return(0L)
  scale <- sqrt(colSums(jac^2))
  if(any(!is.finite(scale))) return(0L)
  jac <- sweep(jac, 2, pmax(scale, 1e-12), "/")
  d <- svd(jac, nu = 0, nv = 0)$d
  sum(d > 1e-7 * max(d, 1))
}
