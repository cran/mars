#' Helper function to read in data
#'
#' This function builds a list of correlation matrices from data that are in
#' flat files where a correlation matrix is coded into a single row, a
#' common format for coding correlation matrices.
#'
#' @param data Data frame input used to convert to correlation matrices.
#' @param variables A character vector of variable names representing the columns
#'  to convert to a pairwise correlation matrix. Variable names take the following format:
#'  "columnname_rowname" where the name prior to the underscore is the column name and the
#'  name after the underscore is the row name.
#' @param ID A variable name, as a character string, to use as names for the list elements.
#'
#' @return A list of correlation matrices.
#' @details Each supplied pair name is mapped to its actual matrix coordinates;
#'   column order does not change pair identity. Supply every distinct pair once,
#'   with values in `[-1,1]` or NA. Variable names must not contain underscores;
#'   exactly one underscore separates the two variable names. Missing entries are
#'   retained for downstream synthesis. An ID column is optional and supplies list
#'   names; correlation synthesis itself requires independent, distinct study IDs.
#'
#' @examples
#' becker09 <- read.csv(paste0(system.file('raw_data', package = 'mars'),
#'    '/Becker09.csv'))
#' becker09_list <- df_to_corr(becker09,
#'    variables = c('Cognitive_Performance',
#'                  'Somatic_Performance',
#'                  'Selfconfidence_Performance',
#'                  'Somatic_Cognitive',
#'                  'Selfconfidence_Cognitive',
#'                  'Selfconfidence_Somatic'),
#'     ID = 'ID')
#'
#' @export
df_to_corr <- function(data, variables, ID = NULL) {
  if(!is.data.frame(data) || !length(variables) || anyDuplicated(variables) ||
     any(!variables %in% names(data))) stop("Supply distinct correlation column names in data.")
  if(!all(vapply(data[variables], is.numeric, logical(1)))) stop("Correlation columns must be numeric.")
  if(any(!is.na(as.matrix(data[variables])) &
         (!is.finite(as.matrix(data[variables])) | abs(as.matrix(data[variables])) > 1)))
    stop("Correlations must be finite in [-1, 1], or NA.")
  if(!is.null(ID) && (length(ID)!=1L || !ID %in% names(data))) stop("ID must name a data column.")
  data_subset <- data[variables]

  column_row_names <- add_variable_names(data_subset)

  data_list <- lapply(seq_len(nrow(data_subset)), function(xx)
      row_to_matrix(data_subset[xx, ], column_row_names)
    )

  if(!is.null(ID)) names(data_list) <- as.character(data[[ID]])

  data_list

}

row_to_matrix <- function(data, var_names) {
  pairs <- correlation_pair_map(names(data))
  corr_matrix <- matrix(NA_real_,length(var_names),length(var_names),
    dimnames=list(var_names,var_names))
  for(j in seq_len(nrow(pairs))) {
    corr_matrix[pairs[j,1],pairs[j,2]] <- corr_matrix[pairs[j,2],pairs[j,1]] <- as.numeric(data[[j]])
  }
  diag(corr_matrix) <- 1

  colnames(corr_matrix) <- rownames(corr_matrix) <- var_names

  corr_matrix
}

correlation_pair_map <- function(names) {
  pairs <- strsplit(names,"_",fixed=TRUE)
  if(any(lengths(pairs)!=2L) || any(!nzchar(unlist(pairs))))
    stop("Correlation names must contain exactly two variable names separated by one underscore.")
  pairs <- do.call(rbind,pairs)
  keys <- paste(pmin(pairs[,1],pairs[,2]),pmax(pairs[,1],pairs[,2]),sep="\r")
  vars <- unique(as.vector(pairs))
  if(any(pairs[,1]==pairs[,2]) || anyDuplicated(keys) ||
     nrow(pairs)!=length(vars)*(length(vars)-1)/2)
    stop("Supply each distinct off-diagonal variable pair exactly once.")
  pairs
}

add_variable_names <- function(data) {
  correlation_pair_map(names(data))
  var_names <- names(data)

  var_names <- strsplit(var_names, split = "_")

  after_ <- unique(unlist(lapply(seq_along(var_names), function(xx)
    var_names[[xx]][2])))

  before_ <- unique(unlist(lapply(seq_along(var_names), function(xx)
    var_names[[xx]][1])))

  c(after_, before_[!(before_ %in% after_)])

}

extract_var_names <- function(var_names) {

  var_names <- strsplit(var_names, split = "_")

  after_ <- unique(unlist(lapply(seq_along(var_names), function(xx)
    var_names[[xx]][2])))

  before_ <- unique(unlist(lapply(seq_along(var_names), function(xx)
    var_names[[xx]][1])))

  c(after_, before_[!(before_ %in% after_)])

}
