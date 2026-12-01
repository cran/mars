# Display helpers deliberately format copies without changing options or model data.
nma_print_header <- function() {
  cat("Results generated with MARS: v", as.character(utils::packageVersion("mars")), "\n", sep="")
  cat("Printed on: ", format(Sys.time(), "%A, %B %e, %Y"), "\n\n", sep="")
}

nma_validate_digits <- function(digits) {
  if(!is.numeric(digits) || length(digits)!=1L || is.na(digits) ||
     !is.finite(digits) || digits!=floor(digits) || digits<1 || digits>22)
    stop("digits must be one integer from 1 to 22.")
  as.integer(digits)
}

nma_format_numeric <- function(value,digits,decimal=TRUE) {
  trimws(formatC(value,format=if(decimal) "f" else "g",digits=digits,width=0))
}

nma_format_output_table <- function(object,digits,preserve=character(),decimal=TRUE) {
  shown <- object
  p_columns <- c("p_value","p_adjusted","total_p_value","total_p_adjusted","p-value","pval","p","p_adj")
  for(name in names(shown)) {
    value <- shown[[name]]
    if(!is.numeric(value)) next
    if(name %in% preserve) {
      shown[[name]] <- as.character(value)
      next
    }
    if(name %in% p_columns) {
      shown[[name]] <- vapply(value,function(p) {
        if(decimal) {
          if(is.na(p)) return("NA")
          if(p<0.0001) return("<0.0001")
          return(nma_format_numeric(p,max(4L,digits),decimal=TRUE))
        }
        trimws(format.pval(p,digits=digits,eps=.Machine$double.eps))
      },character(1))
    } else if(is.integer(value) || name=="df" || grepl("_df$",name)) {
      shown[[name]] <- trimws(format(value,scientific=FALSE,trim=TRUE))
    } else shown[[name]] <- nma_format_numeric(value,digits,decimal=decimal)
  }
  shown
}

# Label the estimated direction in printed copies, retaining raw identifiers.
nma_label_display_contrasts <- function(object) {
  remaining <- object[,!names(object) %in% c("treatment_1","treatment_2"),drop=FALSE]
  label <- "contrast"
  while(label %in% names(remaining)) label <- paste0(".",label)
  shown <- data.frame(paste(object$treatment_2,object$treatment_1,sep=" - "),
                      stringsAsFactors=FALSE)
  names(shown) <- label
  cbind(shown,remaining)
}

# Native display class for diagnostic tables that otherwise use print.data.frame.
nma_output_table <- function(x) {
  class(x) <- unique(c("nma_output_table",class(x)))
  x
}

#' Print network diagnostic tables without rounding stored results
#'
#' Used by descriptive transitivity, heterogeneity-profile and asymmetry tables.
#' @param x,object A network diagnostic table.
#' @param digits Decimal places, an integer from 1 to 22. P-values below 0.0001
#'   print as `<0.0001`; other p-values use at least four decimal places.
#' @param row.names Display row names (default `FALSE`).
#' @param ... Additional arguments passed to [print.data.frame()].
#' @return `print()` invisibly returns its input. `summary()` returns the table
#'   with the requested precision remembered; numerical values are unchanged.
#' @name network_output
NULL

#' @rdname network_output
#' @export
print.nma_output_table <- function(x,...,digits=getOption("digits"),row.names=FALSE) {
  if(missing(digits) && !is.null(attr(x,"display_digits"))) digits <- attr(x,"display_digits")
  digits <- nma_validate_digits(digits)
  shown <- x; class(shown) <- "data.frame"
  print(nma_format_output_table(shown,digits,preserve=attr(x,"identifier_cols")),...,row.names=row.names)
  invisible(x)
}

#' @rdname network_output
#' @export
summary.nma_output_table <- function(object,...,digits=getOption("digits")) {
  attr(object,"display_digits") <- nma_validate_digits(digits)
  object
}

# Format nested diagnostic summaries, including matrices, without rounding data.
nma_format_nested <- function(x,digits) {
  if(is.data.frame(x)) return(nma_format_output_table(as.data.frame(x),digits))
  if(is.list(x)) return(lapply(x,nma_format_nested,digits=digits))
  if(is.numeric(x)) {
    shown <- nma_format_numeric(x,digits)
    attributes(shown) <- attributes(x)
    return(shown)
  }
  x
}
