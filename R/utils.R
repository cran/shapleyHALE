#' @import data.table
#' @importFrom stats runif median quantile setNames
#' @importFrom utils combn
#' @importFrom foreach %dopar%
NULL

.datatable.aware <- TRUE

# Declare global variables to avoid R CMD check NOTES for data.table NSE
utils::globalVariables(c(
  ".", ".N", ":=",
  "measure_id", "sex_id", "year", "cause_id", "cause_name",
  "age_id", "val", "upper", "lower",
  "mx_sampled", "yld_sampled",
  "median", "quantile", "setNames", "combn"
))

#' Triangular random number generator
#'
#' @param n number of observations
#' @param a lower limit
#' @param b upper limit
#' @param c mode
#' @return numeric vector
#' @keywords internal
rtriang <- function(n, a, b, c) {
  stopifnot(all(a <= c & c <= b, na.rm = TRUE))
  Fc <- (c - a) / (b - a)
  U <- stats::runif(n)
  X <- ifelse(U <= Fc,
              a + sqrt(U * (b - a) * (c - a)),
              b - sqrt((1 - U) * (b - a) * (b - c)))
  X[is.na(X)] <- c[is.na(X)]
  X
}

#' Align matrix columns to a full set of cause IDs
#'
#' @param mat matrix
#' @param full character vector of all column names
#' @return matrix with columns ordered as 'full', missing columns filled with 0
#' @keywords internal
align_mat <- function(mat, full) {
  res <- matrix(0, nrow = nrow(mat), ncol = length(full),
                dimnames = list(NULL, full))
  common <- intersect(colnames(mat), full)
  if (length(common)) res[, common] <- mat[, common, drop = FALSE]
  res
}
