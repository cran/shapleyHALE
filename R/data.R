#' Demo GBD rates (simulated)
#'
#' A small simulated dataset mimicking GBD cause-specific mortality and YLD rates.
#'
#' @format A data.table with columns:
#' \describe{
#'   \item{measure_id}{1 = mortality, 3 = YLD}
#'   \item{sex_id}{3 = both sexes}
#'   \item{year}{1990 or 2023}
#'   \item{cause_id}{character cause identifier}
#'   \item{cause_name}{cause name}
#'   \item{age_id}{numeric age group ID}
#'   \item{val}{point estimate (rate)}
#'   \item{upper}{upper 95\% UI}
#'   \item{lower}{lower 95\% UI}
#' }
#' @source Simulated for package examples.
"demo_gbd"

