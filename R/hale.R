#' Compute health-adjusted life expectancy
#'
#' Sullivan method combining mortality and YLD rates.
#'
#' @param mx numeric vector of age-specific mortality rates (per person-year)
#' @param yld_rate numeric vector of YLD rates (per person-year)
#' @param ages data.frame with columns 'age_start' and 'width'
#' @return list containing HALE0 and LE0
#' @export
#' @examples
#' ages <- data.frame(age_start = c(0,1,5), width = c(1,4,5))
#' compute_hale(c(0.01,0.02,0.05), c(0.1,0.1,0.1), ages)
compute_hale <- function(mx, yld_rate, ages) {
  mx[is.na(mx) | mx < 0] <- 0
  yld_rate[is.na(yld_rate) | yld_rate < 0] <- 0
  if (all(mx == 0)) return(list(HALE0 = 100, LE0 = 100))

  n <- nrow(ages)
  width <- ages$width
  nax_frac <- rep(0.5, n)
  nax_frac[1] <- 0.1

  qx <- numeric(n)
  for (i in 1:(n - 1)) {
    denominator <- 1 + width[i] * (1 - nax_frac[i]) * mx[i]
    qx[i] <- (width[i] * mx[i]) / denominator
    if (is.na(qx[i]) || qx[i] > 1) qx[i] <- 1
    if (qx[i] < 0) qx[i] <- 1
  }
  qx[n] <- 1

  lx <- numeric(n)
  dx <- numeric(n)
  Lx <- numeric(n)
  lx[1] <- 1
  for (i in 1:n) {
    if (i < n) {
      dx[i] <- lx[i] * qx[i]
      Lx[i] <- width[i] * (lx[i] - dx[i]) + width[i] * nax_frac[i] * dx[i]
      lx[i + 1] <- lx[i] - dx[i]
    } else {
      dx[i] <- lx[i]
      Lx[i] <- if (mx[i] > 0) lx[i] / mx[i] else 100
    }
  }
  Tx <- rev(cumsum(rev(Lx)))
  LE0 <- Tx[1] / lx[1]
  if (!is.finite(LE0)) LE0 <- 100

  Hx <- Lx * (1 - yld_rate)
  Tx_H <- rev(cumsum(rev(Hx)))
  HALE0 <- Tx_H[1] / lx[1]
  if (!is.finite(HALE0)) HALE0 <- 100

  list(HALE0 = HALE0, LE0 = LE0)
}

