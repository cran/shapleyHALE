#' Shapley decomposition of HALE change
#'
#' Decomposes the HALE change between baseline and target into additive
#' contributions of individual causes, separating mortality and disability
#' effects.
#'
#' @param base_mx matrix of baseline mortality rates (age x cause)
#' @param base_yld matrix of baseline YLD rates (age x cause)
#' @param target_mx matrix of target mortality rates
#' @param target_yld matrix of target YLD rates
#' @param causes character vector of cause IDs (column names)
#' @param ages data.frame with 'age_start' and 'width'
#' @param n_perm number of random permutations (default 5000)
#' @return list with total_change, total_effect, death_effect, disability_effect
#' @export
run_shapley_decomp <- function(base_mx, base_yld, target_mx, target_yld,
                               causes = NULL, ages, n_perm = 5000) {
  if (is.null(causes)) causes <- colnames(base_mx)
  n_cause <- length(causes)

  # align matrices to full cause list
  base_mx   <- align_mat(base_mx, causes)
  base_yld  <- align_mat(base_yld, causes)
  target_mx <- align_mat(target_mx, causes)
  target_yld <- align_mat(target_yld, causes)

  base_total_mx   <- rowSums(base_mx)
  base_total_yld  <- rowSums(base_yld)
  target_total_mx <- rowSums(target_mx)
  target_total_yld <- rowSums(target_yld)

  hale_base   <- compute_hale(base_total_mx, base_total_yld, ages)$HALE0
  hale_target <- compute_hale(target_total_mx, target_total_yld, ages)$HALE0
  total_change <- hale_target - hale_base

  if (!is.finite(total_change)) {
    warning("Total HALE change is not finite.")
    return(list(total_change = NA_real_,
                total_effect = setNames(rep(NA_real_, n_cause), causes),
                death_effect = setNames(rep(NA_real_, n_cause), causes),
                disability_effect = setNames(rep(NA_real_, n_cause), causes)))
  }

  # General Shapley worker
  shapley_core <- function(delta_mx, delta_yld, total_change) {
    if (!is.finite(total_change))
      return(setNames(rep(NA_real_, n_cause), causes))
    value_fun <- function(S) {
      cur_mx  <- base_total_mx + rowSums(delta_mx[, S == 1, drop = FALSE])
      cur_yld <- base_total_yld + rowSums(delta_yld[, S == 1, drop = FALSE])
      compute_hale(cur_mx, cur_yld, ages)$HALE0 - hale_base
    }
    shapley_sum <- rep(0, n_cause)
    names(shapley_sum) <- causes
    for (m in 1:n_perm) {
      perm <- sample(n_cause)
      S <- rep(0, n_cause)
      v_prev <- 0
      for (j in perm) {
        S[j] <- 1
        v_now <- value_fun(S)
        shapley_sum[j] <- shapley_sum[j] + (v_now - v_prev)
        v_prev <- v_now
      }
    }
    shapley_sum / n_perm
  }

  # 1) total effect (both mx and yld change)
  total_effect <- shapley_core(target_mx - base_mx,
                               target_yld - base_yld,
                               total_change)

  # 2) death effect (only mx changes, yld fixed at baseline)
  death_change <- compute_hale(target_total_mx, base_total_yld, ages)$HALE0 -
                  hale_base
  death_effect <- shapley_core(target_mx - base_mx,
                               base_yld - base_yld,   # all zeros
                               death_change)

  # 3) disability effect (only yld changes, mx fixed at baseline)
  disab_change <- compute_hale(base_total_mx, target_total_yld, ages)$HALE0 -
                  hale_base
  disab_effect <- shapley_core(base_mx - base_mx,     # all zeros
                               target_yld - base_yld,
                               disab_change)

  list(total_change = total_change,
       total_effect = total_effect,
       death_effect = death_effect,
       disability_effect = disab_effect)
}

