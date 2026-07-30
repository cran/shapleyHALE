#' Second-order Shapley interaction indices
#'
#' Quantifies pairwise synergies/antagonisms among the leading causes.
#'
#' @param base_mx matrix, baseline mortality rates
#' @param base_yld matrix, baseline YLD rates
#' @param target_mx matrix, target mortality rates
#' @param target_yld matrix, target YLD rates
#' @param causes character vector of all cause IDs
#' @param ages data.frame with age_start and width
#' @param top_n number of leading causes to consider (default 20)
#' @param n_perm number of permutations (default 1000)
#' @param point_est optional named vector of total Shapley values (for ranking)
#' @return data.table with columns cause_A, cause_B, interaction
#' @export
compute_shapley_interactions <- function(base_mx, base_yld,
                                         target_mx, target_yld,
                                         causes, ages,
                                         top_n = 20, n_perm = 1000,
                                         point_est = NULL) {
  base_mx   <- align_mat(base_mx, causes)
  base_yld  <- align_mat(base_yld, causes)
  target_mx <- align_mat(target_mx, causes)
  target_yld <- align_mat(target_yld, causes)

  base_total_mx   <- rowSums(base_mx)
  base_total_yld  <- rowSums(base_yld)
  target_total_mx <- rowSums(target_mx)
  target_total_yld <- rowSums(target_yld)

  hale_base <- compute_hale(base_total_mx, base_total_yld, ages)$HALE0
  delta_mx  <- target_mx - base_mx
  delta_yld <- target_yld - base_yld

  value_fun <- function(S) {
    cur_mx  <- base_total_mx + rowSums(delta_mx[, S == 1, drop = FALSE])
    cur_yld <- base_total_yld + rowSums(delta_yld[, S == 1, drop = FALSE])
    compute_hale(cur_mx, cur_yld, ages)$HALE0 - hale_base
  }

  # select top causes if point_est not given
  if (is.null(point_est)) {
    main <- run_shapley_decomp(base_mx, base_yld, target_mx, target_yld,
                               causes = causes, ages = ages, n_perm = 200)
    point_est <- main$total_effect
  }
  top_causes <- names(sort(abs(point_est), decreasing = TRUE))[1:min(top_n, length(causes))]
  pair_list <- t(combn(top_causes, 2))
  n_pairs <- nrow(pair_list)
  interactions <- setNames(rep(0, n_pairs),
                           paste(pair_list[, 1], pair_list[, 2], sep = ":"))
  n_cause <- length(causes)

  for (m in 1:n_perm) {
    perm <- sample(n_cause)
    for (p in 1:n_pairs) {
      a <- pair_list[p, 1]; b <- pair_list[p, 2]
      idx_a <- which(causes == a); idx_b <- which(causes == b)
      pos_a <- match(idx_a, perm)
      pos_b <- match(idx_b, perm)
      single_pos <- min(pos_a, pos_b)
      S_before <- rep(0, n_cause)
      if (single_pos > 1) S_before[perm[1:(single_pos - 1)]] <- 1
      S_a <- S_before; S_a[idx_a] <- 1
      S_b <- S_before; S_b[idx_b] <- 1
      S_ab <- S_before; S_ab[idx_a] <- 1; S_ab[idx_b] <- 1
      inter <- value_fun(S_ab) - value_fun(S_a) - value_fun(S_b) + value_fun(S_before)
      interactions[p] <- interactions[p] + inter
    }
  }
  interactions <- interactions / n_perm
  data.table::data.table(
    cause_A = pair_list[, 1],
    cause_B = pair_list[, 2],
    interaction = interactions
  )
}

