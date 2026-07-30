#' Create cause-rate matrix from GBD-style data.table
#'
#' @param data data.table with columns year, cause_id, age_id, val
#' @param year_val numeric year
#' @param cause_ids character vector of cause IDs
#' @param age_ids numeric vector of age IDs in correct order
#' @return matrix (ages x causes)
#' @export
create_rate_matrix <- function(data, year_val, cause_ids, age_ids) {
  data <- data.table::as.data.table(data)
  dt <- data[year == year_val & cause_id %in% cause_ids & age_id %in% age_ids]
  
  mat <- matrix(0, nrow = length(age_ids), ncol = length(cause_ids),
                dimnames = list(NULL, cause_ids))
  
  if (nrow(dt) > 0) {
    dt_agg <- dt[, .(val = mean(val, na.rm = TRUE)), by = .(age_id, cause_id)]
    row_idx <- match(dt_agg$age_id, age_ids)
    col_idx <- match(dt_agg$cause_id, cause_ids)
    valid <- !is.na(row_idx) & !is.na(col_idx)
    mat[cbind(row_idx[valid], col_idx[valid])] <- dt_agg$val[valid]
  }
  
  return(mat)
}

#' Parametric bootstrap Shapley decomposition
#'
#' Performs bootstrap uncertainty analysis by sampling rates from triangular
#' distributions defined by point estimates and 95% UIs.
#'
#' @param deaths_data data.table with mortality rates (cols: year, cause_id, age_id, val, lower, upper)
#' @param ylds_data data.table with YLD rates (same structure)
#' @param base_year baseline year
#' @param target_year target year
#' @param cause_ids character vector of cause IDs
#' @param age_ids numeric vector of age IDs in correct order
#' @param ages_info data.frame with age_start and width, matching age_ids
#' @param n_boot number of bootstrap iterations (default 1000)
#' @param n_perm_inner number of Shapley permutations per bootstrap (default 5000)
#' @param parallel logical, use parallel processing?
#' @param n_cores number of cores (NULL = detectCores()-1)
#' @return list containing point estimates and bootstrap summaries
#' @export
bootstrap_shapley <- function(deaths_data, ylds_data,
                              base_year, target_year,
                              cause_ids, age_ids, ages_info,
                              n_boot = 1000, n_perm_inner = 5000,
                              parallel = FALSE, n_cores = NULL) {
  bootstrap_one <- function() {
    dx <- deaths_data[year %in% c(base_year, target_year) &
                      cause_id %in% cause_ids & age_id %in% age_ids]
    dx[, lower := pmax(lower, 0)]
    dx[, upper := pmin(upper, 1)]
    dx[, mx_sampled := rtriang(.N, a = lower, b = upper, c = val)]
    dx[mx_sampled < 0, mx_sampled := 0]

    yx <- ylds_data[year %in% c(base_year, target_year) &
                    cause_id %in% cause_ids & age_id %in% age_ids]
    yx[, lower := pmax(lower, 0)]
    yx[, upper := pmin(upper, 1)]
    yx[, yld_sampled := rtriang(.N, a = lower, b = upper, c = val)]
    yx[yld_sampled < 0, yld_sampled := 0]

    to_mat <- function(dt, yr, val_col) {
      sub <- dt[year == yr]
      mat <- data.table::dcast(sub, age_id ~ cause_id, value.var = val_col)
      mat <- mat[order(match(age_id, age_ids))]
      mat <- as.matrix(mat[, -1])
      mat[is.na(mat)] <- 0
      res <- matrix(0, nrow = nrow(mat), ncol = length(cause_ids),
                    dimnames = list(NULL, cause_ids))
      common <- intersect(colnames(mat), cause_ids)
      if (length(common)) res[, common] <- mat[, common, drop = FALSE]
      res
    }
    base_mx    <- to_mat(dx, base_year, "mx_sampled")
    target_mx  <- to_mat(dx, target_year, "mx_sampled")
    base_yld   <- to_mat(yx, base_year, "yld_sampled")
    target_yld <- to_mat(yx, target_year, "yld_sampled")

    res <- run_shapley_decomp(base_mx, base_yld, target_mx, target_yld,
                              causes = cause_ids, ages = ages_info,
                              n_perm = n_perm_inner)
    list(total = res$total_effect,
         death = res$death_effect,
         disab = res$disability_effect)
  }

  if (parallel) {
    if (is.null(n_cores)) n_cores <- parallel::detectCores() - 1
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    on.exit(parallel::stopCluster(cl))
    results_list <- foreach::foreach(b = 1:n_boot,
                                     .packages = c("data.table", "shapleyHALE")) %dopar% {
      bootstrap_one()
    }
  } else {
    results_list <- vector("list", n_boot)
    for (b in 1:n_boot) results_list[[b]] <- bootstrap_one()
  }

  total_boot <- do.call(rbind, lapply(results_list, `[[`, "total"))
  death_boot <- do.call(rbind, lapply(results_list, `[[`, "death"))
  disab_boot <- do.call(rbind, lapply(results_list, `[[`, "disab"))

  summarize_mat <- function(mat, point) {
    median_est <- apply(mat, 2, median, na.rm = TRUE)
    lower_ci   <- apply(mat, 2, quantile, 0.025, na.rm = TRUE)
    upper_ci   <- apply(mat, 2, quantile, 0.975, na.rm = TRUE)
    data.table::data.table(cause_id = colnames(mat),
                           point_est = point,
                           median = median_est,
                           lower = lower_ci,
                           upper = upper_ci)
  }

  point_res <- run_shapley_decomp(
    create_rate_matrix(deaths_data, base_year, cause_ids, age_ids),
    create_rate_matrix(ylds_data, base_year, cause_ids, age_ids),
    create_rate_matrix(deaths_data, target_year, cause_ids, age_ids),
    create_rate_matrix(ylds_data, target_year, cause_ids, age_ids),
    causes = cause_ids, ages = ages_info, n_perm = n_perm_inner
  )

  list(point_total   = point_res$total_effect,
       point_death   = point_res$death_effect,
       point_disab   = point_res$disability_effect,
       boot_total    = summarize_mat(total_boot, point_res$total_effect),
       boot_death    = summarize_mat(death_boot, point_res$death_effect),
       boot_disab    = summarize_mat(disab_boot, point_res$disability_effect))
}

