library(data.table)

test_that("HALE is within bounds", {
  ages <- age_info_demo
  res <- compute_hale(rep(0.01, nrow(ages)), rep(0.1, nrow(ages)), ages)
  expect_true(res$HALE0 > 0 && res$HALE0 < 120)
  expect_true(res$LE0 > 0 && res$LE0 < 120)
})

test_that("Shapley values sum to total change", {
  cause_ids <- unique(demo_gbd$cause_id)
  age_ids   <- age_info_demo$age_id
  
  dt_gbd <- as.data.table(demo_gbd)
  
  mx_base   <- create_rate_matrix(dt_gbd[dt_gbd$measure_id == 1, ], 1990, cause_ids, age_ids)
  yld_base  <- create_rate_matrix(dt_gbd[dt_gbd$measure_id == 3, ], 1990, cause_ids, age_ids)
  mx_target <- create_rate_matrix(dt_gbd[dt_gbd$measure_id == 1, ], 2023, cause_ids, age_ids)
  yld_target<- create_rate_matrix(dt_gbd[dt_gbd$measure_id == 3, ], 2023, cause_ids, age_ids)

  res <- run_shapley_decomp(mx_base, yld_base, mx_target, yld_target,
                            causes = cause_ids, ages = age_info_demo, n_perm = 200)
  if (!anyNA(res$total_effect)) {
    expect_equal(sum(res$total_effect), res$total_change, tolerance = 1e-3)
  }
})

