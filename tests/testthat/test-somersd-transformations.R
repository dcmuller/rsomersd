test_that("transformations produce finite outputs", {
  skip_if_not(has_fast_kernel(), "Fast kernel not available")
  
  td <- toy_data(n = 80, k = 2, seed = 99)
  cl <- factor(sample(1:8, length(td$x), replace = TRUE))
  transf_list <- c("iden","z","asin","rho","zrho","c")
  
  res <- lapply(transf_list, function(tr) somersd(td$x, td$Y, cluster = cl, transf = tr))
  names(res) <- transf_list
  
  for (tr in transf_list) {
    expect_true(all(is.finite(res[[tr]]$zeta)))
    expect_true(all(is.finite(res[[tr]]$se_transformed)))
  }
  
  # identity = raw
  expect_equal(res$iden$theta, res$iden$zeta, tolerance = 1e-12)
  expect_equal(res$iden$se_raw, res$iden$se_transformed, tolerance = 1e-12)
})