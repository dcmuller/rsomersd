test_that("NA handling drops rows correctly and gives informative errors", {
  skip_if_not(has_fast_kernel(), "Fast kernel not available")
  
  td <- toy_data(n = 30, k = 1, seed = 7)
  x <- td$x; y <- td$Y[,1]
  cl <- factor(sample(1:5, length(x), replace = TRUE))
  
  # Inject NAs
  x[c(2, 10)] <- NA_real_
  y[c(5, 10)] <- NA_real_
  w <- rep(1, length(x))
  w[c(3, 8)] <- NA_real_
  
  expect_error(
    somersd(x, y, weight = w, weight_type = "fweight", cluster = cl),
    regexp = "No valid observations remain"
  )
  
  # Repair NAs
  w[is.na(w)] <- 1
  y[is.na(y)] <- 0
  x[is.na(x)] <- 0
  
  out <- somersd(x, y, weight = w, weight_type = "fweight", cluster = cl)
  expect_s3_class(out, "somersd")
  expect_true(out$diagnostics$n_kept > 0)
})