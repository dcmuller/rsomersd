test_that("somersd basic workflow returns expected structure", {
  skip_if_not(has_fast_kernel(), "Fast kernel not available")
  
  td <- toy_data(n = 40, k = 3, seed = 123)
  out <- somersd(td$x, td$Y)
  
  expect_s3_class(out, "somersd")
  expect_length(out$theta, 3)
  expect_true(is.matrix(out$vcov_raw))
  expect_true(is.matrix(out$vcov_transformed))
  expect_equal(length(out$se_raw), 3)
  expect_equal(length(out$se_transformed), 3)
  
  # S3 methods
  expect_invisible(print(out))
  expect_type(summary(out), "list")
})