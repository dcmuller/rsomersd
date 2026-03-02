test_that("weights and clusters behave consistently", {
  skip_if_not(has_fast_kernel(), "Fast kernel not available")
  
  td <- toy_data(n = 120, k = 2, seed = 42)
  x <- td$x
  Y <- td$Y
  cl <- factor(sample(1:12, length(x), replace = TRUE))
  
  # No weights
  out0 <- somersd(x, Y, cluster = cl)
  
  # fweights = ones → should match
  fw <- rep(1, length(x))
  out1 <- somersd(x, Y, weight = fw, weight_type = "fweight", cluster = cl)
  
  expect_equal(out0$theta, out1$theta, tolerance = 1e-12)
  expect_equal(diag(out0$vcov_raw), diag(out1$vcov_raw), tolerance = 1e-12)
  
  # iweights: proportional scaling of both iweight and cfweight produces same ratio
  iw <- runif(length(x), min = 0.5, max = 1.5)
  cfw <- rep(1, length(x))
  out_iw <- somersd(x, Y, weight = iw, weight_type = "iweight", cfweight = cfw, cluster = cl)
  
  c_scale <- 3
  out_iw2 <- somersd(x, Y, weight = iw * c_scale, weight_type = "iweight",
                     cfweight = cfw * c_scale, cluster = cl)
  
  expect_equal(out_iw$theta, out_iw2$theta, tolerance = 1e-12)
})