test_that("tidot_fast_cpp runs and produces sensible output", {
  skip_if_not(has_fast_kernel(), "Fast kernel not available")
  
  td <- toy_data(n = 30, k = 1, seed = 11)
  x <- td$x
  y <- td$Y[,1]
  w <- rep(1, length(x))
  xcen <- ycen <- rep(0L, length(x))
  
  out <- tidot_fast_cpp(x, y, w, xcen, ycen)
  
  expect_type(out, "double")
  expect_length(out, length(x))
  expect_true(all(is.finite(out)))
})
  
  test_that("tidot_fast_cpp respects weights", {
    skip_if_not(has_fast_kernel(), "Fast kernel not available")
    
    td <- toy_data(n = 25, k = 1, seed = 22)
    x <- td$x; y <- td$Y[,1]
    w1 <- rep(1, length(x))
      w2 <- rep(2, length(x))
      xcen <- ycen <- rep(0L, length(x))
      
      out1 <- tidot_fast_cpp(x, y, w1, xcen, ycen)
      out2 <- tidot_fast_cpp(x, y, w2, xcen, ycen)
      
# Doubling weights doubles linear contributions
      expect_equal(out2, 2 * out1, tolerance = 1e-12)
  })