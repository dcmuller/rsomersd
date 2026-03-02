# Helper: is the fast C++ kernel bound?
has_fast_kernel <- function() {
  exists("tidot_fast_cpp", mode = "function")
}

# Deterministic toy dataset
toy_data <- function(n = 50L, k = 2L, seed = 1L) {
  set.seed(seed)
  x <- rnorm(n)
  Y <- replicate(k, rnorm(n))
  colnames(Y) <- paste0("y", seq_len(k))
  list(x = x, Y = Y)
}