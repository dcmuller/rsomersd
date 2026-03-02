#' Somers' D with Survey‑Style Weights and Cluster Jackknife
#'
#' @title Somers' D for Clustered/Weighted Data
#'
#' @description
#' This is an R implementation of Roger Newson's somersd Stata package. 
#' Computes Somers' D statistics for a predictor \code{x} and one or
#' more outcomes \code{Y}, following the logic of Stata/Mata's
#' \emph{somersd}, including:
#'
#' * Frequency weights (fweights)
#' * Importance weights (iweights)
#' * Probability weights (pweights)
#' * Clustered delete‑cluster jackknife variance estimation
#' * Optional transformations of final estimates (Harrell's C, Fisher z, arcsin, etc.)
#'
#' @details
#' Supports three pseudovalue schemes:
#'
#' * \code{"bcluster"} — standard delete‑cluster jackknife
#' * \code{"wcluster"} — weighted delete‑cluster jackknife
#' * \code{"vonmises"} — von Mises influence‑function analogue
#'
#'
#' @param x Numeric predictor vector.
#' @param Y Numeric outcome vector or matrix.
#' @param weight Sampling weights (default: none).
#' @param weight_type One of \code{""}, \code{"fweight"}, \code{"iweight"}, \code{"pweight"}.
#' @param cfweight Optional cluster‑frequency weight.
#' @param cluster Optional clustering factor.
#' @param xcen Integer vector in \{-1,0,1\} controlling censoring of \code{x} (left, none, right).
#' @param ycen Integer in \{-1,0,1\} controlling censoring of \code{Y} (left, none, right). Can be provided as a vector (same censoring for each element of Y) or a matrix (each column provides a separate censoring indicator for the columns of Y)
#' @param funtype Cluster jackknife type.
#' @param transf Final transformation applied to the Somers' D estimates.
#' @param taua Logical; TRUE for \eqn{\tau_a}, FALSE for Somers' D.
#'
#' @return A list of class \code{"somersd"} containing estimates, variances, and
#' transformed estimates.
#' 
#' @examples
#' set.seed(1)
#' ## Basic single-outcome Somers' D (uncensored, unweighted)
#' set.seed(1)
#' x <- rnorm(100)
#' y <- rnorm(100)
#' fit1 <- somersd(x, y)
#' fit1$theta                       # point estimate(s)
#' fit1$se_raw                      # standard errors (raw scale)
#' fit1$vcov_raw[1, 1]              # variance on raw scale
#'
#' ## Multiple outcomes (two columns), no censoring, identity transform
#' Y2 <- cbind(y1 = rnorm(120), y2 = rnorm(120))
#' x2 <- rnorm(120)
#' fit2 <- somersd(x2, Y2, transf = "iden")
#' fit2$theta
#' sqrt(diag(fit2$vcov_raw))        # same as fit2$se_raw
#'
#' ## Censoring on X and Y (vector ycen used for all outcomes)
#' ## -1 = left-censored, 0 = uncensored, +1 = right-censored
#' n  <- 150
#' x3 <- rnorm(n)
#' y3 <- rnorm(n)
#' xcen3 <- sample(c(-1L, 0L, 1L), n, replace = TRUE, prob = c(0.2, 0.6, 0.2))
#' ycen3 <- sample(c(-1L, 0L, 1L), n, replace = TRUE, prob = c(0.2, 0.6, 0.2))
#' fit3 <- somersd(x3, y3, xcen = xcen3, ycen = ycen3)
#' fit3$theta
#'
#' ## Per-outcome censoring: ycen as an n x K matrix (matches Y’s columns)
#' n  <- 180
#' x4 <- rnorm(n)
#' Y4 <- cbind(
#'   yA = rnorm(n),
#'   yB = rnorm(n),
#'   yC = rnorm(n)
#' )
#' # Column-specific censoring patterns
#' ycen4 <- cbind(
#'   sample(c(-1L,0L,1L), n, TRUE, prob = c(0.3, 0.4, 0.3)),  # yA
#'   sample(c(-1L,0L,1L), n, TRUE, prob = c(0.1, 0.8, 0.1)),  # yB
#'   sample(c(-1L,0L,1L), n, TRUE, prob = c(0.2, 0.6, 0.2))   # yC
#' )
#' fit4 <- somersd(x4, Y4, ycen = ycen4)
#' fit4$theta
#' fit4$vcov_raw
#' fit4$vcov_transformed
#'
#' ## Cluster-robust jackknife (delete-cluster) with identity transform
#' n  <- 200
#' x5 <- rnorm(n)
#' Y5 <- cbind(y1 = rnorm(n), y2 = rnorm(n))
#' cl <- factor(sample(1:10, n, replace = TRUE))
#' fit5 <- somersd(x5, Y5, cluster = cl, transf = "iden")
#' fit5$theta
#' fit5$se_raw
#' # Access the full covariance matrices:
#' fit5$vcov_raw
#' fit5$vcov_transformed
#'
#' ## Transformations: Fisher z ("z"), arcsin ("asin"), rho ("rho"), zrho ("zrho"), c ("c")
#' ## (Outputs include transformed estimates `zeta` and transformed SEs.)
#' x6 <- rnorm(120); y6 <- rnorm(120); cl6 <- factor(sample(1:8, 120, TRUE))
#' fit6z   <- somersd(x6, y6, cluster = cl6, transf = "z")
#' fit6asin<- somersd(x6, y6, cluster = cl6, transf = "asin")
#' fit6rho <- somersd(x6, y6, cluster = cl6, transf = "rho")
#' fit6z$zeta; fit6z$se_transformed
#'
#' ## Weight types:
#' ##  - fweights (frequency weights): integers; identical to replication
#' ##  - iweights (importance weights): positive reals
#' ##  - pweights (probability weights): positive reals
#' \donttest{
#' n  <- 150
#' xw <- rnorm(n); yw <- rnorm(n); clw <- factor(sample(1:12, n, TRUE))
#' fw <- sample(1:3, n, TRUE)       # frequency weights
#' iw <- runif(n, 0.5, 1.5)         # importance weights
#' pw <- runif(n, 0.5, 1.5)         # probability weights
#'
#' fit_fw <- somersd(xw, yw, weight = fw, weight_type = "fweight", cluster = clw)
#' fit_iw <- somersd(xw, yw, weight = iw, weight_type = "iweight", cluster = clw)
#' fit_pw <- somersd(xw, yw, weight = pw, weight_type = "pweight", cluster = clw)
#' }
#'
#' ## Tau-a vs. Somers' D:
#' ##  - taua = TRUE,   tau_a style denominator
#' ##  - taua = FALSE,  Somers' D style denominator (default)
#' xt <- rnorm(100); yt <- rnorm(100); clt <- factor(sample(1:10, 100, TRUE))
#' fit_tauA <- somersd(xt, yt, cluster = clt, taua = TRUE)
#' fit_D    <- somersd(xt, yt, cluster = clt, taua = FALSE)
#' c(tauA = fit_tauA$theta, SomersD = fit_D$theta)
#'
#' 
#' @useDynLib rsomersd, .registration=TRUE
#' @import Rcpp
#' @export
somersd <- function(x, Y,
                    weight = NULL, weight_type = c("", "fweight", "iweight", "pweight"),
                    cfweight = NULL, cluster = NULL,
                    xcen = 0L, ycen = 0L,  # ycen vector or matrix
                    funtype = c("bcluster","wcluster","vonmises"),
                    transf = c("iden","z","asin","rho","zrho","c"),
                    taua = FALSE)
{
  weight_type <- match.arg(weight_type)
  funtype     <- match.arg(funtype)
  transf      <- match.arg(transf)
  
  x <- as.numeric(x)
  Y <- as.matrix(Y)
  
  n0 <- length(x)
  if (nrow(Y) != n0) stop("nrow(Y) must equal length(x)")
  K  <- ncol(Y)
  
  ## x censoring 
  if (!(length(xcen) %in% c(1L, n0)))
    stop("xcen must be length 1 or length(x)")
  xcen <- if (length(xcen) == 1L) rep.int(as.integer(xcen), n0) else as.integer(xcen)
  bad_xc <- which(!(xcen %in% c(-1L,0L,1L)))
  if (length(bad_xc))
    stop("xcen must be in {-1,0,1}")
  
  ## y censoring 
  is_ycen_mat <- is.matrix(ycen)
  if (!is_ycen_mat) {
    # vector mode
    if (!(length(ycen) %in% c(1L, n0)))
      stop("ycen must be length 1 or length(x), or an nxK matrix")
    ycen <- if (length(ycen)==1L) rep.int(as.integer(ycen), n0) else as.integer(ycen)
    bad_y <- which(!(ycen %in% c(-1L,0L,1L)))
    if (length(bad_y))
      stop("ycen must be in {-1,0,1}")
  } else {
    # matrix mode
    if (!all(dim(ycen) == c(n0, K)))
      stop("If ycen is a matrix it must be nxK to match Y")
    storage.mode(ycen) <- "integer"
    bad_y <- sum(!(ycen %in% c(-1L,0L,1L)))
    if (bad_y > 0)
      stop("All entries of ycen matrix must be in {-1,0,1}")
  }
  
  ## clusters
  if (!is.null(cluster) && length(cluster) != n0)
    stop("cluster must have same length as x before filtering")
  
  ## weights
  if (!is.null(cfweight)) {
    cfwei <- as.numeric(cfweight)
    if (is.null(weight)) { ofwei <- cfwei; iwei <- rep.int(1, n0) }
    else if (weight_type=="fweight") { ofwei <- cfwei*as.numeric(weight); iwei <- as.numeric(weight) }
    else { ofwei <- cfwei; iwei <- as.numeric(weight) }
  } else if (!is.null(cluster)) {
    cfwei <- rep.int(1, n0)
    if (is.null(weight)) { ofwei <- rep.int(1, n0); iwei <- rep.int(1, n0) }
    else if (weight_type=="fweight") { ofwei <- as.numeric(weight); iwei <- as.numeric(weight) }
    else { ofwei <- rep.int(1, n0); iwei <- as.numeric(weight) }
  } else {
    if (is.null(weight)) { cfwei <- ofwei <- iwei <- rep.int(1, n0) }
    else if (weight_type=="fweight") { cfwei <- ofwei <- as.numeric(weight); iwei <- rep.int(1, n0) }
    else { cfwei <- ofwei <- rep.int(1, n0); iwei <- as.numeric(weight) }
  }
  
  ## filtering
  is_na_x     <- is.na(x)
  is_na_y_any <- apply(is.na(Y), 1L, any)
  is_bad_w    <- is.na(ofwei) | ofwei==0 | is.na(cfwei) | cfwei==0 | is.na(iwei) | iwei==0
  
  ok <- !(is_na_x | is_na_y_any | is_bad_w)
  
  drop_counts <- list(
    na_x = sum(is_na_x),
    na_any_y = sum(is_na_y_any),
    zero_or_na_weight = sum(is_bad_w),
    invalid_xcen = 0L,
    invalid_ycen = 0L
  )
  
  x     <- x[ok]
  Y     <- Y[ok,,drop=FALSE]
  xcen  <- xcen[ok]
  cfwei <- cfwei[ok]
  ofwei <- ofwei[ok]
  iwei  <- iwei[ok]
  if (!is.null(cluster)) cluster <- as.factor(cluster[ok]) else cluster <- as.factor(seq_len(sum(ok)))
  
  if (is_ycen_mat) ycen <- ycen[ok,,drop=FALSE] else ycen <- ycen[ok]
  
  n <- length(x)
  if (n == 0)
    stop("No valid observations remain after filtering")
  
  ## fast kernel call
  .tidot <- function(a,b,wv,xa,ya) tidot_fast_cpp(a,b,wv,xa,ya)
  
  ## per-cluster 
  idx_list <- split(seq_len(n), cluster)
  
  vidotw <- numeric(n)
  tidotw <- matrix(0, n, 1 + K)
  
  for (idx in idx_list) {
    
    dvidot <- sum(iwei[idx])
    vidotw[idx] <- vidotw[idx] + iwei[idx] * dvidot
    
    # X vs X
    tid_xx <- .tidot(x[idx], x[idx], iwei[idx], xcen[idx], xcen[idx])
    tidotw[idx, 1] <- tidotw[idx, 1] + iwei[idx] * tid_xx
    
    # X vs each Y column with column-specific ycen
    for (j in seq_len(K)) {
      ycen_j <- if (is_ycen_mat) ycen[idx, j] else ycen[idx]
      tid_xy <- .tidot(x[idx], Y[idx, j], iwei[idx], xcen[idx], ycen_j)
      tidotw[idx, 1 + j] <- tidotw[idx, 1 + j] + iwei[idx] * tid_xy
    }
  }
  
  ## overall
  vidot <- numeric(n)
  tidot <- matrix(0, n, 1 + K)
  
  prodwei <- cfwei * iwei
  dvidot_all <- sum(prodwei)
  
  vidot <- vidot + iwei * dvidot_all
  
  tid_xx_all <- .tidot(x, x, prodwei, xcen, xcen)
  tidot[,1]  <- tidot[,1] + iwei * tid_xx_all
  
  for (j in seq_len(K)) {
    ycen_j <- if (is_ycen_mat) ycen[, j] else ycen
    tid_xy_all <- .tidot(x, Y[,j], prodwei, xcen, ycen_j)
    tidot[, 1 + j] <- tidot[, 1 + j] + iwei * tid_xy_all
  }
  
  ## aggregate to clusters
  cfweights <- as.numeric(tapply(cfwei, cluster, max))
  cl_sum    <- function(v) as.numeric(tapply(v, cluster, sum))
  
  pseudmat <- cbind(
    cl_sum(vidot),
    do.call(cbind, lapply(seq_len(ncol(tidot)), function(j) cl_sum(tidot[, j])))
  )
  
  phiiimat <- cbind(
    cl_sum(vidotw),
    do.call(cbind, lapply(seq_len(ncol(tidotw)), function(j) cl_sum(tidotw[, j])))
  )
  
  N_clust <- sum(cfweights)
  
  ## jackknife type
  if (funtype == "wcluster") {
    b_vec   <- if (N_clust > 0) colSums(phiiimat * cfweights)/N_clust else rep(0,ncol(phiiimat))
    phiijack <- v2jackpseud_cpp(phiiimat, matrix(0, nrow(phiiimat), ncol(phiiimat)), cfweights)
    
  } else if (funtype == "vonmises") {
    b_vec   <- if (N_clust > 0) colSums(pseudmat * cfweights)/N_clust else rep(0,ncol(pseudmat))
    phiijack <- v2jackpseud_cpp(pseudmat, phiiimat, cfweights)
    
  } else {  # bcluster
    b_vec   <- if (N_clust <= 1) rep(0,ncol(pseudmat)) else
      colSums((pseudmat - phiiimat) * cfweights) / (N_clust*(N_clust-1))
    phiijack <- u2jackpseud_cpp(pseudmat, phiiimat, cfweights)
  }
  
  ## covariance of pseudovalues
  sw    <- sum(cfweights)
  wnorm <- if (sw > 0) (cfweights / sw) else rep(1/length(cfweights), length(cfweights))
  
  b_jk     <- colSums(phiijack * wnorm)
  centered <- sweep(phiijack, 2L, b_jk, "-")
  
  Vmat <- if (sw <= 1) {
    matrix(0, ncol(phiijack), ncol(phiijack))
  } else {
    (t(centered) %*% (centered * cfweights)) / (sw*(sw-1))
  }
  
  ## ratio + Jacobian 
  if (isTRUE(taua)) {
    Vden <- b_vec[1]
    if (Vden == 0) {
      theta <- rep(0, K)
      vcov_raw <- matrix(0, K, K)
    } else {
      numers <- b_vec[2 + seq_len(K)]
      theta  <- numers / Vden
      J      <- matrix(0, K, 2+K)
      J[,1]  <- - numers/(Vden^2)
      for (j in seq_len(K)) J[j,2+j] <- 1/Vden
      vcov_raw <- J %*% Vmat %*% t(J)
    }
    
  } else {
    Tden <- b_vec[2]
    if (Tden == 0) {
      theta <- rep(0, K)
      vcov_raw <- matrix(0, K, K)
    } else {
      numers <- b_vec[2 + seq_len(K)]
      theta  <- numers / Tden
      J      <- matrix(0, K, 2+K)
      J[,2]  <- - numers/(Tden^2)
      for (j in seq_len(K)) J[j,2+j] <- 1/Tden
      vcov_raw <- J %*% Vmat %*% t(J)
    }
  }
  names(theta) <- colnames(Y)
  colnames(vcov_raw) <- names(theta)
  rownames(vcov_raw) <- names(theta)
  
  ## transformation 
  tr    <- somd_transf_exact_cpp(transf, matrix(theta, ncol=1))
  zeta  <- as.numeric(tr$zeta)
  names(zeta) <- names(theta)
  dz    <- as.numeric(tr$dzeta)
  names(dz) <- names(theta)
  Dz    <- diag(dz, length(dz))
  vcov_transformed <- Dz %*% vcov_raw %*% Dz
  colnames(vcov_transformed) <- names(theta)
  rownames(vcov_transformed) <- names(theta)
  
  ## return
  out <- list(
    theta            = theta,
    zeta             = zeta,
    vcov_raw         = vcov_raw,
    vcov_transformed = vcov_transformed,
    se_raw           = sqrt(diag(vcov_raw)),
    se_transformed   = sqrt(diag(vcov_transformed)),
    transf           = transf,
    diagnostics      = list(
      b_vector  = b_vec,
      b_jk      = b_jk,
      N_clust   = N_clust,
      cfweights = cfweights,
      drop_counts = drop_counts,
      n_input   = n0,
      n_kept    = n
    )
  )
  class(out) <- "somersd"
  out
}


#' Print method for Somers' D
#'
#' @export
print.somersd <- function(x, ...) {
  cat("Somers' D estimates (K =", length(x$theta), ")\n", sep = "")
  df <- data.frame(data.frame(
    theta = as.numeric(x$theta),
    se_raw = as.numeric(x$se_raw),
    zeta = as.numeric(x$zeta),
    se_transformed = as.numeric(x$se_transformed))
  )
  rownames(df) <- names(x$theta)
  print(df)
  cat("\nClusters:", x$diagnostics$N_clust, "\nTransformation:", x$transf)
  invisible(x)
}

#' Summary method for Somers' D
#'
#' @export
summary.somersd <- function(object, ...) {
  list(
    estimates = data.frame(
      theta = as.numeric(object$theta),
      se_raw = as.numeric(object$se_raw),
      zeta = as.numeric(object$zeta),
      se_transformed = as.numeric(object$se_transformed),
      row.names=names(object$theta)
    ),
    transf = object$transf
  )
}

#' Forward Somers' D transform
#' @param transf one of "iden","z","asin","rho","zrho","c"
#' @param theta  numeric matrix (nxK or Kx1)
#' @export
somd_transf <- function(transf, theta) {
  somd_transf_exact_cpp(transf, matrix(theta, ncol=1))
}

#' Inverse Somers' D transform
#' @param transf one of "iden","z","asin","rho","zrho","c"
#' @param zeta   numeric matrix (nxK or Kx1)
#' @export
somd_invtransf <- function(transf, zeta) {
  somd_invtransf_exact_cpp(transf, matrix(zeta, ncol=1))
}