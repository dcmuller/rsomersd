#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>

using namespace Rcpp;

// Fenwick Tree
struct Fenwick {
  int N;
  std::vector<double> ft;
  Fenwick(int n) : N(n), ft(n + 1, 0.0) {}
  inline void add(int i, double v) {
    for (; i <= N; i += (i & -i)) ft[i] += v;
  }
  inline double sum(int i) const {
    double s = 0.0;
    for (; i > 0; i -= (i & -i)) s += ft[i];
    return s;
  }
  inline double range(int l, int r) const {
    if (l > r) return 0.0;
    return sum(r) - sum(l - 1);
  }
};

// Helpers
static inline IntegerVector ensure_int_vec(const IntegerVector &v, int n) {
  if (v.size() == n) return v;
  if (v.size() == 1) return IntegerVector(n, v[0]);
  stop("xcen/ycen must be length 1 or length(x)");
}

static inline NumericVector ensure_num_vec(const NumericVector &v, int n) {
  if (v.size() == n) return v;
  if (v.size() == 1) return NumericVector(n, v[0]);
  stop("weight vector must be length 1 or length(x)");
}

static inline double safe_mat(const NumericMatrix &M, int i, int j) {
  return M(std::min(i, M.nrow() - 1), std::min(j, M.ncol() - 1));
}

static inline double clamp_unit(double v) {
  if (R_IsNA(v)) return v;
  if (v >  1.0) return 1.0;
  if (v < -1.0) return -1.0;
  return v;
}

// Somers’ D kernel

// [[Rcpp::export]]
Rcpp::NumericVector tidot_fast_cpp(
    Rcpp::NumericVector x,
    Rcpp::NumericVector y,
    Rcpp::NumericVector w,
    Rcpp::IntegerVector xcen,
    Rcpp::IntegerVector ycen)
{
  using namespace Rcpp;
  
  const int n = x.size();
  w    = ensure_num_vec(w, n);
  xcen = ensure_int_vec(xcen, n);
  ycen = ensure_int_vec(ycen, n);
  
  struct Obs {
    double x, y, w;
    int xc, yc, idx;
  };
  
  std::vector<Obs> v(n);
  for (int i = 0; i < n; ++i) {
    v[i] = { x[i], y[i], w[i], xcen[i], ycen[i], i };
  }
  
  // ---- 1) sort by x ascending ----
  std::sort(v.begin(), v.end(),
            [](const Obs& a, const Obs& b){ return a.x < b.x; });
  
  // ---- 2) coordinate-compress y ----
  std::vector<double> ys(n);
  for (int i = 0; i < n; ++i) ys[i] = v[i].y;
  std::sort(ys.begin(), ys.end());
  ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  const int m = (int)ys.size();
  
  auto rank_y = [&](double y0)->int {
    return 1 + (int)(std::lower_bound(ys.begin(), ys.end(), y0) - ys.begin());
  };
  
  // ---- 3) Output vector ----
  NumericVector out(n); // initialized to 0
  
  // Forward sweep: accumulate contributions from PREVIOUS (j<i)
  // Case: x-sign is NEGATIVE when (j in LEFT-x, i in RIGHT-x)
  // y-sign = +1 if (y_i < y_j) & (yc_i<=0) & (yc_j>=0)
  //        = -1 if (y_j < y_i) & (yc_j<=0) & (yc_i>=0)
  // Contribution to out[i] uses partner's weight w[j]
  Fenwick L_YL_prev(m), L_YR_prev(m); // weights of previous LEFT-x by y-side
  
  for (int k = 0; k < n; ++k) {
    const int yi  = rank_y(v[k].y);
    const double wi = v[k].w;
    const bool i_left_x  = (v[k].xc <= 0);
    const bool i_right_x = (v[k].xc >= 0);
    const bool i_left_y  = (v[k].yc <= 0);
    const bool i_right_y = (v[k].yc >= 0);
    
    double acc = 0.0;
    
    if (i_right_x) {
      if (i_left_y)  acc -= L_YR_prev.range(yi + 1, m);
      if (i_right_y) acc += L_YL_prev.range(1, yi - 1);
    }
    
    out[v[k].idx] += acc; // NOTE: partner weights already inside Fenwicks
    
    // Insert current into "previous LEFT-x" pools for later i
    if (i_left_x) {
      if (i_left_y)  L_YL_prev.add(yi, wi);
      if (i_right_y) L_YR_prev.add(yi, wi);
    }
  }
  
  // Backward sweep: accumulate contributions from NEXT (j>i)
  // Case: x-sign is POSITIVE when (i in LEFT-x, j in RIGHT-x)
  // y-sign = +1 if (y_i < y_j) & (yc_i<=0) & (yc_j>=0)
  //        = -1 if (y_j < y_i) & (yc_j<=0) & (yc_i>=0)
  // Contribution to out[i] uses partner's weight w[j]
  Fenwick R_YL_next(m), R_YR_next(m); // weights of next RIGHT-x by y-side
  
  for (int k = n - 1; k >= 0; --k) {
    const int yi  = rank_y(v[k].y);
    const double wi = v[k].w;
    const bool i_left_x  = (v[k].xc <= 0);
    const bool i_right_x = (v[k].xc >= 0);
    const bool i_left_y  = (v[k].yc <= 0);
    const bool i_right_y = (v[k].yc >= 0);
    
    double acc = 0.0;
    
    if (i_left_x) {
      if (i_left_y)  acc += R_YR_next.range(yi + 1, m);
      if (i_right_y) acc -= R_YL_next.range(1, yi - 1);
    }
    
    out[v[k].idx] += acc; // NOTE: partner weights already inside Fenwicks
    
    // Insert current into "next RIGHT-x" pools for earlier i (when they run)
    if (i_right_x) {
      if (i_left_y)  R_YL_next.add(yi, wi);
      if (i_right_y) R_YR_next.add(yi, wi);
    }
  }
  
  return out;
}

// Jackknife engines

// [[Rcpp::export]]
NumericMatrix u2jackpseud_cpp(NumericMatrix phiidot,
                              NumericMatrix phiii,
                              NumericVector fweight)
{
  const int n = phiidot.nrow(), p = phiidot.ncol();
  NumericMatrix out = clone(phiidot);
  
  long double ntot = 0.0L;
  if (fweight.size() == 1) ntot = (long double)fweight[0] * n;
  else for (int i = 0; i < n; ++i) ntot += (long double)fweight[i];
  
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < p; ++j)
      out(i,j) -= safe_mat(phiii, i, j);
  
  if (ntot < 2.0L) {
    std::fill(out.begin(), out.end(), 0.0);
    return out;
  }
  
  std::vector<long double> cs(p, 0.0L);
  
  if (fweight.size() == 1) {
    long double f = (long double)fweight[0];
    for (int j = 0; j < p; ++j) {
      long double s = 0.0;
      for (int i = 0; i < n; ++i) s += f * (long double)out(i,j);
      cs[j] = s;
    }
  } else {
    for (int j = 0; j < p; ++j) {
      long double s = 0.0;
      for (int i = 0; i < n; ++i) s += (long double)fweight[i] * (long double)out(i,j);
      cs[j] = s;
    }
  }
  
  long double a = ntot - 1.0L;
  long double b = ntot - 2.0L;
  
  for (int j = 0; j < p; ++j) {
    long double ph = cs[j];
    long double t1 = ph / a;
    for (int i = 0; i < n; ++i) {
      long double pij = (long double)out(i,j);
      long double t2 = (ph - 2.0L*pij) / b;
      out(i,j) = (double)(t1 - t2);
    }
  }
  
  return out;
}

// [[Rcpp::export]]
NumericMatrix v2jackpseud_cpp(NumericMatrix phiidot,
                              NumericMatrix phiii,
                              NumericVector fweight)
{
  const int n = phiidot.nrow(), p = phiidot.ncol();
  NumericMatrix out = clone(phiidot);
  
  long double ntot = 0.0L;
  if (fweight.size() == 1) ntot = (long double)fweight[0] * n;
  else for (int i = 0; i < n; ++i) ntot += (long double)fweight[i];
  
  if (ntot < 2.0L) {
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < p; ++j)
        out(i,j) = safe_mat(phiii, i, j);
    return out;
  }
  
  std::vector<long double> cs(p, 0.0L);
  
  if (fweight.size() == 1) {
    long double f = (long double)fweight[0];
    for (int j = 0; j < p; ++j) {
      long double s = 0.0;
      for (int i = 0; i < n; ++i) s += f * (long double)out(i,j);
      cs[j] = s;
    }
  } else {
    for (int j = 0; j < p; ++j) {
      long double s = 0.0;
      for (int i = 0; i < n; ++i) s += (long double)fweight[i] * (long double)out(i,j);
      cs[j] = s;
    }
  }
  
  for (int j = 0; j < p; ++j) {
    long double ph = cs[j];
    long double t1 = ph / ntot;
    for (int i = 0; i < n; ++i) {
      long double pij = (long double)out(i,j);
      long double pii = (long double)safe_mat(phiii, i, j);
      long double t2 = (ph - 2.0L*pij + pii) / (ntot - 1.0L);
      out(i,j) = (double)(t1 - t2);
    }
  }
  
  return out;
}

// Forward transform

// [[Rcpp::export]]
Rcpp::List somd_transf_exact_cpp(std::string transf, NumericMatrix theta)
{
  const int nr = theta.nrow(), nc = theta.ncol();
  NumericMatrix zeta = clone(theta);
  NumericMatrix dzeta(nr, nc);
  
  const double pi = 3.14159265358979323846;
  const double h  = 0.5 * pi;
  
  double tmax = 1.0;
  if (transf == "z" || transf == "asin") tmax = 1.0 - 1e-15;
  else if (transf == "zrho") tmax = 1.0 - 1e-8;
  else if (!(transf == "iden" || transf == "rho" || transf == "c")) {
    std::fill(zeta.begin(), zeta.end(), NA_REAL);
    return List::create(
      _["zeta"] = zeta,
      _["dzeta"] = zeta,
      _["transf"] = transf
    );
  }
  
  // Clamp
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j < nc; ++j) {
      double t = zeta(i,j);
      if (R_IsNA(t)) continue;
      double s = (t >= 0 ? 1.0 : -1.0);
      double a = std::fabs(t);
      if (a > tmax) a = tmax;
      zeta(i,j) = s * a;
    }
    
    if (transf == "iden") {
      std::fill(dzeta.begin(), dzeta.end(), 1.0);
    }
    else if (transf == "z") {
      for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nc; ++j) {
          double t = zeta(i,j);
          dzeta(i,j) = 1.0 / (1.0 - t*t);
          zeta(i,j)  = 0.5 * std::log((1.0 + t)/(1.0 - t));
        }
    }
    else if (transf == "asin") {
      for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nc; ++j) {
          double t = zeta(i,j);
          dzeta(i,j) = 1.0 / std::sqrt(1.0 - t*t);
          zeta(i,j)  = std::asin(t);
        }
    }
    else if (transf == "rho") {
      for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nc; ++j) {
          double t = zeta(i,j);
          dzeta(i,j) = h * std::cos(h * t);
          zeta(i,j)  = std::sin(h * t);
        }
    }
    else if (transf == "zrho") {
      for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nc; ++j) {
          double t = zeta(i,j);
          double d = h * std::cos(h * t);
          double r = std::sin(h * t);
          dzeta(i,j) = d / (1.0 - r*r);
          zeta(i,j)  = 0.5 * std::log((1.0 + r)/(1.0 - r));
        }
    }
    else if (transf == "c") {
      for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nc; ++j) {
          dzeta(i,j) = 0.5;
          zeta(i,j)  = 0.5 * (zeta(i,j) + 1.0);
        }
    }
    
    return List::create(
      _["zeta"] = zeta,
      _["dzeta"] = dzeta,
      _["transf"] = transf
    );
}

// Inverse transform

// [[Rcpp::export]]
Rcpp::List somd_invtransf_exact_cpp(std::string transf, NumericMatrix zeta)
{
  const int nr = zeta.nrow(), nc = zeta.ncol();
  NumericMatrix theta  = clone(zeta);
  NumericMatrix dtheta(nr, nc);
  
  const double pi = 3.14159265358979323846;
  const double h  = 0.5 * pi;
  
  if (transf == "iden") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        theta(i,j)  = zeta(i,j);
        dtheta(i,j) = 1.0;
      }
  }
  else if (transf == "z") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        double z = zeta(i,j);
        double t = std::tanh(z);
        theta(i,j)  = t;
        dtheta(i,j) = 1.0 - t*t;
      }
  }
  else if (transf == "asin") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        double z = zeta(i,j);
        theta(i,j)  = std::sin(z);
        dtheta(i,j) = std::cos(z);
      }
  }
  else if (transf == "rho") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        double z = clamp_unit(zeta(i,j));
        theta(i,j)  = (2.0/pi) * std::asin(z);
        dtheta(i,j) = (2.0/pi) / std::sqrt(std::max(1.0 - z*z, 0.0));
      }
  }
  else if (transf == "zrho") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        double z = zeta(i,j);
        double r = std::tanh(z);
        double root = std::sqrt(std::max(1.0 - r*r, 0.0));
        theta(i,j)  = (2.0/pi) * std::asin(r);
        dtheta(i,j) = (2.0/pi) * root;
      }
  }
  else if (transf == "c") {
    for (int i = 0; i < nr; ++i)
      for (int j = 0; j < nc; ++j) {
        double z = zeta(i,j);
        theta(i,j)  = 2.0*z - 1.0;
        dtheta(i,j) = 2.0;
      }
  }
  else {
    std::fill(theta.begin(), theta.end(), NA_REAL);
    std::fill(dtheta.begin(), dtheta.end(), NA_REAL);
  }
  
  return List::create(
    _["theta"] = theta,
    _["dtheta"] = dtheta,
    _["transf"] = transf
  );
}