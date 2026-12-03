// Discrete Gaussian-copula rectangle probabilities for the NicheCorr joint
// negative-binomial likelihood. See ncj_rectangle.h for the quadrature.
#include <Rcpp.h>
#include "ncj_rectangle.h"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// [[Rcpp::export(.ncj_kernel_info)]]
List ncj_kernel_info() {
#ifdef _OPENMP
  return List::create(_["version"] = 1L, _["openmp"] = true,
                      _["max_threads"] = omp_get_max_threads());
#else
  return List::create(_["version"] = 1L, _["openmp"] = false, _["max_threads"] = 1L);
#endif
}

// [[Rcpp::export(.ncj_rectangles_cpp)]]
List ncj_rectangles_cpp(NumericVector a, NumericVector b, NumericVector c,
                        NumericVector d, NumericVector logp1, NumericVector logp2,
                        NumericVector rho, double tolerance = 1e-8,
                        int max_depth = 16, int nthreads = 1) {
  const R_xlen_t n = a.size();
  if (n == 0 || b.size() != n || c.size() != n || d.size() != n ||
      logp1.size() != n || logp2.size() != n || rho.size() != n)
    stop("Incompatible rectangle vector lengths");
  if (nthreads < 1 || !(tolerance > 0 && tolerance < .1) || max_depth < 0 || max_depth > 24)
    stop("Invalid quadrature or threading controls");
  NumericVector answer(n);
  IntegerVector status(n);
  const double *ap = a.begin(), *bp = b.begin(), *cp = c.begin(), *dp = d.begin(),
               *p1 = logp1.begin(), *p2 = logp2.begin(), *rp = rho.begin();
  double *out = answer.begin();
  int *st = status.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nthreads) schedule(static)
#endif
  for (R_xlen_t i = 0; i < n; ++i) {
    try {
      out[i] = ncj::rectangle_logpmf(ap[i], bp[i], cp[i], dp[i], p1[i], p2[i], rp[i],
                                     tolerance, max_depth);
      st[i] = 0;
    } catch (...) {
      out[i] = NAN;
      st[i] = 1;
    }
  }
  return List::create(_["logpmf"] = answer, _["status"] = status);
}
