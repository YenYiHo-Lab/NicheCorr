// Closed-form first-order screen (Supplementary S4): per-pair score test with
// sandwich variance, and Demmler-Reinsch penalized correlation curves.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>

// [[Rcpp::export(.ncj_screen_pairs_cpp)]]
Rcpp::List ncj_screen_pairs_cpp(Rcpp::NumericMatrix R, Rcpp::NumericMatrix V,
                                      Rcpp::IntegerVector gi, Rcpp::IntegerVector gj,
                                      Rcpp::NumericMatrix Bt) {
        const int n = R.nrow(), kk = Bt.nrow(), P = gi.size();
        if (Bt.ncol() != n || gj.size() != P) Rcpp::stop("dimension mismatch");
        Rcpp::NumericVector rho0(P), rob(P), mod(P);
        std::vector<double> S(kk), BW(kk), BE(kk), BBW(kk * kk), BBE(kk * kk),
                            A(kk * kk), L(kk * kk), z(kk), m(kk);
        auto quad = [&](const std::vector<double>& M) -> double {
          for (int i = 0; i < kk; ++i) for (int j = 0; j <= i; ++j) {
            double v = M[i + kk * j];
            for (int t = 0; t < j; ++t) v -= L[i + kk * t] * L[j + kk * t];
            if (i == j) { if (!(v > 0)) return NA_REAL; L[i + kk * i] = std::sqrt(v); }
            else L[i + kk * j] = v / L[j + kk * j];
          }
          double q = 0;
          for (int i = 0; i < kk; ++i) {
            double v = S[i];
            for (int t = 0; t < i; ++t) v -= L[i + kk * t] * z[t];
            z[i] = v / L[i + kk * i]; q += z[i] * z[i];
          }
          return q;
        };
        for (int p = 0; p < P; ++p) {
          const double *r1 = &R(0, gi[p]), *r2 = &R(0, gj[p]),
                       *v1 = &V(0, gi[p]), *v2 = &V(0, gj[p]);
          double su = 0, sw = 0;
          for (int c = 0; c < n; ++c) { su += r1[c] * r2[c]; sw += v1[c] * v2[c]; }
          const double rh = su / sw;
          std::fill(S.begin(), S.end(), 0.); std::fill(BW.begin(), BW.end(), 0.);
          std::fill(BE.begin(), BE.end(), 0.); std::fill(BBW.begin(), BBW.end(), 0.);
          std::fill(BBE.begin(), BBE.end(), 0.);
          double se2 = 0;
          for (int c = 0; c < n; ++c) {
            const double w = v1[c] * v2[c], e = r1[c] * r2[c] - rh * w, e2 = e * e;
            const double* b = &Bt(0, c);
            se2 += e2;
            for (int i = 0; i < kk; ++i) {
              S[i] += e * b[i]; BW[i] += w * b[i]; BE[i] += e2 * b[i];
              for (int j = 0; j <= i; ++j) {
                const double bb = b[i] * b[j];
                BBW[i + kk * j] += w * bb; BBE[i + kk * j] += e2 * bb;
              }
            }
          }
          for (int i = 0; i < kk; ++i) for (int j = 0; j < i; ++j) {
            BBW[j + kk * i] = BBW[i + kk * j]; BBE[j + kk * i] = BBE[i + kk * j];
          }
          for (int i = 0; i < kk; ++i) m[i] = BW[i] / sw;
          for (int j = 0; j < kk; ++j) for (int i = 0; i < kk; ++i)
            A[i + kk * j] = BBE[i + kk * j] - m[i] * BE[j] - BE[i] * m[j] + se2 * m[i] * m[j];
          rob[p] = quad(A);
          for (int j = 0; j < kk; ++j) for (int i = 0; i < kk; ++i)
            A[i + kk * j] = BBW[i + kk * j] - BW[i] * BW[j] / sw;
          mod[p] = quad(A);
          rho0[p] = rh;
        }
        return Rcpp::List::create(Rcpp::_["rho0"] = rho0, Rcpp::_["robust"] = rob,
                                  Rcpp::_["model"] = mod);
      }

// [[Rcpp::export(.ncj_dr_curve_cpp)]]
Rcpp::List ncj_dr_curve_cpp(Rcpp::NumericMatrix R, Rcpp::NumericMatrix V,
                                  Rcpp::IntegerVector gi, Rcpp::IntegerVector gj,
                                  Rcpp::NumericMatrix Xt, Rcpp::NumericMatrix S,
                                  Rcpp::NumericVector loglam) {
        const int n = R.nrow(), k = Xt.nrow(), P = gi.size(), G = loglam.size();
        if (Xt.ncol() != n || S.nrow() != k || S.ncol() != k || gj.size() != P)
          Rcpp::stop("dimension mismatch");
        Rcpp::NumericMatrix beta(k, P);
        Rcpp::NumericVector lam_out(P), edf_out(P), neff_out(P);
        std::vector<double> M(k*k), L(k*k), T1(k*k), A(k*k), U(k*k), d(k), xu(k), c(k), z(k), tmp(k);
        auto at = [k](std::vector<double>& m, int i, int j) -> double& { return m[i + k*j]; };
        auto jacobi = [&]() {                       // A = U diag(d) U^T, A destroyed
          for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) at(U,i,j) = (i == j);
          double nrm = 0; for (int i = 0; i < k*k; ++i) nrm += A[i]*A[i];
          for (int sweep = 0; sweep < 100; ++sweep) {
            double off = 0;
            for (int q = 1; q < k; ++q) for (int p = 0; p < q; ++p) off += at(A,p,q)*at(A,p,q);
            if (off <= 1e-30 * (nrm + 1e-300)) break;
            for (int q = 1; q < k; ++q) for (int p = 0; p < q; ++p) {
              const double apq = at(A,p,q);
              if (std::fabs(apq) < 1e-300) continue;
              const double th = (at(A,q,q) - at(A,p,p)) / (2*apq);
              const double t = (th >= 0 ? 1. : -1.) / (std::fabs(th) + std::sqrt(th*th + 1));
              const double cs = 1/std::sqrt(t*t + 1), sn = t*cs;
              for (int r = 0; r < k; ++r) { const double a1 = at(A,r,p), a2 = at(A,r,q);
                at(A,r,p) = cs*a1 - sn*a2; at(A,r,q) = sn*a1 + cs*a2; }
              for (int r = 0; r < k; ++r) { const double a1 = at(A,p,r), a2 = at(A,q,r);
                at(A,p,r) = cs*a1 - sn*a2; at(A,q,r) = sn*a1 + cs*a2; }
              for (int r = 0; r < k; ++r) { const double u1 = at(U,r,p), u2 = at(U,r,q);
                at(U,r,p) = cs*u1 - sn*u2; at(U,r,q) = sn*u1 + cs*u2; }
            }
          }
          for (int i = 0; i < k; ++i) d[i] = std::max(at(A,i,i), 0.);
        };
        for (int p = 0; p < P; ++p) {
          const double *r1 = &R(0, gi[p]), *r2 = &R(0, gj[p]),
                       *v1 = &V(0, gi[p]), *v2 = &V(0, gj[p]);
          std::fill(M.begin(), M.end(), 0.); std::fill(xu.begin(), xu.end(), 0.);
          double yWy = 0, neff = 0;
          for (int cc = 0; cc < n; ++cc) {           // one pass over cells
            const double w = v1[cc]*v2[cc];
            if (!(w > 1e-12)) continue;
            const double u = r1[cc]*r2[cc];
            const double* x = &Xt(0, cc);
            yWy += u*u/w; neff += 1;
            for (int i = 0; i < k; ++i) {
              xu[i] += x[i]*u;
              for (int j = 0; j <= i; ++j) at(M,i,j) += w*x[i]*x[j];
            }
          }
          double tr = 0;
          for (int i = 0; i < k; ++i) { for (int j = 0; j < i; ++j) at(M,j,i) = at(M,i,j); tr += at(M,i,i); }
          for (int i = 0; i < k; ++i) at(M,i,i) += 1e-10*tr/k;
          bool ok = true;                             // Cholesky M = L L^T
          std::fill(L.begin(), L.end(), 0.);
          for (int i = 0; i < k && ok; ++i) for (int j = 0; j <= i; ++j) {
            double v = at(M,i,j);
            for (int t = 0; t < j; ++t) v -= at(L,i,t)*at(L,j,t);
            if (i == j) { if (!(v > 0)) { ok = false; break; } at(L,i,i) = std::sqrt(v); }
            else at(L,i,j) = v / at(L,j,j);
          }
          if (!ok) { for (int i = 0; i < k; ++i) beta(i,p) = NA_REAL;
                     lam_out[p] = edf_out[p] = NA_REAL; neff_out[p] = neff; continue; }
          for (int col = 0; col < k; ++col) for (int i = 0; i < k; ++i) {   // T1 = L^-1 S
            double v = S(i,col);
            for (int t = 0; t < i; ++t) v -= at(L,i,t)*at(T1,t,col);
            at(T1,i,col) = v / at(L,i,i);
          }
          for (int col = 0; col < k; ++col) for (int i = 0; i < k; ++i) {   // A = L^-1 T1^T
            double v = at(T1,col,i);
            for (int t = 0; t < i; ++t) v -= at(L,i,t)*at(A,t,col);
            at(A,i,col) = v / at(L,i,i);
          }
          for (int i = 0; i < k; ++i) for (int j = 0; j < i; ++j) {
            const double m = .5*(at(A,i,j) + at(A,j,i)); at(A,i,j) = at(A,j,i) = m; }
          jacobi();
          for (int i = 0; i < k; ++i) {               // c = L^-1 X^T u ; z = U^T c
            double v = xu[i];
            for (int t = 0; t < i; ++t) v -= at(L,i,t)*c[t];
            c[i] = v / at(L,i,i);
          }
          double zz = 0;
          for (int j = 0; j < k; ++j) { double v = 0; for (int i = 0; i < k; ++i) v += at(U,i,j)*c[i];
                                        z[j] = v; zz += v*v; }
          const double rss0 = yWy - zz;
          double best = R_PosInf, bl = loglam[0], be = NA_REAL;
          for (int g = 0; g < G; ++g) {               // GCV in O(k) per lambda
            const double lam = std::exp(loglam[g]);
            double e = 0, r = rss0;
            for (int j = 0; j < k; ++j) { const double s = 1/(1 + lam*d[j]);
              e += s; r += (1 - s)*(1 - s)*z[j]*z[j]; }
            const double den = neff - e;
            const double gcv = den > 0 ? neff*r/(den*den) : R_PosInf;
            if (gcv < best) { best = gcv; bl = loglam[g]; be = e; }
          }
          const double lam = std::exp(bl);
          for (int i = 0; i < k; ++i) { double v = 0;  // tmp = U theta
            for (int j = 0; j < k; ++j) v += at(U,i,j)*z[j]/(1 + lam*d[j]); tmp[i] = v; }
          for (int i = k - 1; i >= 0; --i) {          // L^T beta = tmp
            double v = tmp[i];
            for (int t = i + 1; t < k; ++t) v -= at(L,t,i)*beta(t,p);
            beta(i,p) = v / at(L,i,i);
          }
          lam_out[p] = bl; edf_out[p] = be; neff_out[p] = neff;
        }
        return Rcpp::List::create(Rcpp::_["beta"] = beta, Rcpp::_["loglam"] = lam_out,
                                  Rcpp::_["edf"] = edf_out, Rcpp::_["n_eff"] = neff_out);
      }
