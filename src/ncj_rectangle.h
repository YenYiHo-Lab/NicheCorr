#ifndef NICHECORR_RECTANGLE_HPP
#define NICHECORR_RECTANGLE_HPP
// Deterministic Gaussian rectangle probabilities for the DISCRETE copula PMF.
// No R dependency. Integrates a conditional normal probability in log space.
#include <cmath>
#include <vector>
#include <limits>
#include <stdexcept>
#include <algorithm>

namespace ncj {
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double LN2PI = 1.837877066409345483560659472811;
inline double logadd(double a, double b) {
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  const double m=std::max(a,b);
  return m+std::log1p(std::exp(std::min(a,b)-m));
}
inline double logcdf(double x) {
  if (x == -INFINITY) return -INFINITY;
  if (x == INFINITY) return 0.;
  if (x < -10.) {
    const double z=-x;
    double cf=0.;
    for (int k=100; k>=1; --k) cf=k/(z+cf);
    return -.5*z*z-.5*LN2PI-std::log(z+cf);
  }
  if (x > 0.) return std::log1p(-.5*std::erfc(x/std::sqrt(2.)));
  return std::log(.5*std::erfc(-x/std::sqrt(2.)));
}
// Inverse normal from a log probability <= log(1/2). Acklam starting value,
// followed by Halley refinements against the log-CDF above.
inline double qnorm_loglower(double lp) {
  if (lp == -INFINITY) return -INFINITY;
  if (!std::isfinite(lp) || lp > -0.6931471805599453094+1e-14)
    throw std::runtime_error("invalid log probability for normal quantile");
  double x;
  if (lp < std::log(.02425)) {
    const double q=std::sqrt(-2.*lp);
    x=(((((-.007784894002430293*q-.3223964580411365)*q-2.400758277161838)*q-2.549732539343734)*q+4.374664141464968)*q+2.938163982698783)/
      ((((.007784695709041462*q+.3224671290700398)*q+2.445134137142996)*q+3.754408661907416)*q+1.);
  } else {
    const double q=std::exp(lp)-.5, r=q*q;
    x=(((((-39.69683028665376*r+220.9460984245205)*r-275.9285104469687)*r+138.3577518672690)*r-30.66479806614716)*r+2.506628277459239)*q/
      (((((-54.47609879822406*r+161.5858368580409)*r-155.6989798598866)*r+66.80131188771972)*r-13.28068155288572)*r+1.);
  }
  for (int k=0;k<3;++k) {
    const double lphi=-.5*x*x-.5*LN2PI;
    const double dx=std::exp(lp-lphi)*std::expm1(logcdf(x)-lp);
    x-=dx/(1.+.5*x*dx);
  }
  return x;
}
inline double logdiff(double a, double b) {
  if (b == -INFINITY) return a;
  if (!(a>b)) throw std::runtime_error("collapsed normal interval");
  return a+std::log(-std::expm1(b-a));
}
inline double loginterval(double a,double b) {
  if (!(a<b)) throw std::runtime_error("nonpositive normal interval");
  if (a>=0.) return logdiff(logcdf(-a),logcdf(-b));
  if (b<=0.) return logdiff(logcdf(b),logcdf(a));
  return std::log(.5*(std::erf(b/std::sqrt(2.))-std::erf(a/std::sqrt(2.))));
}
struct Rule {
  std::vector<double> x,w;
  explicit Rule(int n): x(n),w(n) {
    for(int i=0;i<(n+1)/2;++i) {
      double z=std::cos(PI*(i+.75)/(n+.5)), d=0.;
      for(int it=0;it<50;++it) {
        double p0=1.,p1=z;
        for(int j=2;j<=n;++j) { double p=((2*j-1)*z*p1-(j-1)*p0)/j; p0=p1;p1=p; }
        d=n*(z*p1-p0)/(z*z-1.);
        const double step=p1/d; z-=step;
        if(std::fabs(step)<2e-16) break;
      }
      // Recompute derivative at final root.
      double p0=1.,p1=z;
      for(int j=2;j<=n;++j){double p=((2*j-1)*z*p1-(j-1)*p0)/j;p0=p1;p1=p;}
      d=n*(z*p1-p0)/(z*z-1.);
      const double ww=2./((1.-z*z)*d*d);
      x[i]=-z;x[n-1-i]=z;w[i]=ww;w[n-1-i]=ww;
    }
  }
};
struct Integrand {
  double a,b,c,d,logmass,rho,sd;
  double operator()(double u) const {
    // t=sin^2(pi*u/2) softens integrable endpoint singularities.
    const double ls=std::log(std::sin(.5*PI*u)),lc=std::log(std::cos(.5*PI*u));
    const double lu=logadd(logcdf(a),2.*ls+logmass);
    const double lv=logadd(logcdf(-b),2.*lc+logmass);
    const double z=lu<lv ? qnorm_loglower(lu) : -qnorm_loglower(lv);
    return loginterval((c-rho*z)/sd,(d-rho*z)/sd)+std::log(PI)+ls+lc;
  }
};
inline double quadrature(const Integrand& f,double a,double b,const Rule& rule) {
  const double mid=(a+b)/2., half=(b-a)/2.;
  double out=-INFINITY;
  for(size_t j=0;j<rule.x.size();++j)
    out=logadd(out,std::log(rule.w[j])+f(mid+half*rule.x[j]));
  return std::log(half)+out;
}
inline double adaptive(const Integrand& f,double a,double b,double logtol,int depth) {
  static const Rule lo(12),hi(24);
  const double l=quadrature(f,a,b,lo),h=quadrature(f,a,b,hi);
  if (!std::isfinite(h)) throw std::runtime_error("nonfinite rectangle quadrature");
  if (h+std::log(std::fabs(std::expm1(l-h)))<=logtol) return h;
  if (depth<=0) throw std::runtime_error("rectangle quadrature did not reach tolerance");
  const double m=(a+b)/2.;
  return logadd(adaptive(f,a,m,logtol-std::log(2.),depth-1),adaptive(f,m,b,logtol-std::log(2.),depth-1));
}
inline double rectangle_logpmf(double a,double b,double c,double d,
                               double logp1,double logp2,double rho,
                               double tol=1e-8,int depth=16) {
  if (!(a<b && c<d) || !std::isfinite(logp1) || !std::isfinite(logp2) ||
      logp1>1e-12 || logp2>1e-12 || !std::isfinite(rho) || std::fabs(rho)>=1. ||
      !(tol>0 && tol<.1) || depth<0)
    throw std::runtime_error("invalid Gaussian rectangle inputs");
  if (rho==0.) return logp1+logp2;
  // Integrate over the narrower marginal probability interval.
  if (logp2<logp1) {std::swap(a,c);std::swap(b,d);std::swap(logp1,logp2);}
  const Integrand f{a,b,c,d,logp1,rho,std::sqrt((1.-rho)*(1.+rho))};
  static const Rule initial(24);
  const double scale=quadrature(f,0.,1.,initial);
  const double result=logp1+adaptive(f,0.,1.,std::log(tol)+scale,depth);
  if (!std::isfinite(result) || result>std::min(logp1,logp2)+1e-7)
    throw std::runtime_error("invalid rectangle probability");
  return result;
}
} // namespace ncj
#endif
