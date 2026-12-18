#include <Rcpp.h>
#include <Rmath.h>
#include <cmath>
#include <vector>
#include "tfce_core.h"

using namespace Rcpp;

// Native fitter for the model class the permutation loop uses: mu ~ linear
// predictor (default link of the family), every other distribution parameter
// constant. Densities, links and starting values follow gamlss.dist.
//
// Two-parameter families (NO, LOGNO, LO, GA, IG, IGAMMA) are fitted to the
// maximum of the likelihood: closed form for NO/LOGNO, otherwise RS-type
// scoring cycles with step halving, run to a much tighter tolerance than
// gamlss's default.
//
// The t family (TF) is different. Its likelihood is unbounded on the small
// samples this package fits (nu -> 0, sigma -> 0 around a few interpolated
// points), so "the maximum" is not what gamlss() returns: it returns wherever
// its RS algorithm stops, and reports non-convergence when it has not settled
// in n.cyc cycles. For TF the fitter therefore reproduces gamlss's RS
// algorithm step for step (same starting values, inner GLIM iterations,
// step halving, c.crit = 0.001, n.cyc = 20, cc = 0.001, cyc = 50) instead of
// maximising harder.

namespace {

enum Family { F_NO = 0, F_LOGNO, F_LO, F_GA, F_IG, F_IGAMMA, F_TF, F_COUNT };

const double kLog2Pi = 1.8378770664093454835606594728112;
const double kPi     = 3.1415926535897932384626433832795;

// Orthonormal basis of the column space of (a row-scaled) X, by modified
// Gram-Schmidt with re-orthogonalisation. Columns that are numerically in the
// span of earlier ones are dropped, as lm.wfit() does with aliased columns.
struct Proj {
  int n = 0, r = 0;
  std::vector<double> Q, v;

  void build(const double* X, int n_, int p, const double* sw) {
    n = n_;
    r = 0;
    const int rmax = p < n ? p : n;
    Q.resize(static_cast<size_t>(n) * (rmax > 0 ? rmax : 1));
    v.resize(n);
    for (int j = 0; j < p && r < n; ++j) {
      const double* xj = X + static_cast<size_t>(n) * j;
      double n0 = 0.0;
      for (int i = 0; i < n; ++i) {
        v[i] = sw ? xj[i] * sw[i] : xj[i];
        n0 += v[i] * v[i];
      }
      n0 = std::sqrt(n0);
      if (!(n0 > 0.0)) continue;
      for (int pass = 0; pass < 2; ++pass) {
        for (int q = 0; q < r; ++q) {
          const double* qq = Q.data() + static_cast<size_t>(n) * q;
          double d = 0.0;
          for (int i = 0; i < n; ++i) d += qq[i] * v[i];
          for (int i = 0; i < n; ++i) v[i] -= d * qq[i];
        }
      }
      double n1 = 0.0;
      for (int i = 0; i < n; ++i) n1 += v[i] * v[i];
      n1 = std::sqrt(n1);
      if (!(n1 > 1e-7 * n0)) continue;
      double* qr = Q.data() + static_cast<size_t>(n) * r;
      for (int i = 0; i < n; ++i) qr[i] = v[i] / n1;
      ++r;
    }
  }

  // out = orthogonal projection of z on the basis.
  void apply(const double* z, double* out) const {
    for (int i = 0; i < n; ++i) out[i] = 0.0;
    for (int q = 0; q < r; ++q) {
      const double* qq = Q.data() + static_cast<size_t>(n) * q;
      double d = 0.0;
      for (int i = 0; i < n; ++i) d += qq[i] * z[i];
      for (int i = 0; i < n; ++i) out[i] += d * qq[i];
    }
  }
};

class Fitter {
 public:
  std::vector<double> mu, eta, wt;
  double sigma = NA_REAL, nu = NA_REAL, dev = NA_REAL;
  bool conv = false;
  int rank = 0, iter = 0;

  bool fit(int fam, const double* y, const double* X, int n, int p);

 private:
  bool fit_tf_rs(const double* y, const double* X, int n, int p);
  std::vector<double> ly_, z_, sw_, zw_, ls_, teta_, tmu_;
  Proj proj_;

  double deviance(int fam, const double* y, const double* m, double s,
                  int n) const;
};

double Fitter::deviance(int fam, const double* y, const double* m, double s,
                        int n) const {
  if (!(s > 0.0) || !R_FINITE(s)) return R_PosInf;
  double ll = 0.0;
  const double ls = std::log(s);
  switch (fam) {
    case F_LO:
      for (int i = 0; i < n; ++i) {
        const double t = std::fabs((y[i] - m[i]) / s);
        ll += -t - 2.0 * std::log1p(std::exp(-t)) - ls;
      }
      break;
    case F_GA: {
      const double s2 = s * s, a = 1.0 / s2, lg = R::lgammafn(a);
      for (int i = 0; i < n; ++i) {
        if (!(m[i] > 0.0)) return R_PosInf;
        ll += a * (ly_[i] - std::log(m[i] * s2)) - y[i] / (m[i] * s2) -
              ly_[i] - lg;
      }
      break;
    }
    case F_IG: {
      const double s2 = s * s;
      for (int i = 0; i < n; ++i) {
        if (!(m[i] > 0.0)) return R_PosInf;
        const double d = y[i] - m[i];
        ll += -0.5 * kLog2Pi - ls - 1.5 * ly_[i] -
              (d * d) / (2.0 * s2 * m[i] * m[i] * y[i]);
      }
      break;
    }
    case F_IGAMMA: {
      const double a = 1.0 / (s * s);
      const double c = a * std::log(a + 1.0) - R::lgammafn(a);
      for (int i = 0; i < n; ++i) {
        if (!(m[i] > 0.0)) return R_PosInf;
        ll += a * std::log(m[i]) + c - (a + 1.0) * ly_[i] -
              (m[i] * (a + 1.0)) / y[i];
      }
      break;
    }
    default:
      return R_PosInf;
  }
  const double d = -2.0 * ll;
  return R_FINITE(d) ? d : R_PosInf;
}

bool Fitter::fit(int fam, const double* y, const double* X, int n, int p) {
  conv = false;
  dev = NA_REAL;
  sigma = NA_REAL;
  nu = NA_REAL;
  rank = 0;
  iter = 0;
  if (n < 2 || p < 1 || fam < 0 || fam >= F_COUNT) return false;
  mu.resize(n);
  eta.resize(n);
  wt.resize(n);
  if (fam == F_TF) return fit_tf_rs(y, X, n, p);

  const bool positive = (fam == F_LOGNO || fam == F_GA || fam == F_IG ||
                         fam == F_IGAMMA);
  if (positive) {
    ly_.resize(n);
    for (int i = 0; i < n; ++i) {
      if (!(y[i] > 0.0)) return false;
      ly_[i] = std::log(y[i]);
    }
  }

  // ---- Normal and log-normal: closed form ------------------------------
  if (fam == F_NO || fam == F_LOGNO) {
    const double* yy = (fam == F_NO) ? y : ly_.data();
    proj_.build(X, n, p, nullptr);
    rank = proj_.r;
    proj_.apply(yy, mu.data());
    double rss = 0.0, tss = 0.0, sly = 0.0;
    for (int i = 0; i < n; ++i) {
      const double d = yy[i] - mu[i];
      rss += d * d;
      tss += yy[i] * yy[i];
    }
    const double s2 = rss / n;
    // An interpolating fit (residuals at rounding level) has no finite
    // likelihood.
    if (!(rss > 1e-22 * tss) || !R_FINITE(s2)) return false;
    sigma = std::sqrt(s2);
    dev = n * (kLog2Pi + std::log(s2) + 1.0);
    if (fam == F_LOGNO) {
      for (int i = 0; i < n; ++i) sly += ly_[i];
      dev += 2.0 * sly;
    }
    for (int i = 0; i < n; ++i) { wt[i] = 1.0 / s2; eta[i] = mu[i]; }
    iter = 1;
    conv = R_FINITE(dev);
    return conv;
  }

  // ---- Iterative families ----------------------------------------------
  z_.resize(n); ls_.resize(n); teta_.resize(n); tmu_.resize(n);
  double ybar = 0.0;
  for (int i = 0; i < n; ++i) ybar += y[i];
  ybar /= n;
  double var = 0.0;
  for (int i = 0; i < n; ++i) var += (y[i] - ybar) * (y[i] - ybar);
  var /= (n - 1);
  const double sd = std::sqrt(var);

  const bool loglink = (fam == F_GA || fam == F_IG || fam == F_IGAMMA);
  for (int i = 0; i < n; ++i) mu[i] = 0.5 * (y[i] + ybar);
  switch (fam) {
    case F_LO:     sigma = std::sqrt(3.0) * sd / std::sqrt(kPi); break;
    case F_GA:     sigma = 1.0; break;
    case F_IG:     sigma = sd / std::pow(ybar, 1.5); break;
    case F_IGAMMA:
      for (int i = 0; i < n; ++i) mu[i] = ybar;
      sigma = (ybar * ybar) / var + 2.0;
      break;
  }
  if (!(sigma > 0.0) || !R_FINITE(sigma)) return false;
  for (int i = 0; i < n; ++i) eta[i] = loglink ? std::log(mu[i]) : mu[i];

  // Every family but IG has mu working weights that are constant across
  // observations, so one unweighted basis serves the whole fit.
  const bool const_w = (fam != F_IG);
  proj_.build(X, n, p, nullptr);
  rank = proj_.r;
  if (!const_w) {
    sw_.resize(n);
    zw_.resize(n);
  }
  // Start inside the model space: the family's starting mu is half way to
  // the saturated fit, from which no model-space step can lower the deviance.
  proj_.apply(eta.data(), ls_.data());
  for (int i = 0; i < n; ++i) {
    eta[i] = ls_[i];
    mu[i]  = loglink ? std::exp(eta[i]) : eta[i];
  }

  dev = deviance(fam, y, mu.data(), sigma, n);
  if (!R_FINITE(dev)) return false;

  const int    max_iter = 400;
  const double tol      = 1e-9;
  double last_change = R_PosInf;

  for (iter = 1; iter <= max_iter; ++iter) {
    const double dev0 = dev;
    const double s2 = sigma * sigma;

    // ---- mu: one scoring step ------------------------------------------
    for (int i = 0; i < n; ++i) {
      const double r = y[i] - mu[i];
      double u, w;  // score and weight on the eta scale
      switch (fam) {
        case F_LO:
          u = std::tanh(0.5 * r / sigma) / sigma;
          w = 1.0 / (3.0 * s2);
          break;
        case F_GA:
          u = r / (s2 * mu[i]);
          w = 1.0 / s2;
          break;
        case F_IG:
          u = r / (s2 * mu[i] * mu[i]);
          w = 1.0 / (mu[i] * s2);
          break;
        default: {  // F_IGAMMA
          const double a = 1.0 / s2;
          u = a - (a + 1.0) * mu[i] / y[i];
          w = a;
          break;
        }
      }
      wt[i] = w;
      z_[i] = eta[i] + u / w;
    }
    if (const_w) {
      proj_.apply(z_.data(), ls_.data());
    } else {
      for (int i = 0; i < n; ++i) {
        sw_[i] = std::sqrt(wt[i]);
        zw_[i] = z_[i] * sw_[i];
      }
      proj_.build(X, n, p, sw_.data());
      rank = proj_.r;
      proj_.apply(zw_.data(), ls_.data());
      for (int i = 0; i < n; ++i) ls_[i] /= sw_[i];
    }
    {
      double s = 1.0;
      for (int h = 0; h < 14; ++h, s *= 0.5) {
        for (int i = 0; i < n; ++i) {
          teta_[i] = eta[i] + s * (ls_[i] - eta[i]);
          tmu_[i]  = loglink ? std::exp(teta_[i]) : teta_[i];
        }
        const double d = deviance(fam, y, tmu_.data(), sigma, n);
        if (d <= dev) {
          dev = d;
          eta.swap(teta_);
          mu.swap(tmu_);
          break;
        }
      }
    }

    // ---- sigma: one scoring step on log(sigma) ---------------------------
    {
      double num = 0.0, den = 0.0;
      const double s2c = sigma * sigma, s3 = s2c * sigma;
      switch (fam) {
        case F_LO:
          for (int i = 0; i < n; ++i) {
            const double t = (y[i] - mu[i]) / sigma;
            num += (-1.0 + t * std::tanh(0.5 * t)) / sigma;
          }
          den = n * (1.0 + kPi * kPi / 3.0) / (3.0 * s2c);
          break;
        case F_GA: {
          const double a = 1.0 / s2c, dg = R::digamma(a), l2 = std::log(s2c);
          for (int i = 0; i < n; ++i)
            num += (2.0 / s3) * (y[i] / mu[i] - ly_[i] + std::log(mu[i]) +
                                 l2 - 1.0 + dg);
          den = n * (4.0 * a * a * a * R::trigamma(a) - 4.0 * a * a);
          break;
        }
        case F_IG:
          for (int i = 0; i < n; ++i) {
            const double r = y[i] - mu[i];
            num += -1.0 / sigma + (r * r) / (y[i] * s3 * mu[i] * mu[i]);
          }
          den = n * 2.0 / s2c;
          break;
        default: {  // F_IGAMMA
          const double a = 1.0 / s2c;
          const double c = a / (a + 1.0) + std::log(a + 1.0) - R::digamma(a);
          for (int i = 0; i < n; ++i)
            num += (-2.0 / s3) * (std::log(mu[i]) + c - ly_[i] - mu[i] / y[i]);
          den = n * 4.0 * (R::trigamma(a) -
                           s2c * (1.0 + 2.0 * s2c) / ((1.0 + s2c) * (1.0 + s2c))) /
                (s2c * s2c * s2c);
          break;
        }
      }
      // d/d log(sigma) = sigma * d/d sigma; information scales by sigma^2.
      double delta = (num * sigma) / (den * s2c);
      if (R_FINITE(delta) && den > 0.0) {
        if (delta > 3.0) delta = 3.0;
        if (delta < -3.0) delta = -3.0;
        double s = 1.0;
        for (int h = 0; h < 14; ++h, s *= 0.5) {
          const double st = sigma * std::exp(s * delta);
          const double d = deviance(fam, y, mu.data(), st, n);
          if (d <= dev) { dev = d; sigma = st; break; }
        }
      }
    }

    last_change = dev0 - dev;
    if (last_change < tol) { conv = true; break; }
  }
  // Out of iterations: accept at gamlss's own tolerance on the global deviance.
  if (!conv && last_change < 1e-3) conv = true;
  if (!R_FINITE(dev)) conv = false;
  return conv;
}

// ---- TF: gamlss's RS algorithm, reproduced -------------------------------

// Global deviance of TF(mu, sigma, nu) as gamlss.dist::dTF computes it: the
// density itself (not its log) is evaluated and then logged, and nu > 1e6
// switches to the normal density.
double tf_deviance(const double* y, const double* m, double s, double v, int n) {
  double ll = 0.0;
  for (int i = 0; i < n; ++i) {
    const double lik = (v > 1e6)
        ? R::dnorm4(y[i], m[i], s, 0)
        : R::dt((y[i] - m[i]) / s, v, 0) / s;
    ll += std::log(lik);
  }
  return -2.0 * ll;
}

inline double clamp_wt(double w) {
  if (w > 1e10) return 1e10;
  if (w < 1e-10) return 1e-10;
  return w;
}

bool Fitter::fit_tf_rs(const double* y, const double* X, int n, int p) {
  const double c_crit = 1e-3, cc = 1e-3;     // gamlss.control(), glim.control()
  const int    n_cyc = 20, cyc = 50;
  const double kEps = 2.220446049250313e-16; // .Machine$double.eps

  ls_.resize(n); teta_.resize(n); z_.resize(n);
  double ybar = 0.0;
  for (int i = 0; i < n; ++i) ybar += y[i];
  ybar /= n;
  double var = 0.0;
  for (int i = 0; i < n; ++i) var += (y[i] - ybar) * (y[i] - ybar);
  var /= (n - 1);

  for (int i = 0; i < n; ++i) mu[i] = 0.5 * (y[i] + ybar);   // mu.initial
  sigma = std::sqrt(var);                                    // sigma.initial
  nu = 10.0;                                                 // nu.initial
  if (!(sigma > 0.0) || !R_FINITE(sigma)) return false;

  proj_.build(X, n, p, nullptr);   // mu weights are constant across observations
  rank = proj_.r;

  std::vector<double>& lp = eta;        // linear predictor of mu (identity link)
  std::vector<double>& lpold = teta_;
  std::vector<double>& wv = z_;

  double G = tf_deviance(y, mu.data(), sigma, nu, n);
  if (!R_FINITE(G)) return false;
  double G_old = G + 1.0;
  iter = 0;

  while (std::fabs(G_old - G) > c_crit && iter < n_cyc) {
    // ---- mu ----------------------------------------------------------------
    {
      for (int i = 0; i < n; ++i) lp[i] = mu[i];
      double dv = tf_deviance(y, mu.data(), sigma, nu, n), olddv = dv + 1.0;
      int itn = 0;
      const double s2 = sigma * sigma;
      double d2 = -(nu + 1.0) / ((nu + 3.0) * s2);
      if (!(d2 < -1e-15)) d2 = -1e-15;
      const double w = clamp_wt(-d2);
      for (int i = 0; i < n; ++i) {
        const double r = y[i] - mu[i], dsq = r * r / s2;
        wv[i] = lp[i] + (((nu + 1.0) / (nu + dsq)) * r / s2) / w;
      }
      while (std::fabs(olddv - dv) > cc && itn < cyc) {
        ++itn;
        for (int i = 0; i < n; ++i) {
          if (!R_FINITE(wv[i])) return false;
          lpold[i] = lp[i];
        }
        proj_.apply(wv.data(), lp.data());
        for (int i = 0; i < n; ++i) mu[i] = lp[i];
        olddv = dv;
        dv = tf_deviance(y, mu.data(), sigma, nu, n);
        if (ISNAN(dv)) return false;
        if (dv > olddv && itn >= 2) {
          for (int h = 0; h < 5; ++h) {
            for (int i = 0; i < n; ++i) mu[i] = lp[i] = 0.5 * (lp[i] + lpold[i]);
            dv = tf_deviance(y, mu.data(), sigma, nu, n);
            if (ISNAN(dv)) return false;
            if ((olddv - dv) > cc) break;
          }
        }
        for (int i = 0; i < n; ++i) {
          const double r = y[i] - mu[i], dsq = r * r / s2;
          wv[i] = lp[i] + (((nu + 1.0) / (nu + dsq)) * r / s2) / w;
        }
      }
      for (int i = 0; i < n; ++i) wt[i] = w;
    }

    // ---- sigma (log link, intercept only: lm.wfit is a mean) --------------
    {
      double e = std::log(sigma), eold = e;
      double dv = tf_deviance(y, mu.data(), sigma, nu, n), olddv = dv + 1.0;
      int itn = 0;
      auto working = [&](double sg, double et) {
        const double s2 = sg * sg;
        double d2 = -(2.0 * nu) / ((nu + 3.0) * s2);
        if (!(d2 < -1e-15)) d2 = -1e-15;
        const double dr = 1.0 / sg;                       // d eta / d sigma
        const double w = clamp_wt(-(d2 / (dr * dr)));
        double acc = 0.0;
        for (int i = 0; i < n; ++i) {
          const double r = y[i] - mu[i], dsq = r * r / s2;
          const double dldd = (((nu + 1.0) / (nu + dsq)) * dsq - 1.0) / sg;
          acc += et + dldd / (dr * w);
        }
        return acc / n;
      };
      double target = working(sigma, e);
      while (std::fabs(olddv - dv) > cc && itn < cyc) {
        ++itn;
        if (!R_FINITE(target)) return false;
        eold = e;
        e = target;
        sigma = std::fmax(std::exp(e), kEps);
        olddv = dv;
        dv = tf_deviance(y, mu.data(), sigma, nu, n);
        if (ISNAN(dv)) return false;
        if (dv > olddv && itn >= 2) {
          for (int h = 0; h < 5; ++h) {
            e = 0.5 * (e + eold);
            sigma = std::fmax(std::exp(e), kEps);
            dv = tf_deviance(y, mu.data(), sigma, nu, n);
            if (ISNAN(dv)) return false;
            if ((olddv - dv) > cc) break;
          }
        }
        target = working(sigma, e);
      }
    }

    // ---- nu (log link, intercept only) ------------------------------------
    {
      double e = std::log(nu), eold = e;
      double dv = tf_deviance(y, mu.data(), sigma, nu, n), olddv = dv + 1.0;
      int itn = 0;
      const double s2 = sigma * sigma;
      auto working = [&](double v, double et) {
        const double v2 = 0.5 * v, v3 = 0.5 * (v + 1.0);
        double d2 = 0.25 * (R::trigamma(v3) - R::trigamma(v2) +
                            (2.0 * (v + 5.0)) / (v * (v + 1.0) * (v + 3.0)));
        if (!(d2 < -1e-15)) d2 = -1e-15;
        const double dr = 1.0 / v;                        // d eta / d nu
        const double w = clamp_wt(-(d2 / (dr * dr)));
        const double dg = R::digamma(v3) - R::digamma(v2);
        double acc = 0.0;
        for (int i = 0; i < n; ++i) {
          const double r = y[i] - mu[i], dsq = r * r / s2;
          const double omega = (v + 1.0) / (v + dsq);
          const double dldv = 0.5 * (-std::log(1.0 + dsq / v) +
                                     (omega * dsq - 1.0) / v + dg);
          acc += et + dldv / (dr * w);
        }
        return acc / n;
      };
      double target = working(nu, e);
      while (std::fabs(olddv - dv) > cc && itn < cyc) {
        ++itn;
        if (!R_FINITE(target)) return false;
        eold = e;
        e = target;
        nu = std::fmax(std::exp(e), kEps);
        olddv = dv;
        dv = tf_deviance(y, mu.data(), sigma, nu, n);
        if (ISNAN(dv)) return false;
        if (dv > olddv && itn >= 2) {
          for (int h = 0; h < 5; ++h) {
            e = 0.5 * (e + eold);
            nu = std::fmax(std::exp(e), kEps);
            dv = tf_deviance(y, mu.data(), sigma, nu, n);
            if (ISNAN(dv)) return false;
            if ((olddv - dv) > cc) break;
          }
        }
        target = working(nu, e);
      }
    }

    G_old = G;
    G = tf_deviance(y, mu.data(), sigma, nu, n);
    if (ISNAN(G)) return false;
    ++iter;
  }

  dev = G;
  // gamlss reports convergence by this rule; a fit that has not settled in
  // n.cyc cycles is "not converged" and the package drops its statistic.
  conv = std::fabs(G_old - G) < c_crit && R_FINITE(G);
  return conv;
}

int check_family(int fam) {
  if (fam < 0 || fam >= F_COUNT) stop("Unknown native family code.");
  return fam;
}

}  // namespace

// [[Rcpp::export]]
List native_fit_cpp(NumericVector y, NumericMatrix X, int fam) {
  check_family(fam);
  const int n = y.size();
  if (X.nrow() != n) stop("`X` must have one row per element of `y`.");
  Fitter f;
  const bool ok = f.fit(fam, y.begin(), X.begin(), n, X.ncol());
  // A fit that ran but did not converge still reports where it stopped
  // (converged = FALSE); a fit that could not run reports NA.
  const bool have = R_FINITE(f.dev);
  NumericVector mu(n, NA_REAL), wt(n, NA_REAL);
  if (have) {
    std::copy(f.mu.begin(), f.mu.end(), mu.begin());
    std::copy(f.wt.begin(), f.wt.end(), wt.begin());
  }
  return List::create(
      _["deviance"]   = have ? f.dev : NA_REAL,
      _["converged"]  = ok,
      _["mu"]         = mu,
      _["sigma"]      = have ? f.sigma : NA_REAL,
      _["nu"]         = (have && fam == F_TF) ? f.nu : NA_REAL,
      _["mu_wt"]      = wt,
      _["rank"]       = f.rank,
      _["iterations"] = f.iter);
}

// LRT of X1 (full) against X0 (reduced) on the same response; NA if either
// fit fails, floored at 0.
// [[Rcpp::export]]
double native_lrt_cpp(NumericVector y, NumericMatrix X0, NumericMatrix X1,
                      int fam) {
  check_family(fam);
  const int n = y.size();
  if (X0.nrow() != n || X1.nrow() != n)
    stop("Design matrices must have one row per element of `y`.");
  Fitter f;
  if (!f.fit(fam, y.begin(), X0.begin(), n, X0.ncol())) return NA_REAL;
  const double d0 = f.dev;
  if (!f.fit(fam, y.begin(), X1.begin(), n, X1.ncol())) return NA_REAL;
  const double chi = d0 - f.dev;
  return chi > 0.0 ? chi : 0.0;
}

// Smith permutation null for a block of permutations, entirely in compiled
// code: per permutation and electrode, fit y ~ [Z, Tz[donor, ]], take the LRT
// against the cached reduced deviance, TFCE-enhance the map and keep its
// maximum.
// [[Rcpp::export]]
List smith_null_cpp(List elecs, IntegerMatrix perms, NumericVector A,
                    IntegerVector nn1, IntegerVector nn2,
                    double E, double H, double deltah,
                    bool keep_tfce, bool keep_lrt) {
  const int n_elec = elecs.size();
  const int n_subj = perms.nrow();
  const int n_perm = perms.ncol();
  if (A.size() != n_elec) stop("`A` must have one entry per electrode.");
  if (!(deltah > 0.0)) stop("`deltah` must be positive.");

  struct Elec {
    bool ok = false;
    int n = 0, q = 0, k = 0, fam = 0;
    double red_dev = NA_REAL;
    std::vector<double> y, X;      // X = [Z | room for the permuted Tz]
    std::vector<double> Tz;
    std::vector<int> idx, rmap;
  };
  std::vector<Elec> el(n_elec);
  for (int j = 0; j < n_elec; ++j) {
    List e = elecs[j];
    Elec& s = el[j];
    s.ok = as<bool>(e["ok"]);
    if (!s.ok) continue;
    NumericVector y = e["y"];
    NumericMatrix Z = e["Z"], Tz = e["Tz"];
    IntegerVector idx = e["idx"], rmap = e["rmap"];
    s.fam = check_family(as<int>(e["fam"]));
    s.red_dev = as<double>(e["reduced_deviance"]);
    s.n = y.size();
    s.q = Z.ncol();
    s.k = Tz.ncol();
    if (Z.nrow() != s.n || Tz.nrow() != s.n || idx.size() != s.n ||
        rmap.size() != n_subj)
      stop("Inconsistent dimensions in the Smith electrode data.");
    for (int i = 0; i < s.n; ++i)
      if (idx[i] < 1 || idx[i] > n_subj) stop("Subject index out of range.");
    for (int i = 0; i < n_subj; ++i)
      if (rmap[i] < 1 || rmap[i] > s.n) stop("Receiver map out of range.");
    s.y.assign(y.begin(), y.end());
    s.X.assign(static_cast<size_t>(s.n) * (s.q + s.k), 0.0);
    std::copy(Z.begin(), Z.end(), s.X.begin());
    s.Tz.assign(Tz.begin(), Tz.end());
    s.idx.assign(idx.begin(), idx.end());
    s.rmap.assign(rmap.begin(), rmap.end());
  }

  const int m = nn1.size();
  if (nn2.size() != m) stop("`NNmatrix` must have two columns of equal length.");
  std::vector<int> e1(m), e2(m);
  for (int j = 0; j < m; ++j) {
    if (nn1[j] < 1 || nn1[j] > n_elec || nn2[j] < 1 || nn2[j] > n_elec)
      stop("`NNmatrix` refers to an electrode index outside the map.");
    e1[j] = nn1[j] - 1;
    e2[j] = nn2[j] - 1;
  }

  NumericVector out_max(n_perm);
  NumericMatrix out_tfce(keep_tfce ? n_perm : 0, keep_tfce ? n_elec : 0);
  NumericMatrix out_lrt(keep_lrt ? n_perm : 0, keep_lrt ? n_elec : 0);

  std::vector<double> lrt(n_elec), lrt0(n_elec), tf(n_elec);
  Fitter fitter;
  TfceWork ws;

  for (int b = 0; b < n_perm; ++b) {
    if ((b & 15) == 0) checkUserInterrupt();
    const int* perm = &perms(0, b);
    for (int i = 0; i < n_subj; ++i)
      if (perm[i] < 1 || perm[i] > n_subj) stop("Permutation index out of range.");

    for (int j = 0; j < n_elec; ++j) {
      Elec& s = el[j];
      lrt[j] = NA_REAL;
      if (!s.ok) continue;
      for (int c = 0; c < s.k; ++c) {
        const double* src = s.Tz.data() + static_cast<size_t>(s.n) * c;
        double* dst = s.X.data() + static_cast<size_t>(s.n) * (s.q + c);
        for (int i = 0; i < s.n; ++i)
          dst[i] = src[s.rmap[perm[s.idx[i] - 1] - 1] - 1];
      }
      if (fitter.fit(s.fam, s.y.data(), s.X.data(), s.n, s.q + s.k)) {
        const double chi = s.red_dev - fitter.dev;
        lrt[j] = chi > 0.0 ? chi : 0.0;
      }
    }
    for (int j = 0; j < n_elec; ++j) {
      if (keep_lrt) out_lrt(b, j) = lrt[j];
      lrt0[j] = ISNAN(lrt[j]) ? 0.0 : lrt[j];
    }
    tfce_core(lrt0.data(), A.begin(), n_elec, e1.data(), e2.data(), m,
              E, H, deltah, tf.data(), ws);
    double mx = R_NegInf;
    for (int j = 0; j < n_elec; ++j) {
      if (keep_tfce) out_tfce(b, j) = tf[j];
      if (tf[j] > mx) mx = tf[j];
    }
    out_max[b] = mx;
  }

  List res = List::create(_["max"] = out_max);
  if (keep_tfce) res["tfce"] = out_tfce;
  if (keep_lrt)  res["lrt"]  = out_lrt;
  return res;
}
