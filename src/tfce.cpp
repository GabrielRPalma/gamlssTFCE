#include <Rcpp.h>
#include <Rmath.h>
#include <cfloat>
#include <cmath>
#include "tfce_core.h"

using namespace Rcpp;

namespace {

// A product that the compiler may not fuse with a following addition (FMA):
// R's interpreter multiplies and adds in separate operations, and the output
// has to match it bit for bit.
inline double mul(double a, double b) {
  volatile double r = a * b;
  return r;
}

// R's `^` for a scalar exponent.
inline double rpow(double x, double y) {
  return (y == 2.0) ? mul(x, x) : R_pow(x, y);
}

inline int find_root(std::vector<int>& parent, int a) {
  while (parent[a] != a) {
    parent[a] = parent[parent[a]];
    a = parent[a];
  }
  return a;
}

}  // namespace

void tfce_core(const double* h, const double* A, int n,
               const int* e1, const int* e2, int m,
               double E, double H, double deltah,
               double* out, TfceWork& ws) {
  for (int i = 0; i < n; ++i) out[i] = 0.0;

  double h_max = R_NegInf;
  for (int i = 0; i < n; ++i)
    if (!ISNAN(h[i]) && h[i] > h_max) h_max = h[i];
  if (!R_FINITE(h_max) || h_max <= 0.0) return;

  // thresholds <- seq(deltah, h_max, by = deltah), as seq.default builds it.
  const double from = deltah;
  const double del  = h_max - from;
  const double nd   = del / deltah;
  if (!R_FINITE(nd) || nd < 0.0) return;          // no threshold fits below h_max
  int n_thr;
  const double dd = std::fabs(del) / std::fmax(std::fabs(h_max), std::fabs(from));
  if (dd < 100.0 * DBL_EPSILON) {
    n_thr = 1;
  } else {
    n_thr = static_cast<int>(nd + 1e-10) + 1;
  }

  ws.above.resize(n);
  ws.parent.resize(n);
  ws.pos.resize(n);
  ws.acc.resize(n);
  ws.ext_e.resize(n);

  int prev_n = -1;
  int k = 0;
  for (int t = 0; t < n_thr; ++t) {
    double thr = from + mul(static_cast<double>(t), deltah);
    if (thr > h_max) thr = h_max;                  // pmin(x, to)

    int count = 0;
    for (int i = 0; i < n; ++i) if (h[i] >= thr) ++count;
    if (count == 0) continue;

    if (count != prev_n) {
      prev_n = count;
      k = 0;
      for (int i = 0; i < n; ++i) {
        if (h[i] >= thr) { ws.pos[i] = k; ws.above[k] = i; ++k; }
        else ws.pos[i] = -1;
      }
      for (int a = 0; a < k; ++a) ws.parent[a] = a;
      for (int j = 0; j < m; ++j) {
        const int pa = ws.pos[e1[j]], pb = ws.pos[e2[j]];
        if (pa < 0 || pb < 0) continue;
        const int ra = find_root(ws.parent, pa);
        const int rb = find_root(ws.parent, pb);
        if (ra != rb) ws.parent[rb] = ra;
      }
      // Cluster extents: sum of A over the members in increasing index order,
      // accumulated in long double as R's sum() does.
      for (int a = 0; a < k; ++a) ws.acc[a] = 0.0L;
      for (int a = 0; a < k; ++a)
        ws.acc[find_root(ws.parent, a)] += static_cast<long double>(A[ws.above[a]]);
      for (int a = 0; a < k; ++a) {
        const double ext = static_cast<double>(ws.acc[find_root(ws.parent, a)]);
        ws.ext_e[a] = rpow(ext, E);
      }
    }

    const double thr_h = rpow(thr, H);
    for (int a = 0; a < k; ++a) {
      const double inc = mul(mul(ws.ext_e[a], thr_h), deltah);
      out[ws.above[a]] += inc;
    }
  }
}

// [[Rcpp::export]]
NumericVector tfce_enhance_cpp(NumericVector h, NumericVector A,
                               IntegerVector nn1, IntegerVector nn2,
                               double E, double H, double deltah) {
  const int n = h.size();
  const int m = nn1.size();
  if (A.size() != n) stop("`A` must have the same length as `h`.");
  if (nn2.size() != m) stop("`NNmatrix` must have two columns of equal length.");
  if (!(deltah > 0.0)) stop("`deltah` must be positive.");
  std::vector<int> e1(m), e2(m);
  for (int j = 0; j < m; ++j) {
    if (nn1[j] == NA_INTEGER || nn2[j] == NA_INTEGER ||
        nn1[j] < 1 || nn1[j] > n || nn2[j] < 1 || nn2[j] > n)
      stop("`NNmatrix` refers to an electrode index outside 1..length(h).");
    e1[j] = nn1[j] - 1;
    e2[j] = nn2[j] - 1;
  }
  NumericVector out(n);
  TfceWork ws;
  tfce_core(h.begin(), A.begin(), n, e1.data(), e2.data(), m, E, H, deltah,
            out.begin(), ws);
  return out;
}
