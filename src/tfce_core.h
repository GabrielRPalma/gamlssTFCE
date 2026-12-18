#ifndef GAMLSSTFCE_TFCE_CORE_H
#define GAMLSSTFCE_TFCE_CORE_H

#include <vector>

// Scratch space reused across calls of tfce_core().
struct TfceWork {
  std::vector<int> above, parent, pos;
  std::vector<long double> acc;
  std::vector<double> ext_e;
};

// TFCE enhancement of the map h (length n) on the graph given by the 0-based
// edge list (e1, e2) of length m. Writes the scores to out (length n).
// Bit-for-bit the arithmetic of the reference R implementation.
void tfce_core(const double* h, const double* A, int n,
               const int* e1, const int* e2, int m,
               double E, double H, double deltah,
               double* out, TfceWork& ws);

#endif
