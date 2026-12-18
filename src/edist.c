/* Sums of Euclidean distances for the energy distance, without forming the
   distance matrix. X is n x p and Y is m x p, column-major (R matrices).
   Returns c(sum_ij |X_i - Y_j|, sum_{i != j} |X_i - X_j|, sum_{i != j} |Y_i - Y_j|),
   the last two over ordered pairs. Partial sums are taken row by row to keep
   rounding error small. Memory is O(p), time O((n + m)^2 p). */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>

static double dist_pt(const double *A, int na, int i, const double *B, int nb, int j, int p) {
  double s = 0.0;
  for (int k = 0; k < p; k++) {
    double d = A[i + (R_xlen_t) k * na] - B[j + (R_xlen_t) k * nb];
    s += d * d;
  }
  return sqrt(s);
}

static double cross_sum(const double *A, int na, const double *B, int nb, int p) {
  double total = 0.0;
  if (p == 2) {
    const double *a1 = A, *a2 = A + na, *b1 = B, *b2 = B + nb;
    for (int i = 0; i < na; i++) {
      double x1 = a1[i], x2 = a2[i], s = 0.0;
      for (int j = 0; j < nb; j++) {
        double d1 = x1 - b1[j], d2 = x2 - b2[j];
        s += sqrt(d1 * d1 + d2 * d2);
      }
      total += s;
    }
    return total;
  }
  for (int i = 0; i < na; i++) {
    double s = 0.0;
    for (int j = 0; j < nb; j++) s += dist_pt(A, na, i, B, nb, j, p);
    total += s;
  }
  return total;
}

static double self_sum(const double *A, int n, int p) {
  double total = 0.0;
  if (p == 2) {
    const double *a1 = A, *a2 = A + n;
    for (int i = 0; i < n - 1; i++) {
      double x1 = a1[i], x2 = a2[i], s = 0.0;
      for (int j = i + 1; j < n; j++) {
        double d1 = x1 - a1[j], d2 = x2 - a2[j];
        s += sqrt(d1 * d1 + d2 * d2);
      }
      total += s;
    }
    return 2.0 * total;
  }
  for (int i = 0; i < n - 1; i++) {
    double s = 0.0;
    for (int j = i + 1; j < n; j++) s += dist_pt(A, n, i, A, n, j, p);
    total += s;
  }
  return 2.0 * total;
}

SEXP edist_sums(SEXP X, SEXP Y) {
  int n = nrows(X), m = nrows(Y), p = ncols(X);
  if (ncols(Y) != p) error("X and Y must have the same number of columns");
  SEXP Xd = PROTECT(coerceVector(X, REALSXP)), Yd = PROTECT(coerceVector(Y, REALSXP));
  const double *x = REAL(Xd), *y = REAL(Yd);
  SEXP out = PROTECT(allocVector(REALSXP, 3));
  REAL(out)[0] = cross_sum(x, n, y, m, p);
  REAL(out)[1] = self_sum(x, n, p);
  REAL(out)[2] = self_sum(y, m, p);
  UNPROTECT(3);
  return out;
}

static const R_CallMethodDef call_methods[] = {
  {"edist_sums", (DL_FUNC) &edist_sums, 2},
  {NULL, NULL, 0}
};

void R_init_ebcalibration(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
