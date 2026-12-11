#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
  double val;
  int idx;
} idx_val_t;

/* Fast iterative introsort/quicksort + insertion sort for (value, index) pairs */
static void sort_idx_val(idx_val_t *a, int n) {
  if (n <= 1) return;
  int stack_lo[64];
  int stack_hi[64];
  int top = 0;
  stack_lo[top] = 0;
  stack_hi[top] = n - 1;
  top++;

  while (top > 0) {
    top--;
    int lo = stack_lo[top];
    int hi = stack_hi[top];

    while (hi - lo > 16) {
      int mid = lo + ((hi - lo) >> 1);
      /* median-of-three pivot */
      if (a[mid].val < a[lo].val) { idx_val_t t = a[lo]; a[lo] = a[mid]; a[mid] = t; }
      if (a[hi].val < a[lo].val)  { idx_val_t t = a[lo]; a[lo] = a[hi];  a[hi]  = t; }
      if (a[mid].val < a[hi].val) { idx_val_t t = a[mid]; a[mid] = a[hi]; a[hi] = t; }
      double pivot = a[hi].val;

      int i = lo - 1;
      int j = hi;
      for (;;) {
        do { i++; } while (a[i].val < pivot);
        do { j--; } while (j > lo && a[j].val > pivot);
        if (i >= j) break;
        idx_val_t t = a[i]; a[i] = a[j]; a[j] = t;
      }
      idx_val_t t = a[i]; a[i] = a[hi]; a[hi] = t;

      /* push larger partition, loop on smaller (bounds stack depth to O(log n)) */
      if (i - lo > hi - i) {
        if (i - 1 > lo) {
          stack_lo[top] = lo;
          stack_hi[top] = i - 1;
          top++;
        }
        lo = i + 1;
      } else {
        if (hi > i + 1) {
          stack_lo[top] = i + 1;
          stack_hi[top] = hi;
          top++;
        }
        hi = i - 1;
      }
    }

    /* insertion sort on small partition */
    for (int i = lo + 1; i <= hi; i++) {
      idx_val_t key = a[i];
      int j = i - 1;
      while (j >= lo && a[j].val > key.val) {
        a[j + 1] = a[j];
        j--;
      }
      a[j + 1] = key;
    }
  }
}

/*
 * Exact two-pass sliding-window Pearson correlation for one reference column.
 * mat: double matrix (nrow x ncol), already sorted ascending by ref_col_1based.
 * Returns list(levels = numeric(nwin), similarity = numeric(nwin)).
 */
SEXP noisyr_sliding_pearson_c(SEXP mat_sexp, SEXP ref_col_sexp, SEXP starts_sexp, SEXP win_sexp) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) {
    error("mat must be a double matrix");
  }
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col = asInteger(ref_col_sexp) - 1;
  const int w = asInteger(win_sexp);
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  if (ref_col < 0 || ref_col >= ncol) error("ref_col out of range");
  if (w < 2 || w > nrow) error("win_len out of range");

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  double *dx = (double *) R_alloc((size_t)w, sizeof(double));
  const double inv_w = 1.0 / (double)w;
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  for (int idx = 0; idx < nwin; idx++) {
    const int s = starts[idx] - 1;
    if (s < 0 || s + w > nrow) error("window start out of range");
    const double *x = col_ref + s;

    /* Pass 1 on x: mean + NA check */
    double sum_x = 0.0;
    int x_na = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (ISNA(v) || ISNAN(v)) { x_na = 1; break; }
      sum_x += v;
    }
    if (x_na) {
      levels[idx] = NA_REAL;
      sim[idx] = NA_REAL;
      continue;
    }
    const double mean_x = sum_x * inv_w;
    levels[idx] = mean_x;

    /* Pass 2 on x: centered deviations & ssx */
    double ssx = 0.0;
    for (int t = 0; t < w; t++) {
      double d = x[t] - mean_x;
      dx[t] = d;
      ssx += d * d;
    }
    if (ssx == 0.0) {
      sim[idx] = NA_REAL;
      continue;
    }

    double sum_r = 0.0;
    int count_nz = 0;
    int any_na = 0;

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;

      double sum_y = 0.0;
      int y_na = 0;
      for (int t = 0; t < w; t++) {
        double v = y[t];
        if (ISNA(v) || ISNAN(v)) { y_na = 1; break; }
        sum_y += v;
      }
      if (y_na) { any_na = 1; break; }
      const double mean_y = sum_y * inv_w;

      double ssy = 0.0;
      double sxy = 0.0;
      for (int t = 0; t < w; t++) {
        double dy = y[t] - mean_y;
        ssy += dy * dy;
        sxy += dx[t] * dy;
      }
      if (ssy == 0.0) { any_na = 1; break; }

      double denom = sqrt(ssx) * sqrt(ssy);
      double r = sxy / denom;
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      if (r != 0.0) {
        sum_r += r;
        count_nz++;
      }
    }

    if (any_na) {
      sim[idx] = NA_REAL;
    } else if (count_nz == 0) {
      sim[idx] = R_NaN;
    } else {
      sim[idx] = sum_r / (double)count_nz;
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, out_levels);
  SET_VECTOR_ELT(res, 1, out_sim);
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("levels"));
  SET_STRING_ELT(nms, 1, mkChar("similarity"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(4);
  return res;
}

/*
 * Exact tie-aware sliding-window Spearman correlation for one reference column.
 * Exploits the fact that column `ref_col` is already sorted ascending: ranking x
 * takes a single O(w) pass with zero sorting.
 */
SEXP noisyr_sliding_spearman_c(SEXP mat_sexp, SEXP ref_col_sexp, SEXP starts_sexp, SEXP win_sexp) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) {
    error("mat must be a double matrix");
  }
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col = asInteger(ref_col_sexp) - 1;
  const int w = asInteger(win_sexp);
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  if (ref_col < 0 || ref_col >= ncol) error("ref_col out of range");
  if (w < 2 || w > nrow) error("win_len out of range");

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  double *drx = (double *) R_alloc((size_t)w, sizeof(double));
  idx_val_t *buf = (idx_val_t *) R_alloc((size_t)w, sizeof(idx_val_t));
  const double inv_w = 1.0 / (double)w;
  const double mean_r = 0.5 * ((double)w + 1.0);
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  for (int idx = 0; idx < nwin; idx++) {
    const int s = starts[idx] - 1;
    if (s < 0 || s + w > nrow) error("window start out of range");
    const double *x = col_ref + s;

    /* Pass 1 on x: mean + NA check */
    double sum_x = 0.0;
    int x_na = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (ISNA(v) || ISNAN(v)) { x_na = 1; break; }
      sum_x += v;
    }
    if (x_na) {
      levels[idx] = NA_REAL;
      sim[idx] = NA_REAL;
      continue;
    }
    levels[idx] = sum_x * inv_w;

    /* Linear-time average ranks on already-sorted x */
    double ssx = 0.0;
    int a = 0;
    while (a < w) {
      int b = a;
      double val = x[a];
      while (b + 1 < w && x[b + 1] == val) b++;
      double d = 0.5 * (double)(a + b) + 1.0 - mean_r;
      for (int t = a; t <= b; t++) drx[t] = d;
      ssx += (double)(b - a + 1) * d * d;
      a = b + 1;
    }
    if (ssx == 0.0) {
      sim[idx] = NA_REAL;
      continue;
    }

    double sum_r = 0.0;
    int count_nz = 0;
    int any_na = 0;

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;

      int y_na = 0;
      int all_eq = 1;
      double first_y = y[0];
      for (int t = 0; t < w; t++) {
        double v = y[t];
        if (ISNA(v) || ISNAN(v)) { y_na = 1; break; }
        if (v != first_y) all_eq = 0;
        buf[t].val = v;
        buf[t].idx = t;
      }
      if (y_na || all_eq) { any_na = 1; break; }

      sort_idx_val(buf, w);

      double ssy = 0.0;
      double sxy = 0.0;
      int p = 0;
      while (p < w) {
        int q = p;
        double val = buf[p].val;
        while (q + 1 < w && buf[q + 1].val == val) q++;
        double dry = 0.5 * (double)(p + q) + 1.0 - mean_r;
        double sum_drx = 0.0;
        for (int t = p; t <= q; t++) sum_drx += drx[buf[t].idx];
        ssy += (double)(q - p + 1) * dry * dry;
        sxy += dry * sum_drx;
        p = q + 1;
      }
      if (ssy == 0.0) { any_na = 1; break; }

      double denom = sqrt(ssx) * sqrt(ssy);
      double r = sxy / denom;
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      if (r != 0.0) {
        sum_r += r;
        count_nz++;
      }
    }

    if (any_na) {
      sim[idx] = NA_REAL;
    } else if (count_nz == 0) {
      sim[idx] = R_NaN;
    } else {
      sim[idx] = sum_r / (double)count_nz;
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, out_levels);
  SET_VECTOR_ELT(res, 1, out_sim);
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("levels"));
  SET_STRING_ELT(nms, 1, mkChar("similarity"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(4);
  return res;
}

/*
 * Zero-allocation O(n * R) edge concordance prefix sums for one replicate column.
 * log_mat: double matrix (n x R) of log2(X + 1)
 * orig_mat: double matrix (n x R) of X
 * ord_sexp: 1-based integer permutation ordering column ref_col ascending
 * Returns list(levels = numeric(nwin), similarity = numeric(nwin)).
 */
SEXP noisyr_concordance_col_c(
  SEXP log_mat_sexp,
  SEXP orig_mat_sexp,
  SEXP ref_col_sexp,
  SEXP ord_sexp,
  SEXP starts_sexp,
  SEXP win_sexp,
  SEXP delta_sexp
) {
  if (!isReal(log_mat_sexp) || !isMatrix(log_mat_sexp)) error("log_mat must be a double matrix");
  if (!isReal(orig_mat_sexp) || !isMatrix(orig_mat_sexp)) error("orig_mat must be a double matrix");
  const int nrow = nrows(log_mat_sexp);
  const int ncol = ncols(log_mat_sexp);
  const int ref_col = asInteger(ref_col_sexp) - 1;
  const int w = asInteger(win_sexp);
  const double delta = asReal(delta_sexp);
  const int nwin = length(starts_sexp);
  const int *ord = INTEGER(ord_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *L = REAL(log_mat_sexp);
  const double *X = REAL(orig_mat_sexp);

  if (ref_col < 0 || ref_col >= ncol || ncol < 2) error("invalid ref_col or ncol");
  if (length(ord_sexp) != nrow) error("ord length mismatch");
  if (w < 1 || w > nrow) error("win_len out of range");

  double *cs = (double *) R_alloc((size_t)(nrow + 1), sizeof(double));
  double *cx = (double *) R_alloc((size_t)(nrow + 1), sizeof(double));
  cs[0] = 0.0;
  cx[0] = 0.0;

  const double inv_other = 1.0 / (double)(ncol - 1);
  const double *L_ref = L + (size_t)ref_col * (size_t)nrow;
  const double *X_ref = X + (size_t)ref_col * (size_t)nrow;

  for (int i = 0; i < nrow; i++) {
    const int row = ord[i] - 1;
    if (row < 0 || row >= nrow) error("ord value out of range");
    const double thr = L_ref[row] - delta;
    int hits = 0;
    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      if (L[(size_t)k * (size_t)nrow + row] >= thr) hits++;
    }
    cs[i + 1] = cs[i] + (double)hits * inv_other;
    cx[i + 1] = cx[i] + X_ref[row];
  }

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);
  const double inv_w = 1.0 / (double)w;

  for (int idx = 0; idx < nwin; idx++) {
    const int s = starts[idx] - 1;
    if (s < 0 || s + w > nrow) error("window start out of range");
    sim[idx] = (cs[s + w] - cs[s]) * inv_w;
    levels[idx] = (cx[s + w] - cx[s]) * inv_w;
  }

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, out_levels);
  SET_VECTOR_ELT(res, 1, out_sim);
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("levels"));
  SET_STRING_ELT(nms, 1, mkChar("similarity"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(4);
  return res;
}

static const R_CallMethodDef CallEntries[] = {
  {"noisyr_sliding_pearson_c",  (DL_FUNC) &noisyr_sliding_pearson_c,  4},
  {"noisyr_sliding_spearman_c", (DL_FUNC) &noisyr_sliding_spearman_c, 4},
  {"noisyr_concordance_col_c",  (DL_FUNC) &noisyr_concordance_col_c,  7},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
