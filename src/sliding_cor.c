#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  double val;
  int idx;
} idx_val_t;

typedef struct {
  int start;
  int end;
  int orig_idx;
} exon_iv_t;

/* Fast iterative quicksort + insertion sort for (value, index) pairs */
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

/* Sort exon intervals by (start, end, orig_idx) for O(log E + hits) sweep */
static int cmp_exon_iv(const void *pa, const void *pb) {
  const exon_iv_t *a = (const exon_iv_t *)pa;
  const exon_iv_t *b = (const exon_iv_t *)pb;
  if (a->start < b->start) return -1;
  if (a->start > b->start) return 1;
  if (a->end < b->end) return -1;
  if (a->end > b->end) return 1;
  return (a->orig_idx < b->orig_idx) ? -1 : ((a->orig_idx > b->orig_idx) ? 1 : 0);
}

/* Checked signed int64 addition (returns 0 on overflow) */
static int safe_add_i64(int64_t a, int64_t b, int64_t *out) {
  if ((b > 0 && a > INT64_MAX - b) || (b < 0 && a < INT64_MIN - b)) return 0;
  *out = a + b;
  return 1;
}

/* Safe double -> int64 conversion helper */
static int safe_double_to_i64(double v, int64_t *out) {
  if (!R_FINITE(v) || v < -4.5e18 || v > 4.5e18) return 0;
  *out = (int64_t)v;
  return 1;
}

/*
 * Single shared checked SAMv1 CIGAR tokenizer (fixes C2/C3).
 * Returns:
 *   1 if an operation was parsed (*len_out >= 0, *op_out in {M,=,X,D,N,I,S,H,P}),
 *   0 at end of valid CIGAR string.
 * Calls Rf_error() on malformed CIGAR strings (unknown op, missing op, leading/trailing
 * junk, zero-length op, or int64 overflow).
 */
static int cigar_next_op(const char **ptr_io, int64_t *len_out, char *op_out) {
  const char *p = *ptr_io;
  if (*p == '\0') return 0;
  if (*p < '0' || *p > '9') {
    error("Malformed CIGAR string: expected positive operation length before '%c'", *p);
  }
  int64_t val = 0;
  while (*p >= '0' && *p <= '9') {
    int digit = *p - '0';
    if (val > (INT64_MAX - digit) / 10) {
      error("Malformed CIGAR string: operation length overflows 64-bit integer");
    }
    val = val * 10 + digit;
    p++;
  }
  char op = *p;
  if (op == '\0') {
    error("Malformed CIGAR string: trailing length without operation character");
  }
  if (val <= 0) {
    error("Malformed CIGAR string: operation length must be positive");
  }
  switch (op) {
    case 'M': case '=': case 'X': case 'D': case 'N':
    case 'I': case 'S': case 'H': case 'P':
      break;
    default:
      error("Malformed CIGAR string: unsupported SAMv1 operation '%c'", op);
  }
  *len_out = val;
  *op_out = op;
  *ptr_io = p + 1;
  return 1;
}

/*
 * Shift-and-scale sliding-window Pearson correlation for one reference column (fixes C1).
 * Immune to catastrophic cancellation on large common offsets (e.g. 1e15 + {0,1})
 * and immune to squared-deviation overflow on extreme magnitudes (e.g. 1e160 or 1e308).
 * Uses Neumaier compensated accumulation for means and cross-moments.
 */
static int shift_scale_window(
  const double *v,
  int w,
  double *out_centered,
  double *out_level,
  double *out_sqrt_ss
) {
  double vmin = v[0], vmax = v[0];
  for (int t = 0; t < w; t++) {
    double vt = v[t];
    if (!R_FINITE(vt)) return 0;
    if (vt < vmin) vmin = vt;
    if (vt > vmax) vmax = vt;
  }
  if (vmin == vmax) {
    if (out_level) *out_level = vmin;
    return -1; /* constant finite window */
  }

  double span = vmax - vmin;
  int use_half = !R_FINITE(span) || span <= 0.0;
  double scale = use_half ? (0.5 * vmax - 0.5 * vmin) : span;
  if (!R_FINITE(scale) || scale <= 0.0) return 0;
  double inv_scale = 1.0 / scale;

  /* Pass 1: Neumaier-compensated mean in shifted/scaled [0, 1] coordinates */
  double sum = 0.0, comp = 0.0;
  for (int t = 0; t < w; t++) {
    double s = use_half
      ? ((0.5 * v[t] - 0.5 * vmin) * inv_scale)
      : ((v[t] - vmin) * inv_scale);
    out_centered[t] = s;
    double tmp = sum + s;
    if (fabs(sum) >= fabs(s)) comp += (sum - tmp) + s;
    else comp += (s - tmp) + sum;
    sum = tmp;
  }
  double mean_s = (sum + comp) / (double)w;
  if (out_level) {
    double lvl = use_half ? (vmin + 2.0 * (mean_s * scale)) : (vmin + mean_s * scale);
    *out_level = lvl;
  }

  /* Pass 2: center and compute compensated sum of squares */
  double ss = 0.0, ss_comp = 0.0;
  for (int t = 0; t < w; t++) {
    double d = out_centered[t] - mean_s;
    out_centered[t] = d;
    double sq = d * d;
    double tmp = ss + sq;
    if (fabs(ss) >= fabs(sq)) ss_comp += (ss - tmp) + sq;
    else ss_comp += (sq - tmp) + ss;
    ss = tmp;
  }
  ss += ss_comp;
  if (ss <= 0.0 || !R_FINITE(ss)) return -1;
  *out_sqrt_ss = sqrt(ss);
  return 1;
}

SEXP noisyr_sliding_pearson_c(SEXP mat_sexp, SEXP ref_col_sexp, SEXP starts_sexp, SEXP win_sexp) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) {
    error("mat must be a double matrix");
  }
  if (!isInteger(starts_sexp)) error("starts must be an integer vector");
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col_raw = asInteger(ref_col_sexp);
  const int w = asInteger(win_sexp);
  if (ref_col_raw == NA_INTEGER || ref_col_raw < 1 || ref_col_raw > ncol) {
    error("ref_col out of range");
  }
  if (ncol < 2) error("mat must have at least 2 columns");
  if (w == NA_INTEGER || w < 2 || w > nrow) error("win_len out of range");
  const int ref_col = ref_col_raw - 1;
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  double *dx = (double *) R_alloc((size_t)w, sizeof(double));
  double *dy = (double *) R_alloc((size_t)w, sizeof(double));
  const double inv_other = 1.0 / (double)(ncol - 1);
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  for (int idx = 0; idx < nwin; idx++) {
    if ((idx & 63) == 0) R_CheckUserInterrupt();
    const int s_raw = starts[idx];
    if (s_raw == NA_INTEGER || s_raw < 1 || s_raw - 1 > nrow - w) {
      error("window start out of range");
    }
    const int s = s_raw - 1;
    const double *x = col_ref + s;

    double lvl_x = NA_REAL, sqrt_ssx = 0.0;
    int st_x = shift_scale_window(x, w, dx, &lvl_x, &sqrt_ssx);
    if (st_x <= 0) {
      levels[idx] = (st_x == -1) ? lvl_x : NA_REAL;
      sim[idx] = NA_REAL;
      continue;
    }
    levels[idx] = lvl_x;

    double sum_r = 0.0;
    int any_na = 0;

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;
      double sqrt_ssy = 0.0;
      int st_y = shift_scale_window(y, w, dy, NULL, &sqrt_ssy);
      if (st_y <= 0) {
        any_na = 1;
        break;
      }
      double sxy = 0.0, sxy_comp = 0.0;
      for (int t = 0; t < w; t++) {
        double prod = dx[t] * dy[t];
        double tmp = sxy + prod;
        if (fabs(sxy) >= fabs(prod)) sxy_comp += (sxy - tmp) + prod;
        else sxy_comp += (prod - tmp) + sxy;
        sxy = tmp;
      }
      sxy += sxy_comp;
      double denom = sqrt_ssx * sqrt_ssy;
      if (!R_FINITE(sxy) || !R_FINITE(denom) || denom <= 0.0) {
        any_na = 1;
        break;
      }
      double r = sxy / denom;
      if (!R_FINITE(r)) { any_na = 1; break; }
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      sum_r += r;
    }

    sim[idx] = any_na ? NA_REAL : (sum_r * inv_other);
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

/* Helper: compute centered average ranks of already-sorted double array x[0..w-1] */
static double rank_sorted_centered(const double *x, int w, double mean_r, double *drx) {
  double ssx = 0.0;
  int a = 0;
  while (a < w) {
    int b = a;
    double val = x[a];
    while (b + 1 < w && x[b + 1] == val) b++;
    double d = 0.5 * ((double)a + (double)b) + 1.0 - mean_r;
    for (int t = a; t <= b; t++) drx[t] = d;
    ssx += (double)(b - a + 1) * d * d;
    a = b + 1;
  }
  return ssx;
}

/*
 * Incremental tie-aware sliding-window Spearman correlation for one reference column.
 * O(w + step log step) per window with exact tie-aware ranks and regular interrupts.
 */
SEXP noisyr_sliding_spearman_c(SEXP mat_sexp, SEXP ref_col_sexp, SEXP starts_sexp, SEXP win_sexp) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) {
    error("mat must be a double matrix");
  }
  if (!isInteger(starts_sexp)) error("starts must be an integer vector");
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col_raw = asInteger(ref_col_sexp);
  const int w = asInteger(win_sexp);
  if (ref_col_raw == NA_INTEGER || ref_col_raw < 1 || ref_col_raw > ncol) {
    error("ref_col out of range");
  }
  if (ncol < 2) error("mat must have at least 2 columns");
  if (w == NA_INTEGER || w < 2 || w > nrow) error("win_len out of range");
  const int ref_col = ref_col_raw - 1;
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  const double inv_w = 1.0 / (double)w;
  const double inv_other = 1.0 / (double)(ncol - 1);
  const double mean_r = 0.5 * ((double)w + 1.0);
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  double *sqrt_ssx = (double *) R_alloc((size_t)nwin, sizeof(double));
  double *sum_r    = (double *) R_alloc((size_t)nwin, sizeof(double));
  unsigned char *win_na = (unsigned char *) R_alloc((size_t)nwin, sizeof(unsigned char));

  const size_t total_drx = (size_t)nwin * (size_t)w;
  const int cache_drx = (total_drx <= 4000000u);
  double *drx_buf = (double *) R_alloc(cache_drx ? total_drx : (size_t)w, sizeof(double));

  for (int idx = 0; idx < nwin; idx++) {
    if ((idx & 255) == 0) R_CheckUserInterrupt();
    const int s_raw = starts[idx];
    if (s_raw == NA_INTEGER || s_raw < 1 || s_raw - 1 > nrow - w) {
      error("window start out of range");
    }
    const int s = s_raw - 1;
    const double *x = col_ref + s;

    sum_r[idx] = 0.0;

    double sum_x = 0.0;
    int x_bad = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (!R_FINITE(v)) { x_bad = 1; break; }
      sum_x += v;
    }
    if (x_bad || !R_FINITE(sum_x)) {
      levels[idx] = NA_REAL;
      win_na[idx] = 1;
      sqrt_ssx[idx] = 0.0;
      continue;
    }
    levels[idx] = sum_x * inv_w;

    double *drx_ptr = cache_drx ? (drx_buf + (size_t)idx * (size_t)w) : drx_buf;
    double ssx = rank_sorted_centered(x, w, mean_r, drx_ptr);
    if (ssx <= 0.0) {
      win_na[idx] = 1;
      sqrt_ssx[idx] = 0.0;
    } else {
      win_na[idx] = 0;
      sqrt_ssx[idx] = sqrt(ssx);
    }
  }

  idx_val_t *buf_a   = (idx_val_t *) R_alloc((size_t)w, sizeof(idx_val_t));
  idx_val_t *buf_b   = (idx_val_t *) R_alloc((size_t)w, sizeof(idx_val_t));
  idx_val_t *buf_new = (idx_val_t *) R_alloc((size_t)w, sizeof(idx_val_t));

  for (int k = 0; k < ncol; k++) {
    if (k == ref_col) continue;
    R_CheckUserInterrupt();
    const double *col_y = mat + (size_t)k * (size_t)nrow;

    idx_val_t *prev_buf = buf_a;
    idx_val_t *cur_buf  = buf_b;
    int has_prev = 0;
    int prev_s = -1;

    for (int idx = 0; idx < nwin; idx++) {
      if ((idx & 255) == 0) R_CheckUserInterrupt();
      if (win_na[idx]) continue;

      const int s = starts[idx] - 1;
      const int step = s - prev_s;

      if (has_prev && step > 0 && step < (w >> 1)) {
        int y_bad = 0;
        const int new_start = prev_s + w;
        for (int t = 0; t < step; t++) {
          int row = new_start + t;
          double v = col_y[row];
          if (!R_FINITE(v)) { y_bad = 1; break; }
          buf_new[t].val = v;
          buf_new[t].idx = row;
        }
        if (y_bad) {
          win_na[idx] = 1;
          has_prev = 0;
          continue;
        }
        sort_idx_val(buf_new, step);

        int i = 0, j = 0, out = 0;
        while (i < w && prev_buf[i].idx < s) i++;
        while (i < w && j < step) {
          if (prev_buf[i].val <= buf_new[j].val) {
            cur_buf[out++] = prev_buf[i++];
            while (i < w && prev_buf[i].idx < s) i++;
          } else {
            cur_buf[out++] = buf_new[j++];
          }
        }
        while (i < w) {
          cur_buf[out++] = prev_buf[i++];
          while (i < w && prev_buf[i].idx < s) i++;
        }
        while (j < step) {
          cur_buf[out++] = buf_new[j++];
        }

        idx_val_t *tmp = prev_buf;
        prev_buf = cur_buf;
        cur_buf = tmp;
        prev_s = s;
        has_prev = 1;

        if (prev_buf[0].val == prev_buf[w - 1].val) {
          win_na[idx] = 1;
          continue;
        }
      } else {
        int y_bad = 0;
        int all_eq = 1;
        double first_y = col_y[s];
        for (int t = 0; t < w; t++) {
          int row = s + t;
          double v = col_y[row];
          if (!R_FINITE(v)) { y_bad = 1; break; }
          if (v != first_y) all_eq = 0;
          cur_buf[t].val = v;
          cur_buf[t].idx = row;
        }
        if (y_bad) {
          win_na[idx] = 1;
          has_prev = 0;
          continue;
        }
        if (!all_eq) {
          sort_idx_val(cur_buf, w);
        }
        idx_val_t *tmp = prev_buf;
        prev_buf = cur_buf;
        cur_buf = tmp;
        prev_s = s;
        has_prev = 1;

        if (all_eq) {
          win_na[idx] = 1;
          continue;
        }
      }

      const double *drx = cache_drx ? (drx_buf + (size_t)idx * (size_t)w) : drx_buf;
      if (!cache_drx) {
        rank_sorted_centered(col_ref + s, w, mean_r, drx_buf);
      }

      double ssy = 0.0;
      double sxy = 0.0;
      int p = 0;
      while (p < w) {
        int q = p;
        double val = prev_buf[p].val;
        while (q + 1 < w && prev_buf[q + 1].val == val) q++;
        double dry = 0.5 * ((double)p + (double)q) + 1.0 - mean_r;
        double sum_drx = 0.0;
        for (int t = p; t <= q; t++) sum_drx += drx[prev_buf[t].idx - s];
        ssy += (double)(q - p + 1) * dry * dry;
        sxy += dry * sum_drx;
        p = q + 1;
      }
      if (ssy <= 0.0) {
        win_na[idx] = 1;
        continue;
      }

      double r = sxy / (sqrt_ssx[idx] * sqrt(ssy));
      if (!R_FINITE(r)) {
        win_na[idx] = 1;
        continue;
      }
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      sum_r[idx] += r;
    }
  }

  for (int idx = 0; idx < nwin; idx++) {
    sim[idx] = win_na[idx] ? NA_REAL : (sum_r[idx] * inv_other);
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
 * Fast C99 sliding-window normalised probability distance/similarity kernel
 * matching philentropy::dist_one_many(x/sum(x), t(Y)/colSums(Y)) to < 1e-13.
 * Uses identical floating-point normalization associativity for reference x and
 * comparison y so identical profiles ALWAYS produce exact 0.0 distance (fixes E6).
 */
SEXP noisyr_sliding_dist_c(
  SEXP mat_sexp,
  SEXP ref_col_sexp,
  SEXP starts_sexp,
  SEXP win_sexp,
  SEXP metric_sexp
) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) {
    error("mat must be a double matrix");
  }
  if (!isInteger(starts_sexp)) error("starts must be an integer vector");
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col_raw = asInteger(ref_col_sexp);
  const int w = asInteger(win_sexp);
  const int metric = asInteger(metric_sexp);
  if (ref_col_raw == NA_INTEGER || ref_col_raw < 1 || ref_col_raw > ncol) {
    error("ref_col out of range");
  }
  if (ncol < 2) error("mat must have at least 2 columns");
  if (w == NA_INTEGER || w < 1 || w > nrow) error("win_len out of range");
  if (metric == NA_INTEGER || metric < 0 || metric > 9) error("unsupported metric_id");
  const int ref_col = ref_col_raw - 1;
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  double *p_buf = (double *) R_alloc((size_t)w, sizeof(double));
  double *sqrt_p = (metric == 8) ? (double *) R_alloc((size_t)w, sizeof(double)) : NULL;
  const double inv_w = 1.0 / (double)w;
  const double inv_other = 1.0 / (double)(ncol - 1);
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  for (int idx = 0; idx < nwin; idx++) {
    if ((idx & 63) == 0) R_CheckUserInterrupt();
    const int s_raw = starts[idx];
    if (s_raw == NA_INTEGER || s_raw < 1 || s_raw - 1 > nrow - w) {
      error("window start out of range");
    }
    const int s = s_raw - 1;
    const double *x = col_ref + s;

    double max_ax = 0.0;
    int x_bad = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (!R_FINITE(v)) { x_bad = 1; break; }
      double av = fabs(v);
      if (av > max_ax) max_ax = av;
    }
    if (x_bad) {
      levels[idx] = NA_REAL;
      sim[idx] = NA_REAL;
      continue;
    }
    if (max_ax == 0.0) {
      levels[idx] = 0.0;
      sim[idx] = NA_REAL;
      continue;
    }
    double sum_x_scaled = 0.0;
    const double inv_max_x = 1.0 / max_ax;
    for (int t = 0; t < w; t++) sum_x_scaled += x[t] * inv_max_x;
    levels[idx] = (sum_x_scaled * inv_w) * max_ax;
    if (sum_x_scaled == 0.0 || !R_FINITE(sum_x_scaled)) {
      sim[idx] = NA_REAL;
      continue;
    }

    const double inv_sxs = 1.0 / sum_x_scaled;
    double p_sq = 0.0;
    int dom_bad = 0;
    for (int t = 0; t < w; t++) {
      double pt = (x[t] * inv_max_x) * inv_sxs;
      p_buf[t] = pt;
      if (metric == 4 || metric == 7) p_sq += pt * pt;
      if (metric == 8) {
        if (pt < 0.0) { dom_bad = 1; break; }
        sqrt_p[t] = sqrt(pt);
      } else if (metric == 9 && pt < 0.0) {
        dom_bad = 1; break;
      }
    }
    if (dom_bad) {
      sim[idx] = NA_REAL;
      continue;
    }
    const double sqrt_p_sq = (metric == 4) ? sqrt(p_sq) : 0.0;

    double sum_d = 0.0;
    int any_na = 0;

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;

      double max_ay = 0.0;
      int y_bad = 0;
      for (int t = 0; t < w; t++) {
        double v = y[t];
        if (!R_FINITE(v)) { y_bad = 1; break; }
        double av = fabs(v);
        if (av > max_ay) max_ay = av;
      }
      if (y_bad || max_ay == 0.0) {
        any_na = 1;
        break;
      }
      double sum_y_scaled = 0.0;
      const double inv_max_y = 1.0 / max_ay;
      for (int t = 0; t < w; t++) sum_y_scaled += y[t] * inv_max_y;
      if (sum_y_scaled == 0.0 || !R_FINITE(sum_y_scaled)) {
        any_na = 1;
        break;
      }

      /* Identical two-step multiplication associativity as p_buf[t] */
      const double inv_sys = 1.0 / sum_y_scaled;
      double val = 0.0;

      switch (metric) {
        case 0: { /* euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            double diff = p_buf[t] - qt;
            acc += diff * diff;
          }
          val = sqrt(acc);
          break;
        }
        case 1: { /* manhattan */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            acc += fabs(p_buf[t] - qt);
          }
          val = acc;
          break;
        }
        case 2: { /* chebyshev */
          double mx = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            double ad = fabs(p_buf[t] - qt);
            if (ad > mx) mx = ad;
          }
          val = mx;
          break;
        }
        case 3: { /* squared_euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            double diff = p_buf[t] - qt;
            acc += diff * diff;
          }
          val = acc;
          break;
        }
        case 4: { /* cosine */
          double dot = 0.0, q_sq = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            dot += p_buf[t] * qt;
            q_sq += qt * qt;
          }
          double denom = sqrt_p_sq * sqrt(q_sq);
          val = (denom > 0.0) ? (dot / denom) : NA_REAL;
          break;
        }
        case 5: { /* canberra */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = (y[t] * inv_max_y) * inv_sys;
            double denom = fabs(pt) + fabs(qt);
            if (denom > 0.0) acc += fabs(pt - qt) / denom;
          }
          val = acc;
          break;
        }
        case 6: { /* sorensen */
          double num = 0.0, den = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = (y[t] * inv_max_y) * inv_sys;
            num += fabs(pt - qt);
            den += pt + qt;
          }
          val = (den != 0.0) ? (num / den) : NA_REAL;
          break;
        }
        case 7: { /* jaccard */
          double num = 0.0, q_sq = 0.0, dot = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = (y[t] * inv_max_y) * inv_sys;
            double diff = pt - qt;
            num += diff * diff;
            q_sq += qt * qt;
            dot += pt * qt;
          }
          double den = p_sq + q_sq - dot;
          val = (den > 0.0) ? (num / den) : NA_REAL;
          break;
        }
        case 8: { /* hellinger */
          double acc = 0.0;
          int neg = 0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] * inv_max_y) * inv_sys;
            if (qt < 0.0) { neg = 1; break; }
            double diff = sqrt_p[t] - sqrt(qt);
            acc += diff * diff;
          }
          val = neg ? NA_REAL : (2.0 * sqrt(0.5 * acc));
          break;
        }
        case 9: { /* jensen-shannon */
          double acc = 0.0;
          int neg = 0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = (y[t] * inv_max_y) * inv_sys;
            if (qt < 0.0) { neg = 1; break; }
            double m = 0.5 * (pt + qt);
            if (pt > 0.0) acc += pt * log(pt / m);
            if (qt > 0.0) acc += qt * log(qt / m);
          }
          if (neg) {
            val = NA_REAL;
          } else {
            val = 0.5 * acc;
            if (val < 0.0 && val > -1e-14) val = 0.0;
          }
          break;
        }
      }

      if (!R_FINITE(val)) {
        any_na = 1;
        break;
      }
      sum_d += val;
    }

    sim[idx] = any_na ? NA_REAL : (sum_d * inv_other);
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

/* Exact C99 difference-array + prefix-sum base coverage over 1..len (ungapped fallback) */
SEXP noisyr_coverage_from_reads_c(SEXP pos_sexp, SEXP qwidth_sexp, SEXP len_sexp) {
  const int len = asInteger(len_sexp);
  if (len == NA_INTEGER || len < 0) error("len must be >= 0");
  const int n = length(pos_sexp);
  if (length(qwidth_sexp) != n) error("pos and qwidth must have the same length");

  SEXP out = PROTECT(allocVector(REALSXP, len));
  double *cov = REAL(out);
  if (len == 0) {
    UNPROTECT(1);
    return out;
  }
  memset(cov, 0, (size_t)len * sizeof(double));

  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);
  const int64_t len64 = (int64_t)len;

  for (int r = 0; r < n; r++) {
    if ((r & 4095) == 0) R_CheckUserInterrupt();
    int64_t p, qw;
    if (is_pos_int) {
      int pi = pos_i[r];
      if (pi == NA_INTEGER) continue;
      p = (int64_t)pi;
    } else {
      if (!safe_double_to_i64(pos_d[r], &p)) continue;
    }
    if (is_qw_int) {
      int qi = qw_i[r];
      if (qi == NA_INTEGER) continue;
      qw = (int64_t)qi;
    } else {
      if (!safe_double_to_i64(qw_d[r], &qw)) continue;
    }
    if (qw <= 0) continue;
    int64_t e;
    if (!safe_add_i64(p, qw - 1, &e)) e = INT64_MAX;
    int64_t s = p < 1 ? 1 : p;
    if (e > len64) e = len64;
    if (s <= e) {
      cov[s - 1] += 1.0;
      if (e < len64) cov[e] -= 1.0;
    }
  }

  double acc = 0.0;
  for (int i = 0; i < len; i++) {
    acc += cov[i];
    cov[i] = acc;
  }

  UNPROTECT(1);
  return out;
}

/*
 * SAMv1 CIGAR-aware base coverage + exact exon-overlapping read count over
 * genomic coordinates [region_start, region_start + len - 1] (fixes C2/C3/C4).
 * M, =, X emit sequenced-base coverage; D advances reference without emitting
 * coverage unless include_del == TRUE; N skips introns; I, S, H, P do not
 * consume reference. Rejects malformed CIGAR strings and checked-guards int64 math.
 */
SEXP noisyr_coverage_from_cigar_c(
  SEXP pos_sexp,
  SEXP cigar_sexp,
  SEXP qwidth_sexp,
  SEXP region_start_sexp,
  SEXP len_sexp,
  SEXP include_del_sexp
) {
  const int len = asInteger(len_sexp);
  const int reg_start_i = asInteger(region_start_sexp);
  if (len == NA_INTEGER || len < 0) error("len must be >= 0");
  if (reg_start_i == NA_INTEGER) error("region_start must be finite integer");
  const int include_del = asLogical(include_del_sexp) == TRUE;
  const int n = length(pos_sexp);
  if (length(qwidth_sexp) != n) error("pos and qwidth must have the same length");
  const int has_cigar = !isNull(cigar_sexp);
  if (has_cigar && (!isString(cigar_sexp) || length(cigar_sexp) != n)) {
    error("cigar must be NULL or a character vector of same length as pos");
  }

  SEXP out_cov = PROTECT(allocVector(REALSXP, len));
  double *cov = REAL(out_cov);
  if (len > 0) memset(cov, 0, (size_t)len * sizeof(double));

  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);

  const int64_t reg_start = (int64_t)reg_start_i;
  const int64_t len64 = (int64_t)len;
  const int64_t reg_end = reg_start + len64 - 1;
  int n_overlap = 0;

  if (len > 0) {
    for (int r = 0; r < n; r++) {
      if ((r & 4095) == 0) R_CheckUserInterrupt();
      int64_t p;
      if (is_pos_int) {
        int pi = pos_i[r];
        if (pi == NA_INTEGER) continue;
        p = (int64_t)pi;
      } else {
        if (!safe_double_to_i64(pos_d[r], &p)) continue;
      }

      int used_cigar = 0;
      int read_hit = 0;
      if (has_cigar) {
        SEXP cs = STRING_ELT(cigar_sexp, r);
        if (cs != NA_STRING) {
          const char *cstr = CHAR(cs);
          if (cstr[0] != '\0' && !(cstr[0] == '*' && cstr[1] == '\0')) {
            used_cigar = 1;
            int64_t cur = p;
            const char *ptr = cstr;
            int64_t op_len = 0;
            char op = '\0';
            while (cigar_next_op(&ptr, &op_len, &op)) {
              if (op == 'M' || op == '=' || op == 'X' || (include_del && op == 'D')) {
                int64_t b_s = cur;
                int64_t b_e = 0, next_cur = 0;
                if (!safe_add_i64(cur, op_len - 1, &b_e) || !safe_add_i64(cur, op_len, &next_cur)) {
                  error("CIGAR reference coordinate overflow");
                }
                if (b_s <= reg_end && b_e >= reg_start) {
                  int64_t rel_s = (b_s < reg_start) ? 1 : (b_s - reg_start + 1);
                  int64_t rel_e = (b_e > reg_end) ? len64 : (b_e - reg_start + 1);
                  cov[rel_s - 1] += 1.0;
                  if (rel_e < len64) cov[rel_e] -= 1.0;
                  read_hit = 1;
                }
                cur = next_cur;
              } else if (op == 'N' || op == 'D') {
                int64_t next_cur = 0;
                if (!safe_add_i64(cur, op_len, &next_cur)) {
                  error("CIGAR reference coordinate overflow");
                }
                cur = next_cur;
              }
            }
          }
        }
      }

      if (!used_cigar) {
        int64_t qw;
        if (is_qw_int) {
          int qi = qw_i[r];
          if (qi == NA_INTEGER) continue;
          qw = (int64_t)qi;
        } else {
          if (!safe_double_to_i64(qw_d[r], &qw)) continue;
        }
        if (qw > 0) {
          int64_t b_s = p;
          int64_t b_e = 0;
          if (!safe_add_i64(p, qw - 1, &b_e)) b_e = INT64_MAX;
          if (b_s <= reg_end && b_e >= reg_start) {
            int64_t rel_s = (b_s < reg_start) ? 1 : (b_s - reg_start + 1);
            int64_t rel_e = (b_e > reg_end) ? len64 : (b_e - reg_start + 1);
            cov[rel_s - 1] += 1.0;
            if (rel_e < len64) cov[rel_e] -= 1.0;
            read_hit = 1;
          }
        }
      }

      if (read_hit) n_overlap++;
    }

    double acc = 0.0;
    for (int i = 0; i < len; i++) {
      acc += cov[i];
      cov[i] = acc;
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, out_cov);
  SET_VECTOR_ELT(res, 1, ScalarInteger(n_overlap));
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("coverage"));
  SET_STRING_ELT(nms, 1, mkChar("n_overlapping"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(3);
  return res;
}

/*
 * Fast O(B * (log E + hits)) per-exon read counts for a reduced genomic region
 * using sorted-interval prefix-max sweep + checked SAMv1 CIGAR parser (fixes C2/C3/C5).
 */
SEXP noisyr_cigar_exon_counts_c(
  SEXP pos_sexp,
  SEXP cigar_sexp,
  SEXP qwidth_sexp,
  SEXP ex_starts_sexp,
  SEXP ex_ends_sexp,
  SEXP include_del_sexp
) {
  if (!isInteger(ex_starts_sexp) || !isInteger(ex_ends_sexp)) {
    error("ex_starts and ex_ends must be integer vectors");
  }
  const int n_ex = length(ex_starts_sexp);
  if (length(ex_ends_sexp) != n_ex) error("ex_starts and ex_ends length mismatch");
  const int include_del = asLogical(include_del_sexp) == TRUE;
  const int n = length(pos_sexp);
  if (length(qwidth_sexp) != n) error("pos and qwidth length mismatch");
  const int has_cigar = !isNull(cigar_sexp);
  if (has_cigar && (!isString(cigar_sexp) || length(cigar_sexp) != n)) {
    error("cigar length mismatch");
  }

  SEXP out = PROTECT(allocVector(INTSXP, n_ex));
  int *counts = INTEGER(out);
  for (int e = 0; e < n_ex; e++) counts[e] = 0;
  if (n_ex == 0 || n == 0) {
    UNPROTECT(1);
    return out;
  }

  const int *ex_s = INTEGER(ex_starts_sexp);
  const int *ex_e = INTEGER(ex_ends_sexp);
  exon_iv_t *ivs = (exon_iv_t *) R_alloc((size_t)n_ex, sizeof(exon_iv_t));
  for (int e = 0; e < n_ex; e++) {
    ivs[e].start = ex_s[e];
    ivs[e].end = ex_e[e];
    ivs[e].orig_idx = e;
  }
  qsort(ivs, (size_t)n_ex, sizeof(exon_iv_t), cmp_exon_iv);
  int *pref_max_end = (int *) R_alloc((size_t)n_ex, sizeof(int));
  int cur_max = INT_MIN;
  for (int e = 0; e < n_ex; e++) {
    if (ivs[e].end > cur_max) cur_max = ivs[e].end;
    pref_max_end[e] = cur_max;
  }

  int *last_hit = (int *) R_alloc((size_t)n_ex, sizeof(int));
  for (int e = 0; e < n_ex; e++) last_hit[e] = -1;

  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);

  for (int r = 0; r < n; r++) {
    if ((r & 4095) == 0) R_CheckUserInterrupt();
    int64_t p;
    if (is_pos_int) {
      int pi = pos_i[r];
      if (pi == NA_INTEGER) continue;
      p = (int64_t)pi;
    } else {
      if (!safe_double_to_i64(pos_d[r], &p)) continue;
    }

    int used_cigar = 0;
    if (has_cigar) {
      SEXP cs = STRING_ELT(cigar_sexp, r);
      if (cs != NA_STRING) {
        const char *cstr = CHAR(cs);
        if (cstr[0] != '\0' && !(cstr[0] == '*' && cstr[1] == '\0')) {
          used_cigar = 1;
          int64_t cur = p;
          const char *ptr = cstr;
          int64_t op_len = 0;
          char op = '\0';
          while (cigar_next_op(&ptr, &op_len, &op)) {
            if (op == 'M' || op == '=' || op == 'X' || (include_del && op == 'D')) {
              int64_t b_s = cur;
              int64_t b_e = 0, next_cur = 0;
              if (!safe_add_i64(cur, op_len - 1, &b_e) || !safe_add_i64(cur, op_len, &next_cur)) {
                error("CIGAR reference coordinate overflow");
              }
              /* Binary search first sorted exon with pref_max_end >= b_s */
              int lo = 0, hi = n_ex;
              while (lo < hi) {
                int mid = lo + ((hi - lo) >> 1);
                if ((int64_t)pref_max_end[mid] < b_s) lo = mid + 1;
                else hi = mid;
              }
              for (int e = lo; e < n_ex && (int64_t)ivs[e].start <= b_e; e++) {
                if ((int64_t)ivs[e].end >= b_s) {
                  int oi = ivs[e].orig_idx;
                  if (last_hit[oi] != r) {
                    counts[oi]++;
                    last_hit[oi] = r;
                  }
                }
              }
              cur = next_cur;
            } else if (op == 'N' || op == 'D') {
              int64_t next_cur = 0;
              if (!safe_add_i64(cur, op_len, &next_cur)) {
                error("CIGAR reference coordinate overflow");
              }
              cur = next_cur;
            }
          }
        }
      }
    }

    if (!used_cigar) {
      int64_t qw;
      if (is_qw_int) {
        int qi = qw_i[r];
        if (qi == NA_INTEGER) continue;
        qw = (int64_t)qi;
      } else {
        if (!safe_double_to_i64(qw_d[r], &qw)) continue;
      }
      if (qw > 0) {
        int64_t b_s = p;
        int64_t b_e = 0;
        if (!safe_add_i64(p, qw - 1, &b_e)) b_e = INT64_MAX;
        int lo = 0, hi = n_ex;
        while (lo < hi) {
          int mid = lo + ((hi - lo) >> 1);
          if ((int64_t)pref_max_end[mid] < b_s) lo = mid + 1;
          else hi = mid;
        }
        for (int e = lo; e < n_ex && (int64_t)ivs[e].start <= b_e; e++) {
          if ((int64_t)ivs[e].end >= b_s) {
            counts[ivs[e].orig_idx]++;
          }
        }
      }
    }
  }

  UNPROTECT(1);
  return out;
}

/* Binary-search whether [b_s, b_e] overlaps any interval in sorted disjoint reg_s/reg_e */
static int block_overlaps_sorted(int64_t b_s, int64_t b_e, const int *reg_s, const int *reg_e, int n_reg) {
  int lo = 0, hi = n_reg;
  while (lo < hi) {
    int mid = lo + ((hi - lo) >> 1);
    if ((int64_t)reg_e[mid] < b_s) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  return (lo < n_reg && (int64_t)reg_s[lo] <= b_e);
}

/*
 * Fast O(n_reads * log(n_regions)) SAMv1 CIGAR-aware overlap test against sorted
 * disjoint reference intervals (for single-pass duplicate-free BAM filtering).
 */
SEXP noisyr_cigar_overlaps_sorted_c(
  SEXP pos_sexp,
  SEXP cigar_sexp,
  SEXP qwidth_sexp,
  SEXP reg_starts_sexp,
  SEXP reg_ends_sexp,
  SEXP include_del_sexp
) {
  if (!isInteger(reg_starts_sexp) || !isInteger(reg_ends_sexp)) {
    error("reg_starts and reg_ends must be integer vectors");
  }
  const int n_reg = length(reg_starts_sexp);
  if (length(reg_ends_sexp) != n_reg) error("reg_starts and reg_ends length mismatch");
  const int include_del = asLogical(include_del_sexp) == TRUE;
  const int n = length(pos_sexp);
  if (length(qwidth_sexp) != n) error("pos and qwidth length mismatch");
  const int has_cigar = !isNull(cigar_sexp);
  if (has_cigar && (!isString(cigar_sexp) || length(cigar_sexp) != n)) {
    error("cigar length mismatch");
  }

  SEXP out = PROTECT(allocVector(LGLSXP, n));
  int *hit = LOGICAL(out);
  for (int r = 0; r < n; r++) hit[r] = 0;
  if (n_reg == 0 || n == 0) {
    UNPROTECT(1);
    return out;
  }

  const int *reg_s = INTEGER(reg_starts_sexp);
  const int *reg_e = INTEGER(reg_ends_sexp);
  for (int i = 0; i < n_reg; i++) {
    if (reg_s[i] == NA_INTEGER || reg_e[i] == NA_INTEGER || reg_s[i] > reg_e[i]) {
      error("Invalid region interval at index %d", i + 1);
    }
    if (i > 0 && reg_s[i] <= reg_e[i - 1]) {
      error("Region intervals must be strictly sorted and disjoint");
    }
  }

  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);

  for (int r = 0; r < n; r++) {
    if ((r & 4095) == 0) R_CheckUserInterrupt();
    int64_t p;
    if (is_pos_int) {
      int pi = pos_i[r];
      if (pi == NA_INTEGER) continue;
      p = (int64_t)pi;
    } else {
      if (!safe_double_to_i64(pos_d[r], &p)) continue;
    }

    int used_cigar = 0;
    if (has_cigar) {
      SEXP cs = STRING_ELT(cigar_sexp, r);
      if (cs != NA_STRING) {
        const char *cstr = CHAR(cs);
        if (cstr[0] != '\0' && !(cstr[0] == '*' && cstr[1] == '\0')) {
          used_cigar = 1;
          int64_t cur = p;
          const char *ptr = cstr;
          int64_t op_len = 0;
          char op = '\0';
          while (cigar_next_op(&ptr, &op_len, &op)) {
            if (op == 'M' || op == '=' || op == 'X' || (include_del && op == 'D')) {
              int64_t b_e = 0, next_cur = 0;
              if (!safe_add_i64(cur, op_len - 1, &b_e) || !safe_add_i64(cur, op_len, &next_cur)) {
                error("CIGAR reference coordinate overflow");
              }
              if (block_overlaps_sorted(cur, b_e, reg_s, reg_e, n_reg)) {
                hit[r] = 1;
                break;
              }
              cur = next_cur;
            } else if (op == 'N' || op == 'D') {
              int64_t next_cur = 0;
              if (!safe_add_i64(cur, op_len, &next_cur)) {
                error("CIGAR reference coordinate overflow");
              }
              cur = next_cur;
            }
          }
        }
      }
    }

    if (!used_cigar) {
      int64_t qw;
      if (is_qw_int) {
        int qi = qw_i[r];
        if (qi == NA_INTEGER) continue;
        qw = (int64_t)qi;
      } else {
        if (!safe_double_to_i64(qw_d[r], &qw)) continue;
      }
      if (qw > 0) {
        int64_t b_e = 0;
        if (!safe_add_i64(p, qw - 1, &b_e)) b_e = INT64_MAX;
        if (block_overlaps_sorted(p, b_e, reg_s, reg_e, n_reg)) {
          hit[r] = 1;
        }
      }
    }
  }

  UNPROTECT(1);
  return out;
}

/*
 * Zero-allocation O(n * R) edge concordance prefix sums for one replicate column.
 */
SEXP noisyr_concordance_col_c(
  SEXP log_mat_sexp,
  SEXP orig_mat_sexp,
  SEXP ref_col_sexp,
  SEXP ord_sexp,
  SEXP starts_sexp,
  SEXP win_sexp,
  SEXP delta_sexp,
  SEXP null_adjust_sexp
) {
  if (!isReal(log_mat_sexp) || !isMatrix(log_mat_sexp)) error("log_mat must be a double matrix");
  if (!isReal(orig_mat_sexp) || !isMatrix(orig_mat_sexp)) error("orig_mat must be a double matrix");
  if (!isInteger(ord_sexp)) error("ord must be an integer vector");
  if (!isInteger(starts_sexp)) error("starts must be an integer vector");
  const int nrow = nrows(log_mat_sexp);
  const int ncol = ncols(log_mat_sexp);
  if (nrows(orig_mat_sexp) != nrow || ncols(orig_mat_sexp) != ncol) {
    error("orig_mat dimensions must match log_mat");
  }
  const int ref_col_raw = asInteger(ref_col_sexp);
  const int w = asInteger(win_sexp);
  if (ref_col_raw == NA_INTEGER || ref_col_raw < 1 || ref_col_raw > ncol || ncol < 2) {
    error("invalid ref_col or ncol");
  }
  if (length(ord_sexp) != nrow) error("ord length mismatch");
  if (w == NA_INTEGER || w < 1 || w > nrow) error("win_len out of range");

  const int ref_col = ref_col_raw - 1;
  const double delta = asReal(delta_sexp);
  const int null_adjust = asLogical(null_adjust_sexp) == TRUE;
  const int nwin = length(starts_sexp);
  const int *ord = INTEGER(ord_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *L = REAL(log_mat_sexp);
  const double *X = REAL(orig_mat_sexp);

  const size_t n1 = (size_t)nrow + 1u;
  double *cs = (double *) R_alloc(n1, sizeof(double));
  double *cx = (double *) R_alloc(n1, sizeof(double));
  int    *cn = (int *)    R_alloc(n1, sizeof(int));
  cs[0] = 0.0;
  cx[0] = 0.0;
  cn[0] = 0;

  const double *L_ref = L + (size_t)ref_col * (size_t)nrow;
  const double *X_ref = X + (size_t)ref_col * (size_t)nrow;

  for (int i = 0; i < nrow; i++) {
    if ((i & 65535) == 0) R_CheckUserInterrupt();
    const int row_raw = ord[i];
    if (row_raw == NA_INTEGER || row_raw < 1 || row_raw > nrow) error("ord value out of range");
    const int row = row_raw - 1;
    const double lref = L_ref[row];
    const double xref = X_ref[row];
    if (!R_FINITE(lref) || !R_FINITE(xref)) {
      cs[i + 1] = cs[i];
      cx[i + 1] = cx[i];
      cn[i + 1] = cn[i];
      continue;
    }
    const double thr = lref - delta;
    int hits = 0;
    int valid_k = 0;
    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      double lk = L[(size_t)k * (size_t)nrow + row];
      if (!R_FINITE(lk)) continue;
      valid_k++;
      if (lk >= thr) hits++;
    }
    if (valid_k == 0) {
      cs[i + 1] = cs[i];
      cx[i + 1] = cx[i];
      cn[i + 1] = cn[i];
      continue;
    }
    double score = (double)hits / (double)valid_k;
    if (null_adjust) {
      double p0 = (thr <= 0.0) ? 1.0 : pow(2.0, -thr);
      if (p0 > 1.0) p0 = 1.0;
      score -= p0;
    }
    cs[i + 1] = cs[i] + score;
    cx[i + 1] = cx[i] + xref;
    cn[i + 1] = cn[i] + 1;
  }

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  for (int idx = 0; idx < nwin; idx++) {
    const int s_raw = starts[idx];
    if (s_raw == NA_INTEGER || s_raw < 1 || s_raw - 1 > nrow - w) {
      error("window start out of range");
    }
    const int s = s_raw - 1;
    const int cnt = cn[s + w] - cn[s];
    if (cnt == 0) {
      sim[idx] = NA_REAL;
      levels[idx] = NA_REAL;
    } else {
      sim[idx] = (cs[s + w] - cs[s]) / (double)cnt;
      levels[idx] = (cx[s + w] - cx[s]) / (double)cnt;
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

/* First index g in [0, G-1] such that arr[g] >= val, or G if none */
static int lower_bound_dbl(const double *arr, int G, double val) {
  int lo = 0, hi = G;
  while (lo < hi) {
    int mid = lo + ((hi - lo) >> 1);
    if (arr[mid] < val) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/*
 * Cancellation-free exact upper-tail p-value P(sum_{k=1..R_other} H_k >= S_obs)
 * where H_k ~ Hypergeom(M_k, N - M_k, m_ref) are conditionally independent given ref set j.
 * Exact down to 1e-300 for S_obs <= 1024; continuity-corrected normal for larger S_obs.
 */
static double exact_unsigned_sum_upper_tail(
  int R_other,
  const double *M_arr,
  double n_total,
  double m_ref,
  double s_obs,
  double mu_s,
  double sd_s,
  double *dp_a,
  double *dp_b,
  double *pmf_k
) {
  int S = (int)llround(s_obs);
  if (S <= 0) return 1.0;
  if (R_other <= 0 || m_ref <= 0.0 || n_total <= 0.0) return 1.0;

  if (R_other == 1) {
    double Mk = M_arr[0];
    if (Mk > n_total) Mk = n_total;
    if (Mk < 0.0) Mk = 0.0;
    double Nk = n_total - Mk;
    double p = phyper((double)(S - 1), Mk, Nk, m_ref, 0, 0);
    if (!R_FINITE(p)) return 1.0;
    if (p < 0.0) p = 0.0;
    if (p > 1.0) p = 1.0;
    return p;
  }

  if (S <= 1024) {
    double *cur = dp_a;
    double *nxt = dp_b;
    memset(cur, 0, (size_t)S * sizeof(double));
    cur[0] = 1.0;
    int cur_lo = 0, cur_hi = 0;
    double tail_ge = 0.0;

    for (int idx = 0; idx < R_other; idx++) {
      double Mk = M_arr[idx];
      if (Mk > n_total) Mk = n_total;
      if (Mk < 0.0) Mk = 0.0;
      double Nk = n_total - Mk;
      int h_max = (int)fmin(fmin(m_ref, Mk), (double)(S - 1));
      int h_min = (int)fmax(0.0, m_ref - Nk);
      if (h_min >= S) {
        /* Guaranteed H_k >= S */
        tail_ge = 1.0;
        break;
      }

      /* Compute pmf_k[h_min..h_max] */
      int pmf_lo = h_max + 1, pmf_hi = -1;
      for (int h = h_min; h <= h_max; h++) {
        double pr = dhyper((double)h, Mk, Nk, m_ref, 0);
        pmf_k[h] = pr;
        if (pr > 0.0) {
          if (h < pmf_lo) pmf_lo = h;
          if (h > pmf_hi) pmf_hi = h;
        }
      }

      memset(nxt, 0, (size_t)S * sizeof(double));
      int nxt_lo = S, nxt_hi = -1;

      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca <= 0.0) continue;
        int need = S - a;
        double p_tail = phyper((double)(need - 1), Mk, Nk, m_ref, 0, 0);
        if (R_FINITE(p_tail) && p_tail > 0.0) {
          tail_ge += ca * p_tail;
        }
        int b_hi = (pmf_hi < need - 1) ? pmf_hi : (need - 1);
        for (int b = pmf_lo; b <= b_hi; b++) {
          double pb = pmf_k[b];
          if (pb <= 0.0) continue;
          int s_new = a + b;
          nxt[s_new] += ca * pb;
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    if (!R_FINITE(tail_ge)) return 1.0;
    if (tail_ge < 0.0) tail_ge = 0.0;
    if (tail_ge > 1.0) tail_ge = 1.0;
    return tail_ge;
  }

  /* Large S_obs > 1024: continuity-corrected normal using exact mean and variance */
  if (sd_s <= 0.0) return (s_obs > mu_s) ? 0.0 : 1.0;
  double z_cc = (s_obs - 0.5 - mu_s) / sd_s;
  double p = pnorm(z_cc, 0.0, 1.0, 0, 0);
  if (!R_FINITE(p)) return 1.0;
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  return p;
}

/*
 * Exact signed single-replicate PMF on [0..S-1] and upper tail P(H_k >= S)
 * for H_k = H_+ + H_- under uniform random permutation of disjoint comparison
 * sign sets (M_+, M_-, M_0 = N - M_+ - M_-) against (a_ref pos, b_ref neg).
 */
static void signed_single_pmf_tail(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int S, double *pmf_out, double *p_ge_S_out
) {
  memset(pmf_out, 0, (size_t)S * sizeof(double));
  *p_ge_S_out = 0.0;
  if (S <= 0) { *p_ge_S_out = 1.0; return; }
  if (Mp + Mn > N) {
    double excess = (Mp + Mn) - N;
    Mn = fmax(0.0, Mn - excess);
  }
  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);

  /* Case H_+ >= S contributes directly to P(H >= S) */
  double p_hp_ge = phyper((double)(S - 1), Mp, N - Mp, a_ref, 0, 0);
  double p_ge = (R_FINITE(p_hp_ge) && p_hp_ge > 0.0) ? p_hp_ge : 0.0;

  /* Active support of H_+ in [hp_min, hp_max] capped at S - 1 */
  int hp_min = (int)fmax(0.0, a_ref - (N - Mp));
  int hp_max = (int)fmin(fmin(a_ref, Mp), (double)(S - 1));
  if (hp_min > hp_max) {
    *p_ge_S_out = fmin(1.0, fmax(0.0, p_ge));
    return;
  }

  /* Restrict hp loop around mode when a_ref is large */
  int hp_mode = (int)floor((a_ref + 1.0) * (Mp + 1.0) / (N + 2.0));
  if (hp_mode < hp_min) hp_mode = hp_min;
  if (hp_mode > hp_max) hp_mode = hp_max;
  int hp_lo = hp_mode, hp_hi = hp_mode;
  while (hp_lo > hp_min && dhyper((double)(hp_lo - 1), Mp, N - Mp, a_ref, 0) >= 1e-16) hp_lo--;
  while (hp_hi < hp_max && dhyper((double)(hp_hi + 1), Mp, N - Mp, a_ref, 0) >= 1e-16) hp_hi++;

  for (int hp = hp_lo; hp <= hp_hi; hp++) {
    double p_hp = dhyper((double)hp, Mp, N - Mp, a_ref, 0);
    if (p_hp <= 0.0) continue;
    double rem_a = a_ref - (double)hp;
    int u_min = (int)fmax(0.0, rem_a - M0);
    int u_max = (int)fmin(rem_a, Mn);
    if (u_min > u_max) continue;

    int u_mode = (int)floor((rem_a + 1.0) * (Mn + 1.0) / (Mn + M0 + 2.0));
    if (u_mode < u_min) u_mode = u_min;
    if (u_mode > u_max) u_mode = u_max;
    int u_lo = u_mode, u_hi = u_mode;
    while (u_lo > u_min && dhyper((double)(u_lo - 1), Mn, M0, rem_a, 0) >= 1e-16) u_lo--;
    while (u_hi < u_max && dhyper((double)(u_hi + 1), Mn, M0, rem_a, 0) >= 1e-16) u_hi++;

    int need_hm = S - hp;
    for (int u = u_lo; u <= u_hi; u++) {
      double p_u = dhyper((double)u, Mn, M0, rem_a, 0);
      double joint = p_hp * p_u;
      if (joint <= 1e-18) continue;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);
      double p_hm_ge = phyper((double)(need_hm - 1), mn_rem, blk_rem, b_ref, 0, 0);
      if (R_FINITE(p_hm_ge) && p_hm_ge > 0.0) {
        p_ge += joint * p_hm_ge;
      }
      int hm_min = (int)fmax(0.0, b_ref - blk_rem);
      int hm_max = (int)fmin(fmin(b_ref, mn_rem), (double)(need_hm - 1));
      if (hm_min <= hm_max) {
        int hm_mode = (int)floor((b_ref + 1.0) * (mn_rem + 1.0) / (rem_after_a + 2.0));
        if (hm_mode < hm_min) hm_mode = hm_min;
        if (hm_mode > hm_max) hm_mode = hm_max;
        int hm_lo = hm_mode, hm_hi = hm_mode;
        while (hm_lo > hm_min && dhyper((double)(hm_lo - 1), mn_rem, blk_rem, b_ref, 0) >= 1e-16) hm_lo--;
        while (hm_hi < hm_max && dhyper((double)(hm_hi + 1), mn_rem, blk_rem, b_ref, 0) >= 1e-16) hm_hi++;
        for (int hm = hm_lo; hm <= hm_hi; hm++) {
          pmf_out[hp + hm] += joint * dhyper((double)hm, mn_rem, blk_rem, b_ref, 0);
        }
      }
    }
  }
  *p_ge_S_out = fmin(1.0, fmax(0.0, p_ge));
}

static double exact_signed_sum_upper_tail(
  int R_other,
  const double *Mp_arr,
  const double *Mn_arr,
  double n_total,
  double a_ref,
  double b_ref,
  double s_obs,
  double mu_s,
  double sd_s,
  double *dp_a,
  double *dp_b,
  double *pmf_k
) {
  int S = (int)llround(s_obs);
  if (S <= 0) return 1.0;
  if (a_ref <= 0.0 && b_ref <= 0.0) return 1.0;
  if (a_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail(R_other, Mn_arr, n_total, b_ref, s_obs, mu_s, sd_s, dp_a, dp_b, pmf_k);
  }
  if (b_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail(R_other, Mp_arr, n_total, a_ref, s_obs, mu_s, sd_s, dp_a, dp_b, pmf_k);
  }

  if (S <= 256) {
    if (R_other == 1) {
      double p_ge = 0.0;
      signed_single_pmf_tail(Mp_arr[0], Mn_arr[0], n_total, a_ref, b_ref, S, pmf_k, &p_ge);
      return p_ge;
    }
    double *cur = dp_a;
    double *nxt = dp_b;
    memset(cur, 0, (size_t)S * sizeof(double));
    cur[0] = 1.0;
    int cur_lo = 0, cur_hi = 0;
    double tail_ge = 0.0;
    double suf_ge[258];

    for (int idx = 0; idx < R_other; idx++) {
      double p_ge_S = 0.0;
      signed_single_pmf_tail(Mp_arr[idx], Mn_arr[idx], n_total, a_ref, b_ref, S, pmf_k, &p_ge_S);
      suf_ge[S] = p_ge_S;
      for (int h = S - 1; h >= 0; h--) suf_ge[h] = suf_ge[h + 1] + pmf_k[h];

      int pmf_lo = S, pmf_hi = -1;
      for (int h = 0; h < S; h++) {
        if (pmf_k[h] > 0.0) {
          if (h < pmf_lo) pmf_lo = h;
          if (h > pmf_hi) pmf_hi = h;
        }
      }

      memset(nxt, 0, (size_t)S * sizeof(double));
      int nxt_lo = S, nxt_hi = -1;
      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca <= 0.0) continue;
        int need = S - a;
        tail_ge += ca * suf_ge[need];
        int b_hi = (pmf_hi < need - 1) ? pmf_hi : (need - 1);
        for (int b = pmf_lo; b <= b_hi; b++) {
          double pb = pmf_k[b];
          if (pb <= 0.0) continue;
          int s_new = a + b;
          nxt[s_new] += ca * pb;
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    return fmin(1.0, fmax(0.0, tail_ge));
  }

  if (sd_s <= 0.0) return (s_obs > mu_s) ? 0.0 : 1.0;
  double z_cc = (s_obs - 0.5 - mu_s) / sd_s;
  double p = pnorm(z_cc, 0.0, 1.0, 0, 0);
  return R_FINITE(p) ? fmin(1.0, fmax(0.0, p)) : 1.0;
}

/* Exact signed multivariate-hypergeometric single-comparison variance of proportion H / m_ref */
static double signed_prop_var(double a, double b, double m_ref, double mp_k, double mn_k, double N) {
  if (N <= 1.0 || m_ref <= 0.0) return 0.0;
  double inv_n = 1.0 / N;
  double pp = mp_k * inv_n;
  double pm = mn_k * inv_n;
  if (pp < 0.0) pp = 0.0; else if (pp > 1.0) pp = 1.0;
  if (pm < 0.0) pm = 0.0; else if (pm > 1.0) pm = 1.0;
  double num = a * (N - a) * pp * (1.0 - pp) +
               b * (N - b) * pm * (1.0 - pm) +
               2.0 * a * b * pp * pm;
  double v = num / ((N - 1.0) * m_ref * m_ref);
  return (v > 0.0 && R_FINITE(v)) ? v : 0.0;
}

/*
 * Fast O(M * R^2 * log G) geometric-K local-shell and cumulative top-set overlap
 * with exact tie-aware hypergeometric null (unsigned or exact signed multivariate
 * hypergeometric variance, fixing G3) and exact discrete upper-tail p-values
 * (shell_p, cum_p, fixing G1). Uses compact uint16_t grid-entry storage (fixing C4).
 */
SEXP noisyr_topset_overlap_c(
  SEXP ranks_sexp,
  SEXP signs_sexp,
  SEXP grid_k_sexp,
  SEXP c_factor_sexp,
  SEXP n_total_sexp,
  SEXP sign_aware_sexp,
  SEXP null_adjust_sexp
) {
  if (!isReal(ranks_sexp) || !isMatrix(ranks_sexp)) error("ranks must be a double matrix");
  if (!isInteger(signs_sexp) || !isMatrix(signs_sexp)) error("signs must be an integer matrix");
  if (!isReal(grid_k_sexp)) error("grid_k must be a double vector");

  const int M = nrows(ranks_sexp);
  const int R = ncols(ranks_sexp);
  if (nrows(signs_sexp) != M || ncols(signs_sexp) != R) error("signs dimensions must match ranks");
  if (R < 2) error("ranks must have at least 2 replicate columns");
  const int G = length(grid_k_sexp);
  if (G < 1) error("grid_k must be non-empty");
  if (G > 65534) error("grid_k length must be <= 65534");

  const double c_factor = asReal(c_factor_sexp);
  const double n_total = asReal(n_total_sexp);
  if (!R_FINITE(c_factor) || c_factor < 1.0) error("c_factor must be >= 1");
  if (!R_FINITE(n_total) || n_total < 2.0) error("n_total must be >= 2");
  const int sign_aware = asLogical(sign_aware_sexp) == TRUE;
  const int null_adjust = asLogical(null_adjust_sexp) == TRUE;

  const double *ranks = REAL(ranks_sexp);
  const int *signs = INTEGER(signs_sexp);
  const double *grid_k = REAL(grid_k_sexp);

  double *T = (double *) R_alloc((size_t)G, sizeof(double));
  for (int g = 0; g < G; g++) {
    double tg = floor(c_factor * grid_k[g]);
    if (tg > n_total) tg = n_total;
    if (tg < 1.0) tg = 1.0;
    T[g] = tg;
  }

  const size_t RG = (size_t)R * (size_t)G;
  double *m_tot = (double *) R_alloc(RG, sizeof(double));
  double *m_pos = (double *) R_alloc(RG, sizeof(double));
  double *m_neg = (double *) R_alloc(RG, sizeof(double));
  memset(m_tot, 0, RG * sizeof(double));
  memset(m_pos, 0, RG * sizeof(double));
  memset(m_neg, 0, RG * sizeof(double));

  /* Compact uint16_t grid-entry storage (sentinel = G) saves 50% native RAM */
  uint16_t *g_target = (uint16_t *) R_alloc((size_t)R * (size_t)M, sizeof(uint16_t));
  for (int k = 0; k < R; k++) {
    const double *rk = ranks + (size_t)k * (size_t)M;
    const int *sk = signs + (size_t)k * (size_t)M;
    uint16_t *gt_k = g_target + (size_t)k * (size_t)M;
    double *mt = m_tot + (size_t)k * (size_t)G;
    double *mp = m_pos + (size_t)k * (size_t)G;
    double *mn = m_neg + (size_t)k * (size_t)G;
    for (int e = 0; e < M; e++) {
      if ((e & 65535) == 0) R_CheckUserInterrupt();
      double rv = rk[e];
      if (!R_FINITE(rv) || rv > T[G - 1]) {
        gt_k[e] = (uint16_t)G;
        continue;
      }
      int idx = lower_bound_dbl(T, G, rv);
      gt_k[e] = (uint16_t)idx;
      if (idx < G) {
        mt[idx] += 1.0;
        if (sk[e] > 0) mp[idx] += 1.0;
        else if (sk[e] < 0) mn[idx] += 1.0;
      }
    }
    for (int g = 1; g < G; g++) {
      mt[g] += mt[g - 1];
      mp[g] += mp[g - 1];
      mn[g] += mn[g - 1];
    }
  }

  SEXP s_shell_ov = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_ex = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_p0 = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_z  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_p  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_n  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ov   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ex   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_p0   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_z    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_p    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_n    = PROTECT(allocMatrix(REALSXP, G, R));

  double *shell_ov = REAL(s_shell_ov);
  double *shell_ex = REAL(s_shell_ex);
  double *shell_p0 = REAL(s_shell_p0);
  double *shell_z  = REAL(s_shell_z);
  double *shell_p  = REAL(s_shell_p);
  double *shell_n  = REAL(s_shell_n);
  double *cum_ov   = REAL(s_cum_ov);
  double *cum_ex   = REAL(s_cum_ex);
  double *cum_p0   = REAL(s_cum_p0);
  double *cum_z    = REAL(s_cum_z);
  double *cum_p    = REAL(s_cum_p);
  double *cum_n    = REAL(s_cum_n);

  double *sh_cnt  = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_pos  = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_neg  = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_hits = (double *) R_alloc(RG, sizeof(double));
  double *cu_hits = (double *) R_alloc(RG, sizeof(double));

  /* Scratch buffers for exact discrete convolution (size 1025) */
  double *dp_a   = (double *) R_alloc(1025u, sizeof(double));
  double *dp_b   = (double *) R_alloc(1025u, sizeof(double));
  double *pmf_k  = (double *) R_alloc(1025u, sizeof(double));
  double *M_tmp  = (double *) R_alloc((size_t)R, sizeof(double));
  double *Mp_tmp = (double *) R_alloc((size_t)R, sizeof(double));
  double *Mn_tmp = (double *) R_alloc((size_t)R, sizeof(double));

  const int R_other = R - 1;
  const double inv_other = 1.0 / (double)R_other;
  const double inv_n = 1.0 / n_total;

  for (int j = 0; j < R; j++) {
    R_CheckUserInterrupt();
    memset(sh_cnt,  0, (size_t)G * sizeof(double));
    memset(sh_pos,  0, (size_t)G * sizeof(double));
    memset(sh_neg,  0, (size_t)G * sizeof(double));
    memset(sh_hits, 0, RG * sizeof(double));
    memset(cu_hits, 0, RG * sizeof(double));

    const double *rj = ranks + (size_t)j * (size_t)M;
    const int *sj = signs + (size_t)j * (size_t)M;

    for (int e = 0; e < M; e++) {
      if ((e & 65535) == 0) R_CheckUserInterrupt();
      double rv = rj[e];
      if (!R_FINITE(rv) || rv > grid_k[G - 1]) continue;
      int gj = lower_bound_dbl(grid_k, G, rv);
      if (gj >= G) continue;
      int sign_j = sj[e];
      sh_cnt[gj] += 1.0;
      if (sign_j > 0) sh_pos[gj] += 1.0;
      else if (sign_j < 0) sh_neg[gj] += 1.0;

      for (int k = 0; k < R; k++) {
        if (k == j) continue;
        int gtk = (int)g_target[(size_t)k * (size_t)M + e];
        if (gtk >= G) continue;
        if (sign_aware) {
          int sign_k = signs[(size_t)k * (size_t)M + e];
          if (sign_j == 0 || sign_j != sign_k) continue;
        }
        if (gtk <= gj) {
          sh_hits[(size_t)k * (size_t)G + gj] += 1.0;
        }
        int g_enter = (gj > gtk) ? gj : gtk;
        cu_hits[(size_t)k * (size_t)G + g_enter] += 1.0;
      }
    }

    for (int k = 0; k < R; k++) {
      if (k == j) continue;
      double *ch = cu_hits + (size_t)k * (size_t)G;
      for (int g = 1; g < G; g++) ch[g] += ch[g - 1];
    }

    double c_cnt = 0.0, c_pos = 0.0, c_neg = 0.0;
    const size_t col_off = (size_t)j * (size_t)G;

    for (int g = 0; g < G; g++) {
      double m_sh = sh_cnt[g];
      double a_sh = sh_pos[g];
      double b_sh = sh_neg[g];
      c_cnt += m_sh;
      c_pos += a_sh;
      c_neg += b_sh;

      shell_n[col_off + g] = m_sh;
      cum_n[col_off + g]   = c_cnt;

      /* Shell statistics */
      if (m_sh <= 0.0) {
        shell_ov[col_off + g] = NA_REAL;
        shell_ex[col_off + g] = NA_REAL;
        shell_p0[col_off + g] = NA_REAL;
        shell_z[col_off + g]  = NA_REAL;
        shell_p[col_off + g]  = NA_REAL;
      } else {
        double fpc = (n_total > m_sh) ? ((n_total - m_sh) / (n_total - 1.0)) : 0.0;
        double acc_ov = 0.0, acc_p0 = 0.0, acc_var = 0.0, sum_hits = 0.0;
        int kk = 0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          double hk = sh_hits[(size_t)k * (size_t)G + g];
          sum_hits += hk;
          double ov = hk / m_sh;
          double mk = m_tot[(size_t)k * (size_t)G + g];
          double mpk = m_pos[(size_t)k * (size_t)G + g];
          double mnk = m_neg[(size_t)k * (size_t)G + g];
          M_tmp[kk] = mk; Mp_tmp[kk] = mpk; Mn_tmp[kk] = mnk; kk++;
          double p0, v_k;
          if (sign_aware) {
            p0 = ((a_sh * mpk + b_sh * mnk) / m_sh) * inv_n;
            v_k = signed_prop_var(a_sh, b_sh, m_sh, mpk, mnk, n_total);
          } else {
            p0 = mk * inv_n;
            if (p0 > 1.0) p0 = 1.0; else if (p0 < 0.0) p0 = 0.0;
            v_k = (p0 * (1.0 - p0) / m_sh) * fpc;
          }
          if (p0 > 1.0) p0 = 1.0; else if (p0 < 0.0) p0 = 0.0;
          acc_ov += ov;
          acc_p0 += p0;
          acc_var += v_k;
        }
        double mean_ov = acc_ov * inv_other;
        double mean_p0 = acc_p0 * inv_other;
        double ex = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        double se = sqrt(acc_var * inv_other * inv_other);
        double mu_s = acc_p0 * m_sh;
        double sd_s = sqrt(acc_var) * m_sh;
        double pval = sign_aware
          ? exact_signed_sum_upper_tail(R_other, Mp_tmp, Mn_tmp, n_total, a_sh, b_sh, sum_hits, mu_s, sd_s, dp_a, dp_b, pmf_k)
          : exact_unsigned_sum_upper_tail(R_other, M_tmp, n_total, m_sh, sum_hits, mu_s, sd_s, dp_a, dp_b, pmf_k);
        shell_ov[col_off + g] = mean_ov;
        shell_p0[col_off + g] = mean_p0;
        shell_ex[col_off + g] = ex;
        shell_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0) ? R_PosInf : 0.0);
        shell_p[col_off + g]  = pval;
      }

      /* Cumulative statistics */
      if (c_cnt <= 0.0) {
        cum_ov[col_off + g] = NA_REAL;
        cum_ex[col_off + g] = NA_REAL;
        cum_p0[col_off + g] = NA_REAL;
        cum_z[col_off + g]  = NA_REAL;
        cum_p[col_off + g]  = NA_REAL;
      } else {
        double fpc = (n_total > c_cnt) ? ((n_total - c_cnt) / (n_total - 1.0)) : 0.0;
        double acc_ov = 0.0, acc_p0 = 0.0, acc_var = 0.0, sum_hits = 0.0;
        int kk = 0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          double hk = cu_hits[(size_t)k * (size_t)G + g];
          sum_hits += hk;
          double ov = hk / c_cnt;
          double mk = m_tot[(size_t)k * (size_t)G + g];
          double mpk = m_pos[(size_t)k * (size_t)G + g];
          double mnk = m_neg[(size_t)k * (size_t)G + g];
          M_tmp[kk] = mk; Mp_tmp[kk] = mpk; Mn_tmp[kk] = mnk; kk++;
          double p0, v_k;
          if (sign_aware) {
            p0 = ((c_pos * mpk + c_neg * mnk) / c_cnt) * inv_n;
            v_k = signed_prop_var(c_pos, c_neg, c_cnt, mpk, mnk, n_total);
          } else {
            p0 = mk * inv_n;
            if (p0 > 1.0) p0 = 1.0; else if (p0 < 0.0) p0 = 0.0;
            v_k = (p0 * (1.0 - p0) / c_cnt) * fpc;
          }
          if (p0 > 1.0) p0 = 1.0; else if (p0 < 0.0) p0 = 0.0;
          acc_ov += ov;
          acc_p0 += p0;
          acc_var += v_k;
        }
        double mean_ov = acc_ov * inv_other;
        double mean_p0 = acc_p0 * inv_other;
        double ex = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        double se = sqrt(acc_var * inv_other * inv_other);
        double mu_s = acc_p0 * c_cnt;
        double sd_s = sqrt(acc_var) * c_cnt;
        double pval = sign_aware
          ? exact_signed_sum_upper_tail(R_other, Mp_tmp, Mn_tmp, n_total, c_pos, c_neg, sum_hits, mu_s, sd_s, dp_a, dp_b, pmf_k)
          : exact_unsigned_sum_upper_tail(R_other, M_tmp, n_total, c_cnt, sum_hits, mu_s, sd_s, dp_a, dp_b, pmf_k);
        cum_ov[col_off + g] = mean_ov;
        cum_p0[col_off + g] = mean_p0;
        cum_ex[col_off + g] = ex;
        cum_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0) ? R_PosInf : 0.0);
        cum_p[col_off + g]  = pval;
      }
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 12));
  SET_VECTOR_ELT(res, 0,  s_shell_ov);
  SET_VECTOR_ELT(res, 1,  s_shell_ex);
  SET_VECTOR_ELT(res, 2,  s_shell_p0);
  SET_VECTOR_ELT(res, 3,  s_shell_z);
  SET_VECTOR_ELT(res, 4,  s_shell_p);
  SET_VECTOR_ELT(res, 5,  s_shell_n);
  SET_VECTOR_ELT(res, 6,  s_cum_ov);
  SET_VECTOR_ELT(res, 7,  s_cum_ex);
  SET_VECTOR_ELT(res, 8,  s_cum_p0);
  SET_VECTOR_ELT(res, 9,  s_cum_z);
  SET_VECTOR_ELT(res, 10, s_cum_p);
  SET_VECTOR_ELT(res, 11, s_cum_n);
  SEXP nms = PROTECT(allocVector(STRSXP, 12));
  SET_STRING_ELT(nms, 0,  mkChar("shell_overlap"));
  SET_STRING_ELT(nms, 1,  mkChar("shell_excess"));
  SET_STRING_ELT(nms, 2,  mkChar("shell_p0"));
  SET_STRING_ELT(nms, 3,  mkChar("shell_z"));
  SET_STRING_ELT(nms, 4,  mkChar("shell_p"));
  SET_STRING_ELT(nms, 5,  mkChar("shell_n"));
  SET_STRING_ELT(nms, 6,  mkChar("cum_overlap"));
  SET_STRING_ELT(nms, 7,  mkChar("cum_excess"));
  SET_STRING_ELT(nms, 8,  mkChar("cum_p0"));
  SET_STRING_ELT(nms, 9,  mkChar("cum_z"));
  SET_STRING_ELT(nms, 10, mkChar("cum_p"));
  SET_STRING_ELT(nms, 11, mkChar("cum_n"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(14);
  return res;
}

/*
 * Fast C99 stratified hypergeometric top-set null kernel for `within_target`
 * and `within_regulator` degree-conditioned nulls (fixes G2).
 * Computes exact sum of independent stratum-specific hypergeometric (or signed
 * multivariate-hypergeometric) expectations and variances per (g, j) using
 * O(S * R) working memory via grid-ordered event sweeps.
 */
SEXP noisyr_topset_stratified_c(
  SEXP ranks_sexp,
  SEXP signs_sexp,
  SEXP grid_k_sexp,
  SEXP c_factor_sexp,
  SEXP stratum_id_sexp,
  SEXP stratum_n_sexp,
  SEXP sign_aware_sexp,
  SEXP null_adjust_sexp
) {
  if (!isReal(ranks_sexp) || !isMatrix(ranks_sexp)) error("ranks must be a double matrix");
  if (!isInteger(signs_sexp) || !isMatrix(signs_sexp)) error("signs must be an integer matrix");
  if (!isReal(grid_k_sexp)) error("grid_k must be a double vector");
  if (!isInteger(stratum_id_sexp)) error("stratum_id must be an integer vector");
  if (!isReal(stratum_n_sexp)) error("stratum_n must be a double vector");

  const int M = nrows(ranks_sexp);
  const int R = ncols(ranks_sexp);
  const int G = length(grid_k_sexp);
  const int S = length(stratum_n_sexp);
  if (nrows(signs_sexp) != M || ncols(signs_sexp) != R) error("signs dimensions must match ranks");
  if (length(stratum_id_sexp) != M) error("stratum_id length must match nrow(ranks)");
  if (R < 2 || G < 1 || G > 65534 || S < 1) error("invalid dimensions for stratified topset");

  const double c_factor = asReal(c_factor_sexp);
  const int sign_aware = asLogical(sign_aware_sexp) == TRUE;
  const int null_adjust = asLogical(null_adjust_sexp) == TRUE;
  const double *ranks = REAL(ranks_sexp);
  const int *signs = INTEGER(signs_sexp);
  const double *grid_k = REAL(grid_k_sexp);
  const int *sid = INTEGER(stratum_id_sexp);
  const double *sn = REAL(stratum_n_sexp);

  double n_total = 0.0;
  for (int s = 0; s < S; s++) {
    if (!R_FINITE(sn[s]) || sn[s] < 1.0) error("stratum_n values must be finite and >= 1");
    n_total += sn[s];
  }
  for (int e = 0; e < M; e++) {
    if (sid[e] == NA_INTEGER || sid[e] < 1 || sid[e] > S) error("stratum_id out of range");
  }

  double *T = (double *) R_alloc((size_t)G, sizeof(double));
  for (int g = 0; g < G; g++) {
    double tg = floor(c_factor * grid_k[g]);
    if (tg > n_total) tg = n_total;
    if (tg < 1.0) tg = 1.0;
    T[g] = tg;
  }

  /* Compact grid entry indices for target thresholds T[g] */
  uint16_t *g_target = (uint16_t *) R_alloc((size_t)R * (size_t)M, sizeof(uint16_t));
  /* Bucket edges by (k, g_target) for O(M) incremental sweep across g=0..G-1 */
  int *t_head = (int *) R_alloc((size_t)R * (size_t)G, sizeof(int));
  int *t_next = (int *) R_alloc((size_t)R * (size_t)M, sizeof(int));
  for (size_t i = 0; i < (size_t)R * (size_t)G; i++) t_head[i] = -1;

  for (int k = 0; k < R; k++) {
    const double *rk = ranks + (size_t)k * (size_t)M;
    uint16_t *gt_k = g_target + (size_t)k * (size_t)M;
    int *th_k = t_head + (size_t)k * (size_t)G;
    int *tn_k = t_next + (size_t)k * (size_t)M;
    for (int e = 0; e < M; e++) {
      if ((e & 65535) == 0) R_CheckUserInterrupt();
      double rv = rk[e];
      if (!R_FINITE(rv) || rv > T[G - 1]) {
        gt_k[e] = (uint16_t)G;
        tn_k[e] = -1;
        continue;
      }
      int idx = lower_bound_dbl(T, G, rv);
      gt_k[e] = (uint16_t)idx;
      if (idx < G) {
        tn_k[e] = th_k[idx];
        th_k[idx] = e;
      } else {
        tn_k[e] = -1;
      }
    }
  }

  SEXP s_shell_ov = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_ex = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_p0 = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_z  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_p  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_n  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ov   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ex   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_p0   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_z    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_p    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_n    = PROTECT(allocMatrix(REALSXP, G, R));

  double *shell_ov = REAL(s_shell_ov);
  double *shell_ex = REAL(s_shell_ex);
  double *shell_p0 = REAL(s_shell_p0);
  double *shell_z  = REAL(s_shell_z);
  double *shell_p  = REAL(s_shell_p);
  double *shell_n  = REAL(s_shell_n);
  double *cum_ov   = REAL(s_cum_ov);
  double *cum_ex   = REAL(s_cum_ex);
  double *cum_p0   = REAL(s_cum_p0);
  double *cum_z    = REAL(s_cum_z);
  double *cum_p    = REAL(s_cum_p);
  double *cum_n    = REAL(s_cum_n);

  /* Reference-side per-grid buckets (reused for each j) */
  int *r_head = (int *) R_alloc((size_t)G, sizeof(int));
  int *r_next = (int *) R_alloc((size_t)M, sizeof(int));

  /* Per-stratum running counts for comparison replicates (S x R) and reference j */
  const size_t RS = (size_t)R * (size_t)S;
  double *cm_tot = (double *) R_alloc(RS, sizeof(double));
  double *cm_pos = (double *) R_alloc(RS, sizeof(double));
  double *cm_neg = (double *) R_alloc(RS, sizeof(double));

  double *ref_sh_tot = (double *) R_alloc((size_t)S, sizeof(double));
  double *ref_sh_pos = (double *) R_alloc((size_t)S, sizeof(double));
  double *ref_sh_neg = (double *) R_alloc((size_t)S, sizeof(double));
  double *ref_cu_tot = (double *) R_alloc((size_t)S, sizeof(double));
  double *ref_cu_pos = (double *) R_alloc((size_t)S, sizeof(double));
  double *ref_cu_neg = (double *) R_alloc((size_t)S, sizeof(double));
  int *touched_sh    = (int *)    R_alloc((size_t)S, sizeof(int));
  int *touched_cu    = (int *)    R_alloc((size_t)S, sizeof(int));
  unsigned char *in_cu = (unsigned char *) R_alloc((size_t)S, sizeof(unsigned char));

  const size_t RG = (size_t)R * (size_t)G;
  double *sh_hits = (double *) R_alloc(RG, sizeof(double));
  double *cu_hits = (double *) R_alloc(RG, sizeof(double));

  const int R_other = R - 1;
  memset(ref_sh_tot, 0, (size_t)S * sizeof(double));
  memset(ref_sh_pos, 0, (size_t)S * sizeof(double));
  memset(ref_sh_neg, 0, (size_t)S * sizeof(double));

  for (int j = 0; j < R; j++) {
    R_CheckUserInterrupt();
    for (int g = 0; g < G; g++) r_head[g] = -1;
    memset(sh_hits, 0, RG * sizeof(double));
    memset(cu_hits, 0, RG * sizeof(double));

    const double *rj = ranks + (size_t)j * (size_t)M;
    const int *sj = signs + (size_t)j * (size_t)M;

    for (int e = 0; e < M; e++) {
      if ((e & 65535) == 0) R_CheckUserInterrupt();
      double rv = rj[e];
      if (!R_FINITE(rv) || rv > grid_k[G - 1]) continue;
      int gj = lower_bound_dbl(grid_k, G, rv);
      if (gj >= G) continue;
      r_next[e] = r_head[gj];
      r_head[gj] = e;
      int sign_j = sj[e];

      for (int k = 0; k < R; k++) {
        if (k == j) continue;
        int gtk = (int)g_target[(size_t)k * (size_t)M + e];
        if (gtk >= G) continue;
        if (sign_aware) {
          int sign_k = signs[(size_t)k * (size_t)M + e];
          if (sign_j == 0 || sign_j != sign_k) continue;
        }
        if (gtk <= gj) sh_hits[(size_t)k * (size_t)G + gj] += 1.0;
        int g_enter = (gj > gtk) ? gj : gtk;
        cu_hits[(size_t)k * (size_t)G + g_enter] += 1.0;
      }
    }
    for (int k = 0; k < R; k++) {
      if (k == j) continue;
      double *ch = cu_hits + (size_t)k * (size_t)G;
      for (int g = 1; g < G; g++) ch[g] += ch[g - 1];
    }

    /* Sweep g = 0..G-1 updating per-stratum counts incrementally */
    memset(cm_tot, 0, RS * sizeof(double));
    memset(cm_pos, 0, RS * sizeof(double));
    memset(cm_neg, 0, RS * sizeof(double));
    memset(ref_cu_tot, 0, (size_t)S * sizeof(double));
    memset(ref_cu_pos, 0, (size_t)S * sizeof(double));
    memset(ref_cu_neg, 0, (size_t)S * sizeof(double));
    memset(in_cu, 0, (size_t)S * sizeof(unsigned char));
    int n_touched_cu = 0;
    double c_cnt = 0.0;
    const size_t col_off = (size_t)j * (size_t)G;

    for (int g = 0; g < G; g++) {
      /* Advance comparison target stratum counts for grid point g */
      for (int k = 0; k < R; k++) {
        if (k == j) continue;
        const int *sk = signs + (size_t)k * (size_t)M;
        double *mt = cm_tot + (size_t)k * (size_t)S;
        double *mp = cm_pos + (size_t)k * (size_t)S;
        double *mn = cm_neg + (size_t)k * (size_t)S;
        int e = t_head[(size_t)k * (size_t)G + g];
        while (e >= 0) {
          int s = sid[e] - 1;
          mt[s] += 1.0;
          if (sk[e] > 0) mp[s] += 1.0;
          else if (sk[e] < 0) mn[s] += 1.0;
          e = t_next[(size_t)k * (size_t)M + e];
        }
      }

      /* Collect reference shell edges at grid point g */
      int n_touched_sh = 0;
      double m_sh = 0.0;
      int e = r_head[g];
      while (e >= 0) {
        int s = sid[e] - 1;
        if (ref_sh_tot[s] == 0.0) {
          touched_sh[n_touched_sh++] = s;
        }
        ref_sh_tot[s] += 1.0;
        if (sj[e] > 0) ref_sh_pos[s] += 1.0;
        else if (sj[e] < 0) ref_sh_neg[s] += 1.0;
        if (!in_cu[s]) {
          in_cu[s] = 1;
          touched_cu[n_touched_cu++] = s;
        }
        ref_cu_tot[s] += 1.0;
        if (sj[e] > 0) ref_cu_pos[s] += 1.0;
        else if (sj[e] < 0) ref_cu_neg[s] += 1.0;
        m_sh += 1.0;
        e = r_next[e];
      }
      c_cnt += m_sh;
      shell_n[col_off + g] = m_sh;
      cum_n[col_off + g] = c_cnt;

      /* Shell stratified expectation, exact variance, and tail p-value */
      if (m_sh <= 0.0) {
        shell_ov[col_off + g] = NA_REAL;
        shell_ex[col_off + g] = NA_REAL;
        shell_p0[col_off + g] = NA_REAL;
        shell_z[col_off + g]  = NA_REAL;
        shell_p[col_off + g]  = NA_REAL;
      } else {
        double sum_hits = 0.0, sum_mu = 0.0, sum_var_h = 0.0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          sum_hits += sh_hits[(size_t)k * (size_t)G + g];
          const double *mt = cm_tot + (size_t)k * (size_t)S;
          const double *mp = cm_pos + (size_t)k * (size_t)S;
          const double *mn = cm_neg + (size_t)k * (size_t)S;
          for (int ti = 0; ti < n_touched_sh; ti++) {
            int s = touched_sh[ti];
            double Ns = sn[s];
            double ms = ref_sh_tot[s];
            if (sign_aware) {
              double as = ref_sh_pos[s], bs = ref_sh_neg[s];
              double mps = fmin(Ns, mp[s]), mns = fmin(Ns, mn[s]);
              sum_mu += (as * mps + bs * mns) / Ns;
              sum_var_h += signed_prop_var(as, bs, ms, mps, mns, Ns) * ms * ms;
            } else {
              double Mks = fmin(Ns, mt[s]);
              double ps = Mks / Ns;
              sum_mu += ms * ps;
              if (Ns > 1.0 && Ns > ms) {
                sum_var_h += ms * ps * (1.0 - ps) * ((Ns - ms) / (Ns - 1.0));
              }
            }
          }
        }
        double denom_tot = (double)R_other * m_sh;
        double mean_ov = sum_hits / denom_tot;
        double mean_p0 = sum_mu / denom_tot;
        double sd_s = sqrt(fmax(0.0, sum_var_h));
        double se = sd_s / denom_tot;
        shell_ov[col_off + g] = mean_ov;
        shell_p0[col_off + g] = mean_p0;
        shell_ex[col_off + g] = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        shell_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0 + 1e-12) ? R_PosInf : 0.0);
        if (sd_s <= 0.0) {
          shell_p[col_off + g] = (sum_hits > sum_mu + 1e-12) ? 0.0 : 1.0;
        } else {
          double p_cc = pnorm((sum_hits - 0.5 - sum_mu) / sd_s, 0.0, 1.0, 0, 0);
          /* For small counts under non-negative independent summands, protect against small-sample normal tail optimism via exact Poisson upper-tail bound when mu is small */
          if (sum_hits <= 30.0 && sum_mu > 0.0 && sum_mu < 10.0) {
            double p_pois = ppois(sum_hits - 1.0, sum_mu, 0, 0);
            if (R_FINITE(p_pois) && p_pois > p_cc) p_cc = p_pois;
          }
          shell_p[col_off + g] = R_FINITE(p_cc) ? fmin(1.0, fmax(0.0, p_cc)) : 1.0;
        }
      }

      /* Reset shell scratch only for touched strata */
      for (int ti = 0; ti < n_touched_sh; ti++) {
        int s = touched_sh[ti];
        ref_sh_tot[s] = 0.0;
        ref_sh_pos[s] = 0.0;
        ref_sh_neg[s] = 0.0;
      }

      /* Cumulative stratified expectation, exact variance, and tail p-value */
      if (c_cnt <= 0.0) {
        cum_ov[col_off + g] = NA_REAL;
        cum_ex[col_off + g] = NA_REAL;
        cum_p0[col_off + g] = NA_REAL;
        cum_z[col_off + g]  = NA_REAL;
        cum_p[col_off + g]  = NA_REAL;
      } else {
        double sum_hits = 0.0, sum_mu = 0.0, sum_var_h = 0.0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          sum_hits += cu_hits[(size_t)k * (size_t)G + g];
          const double *mt = cm_tot + (size_t)k * (size_t)S;
          const double *mp = cm_pos + (size_t)k * (size_t)S;
          const double *mn = cm_neg + (size_t)k * (size_t)S;
          for (int ti = 0; ti < n_touched_cu; ti++) {
            int s = touched_cu[ti];
            double Ns = sn[s];
            double ms = ref_cu_tot[s];
            if (sign_aware) {
              double as = ref_cu_pos[s], bs = ref_cu_neg[s];
              double mps = fmin(Ns, mp[s]), mns = fmin(Ns, mn[s]);
              sum_mu += (as * mps + bs * mns) / Ns;
              sum_var_h += signed_prop_var(as, bs, ms, mps, mns, Ns) * ms * ms;
            } else {
              double Mks = fmin(Ns, mt[s]);
              double ps = Mks / Ns;
              sum_mu += ms * ps;
              if (Ns > 1.0 && Ns > ms) {
                sum_var_h += ms * ps * (1.0 - ps) * ((Ns - ms) / (Ns - 1.0));
              }
            }
          }
        }
        double denom_tot = (double)R_other * c_cnt;
        double mean_ov = sum_hits / denom_tot;
        double mean_p0 = sum_mu / denom_tot;
        double sd_s = sqrt(fmax(0.0, sum_var_h));
        double se = sd_s / denom_tot;
        cum_ov[col_off + g] = mean_ov;
        cum_p0[col_off + g] = mean_p0;
        cum_ex[col_off + g] = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        cum_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0 + 1e-12) ? R_PosInf : 0.0);
        if (sd_s <= 0.0) {
          cum_p[col_off + g] = (sum_hits > sum_mu + 1e-12) ? 0.0 : 1.0;
        } else {
          double p_cc = pnorm((sum_hits - 0.5 - sum_mu) / sd_s, 0.0, 1.0, 0, 0);
          if (sum_hits <= 30.0 && sum_mu > 0.0 && sum_mu < 10.0) {
            double p_pois = ppois(sum_hits - 1.0, sum_mu, 0, 0);
            if (R_FINITE(p_pois) && p_pois > p_cc) p_cc = p_pois;
          }
          cum_p[col_off + g] = R_FINITE(p_cc) ? fmin(1.0, fmax(0.0, p_cc)) : 1.0;
        }
      }
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 12));
  SET_VECTOR_ELT(res, 0,  s_shell_ov);
  SET_VECTOR_ELT(res, 1,  s_shell_ex);
  SET_VECTOR_ELT(res, 2,  s_shell_p0);
  SET_VECTOR_ELT(res, 3,  s_shell_z);
  SET_VECTOR_ELT(res, 4,  s_shell_p);
  SET_VECTOR_ELT(res, 5,  s_shell_n);
  SET_VECTOR_ELT(res, 6,  s_cum_ov);
  SET_VECTOR_ELT(res, 7,  s_cum_ex);
  SET_VECTOR_ELT(res, 8,  s_cum_p0);
  SET_VECTOR_ELT(res, 9,  s_cum_z);
  SET_VECTOR_ELT(res, 10, s_cum_p);
  SET_VECTOR_ELT(res, 11, s_cum_n);
  SEXP nms = PROTECT(allocVector(STRSXP, 12));
  SET_STRING_ELT(nms, 0,  mkChar("shell_overlap"));
  SET_STRING_ELT(nms, 1,  mkChar("shell_excess"));
  SET_STRING_ELT(nms, 2,  mkChar("shell_p0"));
  SET_STRING_ELT(nms, 3,  mkChar("shell_z"));
  SET_STRING_ELT(nms, 4,  mkChar("shell_p"));
  SET_STRING_ELT(nms, 5,  mkChar("shell_n"));
  SET_STRING_ELT(nms, 6,  mkChar("cum_overlap"));
  SET_STRING_ELT(nms, 7,  mkChar("cum_excess"));
  SET_STRING_ELT(nms, 8,  mkChar("cum_p0"));
  SET_STRING_ELT(nms, 9,  mkChar("cum_z"));
  SET_STRING_ELT(nms, 10, mkChar("cum_p"));
  SET_STRING_ELT(nms, 11, mkChar("cum_n"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(14);
  return res;
}

static inline uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static inline int rng_bounded_int(uint64_t *state, int bound) {
  uint64_t b = (uint64_t)bound;
  uint64_t thresh = (0ULL - b) % b;
  for (;;) {
    uint64_t r = splitmix64_next(state);
    if (r >= thresh) return (int)(r % b);
  }
}

static inline int tilde_perm_idx(int r, int t, int s, const int *perm_r, const int *inv_r) {
  if (r == 0) return t;
  if (s < 0) return perm_r[t];
  if (t == s) return s;
  if (t == inv_r[s]) return perm_r[s];
  return perm_r[t];
}

static inline int inv_tilde_perm_idx(int r, int orig, int s, const int *perm_r, const int *inv_r) {
  if (r == 0) return orig;
  if (s < 0) return inv_r[orig];
  if (orig == perm_r[s]) return inv_r[s];
  return inv_r[orig];
}

/*
 * Sparse-native O(B * (R*nc + R^2*nr + R*nnz)) exact conditional target-permutation
 * null for calculate_regulator_reproducibility (Pearson / Cosine).
 * Uses exact self-coordinate exclusion bijection tilde_pi_r(s) = s and < 2 MB RAM
 * even on 20,000 x 20,000 x 5 sparse GRNs.
 */
SEXP noisyr_sparse_perm_null_c(
  SEXP p_list,
  SEXP i_list,
  SEXP x_list,
  SEXP mu_mat_sexp,
  SEXP sum_u_sexp,
  SEXP ss_u_sexp,
  SEXP act_mat_sexp,
  SEXP self_col_sexp,
  SEXP n_elig_sexp,
  SEXP obs_sim_sexp,
  SEXP is_pearson_sexp,
  SEXP n_perm_sexp,
  SEXP seed_sexp
) {
  const int R = length(p_list);
  if (R < 2 || length(i_list) != R || length(x_list) != R) {
    error("p_list, i_list, x_list must be lists of length R >= 2");
  }
  const int nc = nrows(mu_mat_sexp);
  const int nr = nrows(sum_u_sexp);
  const int B = asInteger(n_perm_sexp);
  const int is_pearson = asLogical(is_pearson_sexp) == TRUE;
  const int seed_in = asInteger(seed_sexp);

  SEXP out_exc = PROTECT(allocVector(INTSXP, nr));
  int *exceed = INTEGER(out_exc);
  for (int col = 0; col < nr; col++) exceed[col] = 0;
  if (nr == 0 || nc < 2 || B <= 0) {
    UNPROTECT(1);
    return out_exc;
  }

  const int **p_arr = (const int **) R_alloc((size_t)R, sizeof(const int *));
  const int **i_arr = (const int **) R_alloc((size_t)R, sizeof(const int *));
  const double **x_arr = (const double **) R_alloc((size_t)R, sizeof(const double *));
  for (int r = 0; r < R; r++) {
    p_arr[r] = INTEGER(VECTOR_ELT(p_list, r));
    i_arr[r] = INTEGER(VECTOR_ELT(i_list, r));
    x_arr[r] = REAL(VECTOR_ELT(x_list, r));
  }

  const double *mu_mat = REAL(mu_mat_sexp);
  const double *sum_u = REAL(sum_u_sexp);
  const double *ss_u = REAL(ss_u_sexp);
  const int *act_mat = LOGICAL(act_mat_sexp);
  const int *self_col = INTEGER(self_col_sexp);
  const int *n_elig = INTEGER(n_elig_sexp);
  const double *obs_sim = REAL(obs_sim_sexp);

  int has_mu = 0;
  double *mu_sum = (double *) R_alloc((size_t)R, sizeof(double));
  double *mu_ss = (double *) R_alloc((size_t)R, sizeof(double));
  for (int r = 0; r < R; r++) {
    const double *mr = mu_mat + (size_t)r * (size_t)nc;
    double s1 = 0.0, s2 = 0.0;
    for (int t = 0; t < nc; t++) {
      double v = mr[t];
      if (v != 0.0) has_mu = 1;
      s1 += v;
      s2 += v * v;
    }
    mu_sum[r] = s1;
    mu_ss[r] = s2;
  }

  double *inv_sd = (double *) R_alloc((size_t)nr * (size_t)R, sizeof(double));
  double *c_off = (double *) R_alloc((size_t)nr * (size_t)R, sizeof(double));
  int *n_act_col = (int *) R_alloc((size_t)nr, sizeof(int));
  for (int col = 0; col < nr; col++) {
    int na = 0;
    int m = n_elig[col];
    for (int r = 0; r < R; r++) {
      size_t idx = (size_t)r * (size_t)nr + (size_t)col;
      if (act_mat[idx] == TRUE && ss_u[idx] > 0.0 && m >= 2) {
        double a = 1.0 / sqrt(ss_u[idx]);
        inv_sd[idx] = a;
        c_off[idx] = is_pearson ? (-sum_u[idx] * a / (double)m) : 0.0;
        na++;
      } else {
        inv_sd[idx] = 0.0;
        c_off[idx] = 0.0;
      }
    }
    n_act_col[col] = na;
  }

  int *perms = (int *) R_alloc((size_t)(R - 1) * (size_t)nc, sizeof(int));
  int *invs = (int *) R_alloc((size_t)(R - 1) * (size_t)nc, sizeof(int));
  double *buf = (double *) R_alloc((size_t)nc, sizeof(double));
  int *seen = (int *) R_alloc((size_t)nc, sizeof(int));
  int *touched = (int *) R_alloc((size_t)nc, sizeof(int));
  for (int t = 0; t < nc; t++) {
    buf[t] = 0.0;
    seen[t] = 0;
  }
  double *M_full = has_mu ? (double *) R_alloc((size_t)R * (size_t)R, sizeof(double)) : NULL;
  double *A_loc = (double *) R_alloc((size_t)R, sizeof(double));
  int *act_loc = (int *) R_alloc((size_t)R, sizeof(int));

  uint64_t rng_state = (uint64_t)(uint32_t)seed_in ^ 0xd1b54a32d192ed03ULL;
  if (rng_state == 0ULL) rng_state = 0x9e3779b97f4a7c15ULL;
  const double denom_pair = (double)R * (double)(R - 1);
  int stamp = 0;

  for (int b = 0; b < B; b++) {
    if ((b & 7) == 0) R_CheckUserInterrupt();

    for (int r = 1; r < R; r++) {
      int *pr = perms + (size_t)(r - 1) * (size_t)nc;
      int *ir = invs + (size_t)(r - 1) * (size_t)nc;
      for (int t = 0; t < nc; t++) pr[t] = t;
      for (int t = nc - 1; t > 0; t--) {
        int j = rng_bounded_int(&rng_state, t + 1);
        int tmp = pr[t];
        pr[t] = pr[j];
        pr[j] = tmp;
      }
      for (int t = 0; t < nc; t++) ir[pr[t]] = t;
    }

    if (has_mu) {
      for (int a = 0; a < R; a++) {
        M_full[a * R + a] = mu_ss[a];
        const double *mu_a = mu_mat + (size_t)a * (size_t)nc;
        const int *pa = (a == 0) ? NULL : (perms + (size_t)(a - 1) * (size_t)nc);
        for (int c = a + 1; c < R; c++) {
          const double *mu_c = mu_mat + (size_t)c * (size_t)nc;
          const int *pc = perms + (size_t)(c - 1) * (size_t)nc;
          double dot = 0.0;
          if (a == 0) {
            for (int t = 0; t < nc; t++) dot += mu_a[t] * mu_c[pc[t]];
          } else {
            for (int t = 0; t < nc; t++) dot += mu_a[pa[t]] * mu_c[pc[t]];
          }
          M_full[a * R + c] = dot;
          M_full[c * R + a] = dot;
        }
      }
    }

    for (int col = 0; col < nr; col++) {
      double obs = obs_sim[col];
      if (!R_FINITE(obs)) continue;
      int na = n_act_col[col];
      if (na < 2) continue;
      int sc = self_col[col];
      int s = (sc == NA_INTEGER) ? -1 : (sc - 1);
      int m = n_elig[col];

      stamp++;
      if (stamp == INT_MAX) {
        for (int t = 0; t < nc; t++) seen[t] = 0;
        stamp = 1;
      }
      int n_touch = 0;
      double C_tot = 0.0;
      int k_act = 0;

      for (int r = 0; r < R; r++) {
        size_t idx = (size_t)r * (size_t)nr + (size_t)col;
        double a = inv_sd[idx];
        if (a == 0.0) continue;
        act_loc[k_act] = r;
        A_loc[k_act] = a;
        k_act++;
        C_tot += c_off[idx];

        const int *pr = (r == 0) ? NULL : (perms + (size_t)(r - 1) * (size_t)nc);
        const int *ir = (r == 0) ? NULL : (invs + (size_t)(r - 1) * (size_t)nc);
        int start = p_arr[r][col];
        int end = p_arr[r][col + 1];
        for (int k = start; k < end; k++) {
          int orig = i_arr[r][k];
          if (orig == s) continue;
          int dst = inv_tilde_perm_idx(r, orig, s, pr, ir);
          if (seen[dst] != stamp) {
            seen[dst] = stamp;
            touched[n_touch++] = dst;
            buf[dst] = a * x_arr[r][k];
          } else {
            buf[dst] += a * x_arr[r][k];
          }
        }
      }

      double sum_v = 0.0, sum_v2 = 0.0, sum_vm = 0.0;
      for (int k = 0; k < n_touch; k++) {
        int t = touched[k];
        double vt = buf[t];
        sum_v += vt;
        sum_v2 += vt * vt;
        if (has_mu) {
          double mt = 0.0;
          for (int q = 0; q < k_act; q++) {
            int r = act_loc[q];
            const int *pr = (r == 0) ? NULL : (perms + (size_t)(r - 1) * (size_t)nc);
            const int *ir = (r == 0) ? NULL : (invs + (size_t)(r - 1) * (size_t)nc);
            int src = tilde_perm_idx(r, t, s, pr, ir);
            mt -= A_loc[q] * mu_mat[(size_t)r * (size_t)nc + (size_t)src];
          }
          sum_vm += vt * mt;
        }
        buf[t] = 0.0;
      }

      double norm2 = sum_v2 + 2.0 * C_tot * sum_v + (double)m * C_tot * C_tot;
      if (has_mu) {
        double sum_m = 0.0;
        double sum_m2 = 0.0;
        for (int q = 0; q < k_act; q++) {
          int ra = act_loc[q];
          double Aa = A_loc[q];
          const double *mu_a = mu_mat + (size_t)ra * (size_t)nc;
          double ms_a = (s >= 0) ? mu_a[s] : 0.0;
          sum_m -= Aa * (mu_sum[ra] - ms_a);
          sum_m2 += Aa * Aa * (mu_ss[ra] - ms_a * ms_a);
          const int *pa = (ra == 0) ? NULL : (perms + (size_t)(ra - 1) * (size_t)nc);
          const int *ia = (ra == 0) ? NULL : (invs + (size_t)(ra - 1) * (size_t)nc);
          for (int q2 = q + 1; q2 < k_act; q2++) {
            int rb = act_loc[q2];
            double Ab = A_loc[q2];
            const double *mu_b = mu_mat + (size_t)rb * (size_t)nc;
            const int *pb = (rb == 0) ? NULL : (perms + (size_t)(rb - 1) * (size_t)nc);
            const int *ib = (rb == 0) ? NULL : (invs + (size_t)(rb - 1) * (size_t)nc);
            double dot_ab = M_full[ra * R + rb];
            if (s >= 0) {
              int pts[3];
              int n_pts = 0;
              pts[n_pts++] = s;
              if (ra > 0 && ia[s] != s) pts[n_pts++] = ia[s];
              if (rb > 0 && ib[s] != s && (n_pts < 2 || ib[s] != pts[1])) pts[n_pts++] = ib[s];
              for (int pi = 0; pi < n_pts; pi++) {
                int u = pts[pi];
                int oa = (ra == 0) ? u : pa[u];
                int ob = (rb == 0) ? u : pb[u];
                dot_ab -= mu_a[oa] * mu_b[ob];
                if (u != s) {
                  int ta = tilde_perm_idx(ra, u, s, pa, ia);
                  int tb = tilde_perm_idx(rb, u, s, pb, ib);
                  dot_ab += mu_a[ta] * mu_b[tb];
                }
              }
            }
            sum_m2 += 2.0 * Aa * Ab * dot_ab;
          }
        }
        norm2 += 2.0 * sum_vm + sum_m2 + 2.0 * C_tot * sum_m;
      }

      double sim_b = (norm2 - (double)na) / denom_pair;
      if (sim_b >= obs - 1e-12) exceed[col]++;
    }
  }

  UNPROTECT(1);
  return out_exc;
}

static const R_CallMethodDef CallEntries[] = {
  {"noisyr_sliding_pearson_c",      (DL_FUNC) &noisyr_sliding_pearson_c,      4},
  {"noisyr_sliding_spearman_c",     (DL_FUNC) &noisyr_sliding_spearman_c,     4},
  {"noisyr_sliding_dist_c",         (DL_FUNC) &noisyr_sliding_dist_c,         5},
  {"noisyr_coverage_from_reads_c",  (DL_FUNC) &noisyr_coverage_from_reads_c,  3},
  {"noisyr_coverage_from_cigar_c",  (DL_FUNC) &noisyr_coverage_from_cigar_c,  6},
  {"noisyr_cigar_exon_counts_c",    (DL_FUNC) &noisyr_cigar_exon_counts_c,    6},
  {"noisyr_cigar_overlaps_sorted_c",(DL_FUNC) &noisyr_cigar_overlaps_sorted_c,6},
  {"noisyr_concordance_col_c",      (DL_FUNC) &noisyr_concordance_col_c,      8},
  {"noisyr_topset_overlap_c",       (DL_FUNC) &noisyr_topset_overlap_c,       7},
  {"noisyr_topset_stratified_c",    (DL_FUNC) &noisyr_topset_stratified_c,    8},
  {"noisyr_sparse_perm_null_c",     (DL_FUNC) &noisyr_sparse_perm_null_c,    13},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
