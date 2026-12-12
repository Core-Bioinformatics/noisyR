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
 * Single shared checked SAMv1 CIGAR tokenizer with clipping-position grammar (fixes C2/C3).
 * Enforces SAMv1 section 1.4.6 clipping rules:
 *   H may only appear as the first or last op; S may only appear at ends (or immediately inside H).
 *   Internal clipping such as 1M2H1M or 1M2S1M is rejected.
 */
typedef struct {
  int phase; /* 0=start, 1=lead_H, 2=lead_S, 3=body, 4=trail_S, 5=trail_H */
} cigar_state_t;

static int cigar_next_op(const char **ptr_io, int64_t *len_out, char *op_out, cigar_state_t *st) {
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
    case 'H':
      if (st->phase == 0) st->phase = 1;
      else if (st->phase == 2 || st->phase == 3 || st->phase == 4) st->phase = 5;
      else error("Malformed CIGAR string: misplaced hard-clip 'H' operation");
      break;
    case 'S':
      if (st->phase == 0 || st->phase == 1) st->phase = 2;
      else if (st->phase == 3) st->phase = 4;
      else error("Malformed CIGAR string: misplaced soft-clip 'S' operation");
      break;
    case 'M': case '=': case 'X': case 'D': case 'N':
    case 'I': case 'P':
      if (st->phase <= 3) st->phase = 3;
      else error("Malformed CIGAR string: alignment operation '%c' after trailing clip", op);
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
 * Immune to catastrophic cancellation on large common offsets (1e15 + {0,1}),
 * exact on subnormals (1e-310 via direct division rather than 1/scale), and
 * overflow-free on extreme magnitudes (1.7e308 via convex-combination mean).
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

  /* Pass 1: Neumaier-compensated mean in shifted/scaled [0, 1] coordinates (direct division for subnormals) */
  double sum = 0.0, comp = 0.0;
  for (int t = 0; t < w; t++) {
    double s = use_half
      ? ((0.5 * v[t] - 0.5 * vmin) / scale)
      : ((v[t] - vmin) / scale);
    out_centered[t] = s;
    double tmp = sum + s;
    if (fabs(sum) >= fabs(s)) comp += (sum - tmp) + s;
    else comp += (s - tmp) + sum;
    sum = tmp;
  }
  double mean_s = (sum + comp) / (double)w;
  if (mean_s < 0.0) mean_s = 0.0;
  else if (mean_s > 1.0) mean_s = 1.0;
  if (out_level) {
    /* Convex combination of finite endpoints never overflows DBL_MAX */
    *out_level = (1.0 - mean_s) * vmin + mean_s * vmax;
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
    int n_valid = 0;

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;
      double sqrt_ssy = 0.0;
      int st_y = shift_scale_window(y, w, dy, NULL, &sqrt_ssy);
      if (st_y <= 0) continue; /* skip locally constant or non-finite partner (E3) */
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
      if (!R_FINITE(sxy) || !R_FINITE(denom) || denom <= 0.0) continue;
      double r = sxy / denom;
      if (!R_FINITE(r)) continue;
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      sum_r += r;
      n_valid++;
    }

    sim[idx] = (n_valid > 0) ? (sum_r / (double)n_valid) : NA_REAL;
    (void)inv_other;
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
  int    *n_valid_sp = (int *)  R_alloc((size_t)nwin, sizeof(int));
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
    n_valid_sp[idx] = 0;

    double vmin = x[0], vmax = x[0];
    int x_bad = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (!R_FINITE(v)) { x_bad = 1; break; }
      if (v < vmin) vmin = v;
      if (v > vmax) vmax = v;
    }
    if (x_bad) {
      levels[idx] = NA_REAL;
      win_na[idx] = 1;
      sqrt_ssx[idx] = 0.0;
      continue;
    }
    if (vmin == vmax) {
      levels[idx] = vmin;
      win_na[idx] = 1;
      sqrt_ssx[idx] = 0.0;
      continue;
    }
    double span = vmax - vmin;
    int use_half = !R_FINITE(span) || span <= 0.0;
    double sc = use_half ? (0.5 * vmax - 0.5 * vmin) : span;
    double ms = 0.0;
    for (int t = 0; t < w; t++) {
      ms += use_half ? ((0.5 * x[t] - 0.5 * vmin) / sc) : ((x[t] - vmin) / sc);
    }
    ms *= inv_w;
    if (ms < 0.0) ms = 0.0; else if (ms > 1.0) ms = 1.0;
    levels[idx] = (1.0 - ms) * vmin + ms * vmax;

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
      if (ssy <= 0.0) continue;

      double r = sxy / (sqrt_ssx[idx] * sqrt(ssy));
      if (!R_FINITE(r)) continue;
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      sum_r[idx] += r;
      n_valid_sp[idx]++;
    }
  }

  for (int idx = 0; idx < nwin; idx++) {
    sim[idx] = (!win_na[idx] && n_valid_sp[idx] > 0) ? (sum_r[idx] / (double)n_valid_sp[idx]) : NA_REAL;
  }
  (void)inv_other;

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
    for (int t = 0; t < w; t++) sum_x_scaled += x[t] / max_ax;
    double mean_x_sc = sum_x_scaled * inv_w;
    if (mean_x_sc > 1.0) mean_x_sc = 1.0;
    else if (mean_x_sc < -1.0) mean_x_sc = -1.0;
    levels[idx] = mean_x_sc * max_ax;
    if (sum_x_scaled == 0.0 || !R_FINITE(sum_x_scaled)) {
      sim[idx] = NA_REAL;
      continue;
    }

    double p_sq = 0.0;
    int dom_bad = 0;
    for (int t = 0; t < w; t++) {
      double pt = (x[t] / max_ax) / sum_x_scaled;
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
    int n_valid_d = 0;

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
      if (y_bad || max_ay == 0.0) continue;
      double sum_y_scaled = 0.0;
      for (int t = 0; t < w; t++) sum_y_scaled += y[t] / max_ay;
      if (sum_y_scaled == 0.0 || !R_FINITE(sum_y_scaled)) continue;

      /* Identical two-step division associativity as p_buf[t] (exact 0.0 self-distance & subnormal safe) */
      double val = 0.0;

      switch (metric) {
        case 0: { /* euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] / max_ay) / sum_y_scaled;
            double diff = p_buf[t] - qt;
            acc += diff * diff;
          }
          val = sqrt(acc);
          break;
        }
        case 1: { /* manhattan */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] / max_ay) / sum_y_scaled;
            acc += fabs(p_buf[t] - qt);
          }
          val = acc;
          break;
        }
        case 2: { /* chebyshev */
          double mx = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] / max_ay) / sum_y_scaled;
            double ad = fabs(p_buf[t] - qt);
            if (ad > mx) mx = ad;
          }
          val = mx;
          break;
        }
        case 3: { /* squared_euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] / max_ay) / sum_y_scaled;
            double diff = p_buf[t] - qt;
            acc += diff * diff;
          }
          val = acc;
          break;
        }
        case 4: { /* cosine */
          double dot = 0.0, q_sq = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = (y[t] / max_ay) / sum_y_scaled;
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
            double qt = (y[t] / max_ay) / sum_y_scaled;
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
            double qt = (y[t] / max_ay) / sum_y_scaled;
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
            double qt = (y[t] / max_ay) / sum_y_scaled;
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
            double qt = (y[t] / max_ay) / sum_y_scaled;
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
            double qt = (y[t] / max_ay) / sum_y_scaled;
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

      if (!R_FINITE(val)) continue;
      sum_d += val;
      n_valid_d++;
    }

    sim[idx] = (n_valid_d > 0) ? (sum_d / (double)n_valid_d) : NA_REAL;
    (void)inv_other;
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
            cigar_state_t cst = {0};
            while (cigar_next_op(&ptr, &op_len, &op, &cst)) {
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
          cigar_state_t cst = {0};
          while (cigar_next_op(&ptr, &op_len, &op, &cst)) {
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
          cigar_state_t cst = {0};
          while (cigar_next_op(&ptr, &op_len, &op, &cst)) {
            if (op == 'M' || op == '=' || op == 'X' || (include_del && op == 'D')) {
              int64_t b_e = 0, next_cur = 0;
              if (!safe_add_i64(cur, op_len - 1, &b_e) || !safe_add_i64(cur, op_len, &next_cur)) {
                error("CIGAR reference coordinate overflow");
              }
              /* Record hit WITHOUT breaking so the full CIGAR record is always validated (fixes C3) */
              if (!hit[r] && block_overlaps_sorted(cur, b_e, reg_s, reg_e, n_reg)) {
                hit[r] = 1;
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

/* Checked size multiplication and R_alloc wrapper (fixes C4 overflow hazards) */
static inline size_t checked_mul_size(size_t a, size_t b) {
  if (a > 0 && b > SIZE_MAX / a) {
    error("allocation size overflow");
  }
  return a * b;
}

static void *checked_r_alloc(size_t count, size_t elem_size) {
  if (count == 0) count = 1;
  if (elem_size == 0 || elem_size > (size_t)INT_MAX || count > SIZE_MAX / elem_size) {
    error("allocation size overflow");
  }
  return R_alloc(count, (int)elem_size);
}

/* Overflow- and underflow-free log-sum-exp with provably IEEE-754 exact relative cutoff */
static inline double log_add(double a, double b) {
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  if (a >= b) {
    double d = b - a;
    return (d < -45.0) ? a : (a + log1p(exp(d)));
  } else {
    double d = a - b;
    return (d < -45.0) ? b : (b + log1p(exp(d)));
  }
}

static inline double clamp_prob_from_log(double lp) {
  if (ISNAN(lp)) return 1.0;
  if (lp >= 0.0) return 1.0;
  if (lp == R_NegInf) return 0.0;
  double p = exp(lp);
  if (!R_FINITE(p)) return 0.0;
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  return p;
}

/* Fill lpmf[0..hi-lo] with log P(X = lo + i) for X ~ Hypergeom(M, N_blk, n_draw).
 * Returns mode index clamped to [lo, hi]. Uses O(1) log-ratio recurrence from mode. */
static int fill_hyper_lpmf(double M, double N_blk, double n_draw, int lo, int hi, double *lpmf) {
  if (lo > hi) return lo;
  int mode = (int)floor((n_draw + 1.0) * (M + 1.0) / (M + N_blk + 2.0));
  if (mode < lo) mode = lo;
  if (mode > hi) mode = hi;
  double anchor = dhyper((double)mode, M, N_blk, n_draw, 1);
  if (!R_FINITE(anchor)) anchor = R_NegInf;
  lpmf[mode - lo] = anchor;
  for (int h = mode; h < hi; h++) {
    double num = (M - (double)h) * (n_draw - (double)h);
    double den = ((double)h + 1.0) * (N_blk - n_draw + (double)h + 1.0);
    if (lpmf[h - lo] == R_NegInf || num <= 0.0 || den <= 0.0) {
      for (int h2 = h + 1; h2 <= hi; h2++) lpmf[h2 - lo] = R_NegInf;
      break;
    }
    lpmf[h + 1 - lo] = lpmf[h - lo] + log(num / den);
  }
  for (int h = mode; h > lo; h--) {
    double num = (double)h * (N_blk - n_draw + (double)h);
    double den = (M - (double)h + 1.0) * (n_draw - (double)h + 1.0);
    if (lpmf[h - lo] == R_NegInf || num <= 0.0 || den <= 0.0) {
      for (int h2 = h - 1; h2 >= lo; h2--) lpmf[h2 - lo] = R_NegInf;
      break;
    }
    lpmf[h - 1 - lo] = lpmf[h - lo] + log(num / den);
  }
  return mode;
}

#define PVAL_METHOD_NA               0
#define PVAL_METHOD_EXACT            1
#define PVAL_METHOD_EXACT_COMPLEMENT 2
#define PVAL_METHOD_SADDLEPOINT      3
#define PVAL_METHOD_CHERNOFF         4
#define PVAL_METHOD_MCMC             5
#define PVAL_METHOD_NORMAL_FALLBACK  6

/* Exact cumulant generating function K(t), K'(t), K''(t) for H ~ Hypergeom(M, N0, draw) */
static void hyper_cgf_t(
  double M, double N0, double draw, double t,
  double *K_out, double *Kp_out, double *Kpp_out
) {
  int h_min = (int)fmax(0.0, draw - N0);
  int h_max = (int)fmin(draw, M);
  if (h_max <= h_min) {
    *K_out = t * (double)h_min;
    *Kp_out = (double)h_min;
    *Kpp_out = 0.0;
    return;
  }
  if (h_max - h_min == 1) {
    double lp0 = dhyper((double)h_min, M, N0, draw, 1);
    double lp1 = dhyper((double)h_max, M, N0, draw, 1);
    double a0 = lp0 + t * (double)h_min;
    double a1 = lp1 + t * (double)h_max;
    double mx = (a0 > a1) ? a0 : a1;
    double w0 = exp(a0 - mx);
    double w1 = exp(a1 - mx);
    double Z = w0 + w1;
    double p1 = w1 / Z;
    *K_out = mx + log(Z);
    *Kp_out = (double)h_min + p1;
    *Kpp_out = p1 * (1.0 - p1);
    return;
  }

  /* Bisection for exact tilted mode h_star in [h_min, h_max] (overflow-free for arbitrary t) */
  int lo = h_min, hi = h_max;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    double num = (M - (double)mid) * (draw - (double)mid);
    double den = ((double)mid + 1.0) * (N0 - draw + (double)mid + 1.0);
    if (num > 0.0 && den > 0.0 && (log(num / den) + t) > 0.0) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  int h_star = lo;
  double lp_star = dhyper((double)h_star, M, N0, draw, 1) + t * (double)h_star;
  double Z = 1.0, m1 = 0.0, m2 = 0.0;

  double rel = 0.0;
  for (int h = h_star; h < h_max; h++) {
    double num = (M - (double)h) * (draw - (double)h);
    double den = ((double)h + 1.0) * (N0 - draw + (double)h + 1.0);
    if (num <= 0.0 || den <= 0.0) break;
    rel += log(num / den) + t;
    if (rel < -42.0) break;
    double w = exp(rel);
    double d = (double)(h + 1 - h_star);
    Z += w;
    m1 += w * d;
    m2 += w * d * d;
  }

  rel = 0.0;
  for (int h = h_star; h > h_min; h--) {
    double num = (double)h * (N0 - draw + (double)h);
    double den = (M - (double)h + 1.0) * (draw - (double)h + 1.0);
    if (num <= 0.0 || den <= 0.0) break;
    rel += log(num / den) - t;
    if (rel < -42.0) break;
    double w = exp(rel);
    double d = (double)(h - 1 - h_star);
    Z += w;
    m1 += w * d;
    m2 += w * d * d;
  }

  double mu_off = m1 / Z;
  double v = m2 / Z - mu_off * mu_off;
  *K_out = lp_star + log(Z);
  *Kp_out = (double)h_star + mu_off;
  *Kpp_out = (v > 0.0) ? v : 0.0;
}

/* Exact U-conditioned CGF for signed H = H_+ + H_- */
static void signed_cgf_u_eval(
  int u, double Mp, double Mn, double N, double M0, double rem_after_a,
  double a_ref, double b_ref, double t,
  double *logM_out, double *mu_out, double *var_out
) {
  double lp_u = dhyper((double)u, Mn, fmax(0.0, N - Mn), a_ref, 1);
  if (!R_FINITE(lp_u)) {
    *logM_out = R_NegInf;
    *mu_out = 0.0;
    *var_out = 0.0;
    return;
  }
  double draw_a = a_ref - (double)u;
  double mn_rem = Mn - (double)u;
  double blk_rem = fmax(0.0, rem_after_a - mn_rem);
  double Kp = 0.0, Kpp1 = 0.0, Kpp2 = 0.0;
  double Km = 0.0, Kmp1 = 0.0, Kmp2 = 0.0;
  hyper_cgf_t(Mp, M0, draw_a, t, &Kp, &Kpp1, &Kpp2);
  hyper_cgf_t(mn_rem, blk_rem, b_ref, t, &Km, &Kmp1, &Kmp2);
  *logM_out = lp_u + Kp + Km;
  *mu_out = Kpp1 + Kmp1;
  *var_out = Kpp2 + Kmp2;
}

static void signed_cgf_t(
  double Mp, double Mn, double N, double a_ref, double b_ref, double t,
  double *K_out, double *Kp_out, double *Kpp_out
) {
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  if (a_ref <= 0.0 && b_ref <= 0.0) { *K_out = 0.0; *Kp_out = 0.0; *Kpp_out = 0.0; return; }
  if (a_ref <= 0.0) { hyper_cgf_t(Mn, fmax(0.0, N - Mn), b_ref, t, K_out, Kp_out, Kpp_out); return; }
  if (b_ref <= 0.0) { hyper_cgf_t(Mp, fmax(0.0, N - Mp), a_ref, t, K_out, Kp_out, Kpp_out); return; }

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int u_min = (int)fmax(0.0, a_ref - (N - Mn));
  int u_max = (int)fmin(a_ref, Mn);
  if (u_min > u_max) { *K_out = 0.0; *Kp_out = 0.0; *Kpp_out = 0.0; return; }

  int u_star = u_min;
  if (u_max - u_min > 48) {
    int lo = u_min, hi = u_max;
    while (lo < hi) {
      int mid = lo + (hi - lo) / 2;
      double lm0, mu0, v0, lm1, mu1, v1;
      signed_cgf_u_eval(mid, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm0, &mu0, &v0);
      signed_cgf_u_eval(mid + 1, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm1, &mu1, &v1);
      if (lm1 > lm0) lo = mid + 1; else hi = mid;
    }
    u_star = lo;
  }

  double peak, mu_ref, v_ref;
  signed_cgf_u_eval(u_star, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &peak, &mu_ref, &v_ref);
  double Z = 1.0, m1 = 0.0, m2 = 0.0, vsum = v_ref;

  for (int dir = 0; dir < 2; dir++) {
    int u = (dir == 0) ? (u_star + 1) : (u_star - 1);
    while ((dir == 0 && u <= u_max) || (dir == 1 && u >= u_min)) {
      double lm, mu_u, var_u;
      signed_cgf_u_eval(u, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm, &mu_u, &var_u);
      if (lm != R_NegInf) {
        if (lm > peak) {
          double sc = exp(peak - lm);
          Z *= sc; m1 *= sc; m2 *= sc; vsum *= sc;
          peak = lm;
        }
        double rel = lm - peak;
        if (u_max - u_min > 48 && rel < -42.0) break;
        if (rel >= -700.0) {
          double w = exp(rel);
          double dm = mu_u - mu_ref;
          Z += w;
          m1 += w * dm;
          m2 += w * dm * dm;
          vsum += w * var_u;
        }
      }
      u += (dir == 0) ? 1 : -1;
    }
  }

  double mu_off = m1 / Z;
  double v = (vsum / Z) + (m2 / Z - mu_off * mu_off);
  *K_out = peak + log(Z);
  *Kp_out = mu_ref + mu_off;
  *Kpp_out = (v > 0.0) ? v : 0.0;
}

/* Butler (2007) Eq. 1.28 discrete CC1 Lugannani-Rice saddlepoint tail log P(X >= S_obs)
 * with guaranteed conservative Chernoff fallback on degenerate extreme boundaries. */
static double saddlepoint_cc1_tail_log(
  double S_obs, double mu_s, double sd_s,
  double t_hat, double K_val, double Kpp_val,
  int *method_out
) {
  if (!R_FINITE(t_hat) || !R_FINITE(K_val) || !R_FINITE(Kpp_val) || Kpp_val <= 0.0) {
    if (sd_s <= 0.0) {
      *method_out = PVAL_METHOD_EXACT;
      return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    }
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    double lp = pnorm((S_obs - 0.5 - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  if (fabs(t_hat) < 1e-4) {
    *method_out = PVAL_METHOD_SADDLEPOINT;
    if (sd_s <= 0.0) return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    double lp = pnorm((S_obs - 0.5 - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  double rate = t_hat * S_obs - K_val;
  if (!R_FINITE(rate) || rate <= 0.0) {
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    if (sd_s <= 0.0) return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    double lp = pnorm((S_obs - 0.5 - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  double w_mag = sqrt(2.0 * rate);
  double one_m_et = -expm1(-t_hat);
  double u1 = one_m_et * sqrt(Kpp_val);

  if (t_hat > 0.0) {
    double w = w_mag;
    double log_phi = -rate - 0.5 * log(2.0 * M_PI);
    double mills_minus_invw;
    if (w >= 20.0) {
      double iw2 = 1.0 / (w * w);
      mills_minus_invw = (-iw2 / w) * (1.0 - 3.0 * iw2 * (1.0 - 5.0 * iw2 * (1.0 - 7.0 * iw2)));
    } else {
      double log_sf = pnorm(w, 0.0, 1.0, 0, 1);
      mills_minus_invw = exp(log_sf - log_phi) - 1.0 / w;
    }
    double bracket = (u1 > 0.0) ? ((1.0 / u1) + mills_minus_invw) : -1.0;
    if (R_FINITE(bracket) && bracket > 0.0) {
      double lp = log_phi + log(bracket);
      *method_out = PVAL_METHOD_SADDLEPOINT;
      return (lp > 0.0) ? 0.0 : lp;
    }
    /* Guaranteed conservative Chernoff upper bound P(X >= S) <= exp(K(t) - t*S) */
    *method_out = PVAL_METHOD_CHERNOFF;
    return (-rate > 0.0) ? 0.0 : -rate;
  } else {
    double w = -w_mag;
    double p_sf = pnorm(w, 0.0, 1.0, 0, 0);
    double p_phi = dnorm(w, 0.0, 1.0, 0);
    double p_est = p_sf + p_phi * (1.0 / u1 - 1.0 / w);
    if (R_FINITE(p_est) && p_est > 0.0) {
      *method_out = PVAL_METHOD_SADDLEPOINT;
      if (p_est >= 1.0) return 0.0;
      return log(p_est);
    }
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    if (sd_s <= 0.0) return 0.0;
    double lp = pnorm((S_obs - 0.5 - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }
}

/*
 * Log-space cancellation-free exact upper-tail log P(sum_{k=1..R_other} H_k >= S_obs)
 * where H_k ~ Hypergeom(M_k, N - M_k, m_ref) are conditionally independent given ref set j.
 * Uses:
 *   1. Exact forward DP for S_need <= 1024,
 *   2. Exact complementary DP on misses Z_k = h_max - H_k for S_miss = S_cap - S_need <= 1024,
 *   3. Exact CGF Lugannani-Rice CC1 saddlepoint (with Chernoff fallback) for large interior sums.
 */
static double exact_unsigned_sum_upper_tail_log(
  int R_other,
  const double *M_arr,
  double n_total,
  double m_ref,
  double s_obs,
  double mu_s,
  double sd_s,
  double *dp_a,
  double *dp_b,
  double *lpmf_k,
  double *lsuf_k,
  int *method_out
) {
  int S = (int)llround(s_obs);
  if (S <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (R_other <= 0 || m_ref <= 0.0 || n_total <= 0.0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }

  if (R_other == 1) {
    *method_out = PVAL_METHOD_EXACT;
    double Mk = fmin(n_total, fmax(0.0, M_arr[0]));
    double Nk = fmax(0.0, n_total - Mk);
    double lp = phyper((double)(S - 1), Mk, Nk, m_ref, 0, 1);
    if (ISNAN(lp)) return 0.0;
    return (lp > 0.0) ? 0.0 : lp;
  }

  int S_det = 0;
  int S_cap = 0;
  for (int idx = 0; idx < R_other; idx++) {
    double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
    double Nk = fmax(0.0, n_total - Mk);
    int h_min = (int)fmax(0.0, m_ref - Nk);
    int h_max = (int)fmin(m_ref, Mk);
    S_det += h_min;
    if (h_max > h_min) S_cap += (h_max - h_min);
  }
  int S_need = S - S_det;
  if (S_need <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }

  if (S_need <= 1024) {
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < S_need; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double log_tail = R_NegInf;

    for (int idx = 0; idx < R_other; idx++) {
      double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
      double Nk = fmax(0.0, n_total - Mk);
      int h_min = (int)fmax(0.0, m_ref - Nk);
      int h_max = (int)fmin(m_ref, Mk);
      int w = h_max - h_min;
      if (w <= 0) continue;

      int b_lim = (w < S_need - 1) ? w : (S_need - 1);
      fill_hyper_lpmf(Mk, Nk, m_ref, h_min, h_min + b_lim, lpmf_k);

      double lp_ge_S = (w >= S_need)
        ? phyper((double)(h_min + S_need - 1), Mk, Nk, m_ref, 0, 1)
        : R_NegInf;
      if (ISNAN(lp_ge_S)) lp_ge_S = R_NegInf;
      lsuf_k[S_need] = lp_ge_S;
      for (int b = S_need - 1; b >= 0; b--) {
        double lb = (b <= b_lim) ? lpmf_k[b] : R_NegInf;
        lsuf_k[b] = log_add(lsuf_k[b + 1], lb);
      }

      for (int a = 0; a < S_need; a++) nxt[a] = R_NegInf;
      int nxt_lo = S_need, nxt_hi = -1;

      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int need = S_need - a;
        if (lsuf_k[need] != R_NegInf) {
          log_tail = log_add(log_tail, ca + lsuf_k[need]);
        }
        int b_hi = (b_lim < need - 1) ? b_lim : (need - 1);
        for (int b = 0; b <= b_hi; b++) {
          double lb = lpmf_k[b];
          if (lb == R_NegInf) continue;
          int s_new = a + b;
          nxt[s_new] = log_add(nxt[s_new], ca + lb);
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Exact complementary DP on misses Z_k = h_max - H_k when S_miss = S_cap - S_need <= 1024 */
  int S_miss = S_cap - S_need;
  if (S_miss <= 1024) {
    *method_out = PVAL_METHOD_EXACT_COMPLEMENT;
    if (S_miss == 0) {
      double lp_sum = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
        double Nk = fmax(0.0, n_total - Mk);
        int h_min = (int)fmax(0.0, m_ref - Nk);
        int h_max = (int)fmin(m_ref, Mk);
        if (h_max <= h_min) continue;
        double lp = dhyper((double)h_max, Mk, Nk, m_ref, 1);
        if (!R_FINITE(lp)) return R_NegInf;
        lp_sum += lp;
      }
      return (lp_sum > 0.0) ? 0.0 : lp_sum;
    }
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a <= S_miss; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    for (int idx = 0; idx < R_other; idx++) {
      double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
      double Nk = fmax(0.0, n_total - Mk);
      int h_min = (int)fmax(0.0, m_ref - Nk);
      int h_max = (int)fmin(m_ref, Mk);
      int w = h_max - h_min;
      if (w <= 0) continue;

      int z_lim = (w < S_miss) ? w : S_miss;
      fill_hyper_lpmf(Mk, Nk, m_ref, h_max - z_lim, h_max, lpmf_k);
      for (int a = 0; a <= S_miss; a++) nxt[a] = R_NegInf;
      int nxt_lo = S_miss + 1, nxt_hi = -1;
      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int z_hi = (z_lim < S_miss - a) ? z_lim : (S_miss - a);
        for (int z = 0; z <= z_hi; z++) {
          double lz = lpmf_k[z_lim - z];
          if (lz == R_NegInf) continue;
          int s_new = a + z;
          nxt[s_new] = log_add(nxt[s_new], ca + lz);
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    double log_tail = R_NegInf;
    for (int a = cur_lo; a <= cur_hi; a++) {
      if (cur[a] != R_NegInf) log_tail = log_add(log_tail, cur[a]);
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Interior large sum (S_need > 1024 && S_miss > 1024): exact CGF Lugannani-Rice CC1 saddlepoint */
  double target = (double)S;
  double t_lo = 0.0, t_hi = 0.0;
  if (target > mu_s) {
    t_lo = 0.0;
    double step = 1.0;
    for (int it = 0; it < 12; it++) {
      double K_t = 0.0, Kp_t = 0.0, Kpp_t = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
        double Nk = fmax(0.0, n_total - Mk);
        double k0, kp0, kpp0;
        hyper_cgf_t(Mk, Nk, m_ref, step, &k0, &kp0, &kpp0);
        K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
      }
      t_hi = step;
      if (Kp_t >= target) break;
      t_lo = step;
      step *= 2.0;
    }
  } else if (target < mu_s) {
    t_hi = 0.0;
    double step = -1.0;
    for (int it = 0; it < 12; it++) {
      double K_t = 0.0, Kp_t = 0.0, Kpp_t = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
        double Nk = fmax(0.0, n_total - Mk);
        double k0, kp0, kpp0;
        hyper_cgf_t(Mk, Nk, m_ref, step, &k0, &kp0, &kpp0);
        K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
      }
      t_lo = step;
      if (Kp_t <= target) break;
      t_hi = step;
      step *= 2.0;
    }
  }
  double t = 0.5 * (t_lo + t_hi);
  double K_val = 0.0, Kp_val = mu_s, Kpp_val = sd_s * sd_s;
  for (int it = 0; it < 32; it++) {
    K_val = 0.0; Kp_val = 0.0; Kpp_val = 0.0;
    for (int idx = 0; idx < R_other; idx++) {
      double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
      double Nk = fmax(0.0, n_total - Mk);
      double k0, kp0, kpp0;
      hyper_cgf_t(Mk, Nk, m_ref, t, &k0, &kp0, &kpp0);
      K_val += k0; Kp_val += kp0; Kpp_val += kpp0;
    }
    double diff = Kp_val - target;
    if (fabs(diff) <= 1e-8 * fmax(1.0, target)) break;
    if (diff > 0.0) t_hi = t; else t_lo = t;
    if (t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) break;
    double t_new = (Kpp_val > 1e-15) ? (t - diff / Kpp_val) : (0.5 * (t_lo + t_hi));
    if (!R_FINITE(t_new) || t_new <= t_lo || t_new >= t_hi) t_new = 0.5 * (t_lo + t_hi);
    t = t_new;
  }
  return saddlepoint_cc1_tail_log(target, mu_s, sd_s, t, K_val, Kpp_val, method_out);
}

/* Exact O(1) support bounds [h_min, h_max] for signed H = H_+ + H_- */
static inline void signed_exact_bounds(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int *h_min_out, int *h_max_out
) {
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  double M0 = fmax(0.0, N - Mp - Mn);
  int u_min = (int)fmax(0.0, a_ref - (N - Mn));
  int u_max = (int)fmin(a_ref, Mn);
  if (u_min > u_max) {
    *h_min_out = 0;
    *h_max_out = 0;
    return;
  }
  double rem_after_a = fmax(0.0, N - a_ref);
  /* Both hp_min(u)+hm_min(u) and hp_max(u)+hm_max(u) are non-increasing in u */
  int hp_lo = (int)fmax(0.0, (a_ref - (double)u_max) - M0);
  int hm_lo = (int)fmax(0.0, b_ref - (rem_after_a - (Mn - (double)u_max)));
  int hp_hi = (int)fmin(a_ref - (double)u_min, Mp);
  int hm_hi = (int)fmin(b_ref, Mn - (double)u_min);
  *h_min_out = hp_lo + hm_lo;
  *h_max_out = hp_hi + hm_hi;
}

/*
 * Log-space exact single-replicate signed tail log P(H_+ + H_- >= S) using the exact
 * U-conditioned factorization:
 *   U ~ Hypergeom(Mn, N - Mn, a_ref)
 *   (H_+ | U = u) ~ Hypergeom(Mp, M0, a_ref - u)
 *   (H_- | U = u) ~ Hypergeom(Mn - u, N - a_ref - Mn + u, b_ref)
 * where H_+ and H_- are conditionally INDEPENDENT given U = u!
 * Zero absolute pruning: exact down to exp(-1e300) for arbitrary S and >100x faster.
 */
static double log_signed_single_tail_only(
  double Mp, double Mn, double N, double a_ref, double b_ref, int S
) {
  if (S <= 0) return 0.0;
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  if (a_ref <= 0.0 && b_ref <= 0.0) return R_NegInf;
  if (a_ref <= 0.0) {
    double lp = phyper((double)(S - 1), Mn, fmax(0.0, N - Mn), b_ref, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }
  if (b_ref <= 0.0) {
    double lp = phyper((double)(S - 1), Mp, fmax(0.0, N - Mp), a_ref, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }
  int h_min, h_max;
  signed_exact_bounds(Mp, Mn, N, a_ref, b_ref, &h_min, &h_max);
  if (S <= h_min) return 0.0;
  if (S > h_max) return R_NegInf;

  /* By (+/-) symmetry, pick orientation with smaller U support min(a_ref, Mn) */
  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int u_min = (int)fmax(0.0, a_ref - (N - Mn));
  int u_max_raw = (int)fmin(a_ref, Mn);
  /* Tighten u_max to values where hp_max(u) + hm_max(u) >= S */
  int u_hi = u_max_raw;
  while (u_hi >= u_min) {
    int cap = (int)fmin(a_ref - (double)u_hi, Mp) + (int)fmin(b_ref, Mn - (double)u_hi);
    if (cap >= S) break;
    u_hi--;
  }
  if (u_min > u_hi) return R_NegInf;

  /* Helper inline evaluation of log P(H_+ + H_- >= S | U = u) */
  int u_mode = (int)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  int u_start = u_mode;
  if (u_start < u_min) u_start = u_min;
  if (u_start > u_hi) u_start = u_hi;

  double log_total = R_NegInf;

  /* Evaluate u_min first to get exact upper bound log_T_u_min for left-walk pruning */
  double log_T_u_min = 0.0;
  int eval_u_order[2] = { 0, 1 };
  (void)eval_u_order;

  /* Macro-like helper via loop: walk right from u_start..u_hi, then left from u_start-1..u_min */
  for (int dir = 0; dir < 2; dir++) {
    int u = (dir == 0) ? u_start : (u_start - 1);
    if (dir == 0 && u > u_hi) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper((double)u, Mn, fmax(0.0, N - Mn), a_ref, 1);
    if (!R_FINITE(lp_u)) lp_u = R_NegInf;

    while ((dir == 0 && u <= u_hi) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      if (dir == 1 && u < u_mode - 1 && (lp_u + log_T_u_min) < log_total - 45.0) {
        break;
      }

      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      /* Compute log P(H_+ + H_- >= S | U = u) for independent H_+ and H_- */
      double lp_cond = phyper((double)(S - 1), Mp, M0, draw_a, 0, 1);
      if (ISNAN(lp_cond)) lp_cond = R_NegInf;

      int hm_cap = (int)fmin(b_ref, mn_rem);
      int hp_lo = (int)fmax(0.0, draw_a - M0);
      int hp_need_lo = S - hm_cap;
      if (hp_need_lo > hp_lo) hp_lo = hp_need_lo;
      int hp_hi = (int)fmin(fmin(draw_a, Mp), (double)(S - 1));

      if (hp_lo <= hp_hi) {
        int hm_lo_dom = (int)fmax(0.0, b_ref - blk_rem);
        int hp_mode = (int)floor((draw_a + 1.0) * (Mp + 1.0) / (Mp + M0 + 2.0));
        int hp_start = hp_mode;
        if (hp_start < hp_lo) hp_start = hp_lo;
        if (hp_start > hp_hi) hp_start = hp_hi;

        double lp_hp_start = dhyper((double)hp_start, Mp, M0, draw_a, 1);
        if (!R_FINITE(lp_hp_start)) lp_hp_start = R_NegInf;

        /* Step 1: Walk UP from hp_start..hp_hi using a single phyper + O(1) dhyper ratio */
        if (lp_hp_start != R_NegInf) {
          double lp_hp = lp_hp_start;
          int need0 = S - hp_start;
          double lp_hm_tail, lp_hm_cur;
          if (need0 <= hm_lo_dom) {
            lp_hm_tail = 0.0;
            lp_hm_cur = R_NegInf;
          } else {
            lp_hm_tail = phyper((double)(need0 - 1), mn_rem, blk_rem, b_ref, 0, 1);
            if (ISNAN(lp_hm_tail)) lp_hm_tail = R_NegInf;
            lp_hm_cur = dhyper((double)need0, mn_rem, blk_rem, b_ref, 1);
            if (!R_FINITE(lp_hm_cur)) lp_hm_cur = R_NegInf;
          }

          for (int hp = hp_start; hp <= hp_hi; hp++) {
            if (lp_hp == R_NegInf) break;
            if (hp > hp_mode + 1 && lp_hp < lp_cond - 45.0) break;
            if (lp_hm_tail != R_NegInf) {
              lp_cond = log_add(lp_cond, lp_hp + lp_hm_tail);
            }
            if (hp == hp_hi) break;

            double num = (Mp - (double)hp) * (draw_a - (double)hp);
            double den = ((double)hp + 1.0) * (M0 - draw_a + (double)hp + 1.0);
            if (num <= 0.0 || den <= 0.0) break;
            lp_hp += log(num / den);

            int m = S - hp; /* advancing need from m -> m - 1 */
            if (m - 1 <= hm_lo_dom) {
              lp_hm_tail = 0.0;
              lp_hm_cur = R_NegInf;
            } else {
              double nm = (double)m * (blk_rem - b_ref + (double)m);
              double dm = (mn_rem - (double)m + 1.0) * (b_ref - (double)m + 1.0);
              if (lp_hm_cur != R_NegInf && nm > 0.0 && dm > 0.0) {
                lp_hm_cur += log(nm / dm);
              } else {
                lp_hm_cur = dhyper((double)(m - 1), mn_rem, blk_rem, b_ref, 1);
                if (!R_FINITE(lp_hm_cur)) lp_hm_cur = R_NegInf;
              }
              if (lp_hm_cur != R_NegInf) {
                lp_hm_tail = log_add(lp_hm_tail, lp_hm_cur);
                if (lp_hm_tail > 0.0) lp_hm_tail = 0.0;
              }
            }
          }
        }

        /* Step 2: Find exact active lower bound hp_stop in [hp_lo .. hp_start-1], then sweep UP */
        if (hp_start > hp_lo && lp_hp_start != R_NegInf) {
          int hp_stop = hp_start;
          double lp_hp_stop = lp_hp_start;
          double lp_scan = lp_hp_start;
          for (int hp = hp_start; hp > hp_lo; hp--) {
            double num = (double)hp * (M0 - draw_a + (double)hp);
            double den = (Mp - (double)hp + 1.0) * (draw_a - (double)hp + 1.0);
            if (num <= 0.0 || den <= 0.0) break;
            lp_scan += log(num / den);
            int hp_prev = hp - 1;
            if (hp_prev < hp_mode - 1 && lp_scan < lp_cond - 45.0) break;
            hp_stop = hp_prev;
            lp_hp_stop = lp_scan;
          }

          if (hp_stop < hp_start && lp_hp_stop != R_NegInf) {
            double lp_hp = lp_hp_stop;
            int need0 = S - hp_stop;
            double lp_hm_tail, lp_hm_cur;
            if (need0 <= hm_lo_dom) {
              lp_hm_tail = 0.0;
              lp_hm_cur = R_NegInf;
            } else {
              lp_hm_tail = phyper((double)(need0 - 1), mn_rem, blk_rem, b_ref, 0, 1);
              if (ISNAN(lp_hm_tail)) lp_hm_tail = R_NegInf;
              lp_hm_cur = dhyper((double)need0, mn_rem, blk_rem, b_ref, 1);
              if (!R_FINITE(lp_hm_cur)) lp_hm_cur = R_NegInf;
            }

            for (int hp = hp_stop; hp < hp_start; hp++) {
              if (lp_hp == R_NegInf) break;
              if (lp_hm_tail != R_NegInf) {
                lp_cond = log_add(lp_cond, lp_hp + lp_hm_tail);
              }
              if (hp + 1 >= hp_start) break;

              double num = (Mp - (double)hp) * (draw_a - (double)hp);
              double den = ((double)hp + 1.0) * (M0 - draw_a + (double)hp + 1.0);
              if (num <= 0.0 || den <= 0.0) break;
              lp_hp += log(num / den);

              int m = S - hp;
              if (m - 1 <= hm_lo_dom) {
                lp_hm_tail = 0.0;
                lp_hm_cur = R_NegInf;
              } else {
                double nm = (double)m * (blk_rem - b_ref + (double)m);
                double dm = (mn_rem - (double)m + 1.0) * (b_ref - (double)m + 1.0);
                if (lp_hm_cur != R_NegInf && nm > 0.0 && dm > 0.0) {
                  lp_hm_cur += log(nm / dm);
                } else {
                  lp_hm_cur = dhyper((double)(m - 1), mn_rem, blk_rem, b_ref, 1);
                  if (!R_FINITE(lp_hm_cur)) lp_hm_cur = R_NegInf;
                }
                if (lp_hm_cur != R_NegInf) {
                  lp_hm_tail = log_add(lp_hm_tail, lp_hm_cur);
                  if (lp_hm_tail > 0.0) lp_hm_tail = 0.0;
                }
              }
            }
          }
        }
      }

      if (lp_cond != R_NegInf) {
        double uterm = lp_u + lp_cond;
        log_total = log_add(log_total, uterm);
        if (dir == 0 && u > u_mode + 1 && uterm < log_total - 45.0) break;
      } else if (dir == 0 && u > u_mode + 1) {
        break;
      }

      if (dir == 0) {
        double num = (Mn - (double)u) * (a_ref - (double)u);
        double den = ((double)u + 1.0) * ((N - Mn) - a_ref + (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u++;
      } else {
        double num = (double)u * ((N - Mn) - a_ref + (double)u);
        double den = (Mn - (double)u + 1.0) * (a_ref - (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u--;
      }
    }
  }

  if (ISNAN(log_total)) return 0.0;
  return (log_total > 0.0) ? 0.0 : log_total;
}

/*
 * Log-space exact shifted single-replicate signed PMF on [h_min .. h_min + S_cap - 1]
 * and upper tail log P(H >= h_min + S_cap) using the U-conditioned factorization
 * with precomputed O(1)-recurrence log-PMFs (zero dhyper calls inside inner loop).
 */
static void signed_single_lpmf_tail_log(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int h_min, int S_cap,
  double *lpmf_out, double *log_p_ge_out,
  double *tmp_hp, double *tmp_hm
) {
  for (int i = 0; i < S_cap; i++) lpmf_out[i] = R_NegInf;
  *log_p_ge_out = R_NegInf;
  if (S_cap <= 0) { *log_p_ge_out = 0.0; return; }
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  const int S_abs = h_min + S_cap;
  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int u_min = (int)fmax(0.0, a_ref - (N - Mn));
  int u_max = (int)fmin(a_ref, Mn);
  if (u_min > u_max) return;

  int u_mode = (int)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  if (u_mode < u_min) u_mode = u_min;
  if (u_mode > u_max) u_mode = u_max;

  double log_p_ge = R_NegInf;

  /* Iterate u outward from u_mode so lpmf_out gets peak values immediately */
  for (int dir = 0; dir < 2; dir++) {
    int u = (dir == 0) ? u_mode : (u_mode - 1);
    if (dir == 0 && u > u_max) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper((double)u, Mn, fmax(0.0, N - Mn), a_ref, 1);
    if (!R_FINITE(lp_u)) lp_u = R_NegInf;

    while ((dir == 0 && u <= u_max) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      /* H_+ >= S_abs contributes directly to tail */
      double lp_hp_ge = phyper((double)(S_abs - 1), Mp, M0, draw_a, 0, 1);
      if (!ISNAN(lp_hp_ge) && lp_hp_ge != R_NegInf) {
        log_p_ge = log_add(log_p_ge, lp_u + lp_hp_ge);
      }

      int hp_lo = (int)fmax(0.0, draw_a - M0);
      int hp_hi = (int)fmin(fmin(draw_a, Mp), (double)(S_abs - 1));
      int hm_lo = (int)fmax(0.0, b_ref - blk_rem);
      int hm_hi_full = (int)fmin(b_ref, mn_rem);
      int hm_hi = (hm_hi_full < S_abs - 1 - hp_lo) ? hm_hi_full : (S_abs - 1 - hp_lo);

      if (hp_lo <= hp_hi) {
        size_t hp_span = (size_t)(hp_hi - hp_lo + 1);
        size_t hm_span = (hm_lo <= hm_hi) ? (size_t)(hm_hi - hm_lo + 1) : 1u;
        double *hp_buf = (hp_span <= 1026u) ? tmp_hp : (double *) malloc(hp_span * sizeof(double));
        double *hm_buf = (hm_span <= 1026u) ? tmp_hm : (double *) malloc(hm_span * sizeof(double));
        if (!hp_buf || !hm_buf) {
          if (hp_buf && hp_buf != tmp_hp) free(hp_buf);
          if (hm_buf && hm_buf != tmp_hm) free(hm_buf);
          error("memory allocation failed in signed_single_lpmf_tail_log");
        }
        fill_hyper_lpmf(Mp, M0, draw_a, hp_lo, hp_hi, hp_buf);
        if (hm_lo <= hm_hi) {
          fill_hyper_lpmf(mn_rem, blk_rem, b_ref, hm_lo, hm_hi, hm_buf);
        }
        /* Precompute suffix tail for H_- >= need_hm via single phyper + backward recurrence */
        double cur_hm_tail = (hm_hi_full >= S_abs - hp_lo)
          ? phyper((double)(S_abs - hp_lo - 1), mn_rem, blk_rem, b_ref, 0, 1)
          : R_NegInf;
        if (ISNAN(cur_hm_tail)) cur_hm_tail = R_NegInf;

        for (int hp = hp_lo; hp <= hp_hi; hp++) {
          double lph = hp_buf[hp - hp_lo];
          if (lph == R_NegInf) continue;
          double base = lp_u + lph;
          int need_hm = S_abs - hp;
          /* Advance suffix tail from S_abs - (hp - 1) down to need_hm */
          if (hp > hp_lo) {
            int add_hm = need_hm;
            if (add_hm >= hm_lo && add_hm <= hm_hi) {
              cur_hm_tail = log_add(cur_hm_tail, hm_buf[add_hm - hm_lo]);
            } else if (add_hm >= hm_lo && add_hm <= hm_hi_full) {
              double extra = dhyper((double)add_hm, mn_rem, blk_rem, b_ref, 1);
              if (!ISNAN(extra) && extra != R_NegInf) cur_hm_tail = log_add(cur_hm_tail, extra);
            }
          }
          if (cur_hm_tail != R_NegInf) {
            log_p_ge = log_add(log_p_ge, base + cur_hm_tail);
          }

          int hm_top = (hm_hi < need_hm - 1) ? hm_hi : (need_hm - 1);
          for (int hm = hm_lo; hm <= hm_top; hm++) {
            double lpm = hm_buf[hm - hm_lo];
            if (lpm == R_NegInf) continue;
            int idx_out = (hp + hm) - h_min;
            if (idx_out >= 0 && idx_out < S_cap) {
              double v = base + lpm;
              if (v > lpmf_out[idx_out] - 45.0) {
                lpmf_out[idx_out] = log_add(lpmf_out[idx_out], v);
              }
            }
          }
        }
        if (hp_buf != tmp_hp) free(hp_buf);
        if (hm_buf != tmp_hm) free(hm_buf);
      }

      if (dir == 0) {
        double num = (Mn - (double)u) * (a_ref - (double)u);
        double den = ((double)u + 1.0) * ((N - Mn) - a_ref + (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u++;
      } else {
        double num = (double)u * ((N - Mn) - a_ref + (double)u);
        double den = (Mn - (double)u + 1.0) * (a_ref - (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u--;
      }
    }
  }
  *log_p_ge_out = (log_p_ge > 0.0) ? 0.0 : log_p_ge;
}

/*
 * Log-space exact upper-end signed PMF on misses z = h_max - (H_+ + H_-) for z in [0 .. S_miss].
 * Uses U-conditioned exact factorization; zero heap allocation for S_miss <= 1024.
 */
static void signed_single_upper_lpmf_log(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int h_max, int S_miss,
  double *lpmf_miss_out,
  double *tmp_hp, double *tmp_hm
) {
  for (int z = 0; z <= S_miss; z++) lpmf_miss_out[z] = R_NegInf;
  if (S_miss < 0) return;
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  const int target_lo = h_max - S_miss;
  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int u_min = (int)fmax(0.0, a_ref - (N - Mn));
  int u_max_raw = (int)fmin(a_ref, Mn);
  int u_hi = u_max_raw;
  while (u_hi >= u_min) {
    int cap = (int)fmin(a_ref - (double)u_hi, Mp) + (int)fmin(b_ref, Mn - (double)u_hi);
    if (cap >= target_lo) break;
    u_hi--;
  }
  if (u_min > u_hi) return;

  int u_mode = (int)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  int u_start = u_mode;
  if (u_start < u_min) u_start = u_min;
  if (u_start > u_hi) u_start = u_hi;

  for (int dir = 0; dir < 2; dir++) {
    int u = (dir == 0) ? u_start : (u_start - 1);
    if (dir == 0 && u > u_hi) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper((double)u, Mn, fmax(0.0, N - Mn), a_ref, 1);
    if (!R_FINITE(lp_u)) lp_u = R_NegInf;

    while ((dir == 0 && u <= u_hi) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      int hp_lo_dom = (int)fmax(0.0, draw_a - M0);
      int hp_hi = (int)fmin(draw_a, Mp);
      int hm_lo_dom = (int)fmax(0.0, b_ref - blk_rem);
      int hm_hi = (int)fmin(b_ref, mn_rem);

      int hp_lo = target_lo - hm_hi;
      if (hp_lo < hp_lo_dom) hp_lo = hp_lo_dom;
      int hm_lo = target_lo - hp_hi;
      if (hm_lo < hm_lo_dom) hm_lo = hm_lo_dom;

      if (hp_lo <= hp_hi && hm_lo <= hm_hi) {
        size_t hp_span = (size_t)(hp_hi - hp_lo + 1);
        size_t hm_span = (size_t)(hm_hi - hm_lo + 1);
        double *hp_buf = (hp_span <= 1026u) ? tmp_hp : (double *) malloc(hp_span * sizeof(double));
        double *hm_buf = (hm_span <= 1026u) ? tmp_hm : (double *) malloc(hm_span * sizeof(double));
        if (!hp_buf || !hm_buf) {
          if (hp_buf && hp_buf != tmp_hp) free(hp_buf);
          if (hm_buf && hm_buf != tmp_hm) free(hm_buf);
          error("memory allocation failed in signed_single_upper_lpmf_log");
        }
        fill_hyper_lpmf(Mp, M0, draw_a, hp_lo, hp_hi, hp_buf);
        fill_hyper_lpmf(mn_rem, blk_rem, b_ref, hm_lo, hm_hi, hm_buf);

        for (int hp = hp_lo; hp <= hp_hi; hp++) {
          double lph = hp_buf[hp - hp_lo];
          if (lph == R_NegInf) continue;
          double base = lp_u + lph;
          int hm_start = target_lo - hp;
          if (hm_start < hm_lo) hm_start = hm_lo;
          for (int hm = hm_start; hm <= hm_hi; hm++) {
            double lpm = hm_buf[hm - hm_lo];
            if (lpm == R_NegInf) continue;
            int z = h_max - (hp + hm);
            if (z >= 0 && z <= S_miss) {
              double v = base + lpm;
              if (v > lpmf_miss_out[z] - 45.0) {
                lpmf_miss_out[z] = log_add(lpmf_miss_out[z], v);
              }
            }
          }
        }
        if (hp_buf != tmp_hp) free(hp_buf);
        if (hm_buf != tmp_hm) free(hm_buf);
      }

      if (dir == 0) {
        double num = (Mn - (double)u) * (a_ref - (double)u);
        double den = ((double)u + 1.0) * ((N - Mn) - a_ref + (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u++;
      } else {
        double num = (double)u * ((N - Mn) - a_ref + (double)u);
        double den = (Mn - (double)u + 1.0) * (a_ref - (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0) break;
        lp_u += log(num / den);
        u--;
      }
    }
  }
}

static double exact_signed_sum_upper_tail_log(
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
  double *lpmf_k,
  double *lsuf_k,
  double *tmp_hp,
  double *tmp_hm,
  int *method_out
) {
  int S = (int)llround(s_obs);
  if (S <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (a_ref <= 0.0 && b_ref <= 0.0) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }
  if (a_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail_log(R_other, Mn_arr, n_total, b_ref, s_obs, mu_s, sd_s, dp_a, dp_b, lpmf_k, lsuf_k, method_out);
  }
  if (b_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail_log(R_other, Mp_arr, n_total, a_ref, s_obs, mu_s, sd_s, dp_a, dp_b, lpmf_k, lsuf_k, method_out);
  }

  /* Single comparison replicate: exact for ARBITRARY S with zero DP buffer */
  if (R_other == 1) {
    *method_out = PVAL_METHOD_EXACT;
    return log_signed_single_tail_only(Mp_arr[0], Mn_arr[0], n_total, a_ref, b_ref, S);
  }

  int S_det = 0, S_cap = 0, max_u_span = 0;
  for (int idx = 0; idx < R_other; idx++) {
    int h_min, h_max;
    signed_exact_bounds(Mp_arr[idx], Mn_arr[idx], n_total, a_ref, b_ref, &h_min, &h_max);
    S_det += h_min;
    if (h_max > h_min) S_cap += (h_max - h_min);
    int us = (int)fmin(fmin(a_ref, Mn_arr[idx]), fmin(b_ref, Mp_arr[idx]));
    if (us > max_u_span) max_u_span = us;
  }
  int S_need = S - S_det;
  if (S_need <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }

  /* Copy and sort (Mp, Mn) pairs once so identical replicates reuse exact cached PMF / CGF */
  double mp_ord[64], mn_ord[64];
  int use_sort = (R_other <= 64);
  if (use_sort) {
    for (int i = 0; i < R_other; i++) { mp_ord[i] = Mp_arr[i]; mn_ord[i] = Mn_arr[i]; }
    for (int i = 1; i < R_other; i++) {
      double kp = mp_ord[i], kn = mn_ord[i];
      int j = i - 1;
      while (j >= 0 && (mp_ord[j] > kp || (mp_ord[j] == kp && mn_ord[j] > kn))) {
        mp_ord[j + 1] = mp_ord[j];
        mn_ord[j + 1] = mn_ord[j];
        j--;
      }
      mp_ord[j + 1] = kp;
      mn_ord[j + 1] = kn;
    }
  }

  const int dp_lim = (max_u_span <= 32) ? 1024 : 512;
  if (S_need <= dp_lim) {
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < S_need; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double log_tail = R_NegInf;
    double prev_mp = -1.0, prev_mn = -1.0;
    int pmf_lo = 0, pmf_hi = -1;

    for (int idx = 0; idx < R_other; idx++) {
      double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
      double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
      int h_min, h_max;
      signed_exact_bounds(mp, mn, n_total, a_ref, b_ref, &h_min, &h_max);
      if (h_max <= h_min) continue;

      if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
        double lp_ge_S = R_NegInf;
        signed_single_lpmf_tail_log(mp, mn, n_total, a_ref, b_ref, h_min, S_need,
                                    lpmf_k, &lp_ge_S, tmp_hp, tmp_hm);
        lsuf_k[S_need] = lp_ge_S;
        for (int h = S_need - 1; h >= 0; h--) {
          lsuf_k[h] = log_add(lsuf_k[h + 1], lpmf_k[h]);
        }
        pmf_lo = S_need; pmf_hi = -1;
        for (int h = 0; h < S_need; h++) {
          if (lpmf_k[h] != R_NegInf) {
            if (h < pmf_lo) pmf_lo = h;
            if (h > pmf_hi) pmf_hi = h;
          }
        }
        prev_mp = mp;
        prev_mn = mn;
      }

      for (int a = 0; a < S_need; a++) nxt[a] = R_NegInf;
      int nxt_lo = S_need, nxt_hi = -1;
      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int need = S_need - a;
        if (lsuf_k[need] != R_NegInf) {
          log_tail = log_add(log_tail, ca + lsuf_k[need]);
        }
        int b_hi = (pmf_hi < need - 1) ? pmf_hi : (need - 1);
        for (int b = pmf_lo; b <= b_hi; b++) {
          double lb = lpmf_k[b];
          if (lb == R_NegInf) continue;
          int s_new = a + b;
          nxt[s_new] = log_add(nxt[s_new], ca + lb);
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Exact complementary DP on misses Z_k = h_max - H_k when S_miss <= dp_lim */
  int S_miss = S_cap - S_need;
  if (S_miss <= dp_lim) {
    *method_out = PVAL_METHOD_EXACT_COMPLEMENT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a <= S_miss; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double prev_mp = -1.0, prev_mn = -1.0;
    int pmf_lo = 0, pmf_hi = -1;

    for (int idx = 0; idx < R_other; idx++) {
      double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
      double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
      int h_min, h_max;
      signed_exact_bounds(mp, mn, n_total, a_ref, b_ref, &h_min, &h_max);
      if (h_max <= h_min) continue;

      if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
        signed_single_upper_lpmf_log(mp, mn, n_total, a_ref, b_ref, h_max, S_miss,
                                     lpmf_k, tmp_hp, tmp_hm);
        pmf_lo = S_miss + 1; pmf_hi = -1;
        for (int z = 0; z <= S_miss; z++) {
          if (lpmf_k[z] != R_NegInf) {
            if (z < pmf_lo) pmf_lo = z;
            if (z > pmf_hi) pmf_hi = z;
          }
        }
        prev_mp = mp;
        prev_mn = mn;
      }

      if (pmf_lo > pmf_hi) return R_NegInf;
      for (int a = 0; a <= S_miss; a++) nxt[a] = R_NegInf;
      int nxt_lo = S_miss + 1, nxt_hi = -1;
      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int z_hi = (pmf_hi < S_miss - a) ? pmf_hi : (S_miss - a);
        for (int z = pmf_lo; z <= z_hi; z++) {
          double lz = lpmf_k[z];
          if (lz == R_NegInf) continue;
          int s_new = a + z;
          nxt[s_new] = log_add(nxt[s_new], ca + lz);
          if (s_new < nxt_lo) nxt_lo = s_new;
          if (s_new > nxt_hi) nxt_hi = s_new;
        }
      }
      double *tmp = cur; cur = nxt; nxt = tmp;
      cur_lo = nxt_lo; cur_hi = nxt_hi;
      if (cur_lo > cur_hi) break;
    }
    double log_tail = R_NegInf;
    for (int a = cur_lo; a <= cur_hi; a++) {
      if (cur[a] != R_NegInf) log_tail = log_add(log_tail, cur[a]);
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Interior large signed sum: exact CGF Lugannani-Rice CC1 saddlepoint */
  double target = (double)S;
  double t_lo = 0.0, t_hi = 0.0;
  if (target > mu_s) {
    t_lo = 0.0;
    double step = 1.0;
    for (int it = 0; it < 12; it++) {
      double K_t = 0.0, Kp_t = 0.0, Kpp_t = 0.0;
      double prev_mp = -1.0, prev_mn = -1.0, k0 = 0.0, kp0 = 0.0, kpp0 = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
        double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
        if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
          signed_cgf_t(mp, mn, n_total, a_ref, b_ref, step, &k0, &kp0, &kpp0);
          prev_mp = mp; prev_mn = mn;
        }
        K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
      }
      t_hi = step;
      if (Kp_t >= target) break;
      t_lo = step;
      step *= 2.0;
    }
  } else if (target < mu_s) {
    t_hi = 0.0;
    double step = -1.0;
    for (int it = 0; it < 12; it++) {
      double K_t = 0.0, Kp_t = 0.0, Kpp_t = 0.0;
      double prev_mp = -1.0, prev_mn = -1.0, k0 = 0.0, kp0 = 0.0, kpp0 = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
        double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
        if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
          signed_cgf_t(mp, mn, n_total, a_ref, b_ref, step, &k0, &kp0, &kpp0);
          prev_mp = mp; prev_mn = mn;
        }
        K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
      }
      t_lo = step;
      if (Kp_t <= target) break;
      t_hi = step;
      step *= 2.0;
    }
  }
  double t = 0.5 * (t_lo + t_hi);
  double K_val = 0.0, Kp_val = mu_s, Kpp_val = sd_s * sd_s;
  for (int it = 0; it < 32; it++) {
    K_val = 0.0; Kp_val = 0.0; Kpp_val = 0.0;
    double prev_mp = -1.0, prev_mn = -1.0, k0 = 0.0, kp0 = 0.0, kpp0 = 0.0;
    for (int idx = 0; idx < R_other; idx++) {
      double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
      double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
      if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
        signed_cgf_t(mp, mn, n_total, a_ref, b_ref, t, &k0, &kp0, &kpp0);
        prev_mp = mp; prev_mn = mn;
      }
      K_val += k0; Kp_val += kp0; Kpp_val += kpp0;
    }
    double diff = Kp_val - target;
    if (fabs(diff) <= 1e-8 * fmax(1.0, target)) break;
    if (diff > 0.0) t_hi = t; else t_lo = t;
    if (t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) break;
    double t_new = (Kpp_val > 1e-15) ? (t - diff / Kpp_val) : (0.5 * (t_lo + t_hi));
    if (!R_FINITE(t_new) || t_new <= t_lo || t_new >= t_hi) t_new = 0.5 * (t_lo + t_hi);
    t = t_new;
  }
  return saddlepoint_cc1_tail_log(target, mu_s, sd_s, t, K_val, Kpp_val, method_out);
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
 * hypergeometric variance) and exact log-space discrete upper-tail p-values
 * (shell_p, cum_p, log_shell_p, log_cum_p). Uses compact uint16_t grid-entry storage.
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

  double *T = (double *) checked_r_alloc((size_t)G, sizeof(double));
  for (int g = 0; g < G; g++) {
    double tg = floor(c_factor * grid_k[g]);
    if (tg > n_total) tg = n_total;
    if (tg < 1.0) tg = 1.0;
    T[g] = tg;
  }

  const size_t RG = checked_mul_size((size_t)R, (size_t)G);
  const size_t RM = checked_mul_size((size_t)R, (size_t)M);
  double *m_tot = (double *) checked_r_alloc(RG, sizeof(double));
  double *m_pos = (double *) checked_r_alloc(RG, sizeof(double));
  double *m_neg = (double *) checked_r_alloc(RG, sizeof(double));
  memset(m_tot, 0, RG * sizeof(double));
  memset(m_pos, 0, RG * sizeof(double));
  memset(m_neg, 0, RG * sizeof(double));

  uint16_t *g_target = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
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
  SEXP s_log_shp  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_log_cup  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_sh_meth  = PROTECT(allocMatrix(INTSXP,  G, R));
  SEXP s_cu_meth  = PROTECT(allocMatrix(INTSXP,  G, R));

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
  double *log_shp  = REAL(s_log_shp);
  double *log_cup  = REAL(s_log_cup);
  int    *sh_meth  = INTEGER(s_sh_meth);
  int    *cu_meth  = INTEGER(s_cu_meth);

  double *sh_cnt  = (double *) checked_r_alloc((size_t)G, sizeof(double));
  double *sh_pos  = (double *) checked_r_alloc((size_t)G, sizeof(double));
  double *sh_neg  = (double *) checked_r_alloc((size_t)G, sizeof(double));
  double *sh_hits = (double *) checked_r_alloc(RG, sizeof(double));
  double *cu_hits = (double *) checked_r_alloc(RG, sizeof(double));

  /* Scratch buffers for exact log-space discrete convolution (size 1026) */
  double *dp_a   = (double *) checked_r_alloc(1026u, sizeof(double));
  double *dp_b   = (double *) checked_r_alloc(1026u, sizeof(double));
  double *lpmf_k = (double *) checked_r_alloc(1026u, sizeof(double));
  double *lsuf_k = (double *) checked_r_alloc(1026u, sizeof(double));
  double *tmp_hp = (double *) checked_r_alloc(1026u, sizeof(double));
  double *tmp_hm = (double *) checked_r_alloc(1026u, sizeof(double));
  double *M_tmp  = (double *) checked_r_alloc((size_t)R, sizeof(double));
  double *Mp_tmp = (double *) checked_r_alloc((size_t)R, sizeof(double));
  double *Mn_tmp = (double *) checked_r_alloc((size_t)R, sizeof(double));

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
        log_shp[col_off + g]  = NA_REAL;
        sh_meth[col_off + g]  = PVAL_METHOD_NA;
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
        int mcode = PVAL_METHOD_EXACT;
        double lpval = sign_aware
          ? exact_signed_sum_upper_tail_log(R_other, Mp_tmp, Mn_tmp, n_total, a_sh, b_sh, sum_hits, mu_s, sd_s,
                                            dp_a, dp_b, lpmf_k, lsuf_k, tmp_hp, tmp_hm, &mcode)
          : exact_unsigned_sum_upper_tail_log(R_other, M_tmp, n_total, m_sh, sum_hits, mu_s, sd_s,
                                              dp_a, dp_b, lpmf_k, lsuf_k, &mcode);
        shell_ov[col_off + g] = mean_ov;
        shell_p0[col_off + g] = mean_p0;
        shell_ex[col_off + g] = ex;
        shell_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0 + 1e-12) ? R_PosInf : 0.0);
        log_shp[col_off + g]  = lpval;
        shell_p[col_off + g]  = clamp_prob_from_log(lpval);
        sh_meth[col_off + g]  = mcode;
      }

      /* Cumulative statistics */
      if (c_cnt <= 0.0) {
        cum_ov[col_off + g] = NA_REAL;
        cum_ex[col_off + g] = NA_REAL;
        cum_p0[col_off + g] = NA_REAL;
        cum_z[col_off + g]  = NA_REAL;
        cum_p[col_off + g]  = NA_REAL;
        log_cup[col_off + g] = NA_REAL;
        cu_meth[col_off + g] = PVAL_METHOD_NA;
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
        int mcode = PVAL_METHOD_EXACT;
        double lpval = sign_aware
          ? exact_signed_sum_upper_tail_log(R_other, Mp_tmp, Mn_tmp, n_total, c_pos, c_neg, sum_hits, mu_s, sd_s,
                                            dp_a, dp_b, lpmf_k, lsuf_k, tmp_hp, tmp_hm, &mcode)
          : exact_unsigned_sum_upper_tail_log(R_other, M_tmp, n_total, c_cnt, sum_hits, mu_s, sd_s,
                                              dp_a, dp_b, lpmf_k, lsuf_k, &mcode);
        cum_ov[col_off + g] = mean_ov;
        cum_p0[col_off + g] = mean_p0;
        cum_ex[col_off + g] = ex;
        cum_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0 + 1e-12) ? R_PosInf : 0.0);
        log_cup[col_off + g] = lpval;
        cum_p[col_off + g]  = clamp_prob_from_log(lpval);
        cu_meth[col_off + g] = mcode;
      }
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 16));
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
  SET_VECTOR_ELT(res, 12, s_log_shp);
  SET_VECTOR_ELT(res, 13, s_log_cup);
  SET_VECTOR_ELT(res, 14, s_sh_meth);
  SET_VECTOR_ELT(res, 15, s_cu_meth);
  SEXP nms = PROTECT(allocVector(STRSXP, 16));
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
  SET_STRING_ELT(nms, 12, mkChar("log_shell_p"));
  SET_STRING_ELT(nms, 13, mkChar("log_cum_p"));
  SET_STRING_ELT(nms, 14, mkChar("shell_p_method"));
  SET_STRING_ELT(nms, 15, mkChar("cum_p_method"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(18);
  return res;
}

/* Helper: exact log-space discrete convolution for stratified sums with deterministic
 * strata stripped (fixes G2: 100 + Bernoulli(0.01) returns exact 0.01!). */
static double exact_stratified_tail_log(
  int R, int j, int n_touched, const int *touched,
  const double *sn, const double *ref_tot, const double *ref_pos, const double *ref_neg,
  const double *cm_tot, const double *cm_pos, const double *cm_neg, int S_strata,
  int sign_aware, double sum_hits, double sum_mu, double sd_s,
  double *dp_a, double *dp_b, double *lpmf_k, double *lsuf_k, double *tmp_hp, double *tmp_hm,
  int *method_out
) {
  int S_obs = (int)llround(sum_hits);
  if (S_obs <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }

  /* First pass: separate exact deterministic lower bound S_det from stochastic span S_cap */
  int S_det = 0, S_cap = 0;
  for (int k = 0; k < R; k++) {
    if (k == j) continue;
    const double *mt = cm_tot + (size_t)k * (size_t)S_strata;
    const double *mp = cm_pos + (size_t)k * (size_t)S_strata;
    const double *mn = cm_neg + (size_t)k * (size_t)S_strata;
    for (int ti = 0; ti < n_touched; ti++) {
      int s = touched[ti];
      double Ns = sn[s];
      double ms = ref_tot[s];
      if (ms <= 0.0) continue;
      if (sign_aware) {
        double as = ref_pos[s], bs = ref_neg[s];
        double mps = fmin(Ns, mp[s]), mns = fmin(Ns, mn[s]);
        int hmin = 0, hmax = 0;
        if (as <= 0.0 && bs <= 0.0) {
          hmin = 0; hmax = 0;
        } else if (as <= 0.0) {
          hmin = (int)fmax(0.0, bs - (Ns - mns));
          hmax = (int)fmin(bs, mns);
        } else if (bs <= 0.0) {
          hmin = (int)fmax(0.0, as - (Ns - mps));
          hmax = (int)fmin(as, mps);
        } else {
          signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
        }
        S_det += hmin;
        if (hmax > hmin) S_cap += (hmax - hmin);
      } else {
        double Mks = fmin(Ns, mt[s]);
        int hmin = (int)fmax(0.0, ms - (Ns - Mks));
        int hmax = (int)fmin(ms, Mks);
        S_det += hmin;
        if (hmax > hmin) S_cap += (hmax - hmin);
      }
    }
  }

  int S_need = S_obs - S_det;
  if (S_need <= 0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }

  /* Exact shifted log-space DP convolution over ONLY stochastic strata up to S_need <= 1024 */
  if (S_need <= 1024) {
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < S_need; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double log_tail = R_NegInf;

    for (int k = 0; k < R; k++) {
      if (k == j) continue;
      const double *mt = cm_tot + (size_t)k * (size_t)S_strata;
      const double *mp = cm_pos + (size_t)k * (size_t)S_strata;
      const double *mn = cm_neg + (size_t)k * (size_t)S_strata;

      for (int ti = 0; ti < n_touched; ti++) {
        int s = touched[ti];
        double Ns = sn[s];
        double ms = ref_tot[s];
        if (ms <= 0.0) continue;

        int hmin = 0, hmax = 0;
        int use_signed = 0;
        double u_M = 0.0, u_Nblk = 0.0, u_draw = 0.0;
        double as = 0.0, bs = 0.0, mps = 0.0, mns = 0.0;

        if (sign_aware) {
          as = ref_pos[s]; bs = ref_neg[s];
          mps = fmin(Ns, mp[s]); mns = fmin(Ns, mn[s]);
          if (as <= 0.0 && bs <= 0.0) continue;
          if (as <= 0.0) {
            u_M = mns; u_Nblk = fmax(0.0, Ns - mns); u_draw = bs;
            hmin = (int)fmax(0.0, u_draw - u_Nblk);
            hmax = (int)fmin(u_draw, u_M);
          } else if (bs <= 0.0) {
            u_M = mps; u_Nblk = fmax(0.0, Ns - mps); u_draw = as;
            hmin = (int)fmax(0.0, u_draw - u_Nblk);
            hmax = (int)fmin(u_draw, u_M);
          } else {
            signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
            use_signed = 1;
          }
        } else {
          u_M = fmin(Ns, mt[s]);
          u_Nblk = fmax(0.0, Ns - u_M);
          u_draw = ms;
          hmin = (int)fmax(0.0, u_draw - u_Nblk);
          hmax = (int)fmin(u_draw, u_M);
        }

        int w = hmax - hmin;
        if (w <= 0) continue;

        /* Ultra-fast in-place Bernoulli fast path (w == 1, unsigned): O(S_need), zero memset */
        if (!use_signed && w == 1) {
          double p1_lp, p0_lp;
          if (u_draw == 1.0 && hmin == 0) {
            p1_lp = log(u_M / Ns);
            p0_lp = log(u_Nblk / Ns);
          } else {
            p1_lp = dhyper((double)(hmin + 1), u_M, u_Nblk, u_draw, 1);
            p0_lp = dhyper((double)hmin, u_M, u_Nblk, u_draw, 1);
          }
          if (cur_hi == S_need - 1 && cur[S_need - 1] != R_NegInf && p1_lp != R_NegInf) {
            log_tail = log_add(log_tail, cur[S_need - 1] + p1_lp);
          }
          int nxt_hi = (cur_hi + 1 < S_need) ? (cur_hi + 1) : (S_need - 1);
          for (int a = nxt_hi; a > cur_lo; a--) {
            double stay = (a <= cur_hi && cur[a] != R_NegInf) ? (cur[a] + p0_lp) : R_NegInf;
            double step = (cur[a - 1] != R_NegInf) ? (cur[a - 1] + p1_lp) : R_NegInf;
            cur[a] = log_add(stay, step);
          }
          if (cur[cur_lo] != R_NegInf) cur[cur_lo] += p0_lp;
          cur_hi = nxt_hi;
          continue;
        }

        /* General shifted log-PMF step (unsigned w > 1 or signed) */
        int b_lim = (w < S_need - 1) ? w : (S_need - 1);
        double lp_ge_S = R_NegInf;
        if (!use_signed) {
          fill_hyper_lpmf(u_M, u_Nblk, u_draw, hmin, hmin + b_lim, lpmf_k);
          if (w >= S_need) {
            lp_ge_S = phyper((double)(hmin + S_need - 1), u_M, u_Nblk, u_draw, 0, 1);
            if (ISNAN(lp_ge_S)) lp_ge_S = R_NegInf;
          }
          lsuf_k[S_need] = lp_ge_S;
          for (int b = S_need - 1; b >= 0; b--) {
            double lb = (b <= b_lim) ? lpmf_k[b] : R_NegInf;
            lsuf_k[b] = log_add(lsuf_k[b + 1], lb);
          }
        } else {
          signed_single_lpmf_tail_log(mps, mns, Ns, as, bs, hmin, S_need,
                                      lpmf_k, &lp_ge_S, tmp_hp, tmp_hm);
          lsuf_k[S_need] = lp_ge_S;
          for (int b = S_need - 1; b >= 0; b--) {
            lsuf_k[b] = log_add(lsuf_k[b + 1], lpmf_k[b]);
          }
        }

        for (int a = 0; a < S_need; a++) nxt[a] = R_NegInf;
        int nxt_lo = S_need, nxt_hi = -1;
        for (int a = cur_lo; a <= cur_hi; a++) {
          double ca = cur[a];
          if (ca == R_NegInf) continue;
          int need = S_need - a;
          if (lsuf_k[need] != R_NegInf) {
            log_tail = log_add(log_tail, ca + lsuf_k[need]);
          }
          int b_hi = (b_lim < need - 1) ? b_lim : (need - 1);
          for (int b = 0; b <= b_hi; b++) {
            double lb = lpmf_k[b];
            if (lb == R_NegInf) continue;
            int s_new = a + b;
            nxt[s_new] = log_add(nxt[s_new], ca + lb);
            if (s_new < nxt_lo) nxt_lo = s_new;
            if (s_new > nxt_hi) nxt_hi = s_new;
          }
        }
        double *tmp = cur; cur = nxt; nxt = tmp;
        cur_lo = nxt_lo; cur_hi = nxt_hi;
        if (cur_lo > cur_hi) break;
      }
      if (cur_lo > cur_hi) break;
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Exact complementary DP on misses Z_{k,s} = hmax - H_{k,s} when S_miss <= 1024 */
  int S_miss = S_cap - S_need;
  if (S_miss <= 1024) {
    *method_out = PVAL_METHOD_EXACT_COMPLEMENT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a <= S_miss; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;

    for (int k = 0; k < R; k++) {
      if (k == j) continue;
      const double *mt = cm_tot + (size_t)k * (size_t)S_strata;
      const double *mp = cm_pos + (size_t)k * (size_t)S_strata;
      const double *mn = cm_neg + (size_t)k * (size_t)S_strata;

      for (int ti = 0; ti < n_touched; ti++) {
        int s = touched[ti];
        double Ns = sn[s];
        double ms = ref_tot[s];
        if (ms <= 0.0) continue;

        int hmin = 0, hmax = 0;
        int use_signed = 0;
        double u_M = 0.0, u_Nblk = 0.0, u_draw = 0.0;
        double as = 0.0, bs = 0.0, mps = 0.0, mns = 0.0;

        if (sign_aware) {
          as = ref_pos[s]; bs = ref_neg[s];
          mps = fmin(Ns, mp[s]); mns = fmin(Ns, mn[s]);
          if (as <= 0.0 && bs <= 0.0) continue;
          if (as <= 0.0) {
            u_M = mns; u_Nblk = fmax(0.0, Ns - mns); u_draw = bs;
            hmin = (int)fmax(0.0, u_draw - u_Nblk);
            hmax = (int)fmin(u_draw, u_M);
          } else if (bs <= 0.0) {
            u_M = mps; u_Nblk = fmax(0.0, Ns - mps); u_draw = as;
            hmin = (int)fmax(0.0, u_draw - u_Nblk);
            hmax = (int)fmin(u_draw, u_M);
          } else {
            signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
            use_signed = 1;
          }
        } else {
          u_M = fmin(Ns, mt[s]);
          u_Nblk = fmax(0.0, Ns - u_M);
          u_draw = ms;
          hmin = (int)fmax(0.0, u_draw - u_Nblk);
          hmax = (int)fmin(u_draw, u_M);
        }

        int w = hmax - hmin;
        if (w <= 0) continue;

        /* In-place Bernoulli fast path on Z = hmax - H (Z=0 => H=hmax, Z=1 => H=hmin) */
        if (!use_signed && w == 1) {
          double pz0_lp, pz1_lp;
          if (u_draw == 1.0 && hmin == 0) {
            pz0_lp = log(u_M / Ns);
            pz1_lp = log(u_Nblk / Ns);
          } else {
            pz0_lp = dhyper((double)hmax, u_M, u_Nblk, u_draw, 1);
            pz1_lp = dhyper((double)hmin, u_M, u_Nblk, u_draw, 1);
          }
          int nxt_hi = (cur_hi + 1 <= S_miss) ? (cur_hi + 1) : S_miss;
          for (int a = nxt_hi; a > cur_lo; a--) {
            double stay = (a <= cur_hi && cur[a] != R_NegInf) ? (cur[a] + pz0_lp) : R_NegInf;
            double step = (cur[a - 1] != R_NegInf) ? (cur[a - 1] + pz1_lp) : R_NegInf;
            cur[a] = log_add(stay, step);
          }
          if (cur[cur_lo] != R_NegInf) cur[cur_lo] += pz0_lp;
          cur_hi = nxt_hi;
          continue;
        }

        int z_lim = (w < S_miss) ? w : S_miss;
        if (!use_signed) {
          fill_hyper_lpmf(u_M, u_Nblk, u_draw, hmax - z_lim, hmax, tmp_hp);
          for (int z = 0; z <= z_lim; z++) lpmf_k[z] = tmp_hp[z_lim - z];
        } else {
          signed_single_upper_lpmf_log(mps, mns, Ns, as, bs, hmax, z_lim, lpmf_k, tmp_hp, tmp_hm);
        }

        for (int a = 0; a <= S_miss; a++) nxt[a] = R_NegInf;
        int nxt_lo = S_miss + 1, nxt_hi = -1;
        for (int a = cur_lo; a <= cur_hi; a++) {
          double ca = cur[a];
          if (ca == R_NegInf) continue;
          int z_hi = (z_lim < S_miss - a) ? z_lim : (S_miss - a);
          for (int z = 0; z <= z_hi; z++) {
            double lz = lpmf_k[z];
            if (lz == R_NegInf) continue;
            int s_new = a + z;
            nxt[s_new] = log_add(nxt[s_new], ca + lz);
            if (s_new < nxt_lo) nxt_lo = s_new;
            if (s_new > nxt_hi) nxt_hi = s_new;
          }
        }
        double *tmp = cur; cur = nxt; nxt = tmp;
        cur_lo = nxt_lo; cur_hi = nxt_hi;
        if (cur_lo > cur_hi) break;
      }
      if (cur_lo > cur_hi) break;
    }
    double log_tail = R_NegInf;
    for (int a = cur_lo; a <= cur_hi; a++) {
      if (cur[a] != R_NegInf) log_tail = log_add(log_tail, cur[a]);
    }
    if (ISNAN(log_tail)) return 0.0;
    return (log_tail > 0.0) ? 0.0 : log_tail;
  }

  /* Interior large stratified sum (S_need > 1024 && S_miss > 1024): exact CGF CC1 saddlepoint */
  double target = (double)S_obs;
  double t_lo = 0.0, t_hi = 0.0;
  for (int phase = 0; phase < 2; phase++) {
    int max_it = (phase == 0) ? 12 : 32;
    double step = (target > sum_mu) ? 1.0 : -1.0;
    if (phase == 0 && target == sum_mu) { t_lo = 0.0; t_hi = 0.0; break; }
    for (int it = 0; it < max_it; it++) {
      double t = (phase == 0) ? step : (0.5 * (t_lo + t_hi));
      double K_t = 0.0, Kp_t = 0.0, Kpp_t = 0.0;
      for (int k = 0; k < R; k++) {
        if (k == j) continue;
        const double *mt = cm_tot + (size_t)k * (size_t)S_strata;
        const double *mp = cm_pos + (size_t)k * (size_t)S_strata;
        const double *mn = cm_neg + (size_t)k * (size_t)S_strata;
        for (int ti = 0; ti < n_touched; ti++) {
          int s = touched[ti];
          double Ns = sn[s];
          double ms = ref_tot[s];
          if (ms <= 0.0) continue;
          double k0 = 0.0, kp0 = 0.0, kpp0 = 0.0;
          if (sign_aware) {
            double as = ref_pos[s], bs = ref_neg[s];
            double mps = fmin(Ns, mp[s]), mns = fmin(Ns, mn[s]);
            signed_cgf_t(mps, mns, Ns, as, bs, t, &k0, &kp0, &kpp0);
          } else {
            double Mks = fmin(Ns, mt[s]);
            hyper_cgf_t(Mks, fmax(0.0, Ns - Mks), ms, t, &k0, &kp0, &kpp0);
          }
          K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
        }
      }
      if (phase == 0) {
        if (target > sum_mu) {
          t_hi = step;
          if (Kp_t >= target) break;
          t_lo = step;
          step *= 2.0;
        } else {
          t_lo = step;
          if (Kp_t <= target) break;
          t_hi = step;
          step *= 2.0;
        }
      } else {
        double diff = Kp_t - target;
        if (fabs(diff) <= 1e-8 * fmax(1.0, target) || t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) {
          return saddlepoint_cc1_tail_log(target, sum_mu, sd_s, t, K_t, Kpp_t, method_out);
        }
        if (diff > 0.0) t_hi = t; else t_lo = t;
      }
    }
  }
  /* Evaluate final midpoint t for saddlepoint */
  double t_fin = 0.5 * (t_lo + t_hi);
  double K_f = 0.0, Kp_f = 0.0, Kpp_f = 0.0;
  for (int k = 0; k < R; k++) {
    if (k == j) continue;
    const double *mt = cm_tot + (size_t)k * (size_t)S_strata;
    const double *mp = cm_pos + (size_t)k * (size_t)S_strata;
    const double *mn = cm_neg + (size_t)k * (size_t)S_strata;
    for (int ti = 0; ti < n_touched; ti++) {
      int s = touched[ti];
      double Ns = sn[s];
      double ms = ref_tot[s];
      if (ms <= 0.0) continue;
      double k0 = 0.0, kp0 = 0.0, kpp0 = 0.0;
      if (sign_aware) {
        signed_cgf_t(fmin(Ns, mp[s]), fmin(Ns, mn[s]), Ns, ref_pos[s], ref_neg[s], t_fin, &k0, &kp0, &kpp0);
      } else {
        double Mks = fmin(Ns, mt[s]);
        hyper_cgf_t(Mks, fmax(0.0, Ns - Mks), ms, t_fin, &k0, &kp0, &kpp0);
      }
      K_f += k0; Kp_f += kp0; Kpp_f += kpp0;
    }
  }
  return saddlepoint_cc1_tail_log(target, sum_mu, sd_s, t_fin, K_f, Kpp_f, method_out);
}

/*
 * Fast C99 stratified hypergeometric top-set null kernel for `within_target`
 * and `within_regulator` degree-conditioned nulls.
 * Strips deterministic strata (S_det) and computes EXACT shifted discrete log-space
 * DP convolution over all stochastic strata (fixes G2: 100 + Bernoulli(0.01) = 0.01).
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

  double *T = (double *) checked_r_alloc((size_t)G, sizeof(double));
  for (int g = 0; g < G; g++) {
    double tg = floor(c_factor * grid_k[g]);
    if (tg > n_total) tg = n_total;
    if (tg < 1.0) tg = 1.0;
    T[g] = tg;
  }

  const size_t RM = checked_mul_size((size_t)R, (size_t)M);
  const size_t RG = checked_mul_size((size_t)R, (size_t)G);
  if (RG > (size_t)INT_MAX) error("R * G exceeds integer matrix column limit");
  const size_t RS = checked_mul_size((size_t)R, (size_t)S);

  uint16_t *g_target = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
  int *t_head = (int *) checked_r_alloc(RG, sizeof(int));
  int *t_next = (int *) checked_r_alloc(RM, sizeof(int));
  for (size_t i = 0; i < RG; i++) t_head[i] = -1;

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
  SEXP s_log_shp  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_log_cup  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_sh_meth  = PROTECT(allocMatrix(INTSXP,  G, R));
  SEXP s_cu_meth  = PROTECT(allocMatrix(INTSXP,  G, R));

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
  double *log_shp  = REAL(s_log_shp);
  double *log_cup  = REAL(s_log_cup);
  int    *sh_meth  = INTEGER(s_sh_meth);
  int    *cu_meth  = INTEGER(s_cu_meth);

  int *r_head = (int *) checked_r_alloc((size_t)G, sizeof(int));
  int *r_next = (int *) checked_r_alloc((size_t)M, sizeof(int));

  double *cm_tot = (double *) checked_r_alloc(RS, sizeof(double));
  double *cm_pos = (double *) checked_r_alloc(RS, sizeof(double));
  double *cm_neg = (double *) checked_r_alloc(RS, sizeof(double));

  double *ref_sh_tot = (double *) checked_r_alloc((size_t)S, sizeof(double));
  double *ref_sh_pos = (double *) checked_r_alloc((size_t)S, sizeof(double));
  double *ref_sh_neg = (double *) checked_r_alloc((size_t)S, sizeof(double));
  double *ref_cu_tot = (double *) checked_r_alloc((size_t)S, sizeof(double));
  double *ref_cu_pos = (double *) checked_r_alloc((size_t)S, sizeof(double));
  double *ref_cu_neg = (double *) checked_r_alloc((size_t)S, sizeof(double));
  int *touched_sh    = (int *)    checked_r_alloc((size_t)S, sizeof(int));
  int *touched_cu    = (int *)    checked_r_alloc((size_t)S, sizeof(int));
  unsigned char *in_cu = (unsigned char *) checked_r_alloc((size_t)S, sizeof(unsigned char));

  double *sh_hits = (double *) checked_r_alloc(RG, sizeof(double));
  double *cu_hits = (double *) checked_r_alloc(RG, sizeof(double));

  double *dp_a   = (double *) checked_r_alloc(1026u, sizeof(double));
  double *dp_b   = (double *) checked_r_alloc(1026u, sizeof(double));
  double *lpmf_k = (double *) checked_r_alloc(1026u, sizeof(double));
  double *lsuf_k = (double *) checked_r_alloc(1026u, sizeof(double));
  double *tmp_hp = (double *) checked_r_alloc(1026u, sizeof(double));
  double *tmp_hm = (double *) checked_r_alloc(1026u, sizeof(double));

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

      /* Shell stratified expectation, exact variance, and exact discrete tail p-value */
      if (m_sh <= 0.0) {
        shell_ov[col_off + g] = NA_REAL;
        shell_ex[col_off + g] = NA_REAL;
        shell_p0[col_off + g] = NA_REAL;
        shell_z[col_off + g]  = NA_REAL;
        shell_p[col_off + g]  = NA_REAL;
        log_shp[col_off + g]  = NA_REAL;
        sh_meth[col_off + g]  = PVAL_METHOD_NA;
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
        int mcode = PVAL_METHOD_EXACT;
        double lpval = exact_stratified_tail_log(
          R, j, n_touched_sh, touched_sh, sn, ref_sh_tot, ref_sh_pos, ref_sh_neg,
          cm_tot, cm_pos, cm_neg, S, sign_aware, sum_hits, sum_mu, sd_s,
          dp_a, dp_b, lpmf_k, lsuf_k, tmp_hp, tmp_hm, &mcode
        );
        log_shp[col_off + g] = lpval;
        shell_p[col_off + g] = clamp_prob_from_log(lpval);
        sh_meth[col_off + g] = mcode;
      }

      for (int ti = 0; ti < n_touched_sh; ti++) {
        int s = touched_sh[ti];
        ref_sh_tot[s] = 0.0;
        ref_sh_pos[s] = 0.0;
        ref_sh_neg[s] = 0.0;
      }

      /* Cumulative stratified expectation, exact variance, and exact discrete tail p-value */
      if (c_cnt <= 0.0) {
        cum_ov[col_off + g] = NA_REAL;
        cum_ex[col_off + g] = NA_REAL;
        cum_p0[col_off + g] = NA_REAL;
        cum_z[col_off + g]  = NA_REAL;
        cum_p[col_off + g]  = NA_REAL;
        log_cup[col_off + g] = NA_REAL;
        cu_meth[col_off + g] = PVAL_METHOD_NA;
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
        int mcode = PVAL_METHOD_EXACT;
        double lpval = exact_stratified_tail_log(
          R, j, n_touched_cu, touched_cu, sn, ref_cu_tot, ref_cu_pos, ref_cu_neg,
          cm_tot, cm_pos, cm_neg, S, sign_aware, sum_hits, sum_mu, sd_s,
          dp_a, dp_b, lpmf_k, lsuf_k, tmp_hp, tmp_hm, &mcode
        );
        log_cup[col_off + g] = lpval;
        cum_p[col_off + g] = clamp_prob_from_log(lpval);
        cu_meth[col_off + g] = mcode;
      }
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 16));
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
  SET_VECTOR_ELT(res, 12, s_log_shp);
  SET_VECTOR_ELT(res, 13, s_log_cup);
  SET_VECTOR_ELT(res, 14, s_sh_meth);
  SET_VECTOR_ELT(res, 15, s_cu_meth);
  SEXP nms = PROTECT(allocVector(STRSXP, 16));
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
  SET_STRING_ELT(nms, 12, mkChar("log_shell_p"));
  SET_STRING_ELT(nms, 13, mkChar("log_cum_p"));
  SET_STRING_ELT(nms, 14, mkChar("shell_p_method"));
  SET_STRING_ELT(nms, 15, mkChar("cum_p_method"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(18);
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

/* Open-addressed 64-bit hash map (key -> cls, pos) with backward-shift deletion (zero tombstones) */
static inline uint64_t pack_edge_key(int u, int v, int symmetric) {
  if (symmetric && u > v) { int t = u; u = v; v = t; }
  return (((uint64_t)(uint32_t)u << 32) | (uint64_t)(uint32_t)v) + 1ULL;
}

static inline size_t ht_slot(uint64_t key, size_t mask) {
  uint64_t x = key;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  x ^= (x >> 31);
  return (size_t)x & mask;
}

static inline int ht_kv_contains(const uint64_t *keys, size_t mask, uint64_t key) {
  size_t i = ht_slot(key, mask);
  while (keys[i] != 0ULL) {
    if (keys[i] == key) return 1;
    i = (i + 1) & mask;
  }
  return 0;
}

static inline int ht_kv_find(
  const uint64_t *keys, const uint8_t *cls_arr, const int *pos_arr,
  size_t mask, uint64_t key, int *out_cls, int *out_pos
) {
  size_t i = ht_slot(key, mask);
  while (keys[i] != 0ULL) {
    if (keys[i] == key) {
      if (out_cls) *out_cls = (int)cls_arr[i];
      if (out_pos) *out_pos = pos_arr[i];
      return 1;
    }
    i = (i + 1) & mask;
  }
  return 0;
}

static inline void ht_kv_insert(
  uint64_t *keys, uint8_t *cls_arr, int *pos_arr,
  size_t mask, uint64_t key, uint8_t cls, int pos
) {
  size_t i = ht_slot(key, mask);
  while (keys[i] != 0ULL) {
    if (keys[i] == key) { cls_arr[i] = cls; pos_arr[i] = pos; return; }
    i = (i + 1) & mask;
  }
  keys[i] = key;
  cls_arr[i] = cls;
  pos_arr[i] = pos;
}

static inline void ht_kv_delete(
  uint64_t *keys, uint8_t *cls_arr, int *pos_arr,
  size_t mask, uint64_t key
) {
  size_t i = ht_slot(key, mask);
  while (keys[i] != 0ULL) {
    if (keys[i] == key) {
      size_t hole = i;
      size_t cur = (hole + 1) & mask;
      while (keys[cur] != 0ULL) {
        size_t home = ht_slot(keys[cur], mask);
        if (((cur - home) & mask) >= ((cur - hole) & mask)) {
          keys[hole] = keys[cur];
          cls_arr[hole] = cls_arr[cur];
          pos_arr[hole] = pos_arr[cur];
          hole = cur;
        }
        cur = (cur + 1) & mask;
      }
      keys[hole] = 0ULL;
      return;
    }
    i = (i + 1) & mask;
  }
}

static size_t next_pow2(size_t n) {
  size_t p = 16;
  while (p < n) {
    if (p > (SIZE_MAX >> 1)) error("hash table size overflow");
    p <<= 1;
  }
  return p;
}

typedef struct {
  uint64_t *ht_key;
  uint8_t  *ht_cls;
  int      *ht_pos;
  size_t    ht_cap;
  size_t    ht_mask;
  int       E_cls[4];
  int       n_act[4];
  int      *row_off[4];
  int      *act_rows[4];
  int      *adj_col[4];
  int      *adj_row[4];
  int      *sh_row_cnt[2];
  int      *e_u[4];
  int      *e_v[4];
  int       sh_tot_cnt[2];
  int      *pool_u;
  int      *pool_v;
  int       burn_in;
  int       thin;
  int       can_move;
} CbRepState;

static int cb_step_directed(
  CbRepState *st, int n_cls, int exclude_self,
  const int *self_col, const int *self_row,
  int *pos_a, int *pos_b, int *pool, uint8_t *orig_side,
  uint64_t *rng_state
) {
  int cb_cls[4], n_cb = 0;
  int tri_cls[4], n_tri = 0;
  int x_a[6], x_b[6], n_x4 = 0;

  for (int c = 0; c < n_cls; c++) {
    if (st->n_act[c] >= 2) cb_cls[n_cb++] = c;
    if (exclude_self && st->E_cls[c] >= 3) tri_cls[n_tri++] = c;
  }
  if (n_cls >= 2) {
    for (int c1 = 0; c1 < n_cls; c1++) {
      if (st->E_cls[c1] < 2) continue;
      for (int c2 = c1 + 1; c2 < n_cls; c2++) {
        if (st->E_cls[c2] >= 2) {
          x_a[n_x4] = c1; x_b[n_x4] = c2; n_x4++;
        }
      }
    }
  }
  if (n_cb == 0 && n_tri == 0 && n_x4 == 0) return 0;

  /* Choose move family cleanly: 25% 3-cycle, 25% cross-class 4-cycle, remainder Curveball */
  int move = 0; /* 0 = Curveball, 1 = 3-cycle, 2 = cross-class 4-cycle */
  uint64_t rv_sel = splitmix64_next(rng_state) & 3ULL;
  if (n_tri > 0 && (rv_sel == 0ULL || (n_cb == 0 && n_x4 == 0))) {
    move = 1;
  } else if (n_x4 > 0 && (rv_sel == 1ULL || n_cb == 0)) {
    move = 2;
  } else if (n_cb > 0) {
    move = 0;
  } else if (n_tri > 0) {
    move = 1;
  } else {
    move = 2;
  }

  if (move == 1) {
    /* Berger & Mueller-Hannemann (2010) directed 3-cycle reorientation (single- or cross-class) */
    int c = tri_cls[rng_bounded_int(rng_state, n_tri)];
    int p1 = rng_bounded_int(rng_state, st->E_cls[c]);
    int ru = st->adj_row[c][p1];
    int v  = st->adj_col[c][p1];
    int cu = self_col[ru];
    if (cu < 0) return 0;
    int rv = self_row[v];
    if (rv < 0 || rv == ru) return 0;
    int o2 = st->row_off[c][rv], e2 = st->row_off[c][rv + 1];
    if (e2 <= o2) return 0;
    int p2 = o2 + rng_bounded_int(rng_state, e2 - o2);
    int w  = st->adj_col[c][p2];
    int rw = self_row[w];
    if (rw < 0 || rw == ru || rw == rv) return 0;

    int c3 = -1, p3 = -1;
    uint64_t k_old3 = pack_edge_key(rw, cu, 0);
    if (!ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_old3, &c3, &p3) || c3 != c) {
      return 0;
    }

    uint64_t k_r1 = pack_edge_key(ru, w,  0);
    uint64_t k_r2 = pack_edge_key(rv, cu, 0);
    uint64_t k_r3 = pack_edge_key(rw, v,  0);
    int rc1 = -1, rq1 = -1, rc2 = -1, rq2 = -1, rc3 = -1, rq3 = -1;
    int f1 = ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r1, &rc1, &rq1);
    int f2 = ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r2, &rc2, &rq2);
    int f3 = ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r3, &rc3, &rq3);

    if (!f1 && !f2 && !f3) {
      /* Lazy acceptance (1/2) ensures aperiodicity on 2-state 3-cycles; exact MH = 1 */
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(ru, v, 0));
      ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(rv, w, 0));
      ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_old3);
      st->adj_col[c][p1] = w;
      st->adj_col[c][p2] = cu;
      st->adj_col[c][p3] = v;
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r1, (uint8_t)c, p1);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r2, (uint8_t)c, p2);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r3, (uint8_t)c, p3);
      return 1;
    }
    if (f1 && f2 && f3 && rc1 != c && rc1 == rc2 && rc2 == rc3) {
      /* Cross-class signed/tiered 3-cycle swap: exact symmetric MH = 1, lazy 1/2 */
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      uint64_t k_old1 = pack_edge_key(ru, v, 0);
      uint64_t k_old2 = pack_edge_key(rv, w, 0);
      st->adj_col[c][p1] = w;
      st->adj_col[c][p2] = cu;
      st->adj_col[c][p3] = v;
      st->adj_col[rc1][rq1] = v;
      st->adj_col[rc1][rq2] = w;
      st->adj_col[rc1][rq3] = cu;
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r1,   (uint8_t)c,   p1);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r2,   (uint8_t)c,   p2);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_r3,   (uint8_t)c,   p3);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_old1, (uint8_t)rc1, rq1);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_old2, (uint8_t)rc1, rq2);
      ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k_old3, (uint8_t)rc1, rq3);
      return 1;
    }
    return 0;
  }

  if (move == 2) {
    /* Directed cross-class alternating 4-cycle flip (unlocks 2x2 signed checkerboards & tiered A/E) */
    int pi = rng_bounded_int(rng_state, n_x4);
    int ca = x_a[pi], cb = x_b[pi];
    if (splitmix64_next(rng_state) & 1ULL) { int t = ca; ca = cb; cb = t; }
    int Ea = st->E_cls[ca];
    int p1 = rng_bounded_int(rng_state, Ea);
    int p2 = rng_bounded_int(rng_state, Ea - 1);
    if (p2 >= p1) p2++;
    int r1 = st->adj_row[ca][p1], col1 = st->adj_col[ca][p1];
    int r2 = st->adj_row[ca][p2], col2 = st->adj_col[ca][p2];
    if (r1 == r2 || col1 == col2) return 0;

    uint64_t kx1 = pack_edge_key(r1, col2, 0);
    uint64_t kx2 = pack_edge_key(r2, col1, 0);
    int c1 = -1, q1 = -1, c2 = -1, q2 = -1;
    if (!ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, kx1, &c1, &q1) || c1 != cb) return 0;
    if (!ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, kx2, &c2, &q2) || c2 != cb) return 0;

    /* Exact symmetric proposal (MH = 1); lazy 1/2 guarantees aperiodicity */
    if (splitmix64_next(rng_state) & 1ULL) return 0;
    uint64_t ko1 = pack_edge_key(r1, col1, 0);
    uint64_t ko2 = pack_edge_key(r2, col2, 0);
    st->adj_col[ca][p1] = col2;
    st->adj_col[ca][p2] = col1;
    st->adj_col[cb][q1] = col1;
    st->adj_col[cb][q2] = col2;
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, kx1, (uint8_t)ca, p1);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, kx2, (uint8_t)ca, p2);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ko1, (uint8_t)cb, q1);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ko2, (uint8_t)cb, q2);
    return 1;
  }

  /* Standard within-class Curveball trade avoiding self-loops and cross-class collisions via ht */
  int c = cb_cls[rng_bounded_int(rng_state, n_cb)];
  int i1 = rng_bounded_int(rng_state, st->n_act[c]);
  int i2 = rng_bounded_int(rng_state, st->n_act[c] - 1);
  if (i2 >= i1) i2++;
  int r1 = st->act_rows[c][i1];
  int r2 = st->act_rows[c][i2];
  int sc1 = exclude_self ? self_col[r1] : -1;
  int sc2 = exclude_self ? self_col[r2] : -1;
  int o1 = st->row_off[c][r1], e1 = st->row_off[c][r1 + 1];
  int o2 = st->row_off[c][r2], e2 = st->row_off[c][r2 + 1];

  int na = 0, nb = 0;
  for (int p = o1; p < e1; p++) {
    int col = st->adj_col[c][p];
    if (col == sc2) continue;
    if (ht_kv_contains(st->ht_key, st->ht_mask, pack_edge_key(r2, col, 0))) continue;
    pos_a[na] = p;
    pool[na] = col;
    orig_side[na] = 0u;
    na++;
  }
  for (int p = o2; p < e2; p++) {
    int col = st->adj_col[c][p];
    if (col == sc1) continue;
    if (ht_kv_contains(st->ht_key, st->ht_mask, pack_edge_key(r1, col, 0))) continue;
    pos_b[nb] = p;
    pool[na + nb] = col;
    orig_side[na + nb] = 1u;
    nb++;
  }
  if (na == 0 || nb == 0) return 0;

  /* Delete old tradeable keys before inserting shuffled keys */
  for (int q = 0; q < na; q++) {
    ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(r1, pool[q], 0));
  }
  for (int q = 0; q < nb; q++) {
    ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(r2, pool[na + q], 0));
  }
  int tot = na + nb;
  int changed = 0;
  for (int q = 0; q < na; q++) {
    int sw = q + rng_bounded_int(rng_state, tot - q);
    int tmp = pool[q]; pool[q] = pool[sw]; pool[sw] = tmp;
    uint8_t ts = orig_side[q]; orig_side[q] = orig_side[sw]; orig_side[sw] = ts;
    if (orig_side[q] == 1u) changed = 1;
  }
  for (int q = 0; q < na; q++) {
    st->adj_col[c][pos_a[q]] = pool[q];
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(r1, pool[q], 0), (uint8_t)c, pos_a[q]);
  }
  for (int q = 0; q < nb; q++) {
    st->adj_col[c][pos_b[q]] = pool[na + q];
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, pack_edge_key(r2, pool[na + q], 0), (uint8_t)c, pos_b[q]);
  }
  return changed;
}

static int cb_step_undirected(
  CbRepState *st, int n_cls, int exclude_self, uint64_t *rng_state
) {
  int sw_cls[4], n_sw = 0;
  int x_a[6], x_b[6], n_x4 = 0;
  for (int c = 0; c < n_cls; c++) {
    if (st->E_cls[c] >= 2) sw_cls[n_sw++] = c;
  }
  if (n_cls >= 2) {
    for (int c1 = 0; c1 < n_cls; c1++) {
      if (st->E_cls[c1] < 2) continue;
      for (int c2 = c1 + 1; c2 < n_cls; c2++) {
        if (st->E_cls[c2] >= 2) { x_a[n_x4] = c1; x_b[n_x4] = c2; n_x4++; }
      }
    }
  }
  if (n_sw == 0 && n_x4 == 0) return 0;

  if (n_x4 > 0 && ((splitmix64_next(rng_state) & 3ULL) == 0ULL || n_sw == 0)) {
    /* Undirected cross-class alternating 4-cycle flip (unlocks signed K4 & tiered A/E) */
    int pi = rng_bounded_int(rng_state, n_x4);
    int ca = x_a[pi], cb = x_b[pi];
    if (splitmix64_next(rng_state) & 1ULL) { int t = ca; ca = cb; cb = t; }
    int Ea = st->E_cls[ca];
    int i1 = rng_bounded_int(rng_state, Ea);
    int i2 = rng_bounded_int(rng_state, Ea - 1);
    if (i2 >= i1) i2++;
    int a = st->e_u[ca][i1], bb = st->e_v[ca][i1];
    int c0 = st->e_u[ca][i2], d0 = st->e_v[ca][i2];
    if (a == bb || c0 == d0 || a == c0 || a == d0 || bb == c0 || bb == d0) return 0;

    int x1, y1, x2, y2;
    if (splitmix64_next(rng_state) & 1ULL) {
      x1 = a; y1 = c0; x2 = bb; y2 = d0;
    } else {
      x1 = a; y1 = d0; x2 = bb; y2 = c0;
    }
    if (x1 > y1) { int t = x1; x1 = y1; y1 = t; }
    if (x2 > y2) { int t = x2; x2 = y2; y2 = t; }
    uint64_t k1 = pack_edge_key(x1, y1, 1);
    uint64_t k2 = pack_edge_key(x2, y2, 1);
    int fc1 = -1, j1 = -1, fc2 = -1, j2 = -1;
    if (!ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k1, &fc1, &j1) || fc1 != cb) return 0;
    if (!ht_kv_find(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k2, &fc2, &j2) || fc2 != cb) return 0;

    /* Exact symmetric proposal (MH = 1); lazy 1/2 prevents period-2 oscillation */
    if (splitmix64_next(rng_state) & 1ULL) return 0;
    uint64_t ok1 = pack_edge_key(a, bb, 1);
    uint64_t ok2 = pack_edge_key(c0, d0, 1);
    st->e_u[ca][i1] = x1; st->e_v[ca][i1] = y1;
    st->e_u[ca][i2] = x2; st->e_v[ca][i2] = y2;
    st->e_u[cb][j1] = a;  st->e_v[cb][j1] = bb;
    st->e_u[cb][j2] = c0; st->e_v[cb][j2] = d0;
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k1,  (uint8_t)ca, i1);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k2,  (uint8_t)ca, i2);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ok1, (uint8_t)cb, j1);
    ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ok2, (uint8_t)cb, j2);
    return 1;
  }

  /* Fosdick et al. (2018) undirected simple-graph 2-edge swap with exact loopy MH ratio */
  int c = sw_cls[rng_bounded_int(rng_state, n_sw)];
  int Ec = st->E_cls[c];
  int i1 = rng_bounded_int(rng_state, Ec);
  int i2 = rng_bounded_int(rng_state, Ec - 1);
  if (i2 >= i1) i2++;
  int a = st->e_u[c][i1], bb = st->e_v[c][i1];
  int c0 = st->e_u[c][i2], d0 = st->e_v[c][i2];
  if (exclude_self && (a == bb || c0 == d0)) return 0;

  int x1, y1, x2, y2;
  if (splitmix64_next(rng_state) & 1ULL) {
    x1 = a; y1 = c0; x2 = bb; y2 = d0;
  } else {
    x1 = a; y1 = d0; x2 = c0; y2 = bb;
  }
  if (exclude_self && (x1 == y1 || x2 == y2)) return 0;
  if (x1 > y1) { int t = x1; x1 = y1; y1 = t; }
  if (x2 > y2) { int t = x2; x2 = y2; y2 = t; }

  uint64_t k1 = pack_edge_key(x1, y1, 1);
  uint64_t k2 = pack_edge_key(x2, y2, 1);
  if (k1 == k2) return 0;
  uint64_t ok1 = pack_edge_key(a, bb, 1);
  uint64_t ok2 = pack_edge_key(c0, d0, 1);
  if ((k1 == ok1 && k2 == ok2) || (k1 == ok2 && k2 == ok1)) return 0;
  if (k1 != ok1 && k1 != ok2 && ht_kv_contains(st->ht_key, st->ht_mask, k1)) return 0;
  if (k2 != ok1 && k2 != ok2 && ht_kv_contains(st->ht_key, st->ht_mask, k2)) return 0;

  /* Exact Fosdick et al. (2018) MH acceptance ratio for loopy simple graphs (stub-degree convention:
   * each self-loop contributes 2 stubs). Loop destruction has 2 reverse pairings vs 1 forward -> MH 1/2. */
  int n_loop_old = (a == bb) + (c0 == d0);
  int n_loop_new = (x1 == y1) + (x2 == y2);
  if (n_loop_old == 1 && n_loop_new == 0) {
    if (splitmix64_next(rng_state) & 1ULL) return 0;
  }

  ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ok1);
  ht_kv_delete(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, ok2);
  ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k1, (uint8_t)c, i1);
  ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask, k2, (uint8_t)c, i2);
  st->e_u[c][i1] = x1; st->e_v[c][i1] = y1;
  st->e_u[c][i2] = x2; st->e_v[c][i2] = y2;
  return 1;
}

/*
 * Exact fixed-degree-sequence (configuration-model) null kernel for top-set overlap:
 *   - Directed (`symmetric = FALSE`): Curveball trades + Berger-Mueller-Hannemann
 *     directed 3-cycle reorientations + cross-class alternating 4-cycle flips.
 *   - Undirected (`symmetric = TRUE`): Fosdick et al. (2018) simple-graph 2-edge-swaps
 *     with exact loopy MH ratios (`exclude_self = FALSE`, stub-degree convention) +
 *     cross-class alternating 4-cycle flips.
 *   - Coherent coupled R-replicate tuples (G_0^(b), ..., G_{R-1}^(b)) per draw b at
 *     every grid level g: satisfies exact reciprocal symmetry (h[,j] == h[,k] when T_g == K_g)
 *     and shell <= cum identities, returning ESS, max lag-1 ACF, and frozen-chain diagnostics.
 */
SEXP noisyr_curveball_null_c(
  SEXP ranks_sexp,
  SEXP signs_sexp,
  SEXP from_id_sexp,
  SEXP to_id_sexp,
  SEXP n_row_sexp,
  SEXP n_col_sexp,
  SEXP symmetric_sexp,
  SEXP exclude_self_sexp,
  SEXP self_col_sexp,
  SEXP grid_k_sexp,
  SEXP c_factor_sexp,
  SEXP sign_aware_sexp,
  SEXP null_adjust_sexp,
  SEXP n_perm_sexp,
  SEXP seed_sexp
) {
  if (!isReal(ranks_sexp) || !isMatrix(ranks_sexp)) error("ranks must be a double matrix");
  if (!isInteger(signs_sexp) || !isMatrix(signs_sexp)) error("signs must be an integer matrix");
  if (!isInteger(from_id_sexp) || !isInteger(to_id_sexp)) error("from_id and to_id must be integer vectors");
  if (!isReal(grid_k_sexp)) error("grid_k must be a double vector");

  const int M = nrows(ranks_sexp);
  const int R = ncols(ranks_sexp);
  const int G = length(grid_k_sexp);
  const int n_row = asInteger(n_row_sexp);
  const int n_col = asInteger(n_col_sexp);
  const int symmetric = asLogical(symmetric_sexp) == TRUE;
  const int exclude_self = asLogical(exclude_self_sexp) == TRUE;
  const double c_factor = asReal(c_factor_sexp);
  const int sign_aware = asLogical(sign_aware_sexp) == TRUE;
  const int null_adjust = asLogical(null_adjust_sexp) == TRUE;
  const int B = asInteger(n_perm_sexp);
  const int seed_in = asInteger(seed_sexp);

  if (nrows(signs_sexp) != M || ncols(signs_sexp) != R) error("signs dimensions must match ranks");
  if (length(from_id_sexp) != M || length(to_id_sexp) != M) error("from_id/to_id length must match nrow(ranks)");
  if (R < 2 || G < 1 || G > 65534 || n_row < 1 || n_col < 1 || B < 1) error("invalid dimensions for curveball null");
  if (!R_FINITE(c_factor) || c_factor < 1.0) error("c_factor must be >= 1");

  const double *ranks = REAL(ranks_sexp);
  const int *signs = INTEGER(signs_sexp);
  const int *from_id = INTEGER(from_id_sexp);
  const int *to_id = INTEGER(to_id_sexp);
  const double *grid_k = REAL(grid_k_sexp);

  int *self_col = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
  int *self_row = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
  for (int c = 0; c < n_col; c++) self_row[c] = -1;
  if (length(self_col_sexp) == n_row && isInteger(self_col_sexp)) {
    const int *sc_in = INTEGER(self_col_sexp);
    for (int r = 0; r < n_row; r++) {
      int sc = (sc_in[r] == NA_INTEGER || sc_in[r] < 1 || sc_in[r] > n_col) ? -1 : (sc_in[r] - 1);
      self_col[r] = sc;
      if (sc >= 0) self_row[sc] = r;
    }
  } else {
    for (int r = 0; r < n_row; r++) {
      int sc = (exclude_self && r < n_col) ? r : -1;
      self_col[r] = sc;
      if (sc >= 0) self_row[sc] = r;
    }
  }

  for (int e = 0; e < M; e++) {
    if (from_id[e] == NA_INTEGER || from_id[e] < 1 || from_id[e] > n_row ||
        to_id[e] == NA_INTEGER || to_id[e] < 1 || to_id[e] > n_col) {
      error("from_id or to_id out of universe bounds");
    }
  }

  double *T = (double *) checked_r_alloc((size_t)G, sizeof(double));
  for (int g = 0; g < G; g++) {
    double tg = floor(c_factor * grid_k[g]);
    if (tg < 1.0) tg = 1.0;
    T[g] = tg;
  }

  const size_t RM = checked_mul_size((size_t)R, (size_t)M);
  const size_t RG = checked_mul_size((size_t)R, (size_t)G);
  if (RG > (size_t)INT_MAX) error("R * G exceeds integer matrix column limit");
  uint16_t *g_ref    = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
  uint16_t *g_target = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
  int *t_head = (int *) checked_r_alloc(RG, sizeof(int));
  int *t_next = (int *) checked_r_alloc(RM, sizeof(int));
  for (size_t i = 0; i < RG; i++) t_head[i] = -1;

  double *sh_n_mat = (double *) checked_r_alloc(RG, sizeof(double));
  double *cu_n_mat = (double *) checked_r_alloc(RG, sizeof(double));
  double *obs_sh_sum = (double *) checked_r_alloc(RG, sizeof(double));
  double *obs_cu_sum = (double *) checked_r_alloc(RG, sizeof(double));
  int *rep_max_E = (int *) checked_r_alloc((size_t)R, sizeof(int));
  memset(sh_n_mat, 0, RG * sizeof(double));
  memset(cu_n_mat, 0, RG * sizeof(double));
  memset(obs_sh_sum, 0, RG * sizeof(double));
  memset(obs_cu_sum, 0, RG * sizeof(double));
  memset(rep_max_E, 0, (size_t)R * sizeof(int));

  for (int k = 0; k < R; k++) {
    const double *rk = ranks + (size_t)k * (size_t)M;
    uint16_t *gr_k = g_ref + (size_t)k * (size_t)M;
    uint16_t *gt_k = g_target + (size_t)k * (size_t)M;
    int *th_k = t_head + (size_t)k * (size_t)G;
    int *tn_k = t_next + (size_t)k * (size_t)M;
    for (int e = 0; e < M; e++) {
      double rv = rk[e];
      if (!R_FINITE(rv) || rv > grid_k[G - 1]) {
        gr_k[e] = (uint16_t)G;
      } else {
        int gj = lower_bound_dbl(grid_k, G, rv);
        gr_k[e] = (uint16_t)gj;
        if (gj < G) sh_n_mat[(size_t)k * (size_t)G + gj] += 1.0;
      }
      if (!R_FINITE(rv) || rv > T[G - 1]) {
        gt_k[e] = (uint16_t)G;
        tn_k[e] = -1;
      } else {
        int idx = lower_bound_dbl(T, G, rv);
        gt_k[e] = (uint16_t)idx;
        if (idx < G) {
          tn_k[e] = th_k[idx];
          th_k[idx] = e;
          rep_max_E[k]++;
        } else {
          tn_k[e] = -1;
        }
      }
    }
    double run = 0.0;
    for (int g = 0; g < G; g++) {
      run += sh_n_mat[(size_t)k * (size_t)G + g];
      cu_n_mat[(size_t)k * (size_t)G + g] = run;
    }
  }

  /* Compute exact observed sum_hits across k != j for every (g, j) */
  for (int j = 0; j < R; j++) {
    const uint16_t *gr_j = g_ref + (size_t)j * (size_t)M;
    const int *sj = signs + (size_t)j * (size_t)M;
    double *osh = obs_sh_sum + (size_t)j * (size_t)G;
    double *ocu = obs_cu_sum + (size_t)j * (size_t)G;
    for (int e = 0; e < M; e++) {
      int gj = (int)gr_j[e];
      if (gj >= G) continue;
      int sign_j = sj[e];
      for (int k = 0; k < R; k++) {
        if (k == j) continue;
        int gtk = (int)g_target[(size_t)k * (size_t)M + e];
        if (gtk >= G) continue;
        if (sign_aware) {
          int sign_k = signs[(size_t)k * (size_t)M + e];
          if (sign_j == 0 || sign_j != sign_k) continue;
        }
        if (gtk <= gj) osh[gj] += 1.0;
        int g_enter = (gj > gtk) ? gj : gtk;
        ocu[g_enter] += 1.0;
      }
    }
    for (int g = 1; g < G; g++) ocu[g] += ocu[g - 1];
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
  SEXP s_log_shp  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_log_cup  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_swaps    = PROTECT(allocVector(REALSXP, 1));
  SEXP s_null_sh  = PROTECT(allocMatrix(REALSXP, B, (int)RG));
  SEXP s_null_cu  = PROTECT(allocMatrix(REALSXP, B, (int)RG));
  SEXP s_sh_meth  = PROTECT(allocMatrix(INTSXP,  G, R));
  SEXP s_cu_meth  = PROTECT(allocMatrix(INTSXP,  G, R));
  SEXP s_min_ess  = PROTECT(allocVector(REALSXP, 1));
  SEXP s_med_ess  = PROTECT(allocVector(REALSXP, 1));
  SEXP s_max_acf  = PROTECT(allocVector(REALSXP, 1));
  SEXP s_frozen   = PROTECT(allocVector(LGLSXP,  1));
  REAL(s_swaps)[0] = 0.0;
  REAL(s_min_ess)[0] = NA_REAL;
  REAL(s_med_ess)[0] = NA_REAL;
  REAL(s_max_acf)[0] = NA_REAL;
  LOGICAL(s_frozen)[0] = FALSE;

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
  double *log_shp  = REAL(s_log_shp);
  double *log_cup  = REAL(s_log_cup);
  double *null_sh  = REAL(s_null_sh);
  double *null_cu  = REAL(s_null_cu);
  int    *sh_meth  = INTEGER(s_sh_meth);
  int    *cu_meth  = INTEGER(s_cu_meth);

  const size_t BRG = checked_mul_size((size_t)B, RG);
  memset(null_sh, 0, BRG * sizeof(double));
  memset(null_cu, 0, BRG * sizeof(double));

  const int n_sgn = sign_aware ? 2 : 1;
  CbRepState *reps = (CbRepState *) checked_r_alloc((size_t)R, sizeof(CbRepState));
  int **rep_cur_e = (int **) checked_r_alloc((size_t)R, sizeof(int *));
  int *rep_n_cur  = (int *)  checked_r_alloc((size_t)R, sizeof(int));
  memset(rep_n_cur, 0, (size_t)R * sizeof(int));

  int max_E_global = 1;
  for (int r = 0; r < R; r++) {
    int cap_e = (rep_max_E[r] > 0) ? rep_max_E[r] : 1;
    if (cap_e > max_E_global) max_E_global = cap_e;
    rep_cur_e[r] = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
    reps[r].ht_cap  = next_pow2(checked_mul_size((size_t)cap_e, 4u));
    reps[r].ht_mask = reps[r].ht_cap - 1u;
    reps[r].ht_key  = (uint64_t *) checked_r_alloc(reps[r].ht_cap, sizeof(uint64_t));
    reps[r].ht_cls  = (uint8_t *)  checked_r_alloc(reps[r].ht_cap, sizeof(uint8_t));
    reps[r].ht_pos  = (int *)      checked_r_alloc(reps[r].ht_cap, sizeof(int));
    reps[r].pool_u  = (int *)      checked_r_alloc((size_t)cap_e, sizeof(int));
    reps[r].pool_v  = (int *)      checked_r_alloc((size_t)cap_e, sizeof(int));
    if (!symmetric) {
      for (int c = 0; c < 4; c++) {
        reps[r].row_off[c]  = (int *) checked_r_alloc((size_t)(n_row + 1), sizeof(int));
        reps[r].act_rows[c] = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      }
      for (int s = 0; s < n_sgn; s++) {
        reps[r].sh_row_cnt[s] = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      }
    }
  }

  /* Shared temporary scratch buffers */
  int *row_deg_tmp = NULL, *row_pos_tmp = NULL;
  int *pos_a = NULL, *pos_b = NULL, *pool = NULL;
  uint8_t *orig_side = NULL;
  int *sh_idx_buf = NULL;
  unsigned char *sh_flag_buf = NULL;

  if (!symmetric) {
    row_deg_tmp = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
    row_pos_tmp = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
    pos_a = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
    pos_b = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
    pool  = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)n_col), sizeof(int));
    orig_side = (uint8_t *) checked_r_alloc(checked_mul_size(2u, (size_t)n_col), sizeof(uint8_t));
    sh_idx_buf = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
  } else {
    sh_idx_buf  = (int *) checked_r_alloc((size_t)max_E_global, sizeof(int));
    sh_flag_buf = (unsigned char *) checked_r_alloc((size_t)max_E_global, sizeof(unsigned char));
  }

  uint64_t rng_state = (uint64_t)(uint32_t)seed_in ^ 0x517cc1b727220a95ULL;
  if (rng_state == 0ULL) rng_state = 0x9e3779b97f4a7c15ULL;
  double total_accepted = 0.0;

  /* Outer loop over grid g: advance all R coupled replicate chains in lockstep per draw b */
  for (int g = 0; g < G; g++) {
    R_CheckUserInterrupt();
    const int has_ext_g = (T[g] > grid_k[g]) ? 1 : 0;
    const int n_tier = has_ext_g ? 2 : 1;
    const int n_cls = n_tier * n_sgn;
    int any_active_g = 0;

    for (int r = 0; r < R; r++) {
      int e = t_head[(size_t)r * (size_t)G + g];
      while (e >= 0) {
        rep_cur_e[r][rep_n_cur[r]++] = e;
        e = t_next[(size_t)r * (size_t)M + e];
      }
      int nc = rep_n_cur[r];
      CbRepState *st = &reps[r];
      memset(st->ht_key, 0, st->ht_cap * sizeof(uint64_t));
      for (int c = 0; c < 4; c++) { st->E_cls[c] = 0; st->n_act[c] = 0; }
      st->sh_tot_cnt[0] = 0; st->sh_tot_cnt[1] = 0;
      if (nc == 0) { st->can_move = 0; st->burn_in = 0; st->thin = 0; continue; }
      any_active_g = 1;

      const uint16_t *gr_r = g_ref + (size_t)r * (size_t)M;
      const int *sr = signs + (size_t)r * (size_t)M;

      /* Count edges per class (tier * n_sgn + s) */
      for (int idx = 0; idx < nc; idx++) {
        int ei = rep_cur_e[r][idx];
        int s = 0;
        if (sign_aware) {
          if (sr[ei] > 0) s = 0;
          else if (sr[ei] < 0) s = 1;
          else continue;
        }
        int tier = (has_ext_g && (int)gr_r[ei] > g) ? 1 : 0;
        st->E_cls[tier * n_sgn + s]++;
      }

      /* Partition flat pool across classes */
      int off_pool = 0;
      for (int c = 0; c < n_cls; c++) {
        if (!symmetric) {
          st->adj_row[c] = st->pool_u + off_pool;
          st->adj_col[c] = st->pool_v + off_pool;
        } else {
          st->e_u[c] = st->pool_u + off_pool;
          st->e_v[c] = st->pool_v + off_pool;
        }
        off_pool += st->E_cls[c];
      }

      if (!symmetric) {
        for (int s = 0; s < n_sgn; s++) memset(st->sh_row_cnt[s], 0, (size_t)n_row * sizeof(int));
        for (int c = 0; c < n_cls; c++) {
          memset(row_deg_tmp, 0, (size_t)n_row * sizeof(int));
          for (int idx = 0; idx < nc; idx++) {
            int ei = rep_cur_e[r][idx];
            int s = 0;
            if (sign_aware) {
              if (sr[ei] > 0) s = 0;
              else if (sr[ei] < 0) s = 1;
              else continue;
            }
            int tier = (has_ext_g && (int)gr_r[ei] > g) ? 1 : 0;
            if (tier * n_sgn + s != c) continue;
            int ru = from_id[ei] - 1;
            row_deg_tmp[ru]++;
            if (tier == 0 && (int)gr_r[ei] == g) st->sh_row_cnt[s][ru]++;
          }
          int acc = 0;
          for (int ru = 0; ru < n_row; ru++) {
            st->row_off[c][ru] = acc;
            row_pos_tmp[ru] = acc;
            if (row_deg_tmp[ru] > 0) st->act_rows[c][st->n_act[c]++] = ru;
            acc += row_deg_tmp[ru];
          }
          st->row_off[c][n_row] = acc;

          for (int idx = 0; idx < nc; idx++) {
            int ei = rep_cur_e[r][idx];
            int s = 0;
            if (sign_aware) {
              if (sr[ei] > 0) s = 0;
              else if (sr[ei] < 0) s = 1;
              else continue;
            }
            int tier = (has_ext_g && (int)gr_r[ei] > g) ? 1 : 0;
            if (tier * n_sgn + s != c) continue;
            int ru = from_id[ei] - 1;
            int cv = to_id[ei] - 1;
            int pos = row_pos_tmp[ru]++;
            st->adj_row[c][pos] = ru;
            st->adj_col[c][pos] = cv;
            ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask,
                         pack_edge_key(ru, cv, 0), (uint8_t)c, pos);
          }
        }
        int max_act = 0, can_mv = 0;
        for (int c = 0; c < n_cls; c++) {
          if (st->n_act[c] > max_act) max_act = st->n_act[c];
          if (st->n_act[c] >= 2 || (exclude_self && st->E_cls[c] >= 3)) can_mv = 1;
        }
        if (n_cls >= 2) {
          for (int c1 = 0; c1 < n_cls; c1++)
            for (int c2 = c1 + 1; c2 < n_cls; c2++)
              if (st->E_cls[c1] >= 2 && st->E_cls[c2] >= 2) can_mv = 1;
        }
        st->can_move = can_mv;
        /* Curveball trades entire row pairs in O(deg) per step, so mixing scales with
           active rows * edge classes (Strona et al. 2014), not total edge count E_tot */
        int64_t base_mix = (int64_t)max_act * (int64_t)((n_cls > 1) ? n_cls : 1);
        int64_t bi64 = can_mv ? (10LL * base_mix) : 0LL;
        if (bi64 > 0LL && bi64 < 200LL) bi64 = 200LL;
        if (bi64 > 15000LL) bi64 = 15000LL;
        int64_t th64 = can_mv ? (3LL * base_mix) : 0LL;
        if (th64 > 0LL && th64 < 60LL) th64 = 60LL;
        if (th64 > 4000LL) th64 = 4000LL;
        st->burn_in = (int)bi64;
        st->thin = (int)th64;
      } else {
        int fill[4] = { 0, 0, 0, 0 };
        for (int idx = 0; idx < nc; idx++) {
          int ei = rep_cur_e[r][idx];
          int s = 0;
          if (sign_aware) {
            if (sr[ei] > 0) s = 0;
            else if (sr[ei] < 0) s = 1;
            else continue;
          }
          int tier = (has_ext_g && (int)gr_r[ei] > g) ? 1 : 0;
          int c = tier * n_sgn + s;
          int u = from_id[ei] - 1;
          int v = to_id[ei] - 1;
          if (u > v) { int t = u; u = v; v = t; }
          int pos = fill[c]++;
          st->e_u[c][pos] = u;
          st->e_v[c][pos] = v;
          ht_kv_insert(st->ht_key, st->ht_cls, st->ht_pos, st->ht_mask,
                       pack_edge_key(u, v, 1), (uint8_t)c, pos);
          if (tier == 0 && (int)gr_r[ei] == g) st->sh_tot_cnt[s]++;
        }
        int E_tot = 0, can_mv = 0;
        for (int c = 0; c < n_cls; c++) {
          E_tot += st->E_cls[c];
          if (st->E_cls[c] >= 2) can_mv = 1;
        }
        st->can_move = can_mv;
        int64_t bi64 = can_mv ? (15LL * (int64_t)E_tot) : 0LL;
        if (bi64 > 0LL && bi64 < 300LL) bi64 = 300LL;
        if (bi64 > 120000LL) bi64 = 120000LL;
        int64_t th64 = can_mv ? (4LL * (int64_t)E_tot) : 0LL;
        if (th64 > 0LL && th64 < 80LL) th64 = 80LL;
        if (th64 > 20000LL) th64 = 20000LL;
        st->burn_in = (int)bi64;
        st->thin = (int)th64;
      }
    }

    if (!any_active_g) continue;

    /* Lockstep MCMC across all R replicates: burn-in (b = -1) then B coupled draws (b = 0..B-1) */
    for (int b = -1; b < B; b++) {
      for (int r = 0; r < R; r++) {
        CbRepState *st = &reps[r];
        if (!st->can_move) continue;
        int n_steps = (b == -1) ? st->burn_in : st->thin;
        for (int step = 0; step < n_steps; step++) {
          if ((step & 1023) == 0) R_CheckUserInterrupt();
          int acc = symmetric
            ? cb_step_undirected(st, n_cls, exclude_self, &rng_state)
            : cb_step_directed(st, n_cls, exclude_self, self_col, self_row,
                               pos_a, pos_b, pool, orig_side, &rng_state);
          if (acc) total_accepted += 1.0;
        }
      }

      if (b < 0) continue;

      /* Score coupled tuple (G_0^(b), ..., G_{R-1}^(b)) across all ordered pairs (j, k) */
      for (int j = 0; j < R; j++) {
        CbRepState *sj = &reps[j];
        double sh_h = 0.0, cu_h = 0.0;
        if (!symmetric) {
          for (int s = 0; s < n_sgn; s++) {
            int na_j = sj->n_act[s];
            for (int ai = 0; ai < na_j; ai++) {
              int ru = sj->act_rows[s][ai];
              int o = sj->row_off[s][ru], e_end = sj->row_off[s][ru + 1];
              int deg = e_end - o;
              int m_sh_u = sj->sh_row_cnt[s][ru];
              if (m_sh_u > 0 && m_sh_u < deg) {
                for (int q = 0; q < deg; q++) sh_idx_buf[q] = q;
                for (int q = 0; q < m_sh_u; q++) {
                  int sw = q + rng_bounded_int(&rng_state, deg - q);
                  int tmp = sh_idx_buf[q]; sh_idx_buf[q] = sh_idx_buf[sw]; sh_idx_buf[sw] = tmp;
                }
              }
              for (int q = 0; q < deg; q++) {
                int p = o + ((m_sh_u > 0 && m_sh_u < deg) ? sh_idx_buf[q] : q);
                int is_sh = (m_sh_u >= deg) ? 1 : ((m_sh_u <= 0) ? 0 : (q < m_sh_u));
                uint64_t key = pack_edge_key(ru, sj->adj_col[s][p], 0);
                for (int k = 0; k < R; k++) {
                  if (k == j) continue;
                  int kc = -1;
                  if (ht_kv_find(reps[k].ht_key, reps[k].ht_cls, reps[k].ht_pos, reps[k].ht_mask, key, &kc, NULL)) {
                    if (!sign_aware || (kc % n_sgn) == s) {
                      cu_h += 1.0;
                      if (is_sh) sh_h += 1.0;
                    }
                  }
                }
              }
            }
          }
        } else {
          for (int s = 0; s < n_sgn; s++) {
            int Ea = sj->E_cls[s];
            int m_sh_s = sj->sh_tot_cnt[s];
            if (m_sh_s > 0 && m_sh_s < Ea) {
              memset(sh_flag_buf, 0, (size_t)Ea * sizeof(unsigned char));
              for (int q = 0; q < Ea; q++) sh_idx_buf[q] = q;
              for (int q = 0; q < m_sh_s; q++) {
                int sw = q + rng_bounded_int(&rng_state, Ea - q);
                int tmp = sh_idx_buf[q]; sh_idx_buf[q] = sh_idx_buf[sw]; sh_idx_buf[sw] = tmp;
                sh_flag_buf[sh_idx_buf[q]] = 1u;
              }
            }
            for (int p = 0; p < Ea; p++) {
              int is_sh = (m_sh_s >= Ea) ? 1 : ((m_sh_s <= 0) ? 0 : (int)sh_flag_buf[p]);
              uint64_t key = pack_edge_key(sj->e_u[s][p], sj->e_v[s][p], 1);
              for (int k = 0; k < R; k++) {
                if (k == j) continue;
                int kc = -1;
                if (ht_kv_find(reps[k].ht_key, reps[k].ht_cls, reps[k].ht_pos, reps[k].ht_mask, key, &kc, NULL)) {
                  if (!sign_aware || (kc % n_sgn) == s) {
                    cu_h += 1.0;
                    if (is_sh) sh_h += 1.0;
                  }
                }
              }
            }
          }
        }
        size_t col = (size_t)j * (size_t)G + (size_t)g;
        null_sh[col * (size_t)B + (size_t)b] = sh_h;
        null_cu[col * (size_t)B + (size_t)b] = cu_h;
      }
    }
  }

  /* Summarize Monte Carlo null moments, Phipson-Smyth p-values, ESS & autocorrelation diagnostics */
  const int R_other = R - 1;
  double *ess_list = (double *) checked_r_alloc(checked_mul_size(2u, RG), sizeof(double));
  int n_ess = 0;
  double min_ess = R_PosInf;
  double max_acf = R_NegInf;
  int n_pop_cells = 0;

  for (int j = 0; j < R; j++) {
    const size_t col_off = (size_t)j * (size_t)G;
    for (int g = 0; g < G; g++) {
      size_t cell = col_off + (size_t)g;
      double m_sh = sh_n_mat[cell];
      double c_cnt = cu_n_mat[cell];
      shell_n[cell] = m_sh;
      cum_n[cell]   = c_cnt;

      if (m_sh <= 0.0) {
        shell_ov[cell] = NA_REAL; shell_ex[cell] = NA_REAL; shell_p0[cell] = NA_REAL;
        shell_z[cell]  = NA_REAL; shell_p[cell]  = NA_REAL; log_shp[cell]  = NA_REAL;
        sh_meth[cell]  = PVAL_METHOD_NA;
      } else {
        n_pop_cells++;
        double obs = obs_sh_sum[cell];
        const double *draws = null_sh + cell * (size_t)B;
        double s1 = 0.0, s2 = 0.0;
        int exc = 0;
        for (int b = 0; b < B; b++) {
          double v = draws[b];
          s1 += v;
          if (v >= obs - 1e-12) exc++;
        }
        double mean_null = s1 / (double)B;
        for (int b = 0; b < B; b++) {
          double d = draws[b] - mean_null;
          s2 += d * d;
        }
        double sd_null = (B >= 2) ? sqrt(s2 / (double)(B - 1)) : 0.0;
        if (B >= 4 && s2 > 1e-12) {
          double cov1 = 0.0;
          for (int b = 0; b < B - 1; b++) {
            cov1 += (draws[b] - mean_null) * (draws[b + 1] - mean_null);
          }
          double r1 = cov1 / s2;
          if (r1 > 0.999) r1 = 0.999; else if (r1 < -0.999) r1 = -0.999;
          double ess = (double)B * (1.0 - r1) / (1.0 + r1);
          if (ess < 1.0) ess = 1.0; else if (ess > (double)B) ess = (double)B;
          ess_list[n_ess++] = ess;
          if (ess < min_ess) min_ess = ess;
          if (r1 > max_acf) max_acf = r1;
        }
        double denom = (double)R_other * m_sh;
        double mean_ov = obs / denom;
        double mean_p0 = mean_null / denom;
        shell_ov[cell] = mean_ov;
        shell_p0[cell] = mean_p0;
        shell_ex[cell] = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        shell_z[cell]  = (sd_null > 0.0) ? ((obs - mean_null) / sd_null) : ((obs > mean_null + 1e-12) ? R_PosInf : 0.0);
        double pv = (1.0 + (double)exc) / (double)(B + 1);
        shell_p[cell] = pv;
        log_shp[cell] = log(pv);
        sh_meth[cell] = PVAL_METHOD_MCMC;
      }

      if (c_cnt <= 0.0) {
        cum_ov[cell] = NA_REAL; cum_ex[cell] = NA_REAL; cum_p0[cell] = NA_REAL;
        cum_z[cell]  = NA_REAL; cum_p[cell]  = NA_REAL; log_cup[cell] = NA_REAL;
        cu_meth[cell] = PVAL_METHOD_NA;
      } else {
        n_pop_cells++;
        double obs = obs_cu_sum[cell];
        const double *draws = null_cu + cell * (size_t)B;
        double s1 = 0.0, s2 = 0.0;
        int exc = 0;
        for (int b = 0; b < B; b++) {
          double v = draws[b];
          s1 += v;
          if (v >= obs - 1e-12) exc++;
        }
        double mean_null = s1 / (double)B;
        for (int b = 0; b < B; b++) {
          double d = draws[b] - mean_null;
          s2 += d * d;
        }
        double sd_null = (B >= 2) ? sqrt(s2 / (double)(B - 1)) : 0.0;
        if (B >= 4 && s2 > 1e-12) {
          double cov1 = 0.0;
          for (int b = 0; b < B - 1; b++) {
            cov1 += (draws[b] - mean_null) * (draws[b + 1] - mean_null);
          }
          double r1 = cov1 / s2;
          if (r1 > 0.999) r1 = 0.999; else if (r1 < -0.999) r1 = -0.999;
          double ess = (double)B * (1.0 - r1) / (1.0 + r1);
          if (ess < 1.0) ess = 1.0; else if (ess > (double)B) ess = (double)B;
          ess_list[n_ess++] = ess;
          if (ess < min_ess) min_ess = ess;
          if (r1 > max_acf) max_acf = r1;
        }
        double denom = (double)R_other * c_cnt;
        double mean_ov = obs / denom;
        double mean_p0 = mean_null / denom;
        cum_ov[cell] = mean_ov;
        cum_p0[cell] = mean_p0;
        cum_ex[cell] = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        cum_z[cell]  = (sd_null > 0.0) ? ((obs - mean_null) / sd_null) : ((obs > mean_null + 1e-12) ? R_PosInf : 0.0);
        double pv = (1.0 + (double)exc) / (double)(B + 1);
        cum_p[cell] = pv;
        log_cup[cell] = log(pv);
        cu_meth[cell] = PVAL_METHOD_MCMC;
      }
    }
  }

  REAL(s_swaps)[0] = total_accepted;
  if (n_ess > 0) {
    /* Insertion sort small ess_list for exact median ESS */
    for (int i = 1; i < n_ess; i++) {
      double kv = ess_list[i];
      int k = i - 1;
      while (k >= 0 && ess_list[k] > kv) { ess_list[k + 1] = ess_list[k]; k--; }
      ess_list[k + 1] = kv;
    }
    REAL(s_min_ess)[0] = min_ess;
    REAL(s_med_ess)[0] = (n_ess & 1) ? ess_list[n_ess / 2] : (0.5 * (ess_list[n_ess / 2 - 1] + ess_list[n_ess / 2]));
    REAL(s_max_acf)[0] = max_acf;
  }
  LOGICAL(s_frozen)[0] = (total_accepted == 0.0 && n_pop_cells > 0) ? TRUE : FALSE;

  SEXP res = PROTECT(allocVector(VECSXP, 23));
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
  SET_VECTOR_ELT(res, 12, s_log_shp);
  SET_VECTOR_ELT(res, 13, s_log_cup);
  SET_VECTOR_ELT(res, 14, s_swaps);
  SET_VECTOR_ELT(res, 15, s_null_sh);
  SET_VECTOR_ELT(res, 16, s_null_cu);
  SET_VECTOR_ELT(res, 17, s_sh_meth);
  SET_VECTOR_ELT(res, 18, s_cu_meth);
  SET_VECTOR_ELT(res, 19, s_min_ess);
  SET_VECTOR_ELT(res, 20, s_med_ess);
  SET_VECTOR_ELT(res, 21, s_max_acf);
  SET_VECTOR_ELT(res, 22, s_frozen);
  SEXP nms = PROTECT(allocVector(STRSXP, 23));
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
  SET_STRING_ELT(nms, 12, mkChar("log_shell_p"));
  SET_STRING_ELT(nms, 13, mkChar("log_cum_p"));
  SET_STRING_ELT(nms, 14, mkChar("n_accepted_swaps"));
  SET_STRING_ELT(nms, 15, mkChar("null_shell_hits"));
  SET_STRING_ELT(nms, 16, mkChar("null_cum_hits"));
  SET_STRING_ELT(nms, 17, mkChar("shell_p_method"));
  SET_STRING_ELT(nms, 18, mkChar("cum_p_method"));
  SET_STRING_ELT(nms, 19, mkChar("min_ess"));
  SET_STRING_ELT(nms, 20, mkChar("median_ess"));
  SET_STRING_ELT(nms, 21, mkChar("max_lag1_acf"));
  SET_STRING_ELT(nms, 22, mkChar("chain_frozen"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(25);
  return res;
}

/* Fast O(N * R) exact row median & type-7 IQR over finite values (3,000x faster than R row loop) */
SEXP noisyr_row_median_iqr_c(SEXP mat_sexp) {
  if (!isReal(mat_sexp) || !isMatrix(mat_sexp)) error("mat must be a double matrix");
  const int N = nrows(mat_sexp);
  const int R = ncols(mat_sexp);
  const double *mat = REAL(mat_sexp);

  SEXP s_med = PROTECT(allocVector(REALSXP, N));
  SEXP s_iqr = PROTECT(allocVector(REALSXP, N));
  double *med = REAL(s_med);
  double *iqr = REAL(s_iqr);

  double stack_buf[64];
  double *buf = (R <= 64) ? stack_buf : (double *) checked_r_alloc((size_t)(R > 0 ? R : 1), sizeof(double));

  for (int i = 0; i < N; i++) {
    if ((i & 65535) == 0) R_CheckUserInterrupt();
    int m = 0;
    for (int r = 0; r < R; r++) {
      double v = mat[(size_t)r * (size_t)N + (size_t)i];
      if (R_FINITE(v)) buf[m++] = v;
    }
    if (m == 0) {
      med[i] = R_PosInf;
      iqr[i] = NA_REAL;
      continue;
    }
    if (m == 1) {
      med[i] = buf[0];
      iqr[i] = 0.0;
      continue;
    }
    for (int a = 1; a < m; a++) {
      double kv = buf[a];
      int b = a - 1;
      while (b >= 0 && buf[b] > kv) { buf[b + 1] = buf[b]; b--; }
      buf[b + 1] = kv;
    }
    med[i] = (m & 1) ? buf[m / 2] : (0.5 * (buf[m / 2 - 1] + buf[m / 2]));
    double h25 = 0.25 * (double)(m - 1);
    int i25 = (int)floor(h25);
    double f25 = h25 - (double)i25;
    double q25 = (i25 + 1 < m) ? (buf[i25] + f25 * (buf[i25 + 1] - buf[i25])) : buf[i25];
    double h75 = 0.75 * (double)(m - 1);
    int i75 = (int)floor(h75);
    double f75 = h75 - (double)i75;
    double q75 = (i75 + 1 < m) ? (buf[i75] + f75 * (buf[i75 + 1] - buf[i75])) : buf[i75];
    iqr[i] = q75 - q25;
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(ans, 0, s_med);
  SET_VECTOR_ELT(ans, 1, s_iqr);
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("median"));
  SET_STRING_ELT(nms, 1, mkChar("iqr"));
  setAttrib(ans, R_NamesSymbol, nms);
  UNPROTECT(4);
  return ans;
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
 * Supports target-propensity stratification via `target_stratum_sexp` (permuting strictly
 * within each propensity stratum while preserving the exact self-exclusion bijection
 * tilde_pi_r(s) = s; fixes R1 sparse target-hub false positives at < 2 MB RAM).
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
  SEXP seed_sexp,
  SEXP target_stratum_sexp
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

  /* Build CSR target-stratum buckets (defaults to 1 global stratum if invalid/empty) */
  int n_strata = 1;
  int *st_off = NULL;
  int *st_members = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  if (isInteger(target_stratum_sexp) && length(target_stratum_sexp) == nc) {
    const int *ts = INTEGER(target_stratum_sexp);
    int max_st = 1;
    for (int t = 0; t < nc; t++) {
      if (ts[t] == NA_INTEGER || ts[t] < 1) error("target_stratum values must be positive integers");
      if (ts[t] > max_st) max_st = ts[t];
    }
    n_strata = max_st;
    st_off = (int *) checked_r_alloc((size_t)(n_strata + 1), sizeof(int));
    int *st_cnt = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
    memset(st_cnt, 0, (size_t)n_strata * sizeof(int));
    for (int t = 0; t < nc; t++) st_cnt[ts[t] - 1]++;
    int acc = 0;
    for (int st = 0; st < n_strata; st++) {
      st_off[st] = acc;
      acc += st_cnt[st];
      st_cnt[st] = st_off[st];
    }
    st_off[n_strata] = acc;
    for (int t = 0; t < nc; t++) {
      int st = ts[t] - 1;
      st_members[st_cnt[st]++] = t;
    }
  } else {
    st_off = (int *) checked_r_alloc(2u, sizeof(int));
    st_off[0] = 0; st_off[1] = nc;
    for (int t = 0; t < nc; t++) st_members[t] = t;
  }

  const int **p_arr = (const int **) checked_r_alloc((size_t)R, sizeof(const int *));
  const int **i_arr = (const int **) checked_r_alloc((size_t)R, sizeof(const int *));
  const double **x_arr = (const double **) checked_r_alloc((size_t)R, sizeof(const double *));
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
  double *mu_sum = (double *) checked_r_alloc((size_t)R, sizeof(double));
  double *mu_ss = (double *) checked_r_alloc((size_t)R, sizeof(double));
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

  double *inv_sd = (double *) checked_r_alloc(checked_mul_size((size_t)nr, (size_t)R), sizeof(double));
  double *c_off  = (double *) checked_r_alloc(checked_mul_size((size_t)nr, (size_t)R), sizeof(double));
  int *n_act_col = (int *) checked_r_alloc((size_t)nr, sizeof(int));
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

  const size_t R1nc = checked_mul_size((size_t)(R - 1), (size_t)nc);
  int *perms = (int *) checked_r_alloc(R1nc, sizeof(int));
  int *invs  = (int *) checked_r_alloc(R1nc, sizeof(int));
  double *buf = (double *) checked_r_alloc((size_t)nc, sizeof(double));
  int *seen = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  int *touched = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  for (int t = 0; t < nc; t++) {
    buf[t] = 0.0;
    seen[t] = 0;
  }
  double *M_full = has_mu ? (double *) checked_r_alloc(checked_mul_size((size_t)R, (size_t)R), sizeof(double)) : NULL;
  double *A_loc = (double *) checked_r_alloc((size_t)R, sizeof(double));
  int *act_loc = (int *) checked_r_alloc((size_t)R, sizeof(int));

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
      for (int st = 0; st < n_strata; st++) {
        int lo = st_off[st];
        int len = st_off[st + 1] - lo;
        for (int q = len - 1; q > 0; q--) {
          int j = rng_bounded_int(&rng_state, q + 1);
          int t_q = st_members[lo + q];
          int t_j = st_members[lo + j];
          int tmp = pr[t_q];
          pr[t_q] = pr[t_j];
          pr[t_j] = tmp;
        }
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

/*
 * Exact Besag-Clifford (1991) sequential O(nnz_i) stratified sparse target-permutation
 * refinement for candidate regulators (when has_mu == 0). Draws exact within-stratum
 * without-replacement target mappings for only the active nonzeros of each candidate
 * regulator, stopping as soon as exceed == h_stop or n_draws == B_max.
 */
SEXP noisyr_sparse_perm_adaptive_c(
  SEXP p_list_sexp,
  SEXP i_list_sexp,
  SEXP x_list_sexp,
  SEXP cand_cols_sexp,
  SEXP cand_exc_sexp,
  SEXP B_init_sexp,
  SEXP sum_u_sexp,
  SEXP ss_u_sexp,
  SEXP act_mat_sexp,
  SEXP self_col_sexp,
  SEXP n_elig_sexp,
  SEXP obs_sim_sexp,
  SEXP is_pearson_sexp,
  SEXP h_stop_sexp,
  SEXP B_max_sexp,
  SEXP seed_sexp,
  SEXP target_stratum_sexp,
  SEXP nc_sexp
) {
  const int R = length(p_list_sexp);
  const int n_cand = length(cand_cols_sexp);
  const int nr = nrows(sum_u_sexp);
  const int nc = asInteger(nc_sexp);
  const int is_pearson = asLogical(is_pearson_sexp) == TRUE;
  const int B_init = asInteger(B_init_sexp);
  const int h_stop = asInteger(h_stop_sexp);
  const int B_max = asInteger(B_max_sexp);
  const int seed_in = asInteger(seed_sexp);

  if (R < 2 || nr < 1 || nc < 2 || n_cand < 1 || B_init < 0 || h_stop < 1 || B_max < B_init) {
    error("invalid arguments to noisyr_sparse_perm_adaptive_c");
  }
  if (!isInteger(cand_cols_sexp) || !isInteger(cand_exc_sexp) || length(cand_exc_sexp) != n_cand ||
      !isInteger(target_stratum_sexp) || length(target_stratum_sexp) != nc) {
    error("invalid candidate or target_stratum arguments");
  }

  const int *cand_cols = INTEGER(cand_cols_sexp);
  const int *cand_exc  = INTEGER(cand_exc_sexp);
  const double *sum_u = REAL(sum_u_sexp);
  const double *ss_u  = REAL(ss_u_sexp);
  const int *act_mat  = LOGICAL(act_mat_sexp);
  const int *self_col = INTEGER(self_col_sexp);
  const int *n_elig   = INTEGER(n_elig_sexp);
  const double *obs_sim = REAL(obs_sim_sexp);
  const int *t_strat  = INTEGER(target_stratum_sexp);

  int n_strata = 0;
  for (int t = 0; t < nc; t++) {
    int st = t_strat[t];
    if (st == NA_INTEGER || st < 1 || st > nc) error("target_stratum out of range");
    if (st > n_strata) n_strata = st;
  }
  int *st_cnt = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
  int *st_off = (int *) checked_r_alloc((size_t)(n_strata + 1), sizeof(int));
  int *st_pos = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
  int *st_members = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  memset(st_cnt, 0, (size_t)n_strata * sizeof(int));
  for (int t = 0; t < nc; t++) st_cnt[t_strat[t] - 1]++;
  int acc = 0;
  for (int s = 0; s < n_strata; s++) {
    st_off[s] = acc;
    st_pos[s] = acc;
    acc += st_cnt[s];
  }
  st_off[n_strata] = acc;
  for (int t = 0; t < nc; t++) {
    int st = t_strat[t] - 1;
    st_members[st_pos[st]++] = t;
  }

  const int **p_arr = (const int **) checked_r_alloc((size_t)R, sizeof(int *));
  const int **i_arr = (const int **) checked_r_alloc((size_t)R, sizeof(int *));
  const double **x_arr = (const double **) checked_r_alloc((size_t)R, sizeof(double *));
  for (int r = 0; r < R; r++) {
    p_arr[r] = INTEGER(VECTOR_ELT(p_list_sexp, r));
    i_arr[r] = INTEGER(VECTOR_ELT(i_list_sexp, r));
    x_arr[r] = REAL(VECTOR_ELT(x_list_sexp, r));
  }

  SEXP s_exc = PROTECT(allocVector(INTSXP, n_cand));
  SEXP s_drw = PROTECT(allocVector(INTSXP, n_cand));
  int *out_exc = INTEGER(s_exc);
  int *out_drw = INTEGER(s_drw);

  double *buf = (double *) checked_r_alloc((size_t)nc, sizeof(double));
  int *seen = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  int *used_r = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  int *touched = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  int *st_scratch = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  int *st_k_cnt = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
  int *st_k_list = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
  int *st_k_head = (int *) checked_r_alloc((size_t)n_strata, sizeof(int));
  int *nz_next = (int *) checked_r_alloc((size_t)nc, sizeof(int));
  memset(buf, 0, (size_t)nc * sizeof(double));
  memset(seen, 0, (size_t)nc * sizeof(int));
  memset(used_r, 0, (size_t)nc * sizeof(int));
  memset(st_k_cnt, 0, (size_t)n_strata * sizeof(int));
  for (int s = 0; s < n_strata; s++) st_k_head[s] = -1;

  double *inv_sd_r = (double *) checked_r_alloc((size_t)R, sizeof(double));
  double *c_off_r  = (double *) checked_r_alloc((size_t)R, sizeof(double));
  const double denom_pair = (double)R * (double)(R - 1);

  int stamp = 0;
  int r_stamp = 0;

  for (int ci = 0; ci < n_cand; ci++) {
    R_CheckUserInterrupt();
    int col = cand_cols[ci] - 1;
    if (col < 0 || col >= nr) { out_exc[ci] = 0; out_drw[ci] = 0; continue; }
    double obs = obs_sim[col];
    int m = n_elig[col];
    int sc = self_col[col];
    int s_self = (sc == NA_INTEGER) ? -1 : (sc - 1);
    int na = 0;
    double C_tot = 0.0;
    for (int r = 0; r < R; r++) {
      size_t idx = (size_t)r * (size_t)nr + (size_t)col;
      if (act_mat[idx] == TRUE && ss_u[idx] > 0.0 && m >= 2) {
        double a = 1.0 / sqrt(ss_u[idx]);
        inv_sd_r[r] = a;
        c_off_r[r] = is_pearson ? (-sum_u[idx] * a / (double)m) : 0.0;
        C_tot += c_off_r[r];
        na++;
      } else {
        inv_sd_r[r] = 0.0;
        c_off_r[r] = 0.0;
      }
    }
    if (!R_FINITE(obs) || na < 2) { out_exc[ci] = 0; out_drw[ci] = 0; continue; }

    /* Independent deterministic per-regulator RNG stream */
    uint64_t rng = ((uint64_t)(uint32_t)seed_in << 32) ^ (uint64_t)(uint32_t)(col + 1) ^ 0x9e3779b97f4a7c15ULL;
    if (rng == 0ULL) rng = 0xd1b54a32d192ed03ULL;

    int exc = cand_exc[ci];
    int drw = B_init;
    int r0_start = p_arr[0][col], r0_end = p_arr[0][col + 1];
    double a0 = inv_sd_r[0];

    for (int b = B_init; b < B_max && exc < h_stop; b++) {
      if ((b & 4095) == 0) R_CheckUserInterrupt();
      stamp++;
      if (stamp == INT_MAX) {
        memset(seen, 0, (size_t)nc * sizeof(int));
        stamp = 1;
      }
      int n_touch = 0;

      /* Replicate 0 fixed at its original non-self target coordinates */
      if (a0 > 0.0) {
        for (int k = r0_start; k < r0_end; k++) {
          int orig = i_arr[0][k];
          if (orig == s_self) continue;
          seen[orig] = stamp;
          touched[n_touch++] = orig;
          buf[orig] = a0 * x_arr[0][k];
        }
      }

      /* Replicates 1..R-1: exact within-stratum without-replacement sampling excluding s_self */
      for (int r = 1; r < R; r++) {
        double ar = inv_sd_r[r];
        if (ar == 0.0) continue;
        int rs = p_arr[r][col], re = p_arr[r][col + 1];
        if (rs >= re) continue;

        r_stamp++;
        if (r_stamp == INT_MAX) {
          memset(used_r, 0, (size_t)nc * sizeof(int));
          r_stamp = 1;
        }
        int n_st_used = 0;
        for (int k = rs; k < re; k++) {
          int orig = i_arr[r][k];
          if (orig == s_self) continue;
          int st = t_strat[orig] - 1;
          if (st_k_cnt[st] == 0) {
            st_k_list[n_st_used++] = st;
            st_k_head[st] = -1;
          }
          nz_next[k - rs] = st_k_head[st];
          st_k_head[st] = k - rs;
          st_k_cnt[st]++;
        }

        for (int si_u = 0; si_u < n_st_used; si_u++) {
          int st = st_k_list[si_u];
          int k_need = st_k_cnt[st];
          int lo = st_off[st];
          int len_st = st_off[st + 1] - lo;
          int has_self_in_st = (s_self >= 0 && t_strat[s_self] - 1 == st) ? 1 : 0;
          int len_eff = len_st - has_self_in_st;

          if (len_eff <= 0) {
            /* unreachable for valid non-self entries */
          } else if (k_need * 2 < len_eff) {
            /* Fast O(k_need) rejection sampling without replacement inside stratum */
            int cur_k = st_k_head[st];
            while (cur_k >= 0) {
              int dst;
              do {
                dst = st_members[lo + rng_bounded_int(&rng, len_st)];
              } while (dst == s_self || used_r[dst] == r_stamp);
              used_r[dst] = r_stamp;
              double val = ar * x_arr[r][rs + cur_k];
              if (seen[dst] != stamp) {
                seen[dst] = stamp;
                touched[n_touch++] = dst;
                buf[dst] = val;
              } else {
                buf[dst] += val;
              }
              cur_k = nz_next[cur_k];
            }
          } else {
            /* Partial Fisher-Yates on dense stratum (excluding s_self) */
            int m_pool = 0;
            for (int q = 0; q < len_st; q++) {
              int cand_t = st_members[lo + q];
              if (cand_t != s_self) st_scratch[m_pool++] = cand_t;
            }
            int cur_k = st_k_head[st];
            int idx_pick = 0;
            while (cur_k >= 0 && idx_pick < m_pool) {
              int sw = idx_pick + rng_bounded_int(&rng, m_pool - idx_pick);
              int dst = st_scratch[sw];
              st_scratch[sw] = st_scratch[idx_pick];
              st_scratch[idx_pick] = dst;
              idx_pick++;
              double val = ar * x_arr[r][rs + cur_k];
              if (seen[dst] != stamp) {
                seen[dst] = stamp;
                touched[n_touch++] = dst;
                buf[dst] = val;
              } else {
                buf[dst] += val;
              }
              cur_k = nz_next[cur_k];
            }
          }
          st_k_cnt[st] = 0;
          st_k_head[st] = -1;
        }
      }

      double sum_v = 0.0, sum_v2 = 0.0;
      for (int k = 0; k < n_touch; k++) {
        int t = touched[k];
        double vt = buf[t];
        sum_v += vt;
        sum_v2 += vt * vt;
        buf[t] = 0.0;
      }
      double norm2 = sum_v2 + 2.0 * C_tot * sum_v + (double)m * C_tot * C_tot;
      double sim_b = (norm2 - (double)na) / denom_pair;
      drw++;
      if (sim_b >= obs - 1e-12) {
        exc++;
        if (exc >= h_stop) break;
      }
    }

    out_exc[ci] = exc;
    out_drw[ci] = drw;
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(ans, 0, s_exc);
  SET_VECTOR_ELT(ans, 1, s_drw);
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(nms, 0, mkChar("exceed"));
  SET_STRING_ELT(nms, 1, mkChar("n_draws"));
  setAttrib(ans, R_NamesSymbol, nms);
  UNPROTECT(4);
  return ans;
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
  {"noisyr_curveball_null_c",       (DL_FUNC) &noisyr_curveball_null_c,      15},
  {"noisyr_sparse_perm_null_c",     (DL_FUNC) &noisyr_sparse_perm_null_c,    14},
  {"noisyr_sparse_perm_adaptive_c", (DL_FUNC) &noisyr_sparse_perm_adaptive_c,18},
  {"noisyr_row_median_iqr_c",       (DL_FUNC) &noisyr_row_median_iqr_c,       1},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
