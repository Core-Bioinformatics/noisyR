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

/* Precomputed exact log-factorial table for N <= 4096 (150x faster dhyper_log_safe) */
static double noisyr_lfact_tbl[4097];
static int noisyr_lfact_ready = 0;

static inline void ensure_lfact_tbl(void) {
  if (!noisyr_lfact_ready) {
    noisyr_lfact_tbl[0] = 0.0;
    for (int i = 1; i <= 4096; i++) {
      noisyr_lfact_tbl[i] = lgamma((double)i + 1.0);
    }
    noisyr_lfact_ready = 1;
  }
}

/* Cancellation-free exact log hypergeometric PMF: O(1) table lookup for N <= 4096,
 * exact falling-factorial log1p ratios for N > 1e9, R dhyper otherwise. */
static double dhyper_log_safe(double x, double M, double N_blk, double n_draw) {
  if (!R_FINITE(x) || !R_FINITE(M) || !R_FINITE(N_blk) || !R_FINITE(n_draw)) return R_NegInf;
  double N = M + N_blk;
  if (x < 0.0 || x > n_draw || x > M || (n_draw - x) > N_blk) return R_NegInf;
  if (n_draw <= 0.0) return (x == 0.0) ? 0.0 : R_NegInf;
  if (N <= 4096.0) {
    ensure_lfact_tbl();
    int xi  = (int)llround(x);
    int Mi  = (int)llround(M);
    int Nbi = (int)llround(N_blk);
    int ki  = (int)llround(n_draw);
    int Ni  = Mi + Nbi;
    if (xi < 0 || xi > ki || xi > Mi || (ki - xi) > Nbi || Ni > 4096) return R_NegInf;
    double lp = (noisyr_lfact_tbl[Mi]  - noisyr_lfact_tbl[xi]      - noisyr_lfact_tbl[Mi - xi]) +
                (noisyr_lfact_tbl[Nbi] - noisyr_lfact_tbl[ki - xi] - noisyr_lfact_tbl[Nbi - (ki - xi)]) -
                (noisyr_lfact_tbl[Ni]  - noisyr_lfact_tbl[ki]      - noisyr_lfact_tbl[Ni - ki]);
    return (lp > 0.0) ? 0.0 : lp;
  }
  /* Exploit exact hypergeometric symmetry P(H=x; M, N-M, n_draw) == P(H=x; n_draw, N-n_draw, M) */
  if (M < n_draw) {
    double tmp = M; M = n_draw; n_draw = tmp;
    N_blk = N - M;
  }
  if (N > 1e9 && n_draw <= 65536.0) {
    int64_t xi = (int64_t)llround(x);
    int64_t ki = (int64_t)llround(n_draw);
    if (xi < 0 || xi > ki) return R_NegInf;
    double lp = lchoose(n_draw, x);
    for (int64_t j = 0; j < xi; j++) {
      double num = M - (double)j;
      double den = N - (double)j;
      if (num <= 0.0 || den <= 0.0) return R_NegInf;
      lp += log(num / den);
    }
    int64_t rem = ki - xi;
    double m_minus_x = M - (double)xi;
    for (int64_t j = 0; j < rem; j++) {
      double den = N - (double)(xi + j);
      if (den <= 0.0 || m_minus_x >= den) return R_NegInf;
      lp += log1p(-m_minus_x / den);
    }
    if (!R_FINITE(lp)) return R_NegInf;
    return (lp > 0.0) ? 0.0 : lp;
  }
  double lp = dhyper(x, M, N_blk, n_draw, 1);
  if (!R_FINITE(lp)) return R_NegInf;
  return (lp > 0.0) ? 0.0 : lp;
}

/* Cancellation-free exact upper tail log P(H >= x_min) matching dhyper_log_safe at N > 1e9
 * using symmetry min(M, n_draw) so arbitrary draw sizes with small M (e.g. k=4097, M=1, N=5e15)
 * stay exact with zero discontinuity. */
static double phyper_upper_log_safe(double x_minus_1, double M, double N_blk, double n_draw) {
  double N = M + N_blk;
  if (N <= 0.0 || n_draw <= 0.0) return (x_minus_1 < 0.0) ? 0.0 : R_NegInf;
  if (M < n_draw) {
    double tmp = M; M = n_draw; n_draw = tmp;
    N_blk = N - M;
  }
  int64_t h_min = (int64_t)llround(fmax(0.0, n_draw - N_blk));
  int64_t h_max = (int64_t)llround(fmin(n_draw, M));
  int64_t x_req = (int64_t)llround(floor(x_minus_1)) + 1LL;
  if (x_req <= h_min) return 0.0;
  if (x_req > h_max) return R_NegInf;
  if (N > 1e9 && n_draw <= 65536.0) {
    int64_t mode = (int64_t)floor((n_draw + 1.0) * (M + 1.0) / (N + 2.0));
    int64_t start = mode;
    if (start < x_req) start = x_req;
    if (start > h_max) start = h_max;
    double lp_s = dhyper_log_safe((double)start, M, N_blk, n_draw);
    if (lp_s == R_NegInf) return R_NegInf;
    double tot = lp_s;
    double cur = lp_s;
    for (int64_t h = start; h < h_max; h++) {
      double num = (M - (double)h) * (n_draw - (double)h);
      double den = ((double)h + 1.0) * (N_blk - n_draw + (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      cur += log(num / den);
      tot = log_add(tot, cur);
      if (cur < tot - 45.0) break;
    }
    cur = lp_s;
    for (int64_t h = start; h > x_req; h--) {
      double num = (double)h * (N_blk - n_draw + (double)h);
      double den = (M - (double)h + 1.0) * (n_draw - (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      cur += log(num / den);
      tot = log_add(tot, cur);
      if (cur < tot - 45.0) break;
    }
    return (tot > 0.0) ? 0.0 : tot;
  }
  double lp = phyper(x_minus_1, M, N_blk, n_draw, 0, 1);
  if (ISNAN(lp)) return R_NegInf;
  return (lp > 0.0) ? 0.0 : lp;
}

/* Fill lpmf[0..hi-lo] with log P(X = lo + i) for X ~ Hypergeom(M, N_blk, n_draw).
 * Returns mode index clamped to [lo, hi]. Uses O(1) log-ratio recurrence from mode. */
static int64_t fill_hyper_lpmf(double M, double N_blk, double n_draw, int64_t lo, int64_t hi, double *lpmf) {
  if (lo > hi) return lo;
  int64_t mode = (int64_t)floor((n_draw + 1.0) * (M + 1.0) / (M + N_blk + 2.0));
  if (mode < lo) mode = lo;
  if (mode > hi) mode = hi;
  double anchor = dhyper_log_safe((double)mode, M, N_blk, n_draw);
  lpmf[mode - lo] = anchor;
  for (int64_t h = mode; h < hi; h++) {
    double num = (M - (double)h) * (n_draw - (double)h);
    double den = ((double)h + 1.0) * (N_blk - n_draw + (double)h + 1.0);
    if (lpmf[h - lo] == R_NegInf || num <= 0.0 || den <= 0.0) {
      for (int64_t h2 = h + 1; h2 <= hi; h2++) lpmf[h2 - lo] = R_NegInf;
      break;
    }
    lpmf[h + 1 - lo] = lpmf[h - lo] + log(num / den);
  }
  for (int64_t h = mode; h > lo; h--) {
    double num = (double)h * (N_blk - n_draw + (double)h);
    double den = (M - (double)h + 1.0) * (n_draw - (double)h + 1.0);
    if (lpmf[h - lo] == R_NegInf || num <= 0.0 || den <= 0.0) {
      for (int64_t h2 = h - 1; h2 >= lo; h2--) lpmf[h2 - lo] = R_NegInf;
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
  if (t == 0.0) {
    double N = M + N0;
    *K_out = 0.0;
    if (N <= 0.0 || draw <= 0.0) { *Kp_out = 0.0; *Kpp_out = 0.0; return; }
    double p = M / N;
    *Kp_out = draw * p;
    double v = (N > 1.0) ? (draw * p * (1.0 - p) * (N - draw) / (N - 1.0)) : 0.0;
    *Kpp_out = (v > 0.0 && R_FINITE(v)) ? v : 0.0;
    return;
  }
  int64_t h_min = (int64_t)llround(fmax(0.0, draw - N0));
  int64_t h_max = (int64_t)llround(fmin(draw, M));
  if (h_max <= h_min) {
    *K_out = t * (double)h_min;
    *Kp_out = (double)h_min;
    *Kpp_out = 0.0;
    return;
  }
  if (h_max - h_min == 1LL) {
    double lp0 = dhyper_log_safe((double)h_min, M, N0, draw);
    double lp1 = dhyper_log_safe((double)h_max, M, N0, draw);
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

  /* Exact tilted mode h_star in [h_min, h_max]: closed-form quadratic O(1) root +
   * exact integer verification on fast_exp path; 64-bit bisection on extreme-t fallback. */
  const int fast_exp = (fabs(t) <= 64.0 && M <= 1e100 && N0 <= 1e100 && draw <= 1e100);
  const double et = fast_exp ? exp(t) : 0.0;
  const double inv_et = fast_exp ? (1.0 / et) : 0.0;

  int64_t h_star;
  if (fast_exp) {
    double a = et - 1.0;
    double neg_b = et * (M + draw) + (N0 - draw + 2.0);
    double c = et * M * draw - (N0 - draw + 1.0);
    double disc = neg_b * neg_b - 4.0 * a * c;
    double denom = neg_b + sqrt((disc > 0.0) ? disc : 0.0);
    double r = (denom > 0.0) ? (2.0 * c / denom) : (double)h_min;
    if (!R_FINITE(r)) r = (double)h_min;
    h_star = (int64_t)ceil(r);
    if (h_star < h_min) h_star = h_min;
    if (h_star > h_max) h_star = h_max;
    while (h_star < h_max) {
      double num = (M - (double)h_star) * (draw - (double)h_star);
      double den = ((double)h_star + 1.0) * (N0 - draw + (double)h_star + 1.0);
      if (num > 0.0 && den > 0.0 && (num * et) > den) h_star++; else break;
    }
    while (h_star > h_min) {
      int64_t hm1 = h_star - 1LL;
      double num = (M - (double)hm1) * (draw - (double)hm1);
      double den = ((double)hm1 + 1.0) * (N0 - draw + (double)hm1 + 1.0);
      if (!(num > 0.0 && den > 0.0 && (num * et) > den)) h_star--; else break;
    }
  } else {
    int64_t lo = h_min, hi = h_max;
    while (lo < hi) {
      int64_t mid = lo + (hi - lo) / 2LL;
      double num = (M - (double)mid) * (draw - (double)mid);
      double den = ((double)mid + 1.0) * (N0 - draw + (double)mid + 1.0);
      if (num > 0.0 && den > 0.0 && (log(num / den) + t) > 0.0) {
        lo = mid + 1LL;
      } else {
        hi = mid;
      }
    }
    h_star = lo;
  }
  double lp_star = dhyper_log_safe((double)h_star, M, N0, draw) + t * (double)h_star;
  double Z = 1.0, m1 = 0.0, m2 = 0.0;

  if (fast_exp) {
    double w = 1.0;
    for (int64_t h = h_star; h < h_max; h++) {
      double num = (M - (double)h) * (draw - (double)h);
      double den = ((double)h + 1.0) * (N0 - draw + (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      w *= (num * et) / den;
      if (w < 1e-18) break;
      double d = (double)(h + 1LL - h_star);
      Z += w;
      m1 += w * d;
      m2 += w * d * d;
    }

    w = 1.0;
    for (int64_t h = h_star; h > h_min; h--) {
      double num = (double)h * (N0 - draw + (double)h);
      double den = (M - (double)h + 1.0) * (draw - (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      w *= (num * inv_et) / den;
      if (w < 1e-18) break;
      double d = (double)(h - 1LL - h_star);
      Z += w;
      m1 += w * d;
      m2 += w * d * d;
    }
  } else {
    double rel = 0.0;
    for (int64_t h = h_star; h < h_max; h++) {
      double num = (M - (double)h) * (draw - (double)h);
      double den = ((double)h + 1.0) * (N0 - draw + (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      rel += log(num / den) + t;
      if (rel < -42.0) break;
      double w = exp(rel);
      double d = (double)(h + 1LL - h_star);
      Z += w;
      m1 += w * d;
      m2 += w * d * d;
    }

    rel = 0.0;
    for (int64_t h = h_star; h > h_min; h--) {
      double num = (double)h * (N0 - draw + (double)h);
      double den = (M - (double)h + 1.0) * (draw - (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      rel += log(num / den) - t;
      if (rel < -42.0) break;
      double w = exp(rel);
      double d = (double)(h - 1LL - h_star);
      Z += w;
      m1 += w * d;
      m2 += w * d * d;
    }
  }

  double mu_off = m1 / Z;
  double v = m2 / Z - mu_off * mu_off;
  *K_out = lp_star + log(Z);
  *Kp_out = (double)h_star + mu_off;
  *Kpp_out = (v > 0.0) ? v : 0.0;
}

/* Exact check: does signed H = H_+ + H_- live on a spacing-2 lattice?
 * True iff every stratum item is colored in BOTH draws (M0 == 0 && a_ref + b_ref == N),
 * in which case H = a_ref + Mn - 2*U has exact lattice spacing h = 2. */
static inline int signed_is_even_lattice(double Mp, double Mn, double N, double a_ref, double b_ref) {
  if (a_ref <= 0.0 || b_ref <= 0.0) return 0;
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  return (fabs(N - Mp - Mn) <= 0.5) && (fabs(N - a_ref - b_ref) <= 0.5);
}

/* Exact U-conditioned CGF for signed H = H_+ + H_- given precomputed lp_u */
static inline void signed_cgf_u_eval_lp(
  int64_t u, double lp_u, double Mp, double Mn, double M0, double rem_after_a,
  double a_ref, double b_ref, double t,
  double *logM_out, double *mu_out, double *var_out
) {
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

static void signed_cgf_u_eval(
  int64_t u, double Mp, double Mn, double N, double M0, double rem_after_a,
  double a_ref, double b_ref, double t,
  double *logM_out, double *mu_out, double *var_out
) {
  double lp_u = dhyper_log_safe((double)u, Mn, fmax(0.0, N - Mn), a_ref);
  signed_cgf_u_eval_lp(u, lp_u, Mp, Mn, M0, rem_after_a, a_ref, b_ref, t, logM_out, mu_out, var_out);
}

static void signed_cgf_t(
  double Mp, double Mn, double N, double a_ref, double b_ref, double t,
  double *K_out, double *Kp_out, double *Kpp_out
) {
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  if (a_ref <= 0.0 && b_ref <= 0.0) { *K_out = 0.0; *Kp_out = 0.0; *Kpp_out = 0.0; return; }
  if (a_ref <= 0.0) { hyper_cgf_t(Mn, fmax(0.0, N - Mn), b_ref, t, K_out, Kp_out, Kpp_out); return; }
  if (b_ref <= 0.0) { hyper_cgf_t(Mp, fmax(0.0, N - Mp), a_ref, t, K_out, Kp_out, Kpp_out); return; }

  if (t == 0.0) {
    *K_out = 0.0;
    if (N <= 0.0) { *Kp_out = 0.0; *Kpp_out = 0.0; return; }
    double pp = Mp / N, pm = Mn / N;
    *Kp_out = a_ref * pp + b_ref * pm;
    if (N > 1.0) {
      double num = a_ref * (N - a_ref) * pp * (1.0 - pp) +
                   b_ref * (N - b_ref) * pm * (1.0 - pm) +
                   2.0 * a_ref * b_ref * pp * pm;
      double v = num / (N - 1.0);
      *Kpp_out = (v > 0.0 && R_FINITE(v)) ? v : 0.0;
    } else {
      *Kpp_out = 0.0;
    }
    return;
  }

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  /* Exact O(sqrt(a)) fast path when M0 == 0 and a_ref + b_ref == N: H = a_ref + Mn - 2*U */
  if (signed_is_even_lattice(Mp, Mn, N, a_ref, b_ref)) {
    double ku = 0.0, kup = 0.0, kupp = 0.0;
    hyper_cgf_t(Mn, fmax(0.0, N - Mn), a_ref, -2.0 * t, &ku, &kup, &kupp);
    double c0 = a_ref + Mn;
    *K_out = c0 * t + ku;
    *Kp_out = c0 - 2.0 * kup;
    *Kpp_out = 4.0 * kupp;
    return;
  }

  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  double N_minus_Mn = fmax(0.0, N - Mn);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - N_minus_Mn));
  int64_t u_max = (int64_t)llround(fmin(a_ref, Mn));
  if (u_min > u_max) { *K_out = 0.0; *Kp_out = 0.0; *Kpp_out = 0.0; return; }

  int64_t u_star;
  if (u_max - u_min > 8LL) {
    int64_t lo = u_min, hi = u_max;
    while (lo < hi) {
      int64_t mid = lo + (hi - lo) / 2LL;
      double lm0, mu0, v0, lm1, mu1, v1;
      signed_cgf_u_eval(mid, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm0, &mu0, &v0);
      signed_cgf_u_eval(mid + 1LL, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm1, &mu1, &v1);
      if (lm1 > lm0) lo = mid + 1LL; else hi = mid;
    }
    u_star = lo;
  } else {
    u_star = (int64_t)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
    if (u_star < u_min) u_star = u_min;
    if (u_star > u_max) u_star = u_max;
  }

  double lp_u_star = dhyper_log_safe((double)u_star, Mn, N_minus_Mn, a_ref);
  double peak, mu_ref, v_ref;
  signed_cgf_u_eval_lp(u_star, lp_u_star, Mp, Mn, M0, rem_after_a, a_ref, b_ref, t, &peak, &mu_ref, &v_ref);
  double Z = 1.0, m1 = 0.0, m2 = 0.0, vsum = v_ref;

  for (int dir = 0; dir < 2; dir++) {
    int64_t u = u_star;
    double lp_u = lp_u_star;
    double prev_lm = peak;
    while (1) {
      if (dir == 0) {
        if (u >= u_max) break;
        double num = (Mn - (double)u) * (a_ref - (double)u);
        double den = ((double)u + 1.0) * (N_minus_Mn - a_ref + (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0 || !R_FINITE(lp_u)) break;
        lp_u += log(num / den);
        u++;
      } else {
        if (u <= u_min) break;
        double num = (double)u * (N_minus_Mn - a_ref + (double)u);
        double den = (Mn - (double)u + 1.0) * (a_ref - (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0 || !R_FINITE(lp_u)) break;
        lp_u += log(num / den);
        u--;
      }
      double lm, mu_u, var_u;
      signed_cgf_u_eval_lp(u, lp_u, Mp, Mn, M0, rem_after_a, a_ref, b_ref, t, &lm, &mu_u, &var_u);
      if (lm != R_NegInf) {
        if (lm > peak) {
          double sc = exp(peak - lm);
          Z *= sc; m1 *= sc; m2 *= sc; vsum *= sc;
          peak = lm;
        }
        double rel = lm - peak;
        if (lm <= prev_lm && rel < -42.0) break;
        prev_lm = lm;
        if (rel >= -700.0) {
          double w = exp(rel);
          double dm = mu_u - mu_ref;
          Z += w;
          m1 += w * dm;
          m2 += w * dm * dm;
          vsum += w * var_u;
        }
      }
    }
  }

  double mu_off = m1 / Z;
  double v = (vsum / Z) + (m2 / Z - mu_off * mu_off);
  *K_out = peak + log(Z);
  *Kp_out = mu_ref + mu_off;
  *Kpp_out = (v > 0.0) ? v : 0.0;
}

/* Exact parity-resolved CGF structs for universal Parity-Split h = 2 Butler CC1 saddlepoint */
typedef struct {
  double K;
  double p_ev, p_od;
  double mu_ev, mu_od;
  double v_ev, v_od;
} HyperParityDecomp;

typedef struct {
  double K, Kp, Kpp;
  double rho, rhop, rhopp;
  double q;
  int sgn;
} ParityCgf;

static inline void parity_cgf_from_decomp(
  double K_val, double p_ev, double p_od,
  double mu_ev, double mu_od, double v_ev, double v_od,
  ParityCgf *out
) {
  out->K = K_val;
  out->Kp = p_ev * mu_ev + p_od * mu_od;
  double dmu = (p_ev > 0.0 && p_od > 0.0) ? (mu_ev - mu_od) : 0.0;
  double v_tot = p_ev * v_ev + p_od * v_od + p_ev * p_od * dmu * dmu;
  out->Kpp = (v_tot > 0.0 && R_FINITE(v_tot)) ? v_tot : 0.0;
  double rho = p_ev - p_od;
  out->rho = rho;
  out->sgn = (p_ev >= p_od) ? 1 : -1;
  out->q   = 2.0 * ((p_ev >= p_od) ? p_od : p_ev);
  if (p_ev > 0.0 && p_od > 0.0) {
    double fac = 2.0 * p_ev * p_od;
    out->rhop = fac * dmu;
    out->rhopp = fac * ((v_ev - v_od) - rho * dmu * dmu);
  } else {
    out->rhop = 0.0;
    out->rhopp = 0.0;
  }
}

static inline void parity_cgf_accum(ParityCgf *tot, const ParityCgf *add) {
  tot->K   += add->K;
  tot->Kp  += add->Kp;
  tot->Kpp += add->Kpp;
  double nR   = tot->rho   * add->rho;
  double nRp  = tot->rhop  * add->rho + tot->rho * add->rhop;
  double nRpp = tot->rhopp * add->rho + 2.0 * tot->rhop * add->rhop + tot->rho * add->rhopp;
  if (fabs(nR) < 1e-250 && fabs(nRp) < 1e-250 && fabs(nRpp) < 1e-250) {
    tot->rho = 0.0; tot->rhop = 0.0; tot->rhopp = 0.0;
  } else {
    tot->rho = nR; tot->rhop = nRp; tot->rhopp = nRpp;
  }
  tot->sgn *= add->sgn;
  tot->q    = tot->q + add->q * (1.0 - tot->q);
}

static inline int parity_cgf_extract(
  const ParityCgf *tot, int par, double log_D0,
  double *K_p, double *Kp_p, double *Kpp_p
) {
  int s_int = (par == 0) ? 1 : -1;
  double D = (s_int * tot->sgn > 0) ? (2.0 - tot->q) : tot->q;
  if (!(D > 1e-300) || !R_FINITE(D)) return 0;
  double invD = (double)s_int / D;
  double d1 = tot->rhop * invD;
  *K_p = tot->K + log(D) - log_D0;
  *Kp_p = tot->Kp + d1;
  double v = tot->Kpp + tot->rhopp * invD - d1 * d1;
  *Kpp_p = (v > 0.0 && R_FINITE(v)) ? v : 0.0;
  return 1;
}

static void hyper_cgf_parity_decomp_t(
  double M, double N0, double draw, double t,
  HyperParityDecomp *out
) {
  int64_t h_min = (int64_t)llround(fmax(0.0, draw - N0));
  int64_t h_max = (int64_t)llround(fmin(draw, M));
  if (h_max <= h_min) {
    out->K = t * (double)h_min;
    if ((h_min & 1LL) == 0LL) {
      out->p_ev = 1.0; out->p_od = 0.0;
      out->mu_ev = (double)h_min; out->mu_od = 0.0;
    } else {
      out->p_ev = 0.0; out->p_od = 1.0;
      out->mu_ev = 0.0; out->mu_od = (double)h_min;
    }
    out->v_ev = 0.0; out->v_od = 0.0;
    return;
  }
  if (h_max - h_min == 1LL) {
    double lp0 = dhyper_log_safe((double)h_min, M, N0, draw);
    double lp1 = dhyper_log_safe((double)h_max, M, N0, draw);
    double a0 = lp0 + t * (double)h_min;
    double a1 = lp1 + t * (double)h_max;
    double mx = (a0 > a1) ? a0 : a1;
    double w0 = exp(a0 - mx);
    double w1 = exp(a1 - mx);
    double Z = w0 + w1;
    double p0 = w0 / Z, p1 = w1 / Z;
    out->K = mx + log(Z);
    if ((h_min & 1LL) == 0LL) {
      out->p_ev = p0; out->p_od = p1;
      out->mu_ev = (double)h_min; out->mu_od = (double)h_max;
    } else {
      out->p_ev = p1; out->p_od = p0;
      out->mu_ev = (double)h_max; out->mu_od = (double)h_min;
    }
    out->v_ev = 0.0; out->v_od = 0.0;
    return;
  }

  const int fast_exp = (fabs(t) <= 64.0 && M <= 1e100 && N0 <= 1e100 && draw <= 1e100);
  const double et = fast_exp ? exp(t) : 0.0;
  const double inv_et = fast_exp ? (1.0 / et) : 0.0;

  int64_t h_star;
  if (fast_exp) {
    double a = et - 1.0;
    double neg_b = et * (M + draw) + (N0 - draw + 2.0);
    double c = et * M * draw - (N0 - draw + 1.0);
    double disc = neg_b * neg_b - 4.0 * a * c;
    double denom = neg_b + sqrt((disc > 0.0) ? disc : 0.0);
    double r = (denom > 0.0) ? (2.0 * c / denom) : (double)h_min;
    if (!R_FINITE(r)) r = (double)h_min;
    h_star = (int64_t)ceil(r);
    if (h_star < h_min) h_star = h_min;
    if (h_star > h_max) h_star = h_max;
    while (h_star < h_max) {
      double num = (M - (double)h_star) * (draw - (double)h_star);
      double den = ((double)h_star + 1.0) * (N0 - draw + (double)h_star + 1.0);
      if (num > 0.0 && den > 0.0 && (num * et) > den) h_star++; else break;
    }
    while (h_star > h_min) {
      int64_t hm1 = h_star - 1LL;
      double num = (M - (double)hm1) * (draw - (double)hm1);
      double den = ((double)hm1 + 1.0) * (N0 - draw + (double)hm1 + 1.0);
      if (!(num > 0.0 && den > 0.0 && (num * et) > den)) h_star--; else break;
    }
  } else {
    int64_t lo = h_min, hi = h_max;
    while (lo < hi) {
      int64_t mid = lo + (hi - lo) / 2LL;
      double num = (M - (double)mid) * (draw - (double)mid);
      double den = ((double)mid + 1.0) * (N0 - draw + (double)mid + 1.0);
      if (num > 0.0 && den > 0.0 && (log(num / den) + t) > 0.0) lo = mid + 1LL;
      else hi = mid;
    }
    h_star = lo;
  }
  double lp_star = dhyper_log_safe((double)h_star, M, N0, draw) + t * (double)h_star;
  double Z_ev = 0.0, m1_ev = 0.0, m2_ev = 0.0;
  double Z_od = 0.0, m1_od = 0.0, m2_od = 0.0;
  if ((h_star & 1LL) == 0LL) Z_ev = 1.0; else Z_od = 1.0;

  if (fast_exp) {
    double w = 1.0;
    for (int64_t h = h_star; h < h_max; h++) {
      double num = (M - (double)h) * (draw - (double)h);
      double den = ((double)h + 1.0) * (N0 - draw + (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      w *= (num * et) / den;
      if (h > h_star && w < 1e-18) break;
      if (!(w > 1e-300)) break;
      int64_t h1 = h + 1LL;
      double d = (double)(h1 - h_star);
      if ((h1 & 1LL) == 0LL) { Z_ev += w; m1_ev += w * d; m2_ev += w * d * d; }
      else                   { Z_od += w; m1_od += w * d; m2_od += w * d * d; }
    }

    w = 1.0;
    for (int64_t h = h_star; h > h_min; h--) {
      double num = (double)h * (N0 - draw + (double)h);
      double den = (M - (double)h + 1.0) * (draw - (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      w *= (num * inv_et) / den;
      if (h < h_star && w < 1e-18) break;
      if (!(w > 1e-300)) break;
      int64_t h1 = h - 1LL;
      double d = (double)(h1 - h_star);
      if ((h1 & 1LL) == 0LL) { Z_ev += w; m1_ev += w * d; m2_ev += w * d * d; }
      else                   { Z_od += w; m1_od += w * d; m2_od += w * d * d; }
    }
  } else {
    double rel = 0.0;
    for (int64_t h = h_star; h < h_max; h++) {
      double num = (M - (double)h) * (draw - (double)h);
      double den = ((double)h + 1.0) * (N0 - draw + (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      rel += log(num / den) + t;
      if (h > h_star && rel < -42.0) break;
      if (rel < -700.0) break;
      double w = exp(rel);
      int64_t h1 = h + 1LL;
      double d = (double)(h1 - h_star);
      if ((h1 & 1LL) == 0LL) { Z_ev += w; m1_ev += w * d; m2_ev += w * d * d; }
      else                   { Z_od += w; m1_od += w * d; m2_od += w * d * d; }
    }

    rel = 0.0;
    for (int64_t h = h_star; h > h_min; h--) {
      double num = (double)h * (N0 - draw + (double)h);
      double den = (M - (double)h + 1.0) * (draw - (double)h + 1.0);
      if (num <= 0.0 || den <= 0.0) break;
      rel += log(num / den) - t;
      if (h < h_star && rel < -42.0) break;
      if (rel < -700.0) break;
      double w = exp(rel);
      int64_t h1 = h - 1LL;
      double d = (double)(h1 - h_star);
      if ((h1 & 1LL) == 0LL) { Z_ev += w; m1_ev += w * d; m2_ev += w * d * d; }
      else                   { Z_od += w; m1_od += w * d; m2_od += w * d * d; }
    }
  }

  double Z = Z_ev + Z_od;
  out->K = lp_star + log(Z);
  out->p_ev = Z_ev / Z;
  out->p_od = Z_od / Z;
  if (Z_ev > 0.0) {
    double oe = m1_ev / Z_ev;
    out->mu_ev = (double)h_star + oe;
    out->v_ev = fmax(0.0, m2_ev / Z_ev - oe * oe);
  } else {
    out->mu_ev = 0.0; out->v_ev = 0.0;
  }
  if (Z_od > 0.0) {
    double oo = m1_od / Z_od;
    out->mu_od = (double)h_star + oo;
    out->v_od = fmax(0.0, m2_od / Z_od - oo * oo);
  } else {
    out->mu_od = 0.0; out->v_od = 0.0;
  }
}

static void hyper_cgf_parity_t(
  double M, double N0, double draw, double t,
  ParityCgf *out
) {
  HyperParityDecomp d;
  hyper_cgf_parity_decomp_t(M, N0, draw, t, &d);
  parity_cgf_from_decomp(d.K, d.p_ev, d.p_od, d.mu_ev, d.mu_od, d.v_ev, d.v_od, out);
}

static inline void signed_cgf_u_parity_eval_lp(
  int64_t u, double lp_u, double Mp, double Mn, double M0, double rem_after_a,
  double a_ref, double b_ref, double t,
  double *lm_out, HyperParityDecomp *dp_out, HyperParityDecomp *dm_out
) {
  if (!R_FINITE(lp_u)) {
    *lm_out = R_NegInf;
    return;
  }
  double draw_a = a_ref - (double)u;
  double mn_rem = Mn - (double)u;
  double blk_rem = fmax(0.0, rem_after_a - mn_rem);
  hyper_cgf_parity_decomp_t(Mp, M0, draw_a, t, dp_out);
  hyper_cgf_parity_decomp_t(mn_rem, blk_rem, b_ref, t, dm_out);
  *lm_out = lp_u + dp_out->K + dm_out->K;
}

static void signed_cgf_parity_t(
  double Mp, double Mn, double N, double a_ref, double b_ref, double t,
  ParityCgf *out
) {
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  if (a_ref <= 0.0 && b_ref <= 0.0) {
    out->K = 0.0; out->Kp = 0.0; out->Kpp = 0.0;
    out->rho = 1.0; out->rhop = 0.0; out->rhopp = 0.0;
    out->q = 0.0; out->sgn = 1;
    return;
  }
  if (a_ref <= 0.0) { hyper_cgf_parity_t(Mn, fmax(0.0, N - Mn), b_ref, t, out); return; }
  if (b_ref <= 0.0) { hyper_cgf_parity_t(Mp, fmax(0.0, N - Mp), a_ref, t, out); return; }

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  /* Pure spacing-2 stratum: exact O(sqrt(a)) CGF and deterministic parity (-1)^(a_ref + Mn) */
  if (signed_is_even_lattice(Mp, Mn, N, a_ref, b_ref)) {
    double ku = 0.0, kup = 0.0, kupp = 0.0;
    hyper_cgf_t(Mn, fmax(0.0, N - Mn), a_ref, -2.0 * t, &ku, &kup, &kupp);
    double c0 = a_ref + Mn;
    out->K = c0 * t + ku;
    out->Kp = c0 - 2.0 * kup;
    out->Kpp = 4.0 * kupp;
    int is_odd = (int)((llround(a_ref) + llround(Mn)) & 1LL);
    out->rho = is_odd ? -1.0 : 1.0;
    out->rhop = 0.0;
    out->rhopp = 0.0;
    out->sgn = is_odd ? -1 : 1;
    out->q = 0.0;
    return;
  }

  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  double N_minus_Mn = fmax(0.0, N - Mn);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - N_minus_Mn));
  int64_t u_max = (int64_t)llround(fmin(a_ref, Mn));
  if (u_min > u_max) {
    out->K = 0.0; out->Kp = 0.0; out->Kpp = 0.0;
    out->rho = 1.0; out->rhop = 0.0; out->rhopp = 0.0;
    out->q = 0.0; out->sgn = 1;
    return;
  }

  int64_t u_star;
  if (u_max - u_min > 8LL) {
    int64_t lo = u_min, hi = u_max;
    while (lo < hi) {
      int64_t mid = lo + (hi - lo) / 2LL;
      double lm0, mu0, v0, lm1, mu1, v1;
      signed_cgf_u_eval(mid, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm0, &mu0, &v0);
      signed_cgf_u_eval(mid + 1LL, Mp, Mn, N, M0, rem_after_a, a_ref, b_ref, t, &lm1, &mu1, &v1);
      if (lm1 > lm0) lo = mid + 1LL; else hi = mid;
    }
    u_star = lo;
  } else {
    u_star = (int64_t)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
    if (u_star < u_min) u_star = u_min;
    if (u_star > u_max) u_star = u_max;
  }

  double lp_u_star = dhyper_log_safe((double)u_star, Mn, N_minus_Mn, a_ref);
  double peak = R_NegInf;
  HyperParityDecomp dp0, dm0;
  signed_cgf_u_parity_eval_lp(u_star, lp_u_star, Mp, Mn, M0, rem_after_a, a_ref, b_ref, t, &peak, &dp0, &dm0);
  double mu_ref = (dp0.p_ev * dp0.mu_ev + dp0.p_od * dp0.mu_od) +
                  (dm0.p_ev * dm0.mu_ev + dm0.p_od * dm0.mu_od);
  double Z_ev = 0.0, m1_ev = 0.0, m2_ev = 0.0;
  double Z_od = 0.0, m1_od = 0.0, m2_od = 0.0;

  /* Helper macro to fold one (w, dp, dm) contribution into (Z_ev, m1_ev, m2_ev, Z_od, m1_od, m2_od) */
  #define FOLD_U_PARITY(W_, DP_, DM_) do { \
    double w_ee_ = (DP_).p_ev * (DM_).p_ev; \
    if (w_ee_ > 0.0) { \
      double ww_ = (W_) * w_ee_; \
      double dm_ = ((DP_).mu_ev + (DM_).mu_ev) - mu_ref; \
      double vv_ = (DP_).v_ev + (DM_).v_ev; \
      Z_ev += ww_; m1_ev += ww_ * dm_; m2_ev += ww_ * (vv_ + dm_ * dm_); \
    } \
    double w_oo_ = (DP_).p_od * (DM_).p_od; \
    if (w_oo_ > 0.0) { \
      double ww_ = (W_) * w_oo_; \
      double dm_ = ((DP_).mu_od + (DM_).mu_od) - mu_ref; \
      double vv_ = (DP_).v_od + (DM_).v_od; \
      Z_ev += ww_; m1_ev += ww_ * dm_; m2_ev += ww_ * (vv_ + dm_ * dm_); \
    } \
    double w_eo_ = (DP_).p_ev * (DM_).p_od; \
    if (w_eo_ > 0.0) { \
      double ww_ = (W_) * w_eo_; \
      double dm_ = ((DP_).mu_ev + (DM_).mu_od) - mu_ref; \
      double vv_ = (DP_).v_ev + (DM_).v_od; \
      Z_od += ww_; m1_od += ww_ * dm_; m2_od += ww_ * (vv_ + dm_ * dm_); \
    } \
    double w_oe_ = (DP_).p_od * (DM_).p_ev; \
    if (w_oe_ > 0.0) { \
      double ww_ = (W_) * w_oe_; \
      double dm_ = ((DP_).mu_od + (DM_).mu_ev) - mu_ref; \
      double vv_ = (DP_).v_od + (DM_).v_ev; \
      Z_od += ww_; m1_od += ww_ * dm_; m2_od += ww_ * (vv_ + dm_ * dm_); \
    } \
  } while (0)

  if (peak != R_NegInf) {
    FOLD_U_PARITY(1.0, dp0, dm0);
  }

  for (int dir = 0; dir < 2; dir++) {
    int64_t u = u_star;
    double lp_u = lp_u_star;
    double prev_lm = peak;
    while (1) {
      if (dir == 0) {
        if (u >= u_max) break;
        double num = (Mn - (double)u) * (a_ref - (double)u);
        double den = ((double)u + 1.0) * (N_minus_Mn - a_ref + (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0 || !R_FINITE(lp_u)) break;
        lp_u += log(num / den);
        u++;
      } else {
        if (u <= u_min) break;
        double num = (double)u * (N_minus_Mn - a_ref + (double)u);
        double den = (Mn - (double)u + 1.0) * (a_ref - (double)u + 1.0);
        if (num <= 0.0 || den <= 0.0 || !R_FINITE(lp_u)) break;
        lp_u += log(num / den);
        u--;
      }
      double lm;
      HyperParityDecomp dpu, dmu;
      signed_cgf_u_parity_eval_lp(u, lp_u, Mp, Mn, M0, rem_after_a, a_ref, b_ref, t, &lm, &dpu, &dmu);
      if (lm != R_NegInf) {
        if (lm > peak) {
          double sc = (peak == R_NegInf) ? 0.0 : exp(peak - lm);
          Z_ev *= sc; m1_ev *= sc; m2_ev *= sc;
          Z_od *= sc; m1_od *= sc; m2_od *= sc;
          peak = lm;
        }
        double rel = lm - peak;
        int near_star = (u == u_star + 1LL || u == u_star - 1LL);
        if (!near_star && lm <= prev_lm && rel < -42.0) break;
        prev_lm = lm;
        if (rel >= -700.0) {
          double w = exp(rel);
          FOLD_U_PARITY(w, dpu, dmu);
        }
      }
    }
  }
  #undef FOLD_U_PARITY

  double Z = Z_ev + Z_od;
  if (!(Z > 0.0)) {
    out->K = 0.0; out->Kp = 0.0; out->Kpp = 0.0;
    out->rho = 1.0; out->rhop = 0.0; out->rhopp = 0.0;
    out->q = 0.0; out->sgn = 1;
    return;
  }
  double p_ev = Z_ev / Z, p_od = Z_od / Z;
  double mu_ev = (Z_ev > 0.0) ? (mu_ref + m1_ev / Z_ev) : 0.0;
  double mu_od = (Z_od > 0.0) ? (mu_ref + m1_od / Z_od) : 0.0;
  double oe = (Z_ev > 0.0) ? (m1_ev / Z_ev) : 0.0;
  double oo = (Z_od > 0.0) ? (m1_od / Z_od) : 0.0;
  double v_ev = (Z_ev > 0.0) ? fmax(0.0, m2_ev / Z_ev - oe * oe) : 0.0;
  double v_od = (Z_od > 0.0) ? fmax(0.0, m2_od / Z_od - oo * oo) : 0.0;
  parity_cgf_from_decomp(peak + log(Z), p_ev, p_od, mu_ev, mu_od, v_ev, v_od, out);
}

/* Butler (2007) discrete lattice-h CC1 Lugannani-Rice saddlepoint tail log P(X >= S_obs)
 * with exact spacing h (1 or 2), honest normal-fallback labeling near t = 0, and
 * guaranteed conservative Chernoff fallback on extreme boundaries. */
static double saddlepoint_cc1_tail_log(
  double S_obs, double mu_s, double sd_s,
  double t_hat, double K_val, double Kpp_val,
  double h_step,
  int *method_out
) {
  if (!(h_step >= 1.0)) h_step = 1.0;
  if (!R_FINITE(t_hat) || !R_FINITE(K_val) || !R_FINITE(Kpp_val) || Kpp_val <= 0.0) {
    if (sd_s <= 0.0) {
      *method_out = PVAL_METHOD_EXACT;
      return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    }
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    double lp = pnorm((S_obs - 0.5 * h_step - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  if (fabs(t_hat * h_step) < 1e-4) {
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    if (sd_s <= 0.0) return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    double lp = pnorm((S_obs - 0.5 * h_step - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  double rate = t_hat * S_obs - K_val;
  if (!R_FINITE(rate) || rate <= 0.0) {
    *method_out = PVAL_METHOD_NORMAL_FALLBACK;
    if (sd_s <= 0.0) return (S_obs > mu_s + 1e-12) ? R_NegInf : 0.0;
    double lp = pnorm((S_obs - 0.5 * h_step - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }

  double w_mag = sqrt(2.0 * rate);
  /* Exact lattice-h CC1 factor: u1 = ((1 - exp(-h * t_hat)) / h) * sqrt(K''(t_hat)) */
  double one_m_et = (-expm1(-h_step * t_hat)) / h_step;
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
    double lp = pnorm((S_obs - 0.5 * h_step - mu_s) / sd_s, 0.0, 1.0, 0, 1);
    return ISNAN(lp) ? 0.0 : ((lp > 0.0) ? 0.0 : lp);
  }
}

/*
 * Log-space cancellation-free exact upper-tail log P(sum_{k=1..R_other} H_k >= S_obs)
 * where H_k ~ Hypergeom(M_k, N - M_k, m_ref) are conditionally independent given ref set j.
 * Uses checked int64_t totals (zero 32-bit overflow even at >2.2e9 candidates):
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
  if (!R_FINITE(s_obs) || s_obs <= 0.0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (R_other <= 0 || m_ref <= 0.0 || n_total <= 0.0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  int64_t S = (int64_t)llround(s_obs);
  if (S <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }

  if (R_other == 1) {
    *method_out = PVAL_METHOD_EXACT;
    double Mk = fmin(n_total, fmax(0.0, M_arr[0]));
    double Nk = fmax(0.0, n_total - Mk);
    return phyper_upper_log_safe((double)(S - 1LL), Mk, Nk, m_ref);
  }

  int64_t S_det = 0LL;
  int64_t S_cap = 0LL;
  for (int idx = 0; idx < R_other; idx++) {
    double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
    double Nk = fmax(0.0, n_total - Mk);
    int64_t h_min = (int64_t)llround(fmax(0.0, m_ref - Nk));
    int64_t h_max = (int64_t)llround(fmin(m_ref, Mk));
    S_det += h_min;
    if (h_max > h_min) S_cap += (h_max - h_min);
  }
  int64_t S_need = S - S_det;
  if (S_need <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }
  int64_t S_miss64 = S_cap - S_need;

  if (S_need <= 2048LL && S_need <= S_miss64) {
    int Sn = (int)S_need;
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < Sn; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double log_tail = R_NegInf;

    for (int idx = 0; idx < R_other; idx++) {
      double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
      double Nk = fmax(0.0, n_total - Mk);
      int64_t h_min = (int64_t)llround(fmax(0.0, m_ref - Nk));
      int64_t h_max = (int64_t)llround(fmin(m_ref, Mk));
      int64_t w = h_max - h_min;
      if (w <= 0LL) continue;

      int b_lim = (w < (int64_t)(Sn - 1)) ? (int)w : (Sn - 1);
      fill_hyper_lpmf(Mk, Nk, m_ref, h_min, h_min + (int64_t)b_lim, lpmf_k);

      double lp_ge_S = (w >= S_need)
        ? phyper_upper_log_safe((double)(h_min + S_need - 1LL), Mk, Nk, m_ref)
        : R_NegInf;
      if (ISNAN(lp_ge_S)) lp_ge_S = R_NegInf;
      lsuf_k[Sn] = lp_ge_S;
      for (int b = Sn - 1; b >= 0; b--) {
        double lb = (b <= b_lim) ? lpmf_k[b] : R_NegInf;
        lsuf_k[b] = log_add(lsuf_k[b + 1], lb);
      }

      for (int a = 0; a < Sn; a++) nxt[a] = R_NegInf;
      int nxt_lo = Sn, nxt_hi = -1;

      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int need = Sn - a;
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

  /* Exact complementary DP on misses Z_k = h_max - H_k when S_miss = S_cap - S_need <= 2048 */
  if (S_miss64 <= 2048LL) {
    int S_miss = (int)S_miss64;
    *method_out = PVAL_METHOD_EXACT_COMPLEMENT;
    if (S_miss == 0) {
      double lp_sum = 0.0;
      for (int idx = 0; idx < R_other; idx++) {
        double Mk = fmin(n_total, fmax(0.0, M_arr[idx]));
        double Nk = fmax(0.0, n_total - Mk);
        int64_t h_min = (int64_t)llround(fmax(0.0, m_ref - Nk));
        int64_t h_max = (int64_t)llround(fmin(m_ref, Mk));
        if (h_max <= h_min) continue;
        double lp = dhyper_log_safe((double)h_max, Mk, Nk, m_ref);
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
      int64_t h_min = (int64_t)llround(fmax(0.0, m_ref - Nk));
      int64_t h_max = (int64_t)llround(fmin(m_ref, Mk));
      int64_t w = h_max - h_min;
      if (w <= 0LL) continue;

      int z_lim = (w < (int64_t)S_miss) ? (int)w : S_miss;
      fill_hyper_lpmf(Mk, Nk, m_ref, h_max - (int64_t)z_lim, h_max, lpmf_k);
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
  return saddlepoint_cc1_tail_log(target, mu_s, sd_s, t, K_val, Kpp_val, 1.0, method_out);
}

/* Exact O(1) 64-bit support bounds [h_min, h_max] for signed H = H_+ + H_- */
static inline void signed_exact_bounds(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int64_t *h_min_out, int64_t *h_max_out
) {
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  double M0 = fmax(0.0, N - Mp - Mn);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - (N - Mn)));
  int64_t u_max = (int64_t)llround(fmin(a_ref, Mn));
  if (u_min > u_max) {
    *h_min_out = 0LL;
    *h_max_out = 0LL;
    return;
  }
  double rem_after_a = fmax(0.0, N - a_ref);
  int64_t hp_lo = (int64_t)llround(fmax(0.0, (a_ref - (double)u_max) - M0));
  int64_t hm_lo = (int64_t)llround(fmax(0.0, b_ref - (rem_after_a - (Mn - (double)u_max))));
  int64_t hp_hi = (int64_t)llround(fmin(a_ref - (double)u_min, Mp));
  int64_t hm_hi = (int64_t)llround(fmin(b_ref, Mn - (double)u_min));
  *h_min_out = hp_lo + hm_lo;
  *h_max_out = hp_hi + hm_hi;
}

static double log_signed_single_tail_only(
  double Mp, double Mn, double N, double a_ref, double b_ref, int64_t S
) {
  if (S <= 0LL) return 0.0;
  if (Mp + Mn > N) Mn = fmax(0.0, N - Mp);
  if (a_ref <= 0.0 && b_ref <= 0.0) return R_NegInf;
  if (a_ref <= 0.0) {
    return phyper_upper_log_safe((double)(S - 1LL), Mn, fmax(0.0, N - Mn), b_ref);
  }
  if (b_ref <= 0.0) {
    return phyper_upper_log_safe((double)(S - 1LL), Mp, fmax(0.0, N - Mp), a_ref);
  }
  int64_t h_min, h_max;
  signed_exact_bounds(Mp, Mn, N, a_ref, b_ref, &h_min, &h_max);
  if (S <= h_min) return 0.0;
  if (S > h_max) return R_NegInf;

  if (fmin(b_ref, Mp) < fmin(a_ref, Mn)) {
    double ta = a_ref; a_ref = b_ref; b_ref = ta;
    double tm = Mp; Mp = Mn; Mn = tm;
  }

  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - (N - Mn)));
  int64_t u_max_raw = (int64_t)llround(fmin(a_ref, Mn));
  int64_t blo = u_min, bhi = u_max_raw, u_hi = u_min - 1LL;
  while (blo <= bhi) {
    int64_t mid = blo + (bhi - blo) / 2LL;
    int64_t cap = (int64_t)llround(fmin(a_ref - (double)mid, Mp)) +
                  (int64_t)llround(fmin(b_ref, Mn - (double)mid));
    if (cap >= S) {
      u_hi = mid;
      blo = mid + 1LL;
    } else {
      bhi = mid - 1LL;
    }
  }
  if (u_min > u_hi) return R_NegInf;

  int64_t u_mode = (int64_t)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  int64_t u_start = u_mode;
  if (u_start < u_min) u_start = u_min;
  if (u_start > u_hi) u_start = u_hi;

  double log_total = R_NegInf;
  double log_T_u_min = 0.0;

  for (int dir = 0; dir < 2; dir++) {
    int64_t u = (dir == 0) ? u_start : (u_start - 1LL);
    if (dir == 0 && u > u_hi) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper_log_safe((double)u, Mn, fmax(0.0, N - Mn), a_ref);

    while ((dir == 0 && u <= u_hi) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      if (dir == 1 && u < u_mode - 1LL && (lp_u + log_T_u_min) < log_total - 45.0) {
        break;
      }

      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      double lp_cond = phyper_upper_log_safe((double)(S - 1LL), Mp, M0, draw_a);

      int64_t hm_cap = (int64_t)llround(fmin(b_ref, mn_rem));
      int64_t hp_lo = (int64_t)llround(fmax(0.0, draw_a - M0));
      int64_t hp_need_lo = S - hm_cap;
      if (hp_need_lo > hp_lo) hp_lo = hp_need_lo;
      int64_t hp_hi = (int64_t)llround(fmin(fmin(draw_a, Mp), (double)(S - 1LL)));

      if (hp_lo <= hp_hi) {
        int64_t hm_lo_dom = (int64_t)llround(fmax(0.0, b_ref - blk_rem));
        int64_t hp_mode = (int64_t)floor((draw_a + 1.0) * (Mp + 1.0) / (Mp + M0 + 2.0));
        int64_t hp_start = hp_mode;
        if (hp_start < hp_lo) hp_start = hp_lo;
        if (hp_start > hp_hi) hp_start = hp_hi;

        double lp_hp_start = dhyper_log_safe((double)hp_start, Mp, M0, draw_a);

        if (lp_hp_start != R_NegInf) {
          double lp_hp = lp_hp_start;
          int64_t need0 = S - hp_start;
          double lp_hm_tail, lp_hm_cur;
          if (need0 <= hm_lo_dom) {
            lp_hm_tail = 0.0;
            lp_hm_cur = R_NegInf;
          } else {
            lp_hm_tail = phyper_upper_log_safe((double)(need0 - 1LL), mn_rem, blk_rem, b_ref);
            lp_hm_cur = dhyper_log_safe((double)need0, mn_rem, blk_rem, b_ref);
          }

          for (int64_t hp = hp_start; hp <= hp_hi; hp++) {
            if (lp_hp == R_NegInf) break;
            if (hp > hp_mode + 1LL && lp_hp < lp_cond - 45.0) break;
            if (lp_hm_tail != R_NegInf) {
              lp_cond = log_add(lp_cond, lp_hp + lp_hm_tail);
            }
            if (hp == hp_hi) break;

            double num = (Mp - (double)hp) * (draw_a - (double)hp);
            double den = ((double)hp + 1.0) * (M0 - draw_a + (double)hp + 1.0);
            if (num <= 0.0 || den <= 0.0) break;
            lp_hp += log(num / den);

            int64_t m = S - hp;
            if (m - 1LL <= hm_lo_dom) {
              lp_hm_tail = 0.0;
              lp_hm_cur = R_NegInf;
            } else {
              double nm = (double)m * (blk_rem - b_ref + (double)m);
              double dm = (mn_rem - (double)m + 1.0) * (b_ref - (double)m + 1.0);
              if (lp_hm_cur != R_NegInf && nm > 0.0 && dm > 0.0) {
                lp_hm_cur += log(nm / dm);
              } else {
                lp_hm_cur = dhyper_log_safe((double)(m - 1LL), mn_rem, blk_rem, b_ref);
              }
              if (lp_hm_cur != R_NegInf) {
                lp_hm_tail = log_add(lp_hm_tail, lp_hm_cur);
                if (lp_hm_tail > 0.0) lp_hm_tail = 0.0;
              }
            }
          }
        }

        if (hp_start > hp_lo && lp_hp_start != R_NegInf) {
          int64_t hp_stop = hp_start;
          double lp_hp_stop = lp_hp_start;
          double lp_scan = lp_hp_start;
          for (int64_t hp = hp_start; hp > hp_lo; hp--) {
            double num = (double)hp * (M0 - draw_a + (double)hp);
            double den = (Mp - (double)hp + 1.0) * (draw_a - (double)hp + 1.0);
            if (num <= 0.0 || den <= 0.0) break;
            lp_scan += log(num / den);
            int64_t hp_prev = hp - 1LL;
            if (hp_prev < hp_mode - 1LL && lp_scan < lp_cond - 45.0) break;
            hp_stop = hp_prev;
            lp_hp_stop = lp_scan;
          }

          if (hp_stop < hp_start && lp_hp_stop != R_NegInf) {
            double lp_hp = lp_hp_stop;
            int64_t need0 = S - hp_stop;
            double lp_hm_tail, lp_hm_cur;
            if (need0 <= hm_lo_dom) {
              lp_hm_tail = 0.0;
              lp_hm_cur = R_NegInf;
            } else {
              lp_hm_tail = phyper_upper_log_safe((double)(need0 - 1LL), mn_rem, blk_rem, b_ref);
              lp_hm_cur = dhyper_log_safe((double)need0, mn_rem, blk_rem, b_ref);
            }

            for (int64_t hp = hp_stop; hp < hp_start; hp++) {
              if (lp_hp == R_NegInf) break;
              if (lp_hm_tail != R_NegInf) {
                lp_cond = log_add(lp_cond, lp_hp + lp_hm_tail);
              }
              if (hp + 1LL >= hp_start) break;

              double num = (Mp - (double)hp) * (draw_a - (double)hp);
              double den = ((double)hp + 1.0) * (M0 - draw_a + (double)hp + 1.0);
              if (num <= 0.0 || den <= 0.0) break;
              lp_hp += log(num / den);

              int64_t m = S - hp;
              if (m - 1LL <= hm_lo_dom) {
                lp_hm_tail = 0.0;
                lp_hm_cur = R_NegInf;
              } else {
                double nm = (double)m * (blk_rem - b_ref + (double)m);
                double dm = (mn_rem - (double)m + 1.0) * (b_ref - (double)m + 1.0);
                if (lp_hm_cur != R_NegInf && nm > 0.0 && dm > 0.0) {
                  lp_hm_cur += log(nm / dm);
                } else {
                  lp_hm_cur = dhyper_log_safe((double)(m - 1LL), mn_rem, blk_rem, b_ref);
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
        if (dir == 0 && u > u_mode + 1LL && uterm < log_total - 45.0) break;
      } else if (dir == 0 && u > u_mode + 1LL) {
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
  int64_t h_min, int S_cap,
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

  const int64_t S_abs = h_min + (int64_t)S_cap;
  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - (N - Mn)));
  int64_t u_max = (int64_t)llround(fmin(a_ref, Mn));
  if (u_min > u_max) return;

  int64_t u_mode = (int64_t)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  if (u_mode < u_min) u_mode = u_min;
  if (u_mode > u_max) u_mode = u_max;

  double log_p_ge = R_NegInf;

  for (int dir = 0; dir < 2; dir++) {
    int64_t u = (dir == 0) ? u_mode : (u_mode - 1LL);
    if (dir == 0 && u > u_max) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper_log_safe((double)u, Mn, fmax(0.0, N - Mn), a_ref);

    while ((dir == 0 && u <= u_max) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      double lp_hp_ge = phyper_upper_log_safe((double)(S_abs - 1LL), Mp, M0, draw_a);
      if (!ISNAN(lp_hp_ge) && lp_hp_ge != R_NegInf) {
        log_p_ge = log_add(log_p_ge, lp_u + lp_hp_ge);
      }

      int64_t hp_lo = (int64_t)llround(fmax(0.0, draw_a - M0));
      int64_t hp_hi = (int64_t)llround(fmin(fmin(draw_a, Mp), (double)(S_abs - 1LL)));
      int64_t hm_lo = (int64_t)llround(fmax(0.0, b_ref - blk_rem));
      int64_t hm_hi_full = (int64_t)llround(fmin(b_ref, mn_rem));
      int64_t hm_hi = (hm_hi_full < S_abs - 1LL - hp_lo) ? hm_hi_full : (S_abs - 1LL - hp_lo);

      if (hp_lo <= hp_hi) {
        size_t hp_span = (size_t)(hp_hi - hp_lo + 1LL);
        size_t hm_span = (hm_lo <= hm_hi) ? (size_t)(hm_hi - hm_lo + 1LL) : 1u;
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
        double cur_hm_tail = (hm_hi_full >= S_abs - hp_lo)
          ? phyper_upper_log_safe((double)(S_abs - hp_lo - 1LL), mn_rem, blk_rem, b_ref)
          : R_NegInf;
        if (ISNAN(cur_hm_tail)) cur_hm_tail = R_NegInf;

        for (int64_t hp = hp_lo; hp <= hp_hi; hp++) {
          double lph = hp_buf[hp - hp_lo];
          if (lph == R_NegInf) continue;
          double base = lp_u + lph;
          int64_t need_hm = S_abs - hp;
          if (hp > hp_lo) {
            int64_t add_hm = need_hm;
            if (add_hm >= hm_lo && add_hm <= hm_hi) {
              cur_hm_tail = log_add(cur_hm_tail, hm_buf[add_hm - hm_lo]);
            } else if (add_hm >= hm_lo && add_hm <= hm_hi_full) {
              double extra = dhyper_log_safe((double)add_hm, mn_rem, blk_rem, b_ref);
              if (!ISNAN(extra) && extra != R_NegInf) cur_hm_tail = log_add(cur_hm_tail, extra);
            }
          }
          if (cur_hm_tail != R_NegInf) {
            log_p_ge = log_add(log_p_ge, base + cur_hm_tail);
          }

          int64_t hm_top = (hm_hi < need_hm - 1LL) ? hm_hi : (need_hm - 1LL);
          for (int64_t hm = hm_lo; hm <= hm_top; hm++) {
            double lpm = hm_buf[hm - hm_lo];
            if (lpm == R_NegInf) continue;
            int64_t idx_out = (hp + hm) - h_min;
            if (idx_out >= 0LL && idx_out < (int64_t)S_cap) {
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

static void signed_single_upper_lpmf_log(
  double Mp, double Mn, double N, double a_ref, double b_ref,
  int64_t h_max, int S_miss,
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

  const int64_t target_lo = h_max - (int64_t)S_miss;
  double M0 = fmax(0.0, N - Mp - Mn);
  double rem_after_a = fmax(0.0, N - a_ref);
  int64_t u_min = (int64_t)llround(fmax(0.0, a_ref - (N - Mn)));
  int64_t u_max_raw = (int64_t)llround(fmin(a_ref, Mn));
  int64_t blo = u_min, bhi = u_max_raw, u_hi = u_min - 1LL;
  while (blo <= bhi) {
    int64_t mid = blo + (bhi - blo) / 2LL;
    int64_t cap = (int64_t)llround(fmin(a_ref - (double)mid, Mp)) +
                  (int64_t)llround(fmin(b_ref, Mn - (double)mid));
    if (cap >= target_lo) {
      u_hi = mid;
      blo = mid + 1LL;
    } else {
      bhi = mid - 1LL;
    }
  }
  if (u_min > u_hi) return;

  int64_t u_mode = (int64_t)floor((a_ref + 1.0) * (Mn + 1.0) / (N + 2.0));
  int64_t u_start = u_mode;
  if (u_start < u_min) u_start = u_min;
  if (u_start > u_hi) u_start = u_hi;

  for (int dir = 0; dir < 2; dir++) {
    int64_t u = (dir == 0) ? u_start : (u_start - 1LL);
    if (dir == 0 && u > u_hi) continue;
    if (dir == 1 && u < u_min) continue;
    double lp_u = dhyper_log_safe((double)u, Mn, fmax(0.0, N - Mn), a_ref);

    while ((dir == 0 && u <= u_hi) || (dir == 1 && u >= u_min)) {
      if (lp_u == R_NegInf) break;
      double draw_a = a_ref - (double)u;
      double mn_rem = Mn - (double)u;
      double blk_rem = fmax(0.0, rem_after_a - mn_rem);

      int64_t hp_lo_dom = (int64_t)llround(fmax(0.0, draw_a - M0));
      int64_t hp_hi = (int64_t)llround(fmin(draw_a, Mp));
      int64_t hm_lo_dom = (int64_t)llround(fmax(0.0, b_ref - blk_rem));
      int64_t hm_hi = (int64_t)llround(fmin(b_ref, mn_rem));

      int64_t hp_lo = target_lo - hm_hi;
      if (hp_lo < hp_lo_dom) hp_lo = hp_lo_dom;
      int64_t hm_lo = target_lo - hp_hi;
      if (hm_lo < hm_lo_dom) hm_lo = hm_lo_dom;

      if (hp_lo <= hp_hi && hm_lo <= hm_hi) {
        size_t hp_span = (size_t)(hp_hi - hp_lo + 1LL);
        size_t hm_span = (size_t)(hm_hi - hm_lo + 1LL);
        double *hp_buf = (hp_span <= 1026u) ? tmp_hp : (double *) malloc(hp_span * sizeof(double));
        double *hm_buf = (hm_span <= 1026u) ? tmp_hm : (double *) malloc(hm_span * sizeof(double));
        if (!hp_buf || !hm_buf) {
          if (hp_buf && hp_buf != tmp_hp) free(hp_buf);
          if (hm_buf && hm_buf != tmp_hm) free(hm_buf);
          error("memory allocation failed in signed_single_upper_lpmf_log");
        }
        fill_hyper_lpmf(Mp, M0, draw_a, hp_lo, hp_hi, hp_buf);
        fill_hyper_lpmf(mn_rem, blk_rem, b_ref, hm_lo, hm_hi, hm_buf);

        for (int64_t hp = hp_lo; hp <= hp_hi; hp++) {
          double lph = hp_buf[hp - hp_lo];
          if (lph == R_NegInf) continue;
          double base = lp_u + lph;
          int64_t hm_start = target_lo - hp;
          if (hm_start < hm_lo) hm_start = hm_lo;
          for (int64_t hm = hm_start; hm <= hm_hi; hm++) {
            double lpm = hm_buf[hm - hm_lo];
            if (lpm == R_NegInf) continue;
            int64_t z = h_max - (hp + hm);
            if (z >= 0LL && z <= (int64_t)S_miss) {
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
  if (!R_FINITE(s_obs) || s_obs <= 0.0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  int64_t S = (int64_t)llround(s_obs);
  if (S <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (a_ref <= 0.0 && b_ref <= 0.0) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }
  if (a_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail_log(R_other, Mn_arr, n_total, b_ref, s_obs, mu_s, sd_s, dp_a, dp_b, lpmf_k, lsuf_k, method_out);
  }
  if (b_ref <= 0.0) {
    return exact_unsigned_sum_upper_tail_log(R_other, Mp_arr, n_total, a_ref, s_obs, mu_s, sd_s, dp_a, dp_b, lpmf_k, lsuf_k, method_out);
  }

  if (R_other == 1) {
    *method_out = PVAL_METHOD_EXACT;
    return log_signed_single_tail_only(Mp_arr[0], Mn_arr[0], n_total, a_ref, b_ref, S);
  }

  int64_t S_det = 0LL, S_cap = 0LL, max_u_span = 0LL;
  int all_even = 1, any_even = 0, any_stoch = 0;
  for (int idx = 0; idx < R_other; idx++) {
    int64_t h_min, h_max;
    signed_exact_bounds(Mp_arr[idx], Mn_arr[idx], n_total, a_ref, b_ref, &h_min, &h_max);
    S_det += h_min;
    if (h_max > h_min) {
      S_cap += (h_max - h_min);
      any_stoch = 1;
      if (signed_is_even_lattice(Mp_arr[idx], Mn_arr[idx], n_total, a_ref, b_ref)) any_even = 1;
      else all_even = 0;
    }
    int64_t us = (int64_t)llround(fmin(fmin(a_ref, Mn_arr[idx]), fmin(b_ref, Mp_arr[idx])));
    if (us > max_u_span) max_u_span = us;
  }
  int64_t S_need = S - S_det;
  if (S_need <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }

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

  const int dp_lim = (max_u_span <= 32LL) ? 1024 : 512;
  if (S_need <= (int64_t)dp_lim) {
    int Sn = (int)S_need;
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < Sn; a++) cur[a] = R_NegInf;
    cur[0] = 0.0;
    int cur_lo = 0, cur_hi = 0;
    double log_tail = R_NegInf;
    double prev_mp = -1.0, prev_mn = -1.0;
    int pmf_lo = 0, pmf_hi = -1;

    for (int idx = 0; idx < R_other; idx++) {
      double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
      double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
      int64_t h_min, h_max;
      signed_exact_bounds(mp, mn, n_total, a_ref, b_ref, &h_min, &h_max);
      if (h_max <= h_min) continue;

      if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
        double lp_ge_S = R_NegInf;
        signed_single_lpmf_tail_log(mp, mn, n_total, a_ref, b_ref, h_min, Sn,
                                    lpmf_k, &lp_ge_S, tmp_hp, tmp_hm);
        lsuf_k[Sn] = lp_ge_S;
        for (int h = Sn - 1; h >= 0; h--) {
          lsuf_k[h] = log_add(lsuf_k[h + 1], lpmf_k[h]);
        }
        pmf_lo = Sn; pmf_hi = -1;
        for (int h = 0; h < Sn; h++) {
          if (lpmf_k[h] != R_NegInf) {
            if (h < pmf_lo) pmf_lo = h;
            if (h > pmf_hi) pmf_hi = h;
          }
        }
        prev_mp = mp;
        prev_mn = mn;
      }

      for (int a = 0; a < Sn; a++) nxt[a] = R_NegInf;
      int nxt_lo = Sn, nxt_hi = -1;
      for (int a = cur_lo; a <= cur_hi; a++) {
        double ca = cur[a];
        if (ca == R_NegInf) continue;
        int need = Sn - a;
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

  int64_t S_miss64 = S_cap - S_need;
  if (S_miss64 <= (int64_t)dp_lim) {
    int S_miss = (int)S_miss64;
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
      int64_t h_min, h_max;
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

  /* Interior large signed sum:
   * - If mixed even/odd replicates (any_even && !all_even): universal Parity-Split h = 2 Butler CC1.
   * - Otherwise: exact lattice-h (h = 2 if all_even, else h = 1) Butler CC1 saddlepoint. */
  if (any_stoch && any_even && !all_even) {
    ParityCgf tot0 = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
    {
      double prev_mp = -1.0, prev_mn = -1.0;
      ParityCgf c0 = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
      for (int idx = 0; idx < R_other; idx++) {
        double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
        double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
        if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
          signed_cgf_parity_t(mp, mn, n_total, a_ref, b_ref, 0.0, &c0);
          prev_mp = mp; prev_mn = mn;
        }
        parity_cgf_accum(&tot0, &c0);
      }
    }
    double lp_par[2] = { R_NegInf, R_NegInf };
    int meth_par[2] = { PVAL_METHOD_SADDLEPOINT, PVAL_METHOD_SADDLEPOINT };
    for (int par = 0; par < 2; par++) {
      int s_int = (par == 0) ? 1 : -1;
      double D0 = (s_int * tot0.sgn > 0) ? (2.0 - tot0.q) : tot0.q;
      if (!(D0 > 1e-300) || !R_FINITE(D0)) continue;
      double log_D0 = log(D0);
      double log_p_par = log(0.5 * D0);
      int64_t S_par = S + (((S & 1LL) == (int64_t)par) ? 0LL : 1LL);
      if (S_par <= S_det) { lp_par[par] = log_p_par; meth_par[par] = PVAL_METHOD_EXACT; continue; }
      if (S_par > S_det + S_cap) continue;
      double K0 = 0.0, mu_p = 0.0, v_p = 0.0;
      if (!parity_cgf_extract(&tot0, par, log_D0, &K0, &mu_p, &v_p)) continue;
      double sd_p = (v_p > 0.0) ? sqrt(v_p) : 0.0;
      double target_p = (double)S_par;
      double t_lo = 0.0, t_hi = 0.0;
      if (target_p > mu_p) {
        double step = (v_p > 1e-12) ? fmin(2.0, fmax(0.05, (target_p - mu_p) / v_p)) : 0.5;
        for (int it = 0; it < 14; it++) {
          ParityCgf tot = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
          double prev_mp = -1.0, prev_mn = -1.0;
          ParityCgf c0 = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
          for (int idx = 0; idx < R_other; idx++) {
            double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
            double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
            if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
              signed_cgf_parity_t(mp, mn, n_total, a_ref, b_ref, step, &c0);
              prev_mp = mp; prev_mn = mn;
            }
            parity_cgf_accum(&tot, &c0);
          }
          double kt = 0.0, kpt = 0.0, kppt = 0.0;
          t_hi = step;
          if (!parity_cgf_extract(&tot, par, log_D0, &kt, &kpt, &kppt) || kpt >= target_p) break;
          t_lo = step;
          step *= 2.0;
          if (step > 64.0) { t_hi = 64.0; break; }
        }
      } else if (target_p < mu_p) {
        double step = (v_p > 1e-12) ? fmax(-2.0, fmin(-0.05, (target_p - mu_p) / v_p)) : -0.5;
        for (int it = 0; it < 14; it++) {
          ParityCgf tot = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
          double prev_mp = -1.0, prev_mn = -1.0;
          ParityCgf c0 = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
          for (int idx = 0; idx < R_other; idx++) {
            double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
            double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
            if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
              signed_cgf_parity_t(mp, mn, n_total, a_ref, b_ref, step, &c0);
              prev_mp = mp; prev_mn = mn;
            }
            parity_cgf_accum(&tot, &c0);
          }
          double kt = 0.0, kpt = 0.0, kppt = 0.0;
          t_lo = step;
          if (!parity_cgf_extract(&tot, par, log_D0, &kt, &kpt, &kppt) || kpt <= target_p) break;
          t_hi = step;
          step *= 2.0;
          if (step < -64.0) { t_lo = -64.0; break; }
        }
      }
      double t = (v_p > 1e-12) ? ((target_p - mu_p) / v_p) : (0.5 * (t_lo + t_hi));
      if (!R_FINITE(t) || t <= t_lo || t >= t_hi) t = 0.5 * (t_lo + t_hi);
      double K_val = 0.0, Kp_val = mu_p, Kpp_val = v_p;
      int ok_val = 1;
      for (int it = 0; it < 28; it++) {
        ParityCgf tot = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
        double prev_mp = -1.0, prev_mn = -1.0;
        ParityCgf c0 = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1 };
        for (int idx = 0; idx < R_other; idx++) {
          double mp = use_sort ? mp_ord[idx] : Mp_arr[idx];
          double mn = use_sort ? mn_ord[idx] : Mn_arr[idx];
          if (!(idx > 0 && mp == prev_mp && mn == prev_mn)) {
            signed_cgf_parity_t(mp, mn, n_total, a_ref, b_ref, t, &c0);
            prev_mp = mp; prev_mn = mn;
          }
          parity_cgf_accum(&tot, &c0);
        }
        if (!parity_cgf_extract(&tot, par, log_D0, &K_val, &Kp_val, &Kpp_val)) {
          ok_val = 0;
          if (target_p > mu_p) t_hi = t; else t_lo = t;
          t = 0.5 * (t_lo + t_hi);
          continue;
        }
        ok_val = 1;
        double diff = Kp_val - target_p;
        if (fabs(diff) <= 1e-8 * fmax(1.0, fabs(target_p))) break;
        if (diff > 0.0) t_hi = t; else t_lo = t;
        if (t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) break;
        double t_new = (Kpp_val > 1e-15) ? (t - diff / Kpp_val) : (0.5 * (t_lo + t_hi));
        if (!R_FINITE(t_new) || t_new <= t_lo + 0.02 * (t_hi - t_lo) || t_new >= t_hi - 0.02 * (t_hi - t_lo)) {
          t_new = 0.5 * (t_lo + t_hi);
        }
        t = t_new;
      }
      double lp_e = ok_val
        ? saddlepoint_cc1_tail_log(target_p, mu_p, sd_p, t, K_val, Kpp_val, 2.0, &meth_par[par])
        : saddlepoint_cc1_tail_log(target_p, mu_p, sd_p, NA_REAL, NA_REAL, NA_REAL, 2.0, &meth_par[par]);
      lp_par[par] = (lp_e == R_NegInf) ? R_NegInf : (log_p_par + lp_e);
    }
    double log_tot = log_add(lp_par[0], lp_par[1]);
    int m_fin = PVAL_METHOD_SADDLEPOINT;
    for (int par = 0; par < 2; par++) {
      if (lp_par[par] != R_NegInf && lp_par[par] >= log_tot - 30.0 &&
          meth_par[par] != PVAL_METHOD_SADDLEPOINT && meth_par[par] != PVAL_METHOD_EXACT) {
        m_fin = meth_par[par];
      }
    }
    *method_out = m_fin;
    if (ISNAN(log_tot)) return 0.0;
    return (log_tot > 0.0) ? 0.0 : log_tot;
  }

  double h_step = (any_stoch && all_even) ? 2.0 : 1.0;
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
  return saddlepoint_cc1_tail_log(target, mu_s, sd_s, t, K_val, Kpp_val, h_step, method_out);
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
  double *dp_a   = (double *) checked_r_alloc(2050u, sizeof(double));
  double *dp_b   = (double *) checked_r_alloc(2050u, sizeof(double));
  double *lpmf_k = (double *) checked_r_alloc(2050u, sizeof(double));
  double *lsuf_k = (double *) checked_r_alloc(2050u, sizeof(double));
  double *tmp_hp = (double *) checked_r_alloc(2050u, sizeof(double));
  double *tmp_hm = (double *) checked_r_alloc(2050u, sizeof(double));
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
  if (!R_FINITE(sum_hits) || sum_hits <= 0.0) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  int64_t S_obs = (int64_t)llround(sum_hits);
  if (S_obs <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }

  int64_t S_det = 0LL, S_cap = 0LL;
  int n_even_stoch = 0;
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
        int64_t hmin = 0LL, hmax = 0LL;
        int is_ev = 0;
        if (as <= 0.0 && bs <= 0.0) {
          hmin = 0LL; hmax = 0LL;
        } else if (as <= 0.0) {
          hmin = (int64_t)llround(fmax(0.0, bs - (Ns - mns)));
          hmax = (int64_t)llround(fmin(bs, mns));
        } else if (bs <= 0.0) {
          hmin = (int64_t)llround(fmax(0.0, as - (Ns - mps)));
          hmax = (int64_t)llround(fmin(as, mps));
        } else {
          signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
          is_ev = signed_is_even_lattice(mps, mns, Ns, as, bs);
        }
        S_det += hmin;
        if (hmax > hmin) {
          S_cap += (hmax - hmin);
          if (is_ev) n_even_stoch++;
        }
      } else {
        double Mks = fmin(Ns, mt[s]);
        int64_t hmin = (int64_t)llround(fmax(0.0, ms - (Ns - Mks)));
        int64_t hmax = (int64_t)llround(fmin(ms, Mks));
        S_det += hmin;
        if (hmax > hmin) S_cap += (hmax - hmin);
      }
    }
  }

  int64_t S_need = S_obs - S_det;
  if (S_need <= 0LL) { *method_out = PVAL_METHOD_EXACT; return 0.0; }
  if (S_need > S_cap) { *method_out = PVAL_METHOD_EXACT; return R_NegInf; }
  int64_t S_miss64 = S_cap - S_need;

  if (S_need <= 2048LL && S_need <= S_miss64) {
    int Sn = (int)S_need;
    *method_out = PVAL_METHOD_EXACT;
    double *cur = dp_a;
    double *nxt = dp_b;
    for (int a = 0; a < Sn; a++) cur[a] = R_NegInf;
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

        int64_t hmin = 0LL, hmax = 0LL;
        int use_signed = 0;
        double u_M = 0.0, u_Nblk = 0.0, u_draw = 0.0;
        double as = 0.0, bs = 0.0, mps = 0.0, mns = 0.0;

        if (sign_aware) {
          as = ref_pos[s]; bs = ref_neg[s];
          mps = fmin(Ns, mp[s]); mns = fmin(Ns, mn[s]);
          if (as <= 0.0 && bs <= 0.0) continue;
          if (as <= 0.0) {
            u_M = mns; u_Nblk = fmax(0.0, Ns - mns); u_draw = bs;
            hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
            hmax = (int64_t)llround(fmin(u_draw, u_M));
          } else if (bs <= 0.0) {
            u_M = mps; u_Nblk = fmax(0.0, Ns - mps); u_draw = as;
            hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
            hmax = (int64_t)llround(fmin(u_draw, u_M));
          } else {
            signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
            use_signed = 1;
          }
        } else {
          u_M = fmin(Ns, mt[s]);
          u_Nblk = fmax(0.0, Ns - u_M);
          u_draw = ms;
          hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
          hmax = (int64_t)llround(fmin(u_draw, u_M));
        }

        int64_t w = hmax - hmin;
        if (w <= 0LL) continue;

        if (!use_signed && w == 1LL) {
          double p1_lp, p0_lp;
          if (u_draw == 1.0 && hmin == 0LL) {
            p1_lp = log(u_M / Ns);
            p0_lp = log(u_Nblk / Ns);
          } else {
            p1_lp = dhyper_log_safe((double)(hmin + 1LL), u_M, u_Nblk, u_draw);
            p0_lp = dhyper_log_safe((double)hmin, u_M, u_Nblk, u_draw);
          }
          if (cur_hi == Sn - 1 && cur[Sn - 1] != R_NegInf && p1_lp != R_NegInf) {
            log_tail = log_add(log_tail, cur[Sn - 1] + p1_lp);
          }
          int nxt_hi = (cur_hi + 1 < Sn) ? (cur_hi + 1) : (Sn - 1);
          for (int a = nxt_hi; a > cur_lo; a--) {
            double stay = (a <= cur_hi && cur[a] != R_NegInf) ? (cur[a] + p0_lp) : R_NegInf;
            double step = (cur[a - 1] != R_NegInf) ? (cur[a - 1] + p1_lp) : R_NegInf;
            cur[a] = log_add(stay, step);
          }
          if (cur[cur_lo] != R_NegInf) cur[cur_lo] += p0_lp;
          cur_hi = nxt_hi;
          continue;
        }

        int b_lim = (w < (int64_t)(Sn - 1)) ? (int)w : (Sn - 1);
        double lp_ge_S = R_NegInf;
        if (!use_signed) {
          fill_hyper_lpmf(u_M, u_Nblk, u_draw, hmin, hmin + (int64_t)b_lim, lpmf_k);
          if (w >= S_need) {
            lp_ge_S = phyper_upper_log_safe((double)(hmin + S_need - 1LL), u_M, u_Nblk, u_draw);
            if (ISNAN(lp_ge_S)) lp_ge_S = R_NegInf;
          }
          lsuf_k[Sn] = lp_ge_S;
          for (int b = Sn - 1; b >= 0; b--) {
            double lb = (b <= b_lim) ? lpmf_k[b] : R_NegInf;
            lsuf_k[b] = log_add(lsuf_k[b + 1], lb);
          }
        } else {
          signed_single_lpmf_tail_log(mps, mns, Ns, as, bs, hmin, Sn,
                                      lpmf_k, &lp_ge_S, tmp_hp, tmp_hm);
          lsuf_k[Sn] = lp_ge_S;
          for (int b = Sn - 1; b >= 0; b--) {
            lsuf_k[b] = log_add(lsuf_k[b + 1], lpmf_k[b]);
          }
        }

        for (int a = 0; a < Sn; a++) nxt[a] = R_NegInf;
        int nxt_lo = Sn, nxt_hi = -1;
        for (int a = cur_lo; a <= cur_hi; a++) {
          double ca = cur[a];
          if (ca == R_NegInf) continue;
          int need = Sn - a;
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

  if (S_miss64 <= 2048LL) {
    int S_miss = (int)S_miss64;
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

        int64_t hmin = 0LL, hmax = 0LL;
        int use_signed = 0;
        double u_M = 0.0, u_Nblk = 0.0, u_draw = 0.0;
        double as = 0.0, bs = 0.0, mps = 0.0, mns = 0.0;

        if (sign_aware) {
          as = ref_pos[s]; bs = ref_neg[s];
          mps = fmin(Ns, mp[s]); mns = fmin(Ns, mn[s]);
          if (as <= 0.0 && bs <= 0.0) continue;
          if (as <= 0.0) {
            u_M = mns; u_Nblk = fmax(0.0, Ns - mns); u_draw = bs;
            hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
            hmax = (int64_t)llround(fmin(u_draw, u_M));
          } else if (bs <= 0.0) {
            u_M = mps; u_Nblk = fmax(0.0, Ns - mps); u_draw = as;
            hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
            hmax = (int64_t)llround(fmin(u_draw, u_M));
          } else {
            signed_exact_bounds(mps, mns, Ns, as, bs, &hmin, &hmax);
            use_signed = 1;
          }
        } else {
          u_M = fmin(Ns, mt[s]);
          u_Nblk = fmax(0.0, Ns - u_M);
          u_draw = ms;
          hmin = (int64_t)llround(fmax(0.0, u_draw - u_Nblk));
          hmax = (int64_t)llround(fmin(u_draw, u_M));
        }

        int64_t w = hmax - hmin;
        if (w <= 0LL) continue;

        if (!use_signed && w == 1LL) {
          double pz0_lp, pz1_lp;
          if (u_draw == 1.0 && hmin == 0LL) {
            pz0_lp = log(u_M / Ns);
            pz1_lp = log(u_Nblk / Ns);
          } else {
            pz0_lp = dhyper_log_safe((double)hmax, u_M, u_Nblk, u_draw);
            pz1_lp = dhyper_log_safe((double)hmin, u_M, u_Nblk, u_draw);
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

        int z_lim = (w < (int64_t)S_miss) ? (int)w : S_miss;
        if (!use_signed) {
          fill_hyper_lpmf(u_M, u_Nblk, u_draw, hmax - (int64_t)z_lim, hmax, tmp_hp);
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

  /* Interior large stratified sum (S_need > 1024 && S_miss > 1024):
   * - Whenever sign_aware && n_even_stoch > 0 (pure spacing-2 OR arbitrary mixed lattice with
   *   ANY number of odd strata and ZERO S_cap_odd limit!): universal exact Parity-Split h = 2
   *   Butler CC1 saddlepoint with division-free (R, R', R'') accumulation, exact zero-approx
   *   saturation short-circuit into plain signed_cgf_t once q == 1 and |R|,|R'|,|R''| < 1e-30,
   *   and safeguarded Newton.
   * - Otherwise: pure h = 1 Butler CC1 saddlepoint with safeguarded Newton. */
  if (sign_aware && n_even_stoch > 0) {
    #define EVAL_STRAT_PARITY(TOT_, TVAL_) do { \
      (TOT_).K = 0.0; (TOT_).Kp = 0.0; (TOT_).Kpp = 0.0; \
      (TOT_).rho = 1.0; (TOT_).rhop = 0.0; (TOT_).rhopp = 0.0; \
      (TOT_).q = 0.0; (TOT_).sgn = 1; \
      int par_sat_ = 0; \
      for (int k_ = 0; k_ < R; k_++) { \
        if (k_ == j) continue; \
        const double *mp_ = cm_pos + (size_t)k_ * (size_t)S_strata; \
        const double *mn_ = cm_neg + (size_t)k_ * (size_t)S_strata; \
        for (int ti_ = 0; ti_ < n_touched; ti_++) { \
          int s_ = touched[ti_]; \
          double Ns_ = sn[s_]; \
          if (ref_tot[s_] <= 0.0) continue; \
          if (par_sat_) { \
            double k0_ = 0.0, kp0_ = 0.0, kpp0_ = 0.0; \
            signed_cgf_t(fmin(Ns_, mp_[s_]), fmin(Ns_, mn_[s_]), Ns_, ref_pos[s_], ref_neg[s_], (TVAL_), &k0_, &kp0_, &kpp0_); \
            (TOT_).K += k0_; (TOT_).Kp += kp0_; (TOT_).Kpp += kpp0_; \
          } else { \
            ParityCgf c0_; \
            signed_cgf_parity_t(fmin(Ns_, mp_[s_]), fmin(Ns_, mn_[s_]), Ns_, ref_pos[s_], ref_neg[s_], (TVAL_), &c0_); \
            parity_cgf_accum(&(TOT_), &c0_); \
            if ((TOT_).q >= 1.0 - 1e-15 && fabs((TOT_).rho) < 1e-30 && \
                fabs((TOT_).rhop) < 1e-30 && fabs((TOT_).rhopp) < 1e-30) { \
              par_sat_ = 1; \
            } \
          } \
        } \
      } \
    } while (0)

    ParityCgf tot0;
    EVAL_STRAT_PARITY(tot0, 0.0);
    double lp_par[2] = { R_NegInf, R_NegInf };
    int meth_par[2] = { PVAL_METHOD_SADDLEPOINT, PVAL_METHOD_SADDLEPOINT };
    for (int par = 0; par < 2; par++) {
      int s_int = (par == 0) ? 1 : -1;
      double D0 = (s_int * tot0.sgn > 0) ? (2.0 - tot0.q) : tot0.q;
      if (!(D0 > 1e-300) || !R_FINITE(D0)) continue;
      double log_D0 = log(D0);
      double log_p_par = log(0.5 * D0);
      int64_t S_par = S_obs + (((S_obs & 1LL) == (int64_t)par) ? 0LL : 1LL);
      if (S_par <= S_det) { lp_par[par] = log_p_par; meth_par[par] = PVAL_METHOD_EXACT; continue; }
      if (S_par > S_det + S_cap) continue;
      double K0 = 0.0, mu_p = 0.0, v_p = 0.0;
      if (!parity_cgf_extract(&tot0, par, log_D0, &K0, &mu_p, &v_p)) continue;
      double sd_p = (v_p > 0.0) ? sqrt(v_p) : 0.0;
      double target_p = (double)S_par;
      double t_lo = 0.0, t_hi = 0.0;
      double t = 0.0;
      double K_val = K0, Kp_val = mu_p, Kpp_val = v_p;
      int ok_val = 1, already_conv = 0;
      if (target_p > mu_p) {
        double step = (v_p > 1e-12) ? fmin(2.0, fmax(0.05, (target_p - mu_p) / v_p)) : 0.5;
        for (int it = 0; it < 14; it++) {
          ParityCgf tot;
          EVAL_STRAT_PARITY(tot, step);
          double kt = 0.0, kpt = 0.0, kppt = 0.0;
          t_hi = step;
          if (!parity_cgf_extract(&tot, par, log_D0, &kt, &kpt, &kppt)) break;
          if (fabs(kpt - target_p) <= 1e-8 * fmax(1.0, fabs(target_p))) {
            t = step; K_val = kt; Kp_val = kpt; Kpp_val = kppt; already_conv = 1; break;
          }
          if (kpt >= target_p) {
            t = (kppt > 1e-15) ? (step - (kpt - target_p) / kppt) : (0.5 * (t_lo + t_hi));
            break;
          }
          t_lo = step;
          step *= 2.0;
          if (step > 64.0) { t_hi = 64.0; break; }
        }
      } else if (target_p < mu_p) {
        double step = (v_p > 1e-12) ? fmax(-2.0, fmin(-0.05, (target_p - mu_p) / v_p)) : -0.5;
        for (int it = 0; it < 14; it++) {
          ParityCgf tot;
          EVAL_STRAT_PARITY(tot, step);
          double kt = 0.0, kpt = 0.0, kppt = 0.0;
          t_lo = step;
          if (!parity_cgf_extract(&tot, par, log_D0, &kt, &kpt, &kppt)) break;
          if (fabs(kpt - target_p) <= 1e-8 * fmax(1.0, fabs(target_p))) {
            t = step; K_val = kt; Kp_val = kpt; Kpp_val = kppt; already_conv = 1; break;
          }
          if (kpt <= target_p) {
            t = (kppt > 1e-15) ? (step - (kpt - target_p) / kppt) : (0.5 * (t_lo + t_hi));
            break;
          }
          t_hi = step;
          step *= 2.0;
          if (step < -64.0) { t_lo = -64.0; break; }
        }
      } else {
        already_conv = 1;
      }
      if (!already_conv) {
        if (!R_FINITE(t) || t <= t_lo || t >= t_hi) t = 0.5 * (t_lo + t_hi);
        for (int it = 0; it < 28; it++) {
          ParityCgf tot;
          EVAL_STRAT_PARITY(tot, t);
          if (!parity_cgf_extract(&tot, par, log_D0, &K_val, &Kp_val, &Kpp_val)) {
            ok_val = 0;
            if (target_p > mu_p) t_hi = t; else t_lo = t;
            t = 0.5 * (t_lo + t_hi);
            continue;
          }
          ok_val = 1;
          double diff = Kp_val - target_p;
          if (fabs(diff) <= 1e-8 * fmax(1.0, fabs(target_p))) break;
          if (diff > 0.0) t_hi = t; else t_lo = t;
          if (t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) break;
          double t_new = (Kpp_val > 1e-15) ? (t - diff / Kpp_val) : (0.5 * (t_lo + t_hi));
          if (!R_FINITE(t_new) || t_new <= t_lo + 0.02 * (t_hi - t_lo) || t_new >= t_hi - 0.02 * (t_hi - t_lo)) {
            t_new = 0.5 * (t_lo + t_hi);
          }
          t = t_new;
        }
      }
      double lp_e = ok_val
        ? saddlepoint_cc1_tail_log(target_p, mu_p, sd_p, t, K_val, Kpp_val, 2.0, &meth_par[par])
        : saddlepoint_cc1_tail_log(target_p, mu_p, sd_p, NA_REAL, NA_REAL, NA_REAL, 2.0, &meth_par[par]);
      lp_par[par] = (lp_e == R_NegInf) ? R_NegInf : (log_p_par + lp_e);
    }
    #undef EVAL_STRAT_PARITY
    double log_tot = log_add(lp_par[0], lp_par[1]);
    int m_fin = PVAL_METHOD_SADDLEPOINT;
    for (int par = 0; par < 2; par++) {
      if (lp_par[par] != R_NegInf && lp_par[par] >= log_tot - 30.0 &&
          meth_par[par] != PVAL_METHOD_SADDLEPOINT && meth_par[par] != PVAL_METHOD_EXACT) {
        m_fin = meth_par[par];
      }
    }
    *method_out = m_fin;
    if (ISNAN(log_tot)) return 0.0;
    return (log_tot > 0.0) ? 0.0 : log_tot;
  }

  /* Pure h = 1 stratified Butler CC1 saddlepoint with safeguarded Newton-Raphson */
  double target = (double)S_obs;
  double t_lo = 0.0, t_hi = 0.0;
  double v0_est = sd_s * sd_s;
  double t = 0.0;
  double K_f = 0.0, Kp_f = sum_mu, Kpp_f = v0_est;
  int already_conv = (fabs(target - sum_mu) <= 1e-8 * fmax(1.0, fabs(target)));
  if (!already_conv && target > sum_mu) {
    double step = (v0_est > 1e-12) ? fmin(2.0, fmax(0.05, (target - sum_mu) / v0_est)) : 0.5;
    for (int it = 0; it < 14; it++) {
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
            signed_cgf_t(fmin(Ns, mp[s]), fmin(Ns, mn[s]), Ns, ref_pos[s], ref_neg[s], step, &k0, &kp0, &kpp0);
          } else {
            double Mks = fmin(Ns, mt[s]);
            hyper_cgf_t(Mks, fmax(0.0, Ns - Mks), ms, step, &k0, &kp0, &kpp0);
          }
          K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
        }
      }
      t_hi = step;
      if (fabs(Kp_t - target) <= 1e-8 * fmax(1.0, fabs(target))) {
        t = step; K_f = K_t; Kp_f = Kp_t; Kpp_f = Kpp_t; already_conv = 1; break;
      }
      if (Kp_t >= target) {
        t = (Kpp_t > 1e-15) ? (step - (Kp_t - target) / Kpp_t) : (0.5 * (t_lo + t_hi));
        break;
      }
      t_lo = step;
      step *= 2.0;
      if (step > 64.0) { t_hi = 64.0; break; }
    }
  } else if (!already_conv && target < sum_mu) {
    double step = (v0_est > 1e-12) ? fmax(-2.0, fmin(-0.05, (target - sum_mu) / v0_est)) : -0.5;
    for (int it = 0; it < 14; it++) {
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
            signed_cgf_t(fmin(Ns, mp[s]), fmin(Ns, mn[s]), Ns, ref_pos[s], ref_neg[s], step, &k0, &kp0, &kpp0);
          } else {
            double Mks = fmin(Ns, mt[s]);
            hyper_cgf_t(Mks, fmax(0.0, Ns - Mks), ms, step, &k0, &kp0, &kpp0);
          }
          K_t += k0; Kp_t += kp0; Kpp_t += kpp0;
        }
      }
      t_lo = step;
      if (fabs(Kp_t - target) <= 1e-8 * fmax(1.0, fabs(target))) {
        t = step; K_f = K_t; Kp_f = Kp_t; Kpp_f = Kpp_t; already_conv = 1; break;
      }
      if (Kp_t <= target) {
        t = (Kpp_t > 1e-15) ? (step - (Kp_t - target) / Kpp_t) : (0.5 * (t_lo + t_hi));
        break;
      }
      t_hi = step;
      step *= 2.0;
      if (step < -64.0) { t_lo = -64.0; break; }
    }
  }
  if (!already_conv) {
    if (!R_FINITE(t) || t <= t_lo || t >= t_hi) t = 0.5 * (t_lo + t_hi);
    for (int it = 0; it < 28; it++) {
      K_f = 0.0; Kp_f = 0.0; Kpp_f = 0.0;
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
            signed_cgf_t(fmin(Ns, mp[s]), fmin(Ns, mn[s]), Ns, ref_pos[s], ref_neg[s], t, &k0, &kp0, &kpp0);
          } else {
            double Mks = fmin(Ns, mt[s]);
            hyper_cgf_t(Mks, fmax(0.0, Ns - Mks), ms, t, &k0, &kp0, &kpp0);
          }
          K_f += k0; Kp_f += kp0; Kpp_f += kpp0;
        }
      }
      double diff = Kp_f - target;
      if (fabs(diff) <= 1e-8 * fmax(1.0, fabs(target))) break;
      if (diff > 0.0) t_hi = t; else t_lo = t;
      if (t_hi - t_lo <= 1e-11 * fmax(1.0, fabs(t))) break;
      double t_new = (Kpp_f > 1e-15) ? (t - diff / Kpp_f) : (0.5 * (t_lo + t_hi));
      if (!R_FINITE(t_new) || t_new <= t_lo + 0.02 * (t_hi - t_lo) || t_new >= t_hi - 0.02 * (t_hi - t_lo)) {
        t_new = 0.5 * (t_lo + t_hi);
      }
      t = t_new;
    }
  }
  return saddlepoint_cc1_tail_log(target, sum_mu, sd_s, t, K_f, Kpp_f, 1.0, method_out);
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

  double *dp_a   = (double *) checked_r_alloc(2050u, sizeof(double));
  double *dp_b   = (double *) checked_r_alloc(2050u, sizeof(double));
  double *lpmf_k = (double *) checked_r_alloc(2050u, sizeof(double));
  double *lsuf_k = (double *) checked_r_alloc(2050u, sizeof(double));
  double *tmp_hp = (double *) checked_r_alloc(2050u, sizeof(double));
  double *tmp_hm = (double *) checked_r_alloc(2050u, sizeof(double));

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

/* Open-addressed 64-bit hash maps for auxiliary-state watched Curveball:
 *   1. ht_ck : (cell_key, cls) -> pos   (per-class exact edge lookup in O(1), zero collisions)
 *   2. ht_occ: cell_key -> (occ_cnt, head_slot) + doubly-linked slot list + ov_slots[]
 *      so overlap count V = sum max(0, occ - 1) and active overlapping slots are O(1) maintained.
 * Both tables use backward-shift deletion (zero tombstones). */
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

static inline size_t ht_slot_ck(uint64_t key, uint16_t cls, size_t mask) {
  uint64_t x = key ^ ((uint64_t)cls * 0x9e3779b97f4a7c15ULL);
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  x ^= (x >> 31);
  return (size_t)x & mask;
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
  /* Per-class exact hash table: (cell_key, cls) -> pos */
  uint64_t *ht_ck_key;
  uint16_t *ht_ck_cls;
  int      *ht_ck_pos;
  /* Per-cell occupancy hash table: cell_key -> (occ_cnt, head_slot) */
  uint64_t *ht_occ_key;
  uint16_t *ht_occ_cnt;
  int      *ht_occ_head;
  size_t    ht_cap;
  size_t    ht_mask;
  /* Per-slot doubly-linked list on shared cell & O(1) overlapping-slot registry */
  int      *occ_prev;
  int      *occ_next;
  int      *ov_slots;
  int      *ov_pos;
  int      *ov_cls_cnt;
  int       n_ov;
  int       V;
  int       E_tot;
  int       has_tri_cls;
  double    beta;
  int       n_cls;
  int      *E_cls;
  int      *cls_off;
  int      *n_act;
  int      *n_loops;
  int     **row_off;
  int     **act_rows;
  int     **adj_col;
  int     **adj_row;
  int     **e_u;
  int     **e_v;
  int      *any_act_rows;
  int       n_any_act;
  int      *any_act_cols;
  int       n_any_act_cols;
  int      *pool_u;
  int      *pool_v;
  uint16_t *pool_cls;
  int      *pool_pos;
  /* Directed static all-class row incidence & dynamic all-class column doubly-linked list */
  int      *row_head;
  int      *row_next;
  int      *col_head;
  int      *col_prev;
  int      *col_next;
  /* Undirected dynamic all-class vertex doubly-linked incidence list (2 half-edges/slot) */
  int      *v_head;
  int      *v_prev;
  int      *v_next;
  int       burn_in;
  int       thin;
  int       can_move;
  int       is_packed;
  /* Precomputed state-invariant active-class lists (replaces O(n_cls) scan per MCMC step) */
  int      *cb_cls;
  int      *tri_cls;
  int      *xa_cls;
  int      *rot_cls;
  int       n_cb;
  int       n_tri;
  int       n_x4;
  int       n_rot;
} CbRepState;

typedef struct {
  int     *pos_a;
  int     *pos_b;
  int     *pool;
  int     *e_u_col;
  int     *e_v_col;
  int     *e_nxt;
  uint8_t *orig_side;
  int     *hc_head;
  int     *hc_outdeg;
  int     *hc_indeg;
  int     *hc_cyc_e;
  uint8_t *hc_vis;
  int     *cb_cls;
  int     *tri_cls;
  int     *xa_cls;
  int     *rot_cls;
} CbWork;

static inline int ht_ck_contains(const CbRepState *st, uint64_t key, uint16_t cls) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot_ck(key, cls, mask);
  while (st->ht_ck_key[i] != 0ULL) {
    if (st->ht_ck_key[i] == key && st->ht_ck_cls[i] == cls) return 1;
    i = (i + 1) & mask;
  }
  return 0;
}

static inline int ht_ck_find(const CbRepState *st, uint64_t key, uint16_t cls, int *out_pos) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot_ck(key, cls, mask);
  while (st->ht_ck_key[i] != 0ULL) {
    if (st->ht_ck_key[i] == key && st->ht_ck_cls[i] == cls) {
      if (out_pos) *out_pos = st->ht_ck_pos[i];
      return 1;
    }
    i = (i + 1) & mask;
  }
  return 0;
}

static inline void ht_ck_insert(CbRepState *st, uint64_t key, uint16_t cls, int pos) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot_ck(key, cls, mask);
  while (st->ht_ck_key[i] != 0ULL) {
    if (st->ht_ck_key[i] == key && st->ht_ck_cls[i] == cls) {
      st->ht_ck_pos[i] = pos;
      return;
    }
    i = (i + 1) & mask;
  }
  st->ht_ck_key[i] = key;
  st->ht_ck_cls[i] = cls;
  st->ht_ck_pos[i] = pos;
}

static inline void ht_ck_delete(CbRepState *st, uint64_t key, uint16_t cls) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot_ck(key, cls, mask);
  while (st->ht_ck_key[i] != 0ULL) {
    if (st->ht_ck_key[i] == key && st->ht_ck_cls[i] == cls) {
      size_t hole = i;
      size_t cur = (hole + 1) & mask;
      while (st->ht_ck_key[cur] != 0ULL) {
        size_t home = ht_slot_ck(st->ht_ck_key[cur], st->ht_ck_cls[cur], mask);
        if (((cur - home) & mask) >= ((cur - hole) & mask)) {
          st->ht_ck_key[hole] = st->ht_ck_key[cur];
          st->ht_ck_cls[hole] = st->ht_ck_cls[cur];
          st->ht_ck_pos[hole] = st->ht_ck_pos[cur];
          hole = cur;
        }
        cur = (cur + 1) & mask;
      }
      st->ht_ck_key[hole] = 0ULL;
      return;
    }
    i = (i + 1) & mask;
  }
}

static inline int ht_occ_count(const CbRepState *st, uint64_t key) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot(key, mask);
  while (st->ht_occ_key[i] != 0ULL) {
    if (st->ht_occ_key[i] == key) return (int)st->ht_occ_cnt[i];
    i = (i + 1) & mask;
  }
  return 0;
}

static inline int ht_occ_contains(const CbRepState *st, uint64_t key) {
  return ht_occ_count(st, key) > 0;
}

/* Exact unique occupant lookup when V == 0 (for P_zero moves and sample recording) */
static inline int ht_occ_find_unique(
  const CbRepState *st, uint64_t key, int *out_cls, int *out_pos
) {
  size_t mask = st->ht_mask;
  size_t i = ht_slot(key, mask);
  while (st->ht_occ_key[i] != 0ULL) {
    if (st->ht_occ_key[i] == key) {
      int sl = st->ht_occ_head[i];
      if (out_cls) *out_cls = (int)st->pool_cls[sl];
      if (out_pos) *out_pos = st->pool_pos[sl];
      return 1;
    }
    i = (i + 1) & mask;
  }
  return 0;
}

static inline void cb_ov_push(CbRepState *st, int slot) {
  if (st->ov_pos[slot] < 0) {
    int idx = st->n_ov++;
    st->ov_slots[idx] = slot;
    st->ov_pos[slot] = idx;
    st->ov_cls_cnt[st->pool_cls[slot]]++;
  }
}

static inline void cb_ov_pop(CbRepState *st, int slot) {
  int idx = st->ov_pos[slot];
  if (idx >= 0) {
    int last_slot = st->ov_slots[--st->n_ov];
    if (idx < st->n_ov) {
      st->ov_slots[idx] = last_slot;
      st->ov_pos[last_slot] = idx;
    }
    st->ov_pos[slot] = -1;
    st->ov_cls_cnt[st->pool_cls[slot]]--;
  }
}

/* Atomically add (key, cls, pos) to both ht_ck and ht_occ + update V & ov_slots in O(1) */
static inline void cb_idx_add(CbRepState *st, uint64_t key, uint16_t cls, int pos) {
  int slot = st->cls_off[cls] + pos;
  ht_ck_insert(st, key, cls, pos);
  size_t mask = st->ht_mask;
  size_t i = ht_slot(key, mask);
  while (st->ht_occ_key[i] != 0ULL) {
    if (st->ht_occ_key[i] == key) {
      uint16_t old_occ = st->ht_occ_cnt[i];
      int old_head = st->ht_occ_head[i];
      st->occ_prev[slot] = -1;
      st->occ_next[slot] = old_head;
      if (old_head >= 0) st->occ_prev[old_head] = slot;
      st->ht_occ_head[i] = slot;
      st->ht_occ_cnt[i] = (uint16_t)(old_occ + 1u);
      st->V++;
      if (old_occ == 1u) cb_ov_push(st, old_head);
      cb_ov_push(st, slot);
      return;
    }
    i = (i + 1) & mask;
  }
  st->ht_occ_key[i] = key;
  st->ht_occ_cnt[i] = 1u;
  st->ht_occ_head[i] = slot;
  st->occ_prev[slot] = -1;
  st->occ_next[slot] = -1;
}

/* Atomically remove (key, cls, pos) from both ht_ck and ht_occ + update V & ov_slots in O(1) */
static inline void cb_idx_del(CbRepState *st, uint64_t key, uint16_t cls, int pos) {
  int slot = st->cls_off[cls] + pos;
  ht_ck_delete(st, key, cls);
  size_t mask = st->ht_mask;
  size_t i = ht_slot(key, mask);
  while (st->ht_occ_key[i] != 0ULL) {
    if (st->ht_occ_key[i] == key) {
      uint16_t old_occ = st->ht_occ_cnt[i];
      int pr = st->occ_prev[slot], nx = st->occ_next[slot];
      if (pr >= 0) st->occ_next[pr] = nx; else st->ht_occ_head[i] = nx;
      if (nx >= 0) st->occ_prev[nx] = pr;
      st->occ_prev[slot] = -1;
      st->occ_next[slot] = -1;
      if (old_occ <= 1u) {
        size_t hole = i;
        size_t cur = (hole + 1) & mask;
        while (st->ht_occ_key[cur] != 0ULL) {
          size_t home = ht_slot(st->ht_occ_key[cur], mask);
          if (((cur - home) & mask) >= ((cur - hole) & mask)) {
            st->ht_occ_key[hole]  = st->ht_occ_key[cur];
            st->ht_occ_cnt[hole]  = st->ht_occ_cnt[cur];
            st->ht_occ_head[hole] = st->ht_occ_head[cur];
            hole = cur;
          }
          cur = (cur + 1) & mask;
        }
        st->ht_occ_key[hole] = 0ULL;
        st->ht_occ_cnt[hole] = 0u;
        st->ht_occ_head[hole] = -1;
      } else {
        st->ht_occ_cnt[i] = (uint16_t)(old_occ - 1u);
        st->V--;
        cb_ov_pop(st, slot);
        if (old_occ == 2u) {
          int rem_slot = st->ht_occ_head[i];
          if (rem_slot >= 0) cb_ov_pop(st, rem_slot);
        }
      }
      return;
    }
    i = (i + 1) & mask;
  }
}

static inline double cb_p1_slot(int slot_is_ov, int n_ov, int E_tot) {
  if (n_ov <= 0) return 1.0 / (double)E_tot;
  return (0.5 / (double)E_tot) + (slot_is_ov ? (0.5 / (double)n_ov) : 0.0);
}

/* Exact unordered-pair proposal density for 50/50 Branch A (single-ov/uniform) +
 * Branch B (double-ov same-class targeted) auxiliary 2-edge swap. */
static inline double cb_q_pair(int ov1, int ov2, int n_ov, int kc, int Ec, int E_tot) {
  if (n_ov <= 0) {
    return 2.0 / ((double)E_tot * (double)(Ec - 1));
  }
  double qA = (cb_p1_slot(ov1, n_ov, E_tot) + cb_p1_slot(ov2, n_ov, E_tot)) / (double)(Ec - 1);
  double qB = (ov1 && ov2 && kc >= 2) ? (2.0 / ((double)n_ov * (double)(kc - 1))) : 0.0;
  return 0.5 * qA + 0.5 * qB;
}

static inline int cb_pick_ov_partner_same_cls(
  const CbRepState *st, int s1, int c, int kc, uint64_t *rng_state
) {
  int r2 = rng_bounded_int(rng_state, kc - 1);
  uint16_t cu = (uint16_t)c;
  for (int i = 0; i < st->n_ov; i++) {
    int sl = st->ov_slots[i];
    if (sl != s1 && st->pool_cls[sl] == cu) {
      if (r2-- == 0) return st->pool_pos[sl];
    }
  }
  return -1;
}

static inline int cb_pick_first_slot(const CbRepState *st, uint64_t *rng_state) {
  if (st->n_ov > 0 && (splitmix64_next(rng_state) & 1ULL)) {
    return st->ov_slots[rng_bounded_int(rng_state, st->n_ov)];
  }
  return rng_bounded_int(rng_state, st->E_tot);
}

static inline int cb_nov_dec(int old_occ) {
  if (old_occ == 2) return -2;
  if (old_occ > 2)  return -1;
  return 0;
}

static inline int cb_nov_inc(int old_occ) {
  if (old_occ == 1) return 2;
  if (old_occ > 1)  return 1;
  return 0;
}

static inline double rng_u01(uint64_t *rng_state) {
  return (double)(splitmix64_next(rng_state) >> 11) * (1.0 / 9007199254740992.0);
}

static inline void cb_col_unlink(CbRepState *st, int slot, int col) {
  int pr = st->col_prev[slot], nx = st->col_next[slot];
  if (pr >= 0) st->col_next[pr] = nx; else st->col_head[col] = nx;
  if (nx >= 0) st->col_prev[nx] = pr;
  st->col_prev[slot] = -1;
  st->col_next[slot] = -1;
}

static inline void cb_col_link(CbRepState *st, int slot, int col) {
  int hd = st->col_head[col];
  st->col_prev[slot] = -1;
  st->col_next[slot] = hd;
  if (hd >= 0) st->col_prev[hd] = slot;
  st->col_head[col] = slot;
}

static inline void cb_col_move(CbRepState *st, int cls, int pos, int old_col, int new_col) {
  if (old_col == new_col) return;
  int slot = st->cls_off[cls] + pos;
  cb_col_unlink(st, slot, old_col);
  cb_col_link(st, slot, new_col);
}

static inline void cb_undir_he_unlink(CbRepState *st, int he, int v) {
  int pr = st->v_prev[he], nx = st->v_next[he];
  if (pr >= 0) st->v_next[pr] = nx; else st->v_head[v] = nx;
  if (nx >= 0) st->v_prev[nx] = pr;
  st->v_prev[he] = -2;
  st->v_next[he] = -2;
}

static inline void cb_undir_he_link(CbRepState *st, int he, int v) {
  int hd = st->v_head[v];
  st->v_prev[he] = -1;
  st->v_next[he] = hd;
  if (hd >= 0) st->v_prev[hd] = he;
  st->v_head[v] = he;
}

static inline void cb_undir_unlink(CbRepState *st, int cls, int pos) {
  int slot = st->cls_off[cls] + pos;
  int u = st->e_u[cls][pos], v = st->e_v[cls][pos];
  cb_undir_he_unlink(st, 2 * slot, u);
  if (u != v) cb_undir_he_unlink(st, 2 * slot + 1, v);
}

static inline void cb_undir_link(CbRepState *st, int cls, int pos, int u, int v) {
  int slot = st->cls_off[cls] + pos;
  st->e_u[cls][pos] = u;
  st->e_v[cls][pos] = v;
  cb_undir_he_link(st, 2 * slot, u);
  if (u != v) {
    cb_undir_he_link(st, 2 * slot + 1, v);
  } else {
    st->v_prev[2 * slot + 1] = -2;
    st->v_next[2 * slot + 1] = -2;
  }
}

/* Shared directed 1-core peel + unbounded simple directed cycle finder on H_core (exact MH = 1.0) */
static int hc_find_simple_cycle(
  int n_cls, int m_edges,
  const int *e_u_col, const int *e_v_col, uint8_t *orig_side, int *e_nxt,
  int *head, int *outdeg, int *indeg, int *cyc_e, uint8_t *vis,
  uint64_t *rng_state
) {
  if (m_edges < 2) return 0;
  int changed_peel = 1;
  while (changed_peel) {
    changed_peel = 0;
    for (int e = 0; e < m_edges; e++) {
      if (!orig_side[e]) continue;
      int u = e_u_col[e], v = e_v_col[e];
      if (indeg[u] == 0 || outdeg[u] == 0 || indeg[v] == 0 || outdeg[v] == 0) {
        orig_side[e] = 0u;
        outdeg[u]--;
        indeg[v]--;
        changed_peel = 1;
      }
    }
  }
  int m_core = 0;
  for (int e = 0; e < m_edges; e++) {
    if (!orig_side[e]) continue;
    int u = e_u_col[e];
    e_nxt[e] = head[u];
    head[u] = e;
    m_core++;
  }
  if (m_core < 2) return 0;

  int pick_k = rng_bounded_int(rng_state, m_core);
  int e0 = -1;
  for (int e = 0; e < m_edges; e++) {
    if (!orig_side[e]) continue;
    if (pick_k-- == 0) { e0 = e; break; }
  }
  if (e0 < 0) return 0;
  int v0 = e_u_col[e0];
  int cur = e_v_col[e0];
  int max_L = n_cls + 1;
  memset(vis, 0, (size_t)(n_cls + 1) * sizeof(uint8_t));
  cyc_e[0] = e0;
  vis[v0] = 1u;
  int L = 1;
  while (cur != v0) {
    if (L >= max_L) return 0;
    int d = outdeg[cur];
    if (d <= 0) return 0;
    int step_k = rng_bounded_int(rng_state, d);
    int ek = head[cur];
    while (step_k-- > 0) ek = e_nxt[ek];
    int nxt = e_v_col[ek];
    if (nxt != v0 && vis[nxt]) return 0;
    vis[cur] = 1u;
    cyc_e[L++] = ek;
    cur = nxt;
  }
  return L;
}

/* Directed multi-shell ergodic step (moves 0..5):
 *   0 = within-class Curveball
 *   1 = Berger & Mueller-Hannemann directed 3-cycle (single/cross-class)
 *   2 = unified cross-class alternating 4-cycle
 *   3 = row-pair H_core unbounded multi-color cycle trade (MH = 1.0)
 *   4 = col-pair H_core unbounded multi-color cycle trade (MH = 1.0)
 *   5 = single/dual-class 3-edge column rotation (6-cycle, MH = 1.0) */
static int cb_step_directed(
  CbRepState *st, int n_cls, int exclude_self, int is_dense_packed,
  const int *self_col, const int *self_row,
  CbWork *wk, uint64_t *rng_state, int *move_used_out
) {
  const int *cb_cls  = st->cb_cls;
  const int *tri_cls = st->tri_cls;
  const int *xa_cls  = st->xa_cls;
  const int *rot_cls = st->rot_cls;
  const int n_cb  = st->n_cb;
  const int n_tri = st->n_tri;
  const int n_x4  = st->n_x4;
  const int n_rot = st->n_rot;
  int can_rhc = (n_cls >= 2 && st->n_any_act >= 2);
  int can_chc = (n_cls >= 2 && st->n_any_act_cols >= 2);
  if (n_cb == 0 && n_tri == 0 && n_x4 == 0 && n_rot == 0 && !can_rhc && !can_chc) {
    *move_used_out = -1;
    return 0;
  }

  /* State-invariant move budget depending only on fixed matrix dimensions, density & class sizes.
   * On wide rectangular GRNs (n_any_act_cols > 2 * n_any_act), shift H_core budget from row-pair
   * (O(deg_row)) to its exact transpose col-pair (O(deg_col)) while preserving positive weight on both. */
  int move = -1;
  uint64_t rv = splitmix64_next(rng_state) % 20ULL;
  if ((can_rhc || can_chc) && is_dense_packed) {
    uint64_t rhc_cut = 7ULL;
    if (can_rhc && can_chc) {
      if (st->n_any_act_cols > 2 * st->n_any_act) rhc_cut = 1ULL;
      else if (st->n_any_act > 2 * st->n_any_act_cols) rhc_cut = 11ULL;
    }
    if (rv < rhc_cut && can_rhc) move = 3;
    else if (rv < 12ULL && can_chc) move = 4;
    else if (rv < 15ULL && n_rot > 0) move = 5;
    else if (rv < 17ULL && n_cb > 0) move = 0;
    else if (rv < 19ULL && n_x4 > 0) move = 2;
    else if (n_tri > 0) move = 1;
    else if (can_chc) move = 4;
    else if (can_rhc) move = 3;
    else if (n_rot > 0) move = 5;
    else move = 0;
  } else if (can_rhc || can_chc) {
    if (rv < 14ULL && n_cb > 0) move = 0;
    else if (rv < 16ULL && can_rhc && !(can_chc && st->n_any_act_cols > 2 * st->n_any_act && rv == 15ULL)) move = 3;
    else if (rv < 17ULL && can_chc) move = 4;
    else if (rv < 18ULL && n_rot > 0) move = 5;
    else if (rv < 19ULL && n_x4 > 0) move = 2;
    else if (n_tri > 0) move = 1;
    else if (n_cb > 0) move = 0;
    else if (can_chc) move = 4;
    else if (can_rhc) move = 3;
    else move = 5;
  } else {
    if (rv < 16ULL && n_cb > 0) move = 0;
    else if (rv < 18ULL && n_rot > 0) move = 5;
    else if (n_tri > 0) move = 1;
    else if (n_cb > 0) move = 0;
    else if (n_rot > 0) move = 5;
    else { *move_used_out = -1; return 0; }
  }
  *move_used_out = move;

  if (move == 1) {
    /* Move 1: Berger & Mueller-Hannemann (2010) directed 3-cycle reorientation (single- or cross-class) */
    int c = tri_cls[rng_bounded_int(rng_state, n_tri)];
    int p1 = rng_bounded_int(rng_state, st->E_cls[c]);
    int ru = st->adj_row[c][p1];
    int v  = st->adj_col[c][p1];
    int cu = self_col[ru];
    if (cu < 0) return 0;
    int rv_idx = self_row[v];
    if (rv_idx < 0 || rv_idx == ru) return 0;
    int o2 = st->row_off[c][rv_idx], e2 = st->row_off[c][rv_idx + 1];
    if (e2 <= o2) return 0;
    int p2 = o2 + rng_bounded_int(rng_state, e2 - o2);
    int w  = st->adj_col[c][p2];
    int rw = self_row[w];
    if (rw < 0 || rw == ru || rw == rv_idx) return 0;

    int c3 = -1, p3 = -1;
    uint64_t k_old3 = pack_edge_key(rw, cu, 0);
    if (!ht_occ_find_unique(st, k_old3, &c3, &p3) || c3 != c) {
      return 0;
    }

    uint64_t k_r1 = pack_edge_key(ru, w,  0);
    uint64_t k_r2 = pack_edge_key(rv_idx, cu, 0);
    uint64_t k_r3 = pack_edge_key(rw, v,  0);
    int rc1 = -1, rq1 = -1, rc2 = -1, rq2 = -1, rc3 = -1, rq3 = -1;
    int f1 = ht_occ_find_unique(st, k_r1, &rc1, &rq1);
    int f2 = ht_occ_find_unique(st, k_r2, &rc2, &rq2);
    int f3 = ht_occ_find_unique(st, k_r3, &rc3, &rq3);

    if (!f1 && !f2 && !f3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      cb_idx_del(st, pack_edge_key(ru, v, 0), (uint16_t)c, p1);
      cb_idx_del(st, pack_edge_key(rv_idx, w, 0), (uint16_t)c, p2);
      cb_idx_del(st, k_old3, (uint16_t)c, p3);
      cb_col_move(st, c, p1, v,  w);
      cb_col_move(st, c, p2, w,  cu);
      cb_col_move(st, c, p3, cu, v);
      st->adj_col[c][p1] = w;
      st->adj_col[c][p2] = cu;
      st->adj_col[c][p3] = v;
      cb_idx_add(st, k_r1, (uint16_t)c, p1);
      cb_idx_add(st, k_r2, (uint16_t)c, p2);
      cb_idx_add(st, k_r3, (uint16_t)c, p3);
      return 1;
    }
    if (f1 && f2 && f3 && rc1 != c && rc1 == rc2 && rc2 == rc3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      uint64_t k_old1 = pack_edge_key(ru, v, 0);
      uint64_t k_old2 = pack_edge_key(rv_idx, w, 0);
      cb_idx_del(st, k_old1, (uint16_t)c,   p1);
      cb_idx_del(st, k_old2, (uint16_t)c,   p2);
      cb_idx_del(st, k_old3, (uint16_t)c,   p3);
      cb_idx_del(st, k_r1,   (uint16_t)rc1, rq1);
      cb_idx_del(st, k_r2,   (uint16_t)rc1, rq2);
      cb_idx_del(st, k_r3,   (uint16_t)rc1, rq3);
      cb_col_move(st, c,   p1,  v,  w);
      cb_col_move(st, c,   p2,  w,  cu);
      cb_col_move(st, c,   p3,  cu, v);
      cb_col_move(st, rc1, rq1, w,  v);
      cb_col_move(st, rc1, rq2, cu, w);
      cb_col_move(st, rc1, rq3, v,  cu);
      st->adj_col[c][p1] = w;
      st->adj_col[c][p2] = cu;
      st->adj_col[c][p3] = v;
      st->adj_col[rc1][rq1] = v;
      st->adj_col[rc1][rq2] = w;
      st->adj_col[rc1][rq3] = cu;
      cb_idx_add(st, k_r1,   (uint16_t)c,   p1);
      cb_idx_add(st, k_r2,   (uint16_t)c,   p2);
      cb_idx_add(st, k_r3,   (uint16_t)c,   p3);
      cb_idx_add(st, k_old1, (uint16_t)rc1, rq1);
      cb_idx_add(st, k_old2, (uint16_t)rc1, rq2);
      cb_idx_add(st, k_old3, (uint16_t)rc1, rq3);
      return 1;
    }
    return 0;
  }

  if (move == 2) {
    /* Move 2: Unified directed cross-class alternating 4-cycle flip (exact MH = 1.0) */
    int ia = rng_bounded_int(rng_state, n_x4);
    int ca = xa_cls[ia];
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
    if (!ht_occ_find_unique(st, kx1, &c1, &q1)) return 0;
    if (!ht_occ_find_unique(st, kx2, &c2, &q2)) return 0;
    if (c1 != c2 || c1 == ca) return 0;
    int cb = c1;

    if (splitmix64_next(rng_state) & 1ULL) return 0;
    uint64_t ko1 = pack_edge_key(r1, col1, 0);
    uint64_t ko2 = pack_edge_key(r2, col2, 0);
    cb_idx_del(st, ko1, (uint16_t)ca, p1);
    cb_idx_del(st, ko2, (uint16_t)ca, p2);
    cb_idx_del(st, kx1, (uint16_t)cb, q1);
    cb_idx_del(st, kx2, (uint16_t)cb, q2);
    cb_col_move(st, ca, p1, col1, col2);
    cb_col_move(st, ca, p2, col2, col1);
    cb_col_move(st, cb, q1, col2, col1);
    cb_col_move(st, cb, q2, col1, col2);
    st->adj_col[ca][p1] = col2;
    st->adj_col[ca][p2] = col1;
    st->adj_col[cb][q1] = col1;
    st->adj_col[cb][q2] = col2;
    cb_idx_add(st, kx1, (uint16_t)ca, p1);
    cb_idx_add(st, kx2, (uint16_t)ca, p2);
    cb_idx_add(st, ko1, (uint16_t)cb, q1);
    cb_idx_add(st, ko2, (uint16_t)cb, q2);
    return 1;
  }

  if (move == 5) {
    /* Move 5: Directed single- or dual-class 3-edge column rotation (6-cycle, exact MH = 1.0).
     * Unlocks parity-separated signed bipartite realizations (e.g. diag(3) - P_shift overlap-3). */
    int ca = rot_cls[rng_bounded_int(rng_state, n_rot)];
    int Ea = st->E_cls[ca];
    int p1 = rng_bounded_int(rng_state, Ea);
    int p2 = rng_bounded_int(rng_state, Ea - 1);
    if (p2 >= p1) p2++;
    int p3 = rng_bounded_int(rng_state, Ea - 2);
    int lo = (p1 < p2) ? p1 : p2, hi = (p1 < p2) ? p2 : p1;
    if (p3 >= lo) p3++;
    if (p3 >= hi) p3++;

    int r1 = st->adj_row[ca][p1], c1 = st->adj_col[ca][p1];
    int r2 = st->adj_row[ca][p2], c2 = st->adj_col[ca][p2];
    int r3 = st->adj_row[ca][p3], c3 = st->adj_col[ca][p3];
    if (r1 == r2 || r1 == r3 || r2 == r3 || c1 == c2 || c1 == c3 || c2 == c3) return 0;
    if (exclude_self && (c2 == self_col[r1] || c3 == self_col[r2] || c1 == self_col[r3])) return 0;

    uint64_t kd1 = pack_edge_key(r1, c2, 0);
    uint64_t kd2 = pack_edge_key(r2, c3, 0);
    uint64_t kd3 = pack_edge_key(r3, c1, 0);
    int cb1 = -1, q1 = -1, cb2 = -1, q2 = -1, cb3 = -1, q3 = -1;
    int f1 = ht_occ_find_unique(st, kd1, &cb1, &q1);
    int f2 = ht_occ_find_unique(st, kd2, &cb2, &q2);
    int f3 = ht_occ_find_unique(st, kd3, &cb3, &q3);

    if (!f1 && !f2 && !f3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      cb_idx_del(st, pack_edge_key(r1, c1, 0), (uint16_t)ca, p1);
      cb_idx_del(st, pack_edge_key(r2, c2, 0), (uint16_t)ca, p2);
      cb_idx_del(st, pack_edge_key(r3, c3, 0), (uint16_t)ca, p3);
      cb_col_move(st, ca, p1, c1, c2);
      cb_col_move(st, ca, p2, c2, c3);
      cb_col_move(st, ca, p3, c3, c1);
      st->adj_col[ca][p1] = c2;
      st->adj_col[ca][p2] = c3;
      st->adj_col[ca][p3] = c1;
      cb_idx_add(st, kd1, (uint16_t)ca, p1);
      cb_idx_add(st, kd2, (uint16_t)ca, p2);
      cb_idx_add(st, kd3, (uint16_t)ca, p3);
      return 1;
    }
    if (f1 && f2 && f3 && cb1 != ca && cb1 == cb2 && cb2 == cb3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      int cb = cb1;
      uint64_t ko1 = pack_edge_key(r1, c1, 0);
      uint64_t ko2 = pack_edge_key(r2, c2, 0);
      uint64_t ko3 = pack_edge_key(r3, c3, 0);
      cb_idx_del(st, ko1, (uint16_t)ca, p1);
      cb_idx_del(st, ko2, (uint16_t)ca, p2);
      cb_idx_del(st, ko3, (uint16_t)ca, p3);
      cb_idx_del(st, kd1, (uint16_t)cb, q1);
      cb_idx_del(st, kd2, (uint16_t)cb, q2);
      cb_idx_del(st, kd3, (uint16_t)cb, q3);
      cb_col_move(st, ca, p1, c1, c2);
      cb_col_move(st, ca, p2, c2, c3);
      cb_col_move(st, ca, p3, c3, c1);
      cb_col_move(st, cb, q1, c2, c1);
      cb_col_move(st, cb, q2, c3, c2);
      cb_col_move(st, cb, q3, c1, c3);
      st->adj_col[ca][p1] = c2;
      st->adj_col[ca][p2] = c3;
      st->adj_col[ca][p3] = c1;
      st->adj_col[cb][q1] = c1;
      st->adj_col[cb][q2] = c2;
      st->adj_col[cb][q3] = c3;
      cb_idx_add(st, kd1, (uint16_t)ca, p1);
      cb_idx_add(st, kd2, (uint16_t)ca, p2);
      cb_idx_add(st, kd3, (uint16_t)ca, p3);
      cb_idx_add(st, ko1, (uint16_t)cb, q1);
      cb_idx_add(st, ko2, (uint16_t)cb, q2);
      cb_idx_add(st, ko3, (uint16_t)cb, q3);
      return 1;
    }
    return 0;
  }

  if (move == 3) {
    /* Move 3: Exact reversible unbounded-length multi-color row-pair H_core cycle trade (MH = 1.0)
     * Uses static all-class row incidence list: O(deg(r1) + deg(r2)), independent of n_cls! */
    int i1 = rng_bounded_int(rng_state, st->n_any_act);
    int i2 = rng_bounded_int(rng_state, st->n_any_act - 1);
    if (i2 >= i1) i2++;
    int r1 = st->any_act_rows[i1];
    int r2 = st->any_act_rows[i2];
    int sc1 = exclude_self ? self_col[r1] : -1;
    int sc2 = exclude_self ? self_col[r2] : -1;

    int *pos_a = wk->pos_a, *pos_b = wk->pos_b, *e_col = wk->pool;
    int *e_u_col = wk->e_u_col, *e_v_col = wk->e_v_col, *e_nxt = wk->e_nxt;
    uint8_t *orig_side = wk->orig_side;
    int *head = wk->hc_head, *outdeg = wk->hc_outdeg, *indeg = wk->hc_indeg;
    for (int c = 0; c <= n_cls; c++) { head[c] = -1; outdeg[c] = 0; indeg[c] = 0; }
    int m_edges = 0;

    for (int sl = st->row_head[r1]; sl >= 0; sl = st->row_next[sl]) {
      int c = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int col = st->adj_col[c][p];
      if (exclude_self && (col == sc1 || col == sc2)) continue;
      int c2 = -1, p2 = -1;
      int f2 = ht_occ_find_unique(st, pack_edge_key(r2, col, 0), &c2, &p2);
      if (f2 && c2 == c) continue;
      int u = c + 1;
      int v = f2 ? (c2 + 1) : 0;
      pos_a[m_edges] = p;
      pos_b[m_edges] = f2 ? p2 : -1;
      e_col[m_edges] = col;
      e_u_col[m_edges] = u;
      e_v_col[m_edges] = v;
      orig_side[m_edges] = 1u;
      outdeg[u]++;
      indeg[v]++;
      m_edges++;
    }
    for (int sl = st->row_head[r2]; sl >= 0; sl = st->row_next[sl]) {
      int c = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int col = st->adj_col[c][p];
      if (exclude_self && (col == sc1 || col == sc2)) continue;
      if (ht_occ_contains(st, pack_edge_key(r1, col, 0))) continue;
      int v = c + 1;
      pos_a[m_edges] = -1;
      pos_b[m_edges] = p;
      e_col[m_edges] = col;
      e_u_col[m_edges] = 0;
      e_v_col[m_edges] = v;
      orig_side[m_edges] = 1u;
      outdeg[0]++;
      indeg[v]++;
      m_edges++;
    }
    int L = hc_find_simple_cycle(n_cls, m_edges, e_u_col, e_v_col, orig_side, e_nxt,
                                 head, outdeg, indeg, wk->hc_cyc_e, wk->hc_vis, rng_state);
    if (L < 2) return 0;
    if (splitmix64_next(rng_state) & 1ULL) return 0;

    int *cyc_e = wk->hc_cyc_e;
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int col = e_col[ek];
      int u = e_u_col[ek], v = e_v_col[ek];
      if (u > 0) cb_idx_del(st, pack_edge_key(r1, col, 0), (uint16_t)(u - 1), pos_a[ek]);
      if (v > 0) cb_idx_del(st, pack_edge_key(r2, col, 0), (uint16_t)(v - 1), pos_b[ek]);
    }
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int u = e_u_col[ek];
      if (u == 0) continue;
      int cls = u - 1;
      int ek_prv = cyc_e[(i + L - 1) % L];
      int col_i = e_col[ek];
      int col_prv = e_col[ek_prv];
      int p1 = pos_a[ek];
      int p2 = pos_b[ek_prv];
      cb_col_move(st, cls, p1, col_i, col_prv);
      cb_col_move(st, cls, p2, col_prv, col_i);
      st->adj_col[cls][p1] = col_prv;
      st->adj_col[cls][p2] = col_i;
      cb_idx_add(st, pack_edge_key(r1, col_prv, 0), (uint16_t)cls, p1);
      cb_idx_add(st, pack_edge_key(r2, col_i,   0), (uint16_t)cls, p2);
    }
    return 1;
  }

  if (move == 4) {
    /* Move 4: Exact reversible unbounded-length multi-color column-pair H_core cycle trade (MH = 1.0)
     * Exact transpose of Move 3: walks dynamic all-class column incidence list in O(deg(c1) + deg(c2)).
     * Every affected edge preserves its exact (class, row) slot and simply swaps c1 <-> c2! */
    int i1 = rng_bounded_int(rng_state, st->n_any_act_cols);
    int i2 = rng_bounded_int(rng_state, st->n_any_act_cols - 1);
    if (i2 >= i1) i2++;
    int c1 = st->any_act_cols[i1];
    int c2 = st->any_act_cols[i2];
    int sr1 = exclude_self ? self_row[c1] : -1;
    int sr2 = exclude_self ? self_row[c2] : -1;

    int *pos_a = wk->pos_a, *pos_b = wk->pos_b, *e_row = wk->pool;
    int *e_u_col = wk->e_u_col, *e_v_col = wk->e_v_col, *e_nxt = wk->e_nxt;
    uint8_t *orig_side = wk->orig_side;
    int *head = wk->hc_head, *outdeg = wk->hc_outdeg, *indeg = wk->hc_indeg;
    for (int c = 0; c <= n_cls; c++) { head[c] = -1; outdeg[c] = 0; indeg[c] = 0; }
    int m_edges = 0;

    for (int sl = st->col_head[c1]; sl >= 0; sl = st->col_next[sl]) {
      int cls = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int rw = st->adj_row[cls][p];
      if (exclude_self && (rw == sr1 || rw == sr2)) continue;
      int cls2 = -1, p2 = -1;
      int f2 = ht_occ_find_unique(st, pack_edge_key(rw, c2, 0), &cls2, &p2);
      if (f2 && cls2 == cls) continue;
      int u = cls + 1;
      int v = f2 ? (cls2 + 1) : 0;
      pos_a[m_edges] = p;
      pos_b[m_edges] = f2 ? p2 : -1;
      e_row[m_edges] = rw;
      e_u_col[m_edges] = u;
      e_v_col[m_edges] = v;
      orig_side[m_edges] = 1u;
      outdeg[u]++;
      indeg[v]++;
      m_edges++;
    }
    for (int sl = st->col_head[c2]; sl >= 0; sl = st->col_next[sl]) {
      int cls = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int rw = st->adj_row[cls][p];
      if (exclude_self && (rw == sr1 || rw == sr2)) continue;
      if (ht_occ_contains(st, pack_edge_key(rw, c1, 0))) continue;
      int v = cls + 1;
      pos_a[m_edges] = -1;
      pos_b[m_edges] = p;
      e_row[m_edges] = rw;
      e_u_col[m_edges] = 0;
      e_v_col[m_edges] = v;
      orig_side[m_edges] = 1u;
      outdeg[0]++;
      indeg[v]++;
      m_edges++;
    }
    int L = hc_find_simple_cycle(n_cls, m_edges, e_u_col, e_v_col, orig_side, e_nxt,
                                 head, outdeg, indeg, wk->hc_cyc_e, wk->hc_vis, rng_state);
    if (L < 2) return 0;
    if (splitmix64_next(rng_state) & 1ULL) return 0;

    int *cyc_e = wk->hc_cyc_e;
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int rw = e_row[ek];
      int u = e_u_col[ek], v = e_v_col[ek];
      if (u > 0) cb_idx_del(st, pack_edge_key(rw, c1, 0), (uint16_t)(u - 1), pos_a[ek]);
      if (v > 0) cb_idx_del(st, pack_edge_key(rw, c2, 0), (uint16_t)(v - 1), pos_b[ek]);
    }
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int rw = e_row[ek];
      int u = e_u_col[ek], v = e_v_col[ek];
      if (u > 0) {
        int cls = u - 1, p1 = pos_a[ek];
        cb_col_move(st, cls, p1, c1, c2);
        st->adj_col[cls][p1] = c2;
        cb_idx_add(st, pack_edge_key(rw, c2, 0), (uint16_t)cls, p1);
      }
      if (v > 0) {
        int cls = v - 1, p2 = pos_b[ek];
        cb_col_move(st, cls, p2, c2, c1);
        st->adj_col[cls][p2] = c1;
        cb_idx_add(st, pack_edge_key(rw, c1, 0), (uint16_t)cls, p2);
      }
    }
    return 1;
  }

  /* Move 0: Standard within-class Curveball trade avoiding self-loops and cross-class collisions */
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

  int *pos_a = wk->pos_a, *pos_b = wk->pos_b, *pool = wk->pool;
  uint8_t *orig_side = wk->orig_side;
  int na = 0, nb = 0;
  for (int p = o1; p < e1; p++) {
    int col = st->adj_col[c][p];
    if (col == sc2) continue;
    if (ht_occ_contains(st, pack_edge_key(r2, col, 0))) continue;
    pos_a[na] = p;
    pool[na] = col;
    orig_side[na] = 0u;
    na++;
  }
  for (int p = o2; p < e2; p++) {
    int col = st->adj_col[c][p];
    if (col == sc1) continue;
    if (ht_occ_contains(st, pack_edge_key(r1, col, 0))) continue;
    pos_b[nb] = p;
    pool[na + nb] = col;
    orig_side[na + nb] = 1u;
    nb++;
  }
  if (na == 0 || nb == 0) return 0;

  for (int q = 0; q < na; q++) {
    cb_idx_del(st, pack_edge_key(r1, pool[q], 0), (uint16_t)c, pos_a[q]);
  }
  for (int q = 0; q < nb; q++) {
    cb_idx_del(st, pack_edge_key(r2, pool[na + q], 0), (uint16_t)c, pos_b[q]);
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
    int old_c = st->adj_col[c][pos_a[q]];
    cb_col_move(st, c, pos_a[q], old_c, pool[q]);
    st->adj_col[c][pos_a[q]] = pool[q];
    cb_idx_add(st, pack_edge_key(r1, pool[q], 0), (uint16_t)c, pos_a[q]);
  }
  for (int q = 0; q < nb; q++) {
    int old_c = st->adj_col[c][pos_b[q]];
    cb_col_move(st, c, pos_b[q], old_c, pool[na + q]);
    st->adj_col[c][pos_b[q]] = pool[na + q];
    cb_idx_add(st, pack_edge_key(r2, pool[na + q], 0), (uint16_t)c, pos_b[q]);
  }
  return changed;
}

/* Undirected multi-shell ergodic step (moves 0..4):
 *   0 = Fosdick et al. (2018) single-class loopy/simple 2-edge swap (exact MH)
 *   1 = unified cross-class loopy/simple 2-edge swap (exact (Ea, Eb, loop) MH)
 *   2 = Nishimura (2018) single- or cross-class 3-loop <-> triangle (exact MH)
 *   3 = vertex-pair H_core unbounded multi-color cycle trade (exact MH = 1.0)
 *   4 = single- or cross-class simple 3-edge alternating 6-cycle (exact MH = 1.0) */
static int cb_step_undirected(
  CbRepState *st, int n_cls, int exclude_self,
  CbWork *wk, uint64_t *rng_state, int *move_used_out
) {
  int *sw_cls = wk->cb_cls;
  int *lp_cls = wk->tri_cls;
  int *cyc6_cls = wk->rot_cls;
  int n_sw = 0, n_lp = 0, n_6c = 0;
  for (int c = 0; c < n_cls; c++) {
    if (st->E_cls[c] >= 2) sw_cls[n_sw++] = c;
    if (st->E_cls[c] >= 3) {
      cyc6_cls[n_6c++] = c;
      if (!exclude_self) lp_cls[n_lp++] = c;
    }
  }
  int can_vhc = (n_cls >= 2 && st->n_any_act >= 2);
  if (n_sw == 0 && n_lp == 0 && n_6c == 0 && !can_vhc) {
    *move_used_out = -1;
    return 0;
  }

  int move = -1;
  uint64_t rv = splitmix64_next(rng_state) % 20ULL;
  if (can_vhc) {
    if (rv < 6ULL) move = 3;
    else if (rv < 11ULL && n_sw > 0) move = 0;
    else if (rv < 15ULL && n_sw >= 2) move = 1;
    else if (rv < 18ULL && n_6c > 0) move = 4;
    else if (!exclude_self && n_lp > 0) move = 2;
    else if (n_sw > 0) move = 0;
    else move = 3;
  } else {
    if (rv < 14ULL && n_sw > 0) move = 0;
    else if (rv < 18ULL && !exclude_self && n_lp > 0) move = 2;
    else if (n_6c > 0) move = 4;
    else if (n_sw > 0) move = 0;
    else if (!exclude_self && n_lp > 0) move = 2;
    else { *move_used_out = -1; return 0; }
  }
  *move_used_out = move;

  if (move == 3) {
    /* Move 3: Exact reversible unbounded-length undirected vertex-pair H_core cycle trade (MH = 1.0)
     * Walks dynamic all-class vertex incidence list in O(deg(u) + deg(v)); unlocks all 12,573 5-vertex signed groups! */
    int i1 = rng_bounded_int(rng_state, st->n_any_act);
    int i2 = rng_bounded_int(rng_state, st->n_any_act - 1);
    if (i2 >= i1) i2++;
    int u_v = st->any_act_rows[i1];
    int v_v = st->any_act_rows[i2];

    int *pos_a = wk->pos_a, *pos_b = wk->pos_b, *e_w = wk->pool;
    int *e_u_col = wk->e_u_col, *e_v_col = wk->e_v_col, *e_nxt = wk->e_nxt;
    uint8_t *orig_side = wk->orig_side;
    int *head = wk->hc_head, *outdeg = wk->hc_outdeg, *indeg = wk->hc_indeg;
    for (int c = 0; c <= n_cls; c++) { head[c] = -1; outdeg[c] = 0; indeg[c] = 0; }
    int m_edges = 0;

    for (int he = st->v_head[u_v]; he >= 0; he = st->v_next[he]) {
      int sl = he >> 1;
      int cls = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int a = st->e_u[cls][p], b = st->e_v[cls][p];
      if (a == b) continue; /* skip self-loops */
      int w = (a == u_v) ? b : a;
      if (w == v_v) continue; /* skip edge (u_v, v_v) */
      int c2 = -1, p2 = -1;
      int f2 = ht_occ_find_unique(st, pack_edge_key(v_v, w, 1), &c2, &p2);
      if (f2 && c2 == cls) continue;
      int uc = cls + 1;
      int vc = f2 ? (c2 + 1) : 0;
      pos_a[m_edges] = p;
      pos_b[m_edges] = f2 ? p2 : -1;
      e_w[m_edges] = w;
      e_u_col[m_edges] = uc;
      e_v_col[m_edges] = vc;
      orig_side[m_edges] = 1u;
      outdeg[uc]++;
      indeg[vc]++;
      m_edges++;
    }
    for (int he = st->v_head[v_v]; he >= 0; he = st->v_next[he]) {
      int sl = he >> 1;
      int cls = (int)st->pool_cls[sl];
      int p = st->pool_pos[sl];
      int a = st->e_u[cls][p], b = st->e_v[cls][p];
      if (a == b) continue;
      int w = (a == v_v) ? b : a;
      if (w == u_v) continue;
      if (ht_occ_contains(st, pack_edge_key(u_v, w, 1))) continue;
      int vc = cls + 1;
      pos_a[m_edges] = -1;
      pos_b[m_edges] = p;
      e_w[m_edges] = w;
      e_u_col[m_edges] = 0;
      e_v_col[m_edges] = vc;
      orig_side[m_edges] = 1u;
      outdeg[0]++;
      indeg[vc]++;
      m_edges++;
    }
    int L = hc_find_simple_cycle(n_cls, m_edges, e_u_col, e_v_col, orig_side, e_nxt,
                                 head, outdeg, indeg, wk->hc_cyc_e, wk->hc_vis, rng_state);
    if (L < 2) return 0;
    if (splitmix64_next(rng_state) & 1ULL) return 0;

    int *cyc_e = wk->hc_cyc_e;
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int w = e_w[ek];
      int uc = e_u_col[ek], vc = e_v_col[ek];
      if (uc > 0) {
        cb_undir_unlink(st, uc - 1, pos_a[ek]);
        cb_idx_del(st, pack_edge_key(u_v, w, 1), (uint16_t)(uc - 1), pos_a[ek]);
      }
      if (vc > 0) {
        cb_undir_unlink(st, vc - 1, pos_b[ek]);
        cb_idx_del(st, pack_edge_key(v_v, w, 1), (uint16_t)(vc - 1), pos_b[ek]);
      }
    }
    for (int i = 0; i < L; i++) {
      int ek = cyc_e[i];
      int w = e_w[ek];
      int uc = e_u_col[ek], vc = e_v_col[ek];
      if (uc > 0) {
        int cls = uc - 1, p1 = pos_a[ek];
        int x = (v_v < w) ? v_v : w, y = (v_v < w) ? w : v_v;
        cb_undir_link(st, cls, p1, x, y);
        cb_idx_add(st, pack_edge_key(x, y, 1), (uint16_t)cls, p1);
      }
      if (vc > 0) {
        int cls = vc - 1, p2 = pos_b[ek];
        int x = (u_v < w) ? u_v : w, y = (u_v < w) ? w : u_v;
        cb_undir_link(st, cls, p2, x, y);
        cb_idx_add(st, pack_edge_key(x, y, 1), (uint16_t)cls, p2);
      }
    }
    return 1;
  }

  if (move == 4) {
    /* Move 4: Undirected single- or cross-class simple 3-edge alternating 6-cycle (exact MH = 1.0) */
    int ca = cyc6_cls[rng_bounded_int(rng_state, n_6c)];
    int Ea = st->E_cls[ca];
    int i1 = rng_bounded_int(rng_state, Ea);
    int i2 = rng_bounded_int(rng_state, Ea - 1);
    if (i2 >= i1) i2++;
    int i3 = rng_bounded_int(rng_state, Ea - 2);
    int lo = (i1 < i2) ? i1 : i2, hi = (i1 < i2) ? i2 : i1;
    if (i3 >= lo) i3++;
    if (i3 >= hi) i3++;

    int a1 = st->e_u[ca][i1], b1 = st->e_v[ca][i1];
    int a2 = st->e_u[ca][i2], b2 = st->e_v[ca][i2];
    int a3 = st->e_u[ca][i3], b3 = st->e_v[ca][i3];
    /* Restrict to non-loop edges so each oriented pairing is strictly bijective (MH = 1.0) */
    if (a1 == b1 || a2 == b2 || a3 == b3) return 0;

    uint64_t bits = splitmix64_next(rng_state);
    if (bits & 1ULL) { int t = a1; a1 = b1; b1 = t; }
    if (bits & 2ULL) { int t = a2; a2 = b2; b2 = t; }
    if (bits & 4ULL) { int t = a3; a3 = b3; b3 = t; }
    int x1 = b1, y1 = a2;
    int x2 = b2, y2 = a3;
    int x3 = b3, y3 = a1;
    if (x1 == y1 || x2 == y2 || x3 == y3) return 0;
    if (x1 > y1) { int t = x1; x1 = y1; y1 = t; }
    if (x2 > y2) { int t = x2; x2 = y2; y2 = t; }
    if (x3 > y3) { int t = x3; x3 = y3; y3 = t; }

    uint64_t k1 = pack_edge_key(x1, y1, 1);
    uint64_t k2 = pack_edge_key(x2, y2, 1);
    uint64_t k3 = pack_edge_key(x3, y3, 1);
    if (k1 == k2 || k1 == k3 || k2 == k3) return 0;
    uint64_t ok1 = pack_edge_key(st->e_u[ca][i1], st->e_v[ca][i1], 1);
    uint64_t ok2 = pack_edge_key(st->e_u[ca][i2], st->e_v[ca][i2], 1);
    uint64_t ok3 = pack_edge_key(st->e_u[ca][i3], st->e_v[ca][i3], 1);
    if (k1 == ok1 || k1 == ok2 || k1 == ok3 ||
        k2 == ok1 || k2 == ok2 || k2 == ok3 ||
        k3 == ok1 || k3 == ok2 || k3 == ok3) return 0;

    int fc1 = -1, j1 = -1, fc2 = -1, j2 = -1, fc3 = -1, j3 = -1;
    int f1 = ht_occ_find_unique(st, k1, &fc1, &j1);
    int f2 = ht_occ_find_unique(st, k2, &fc2, &j2);
    int f3 = ht_occ_find_unique(st, k3, &fc3, &j3);

    if (!f1 && !f2 && !f3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      cb_undir_unlink(st, ca, i1); cb_undir_unlink(st, ca, i2); cb_undir_unlink(st, ca, i3);
      cb_idx_del(st, ok1, (uint16_t)ca, i1);
      cb_idx_del(st, ok2, (uint16_t)ca, i2);
      cb_idx_del(st, ok3, (uint16_t)ca, i3);
      cb_undir_link(st, ca, i1, x1, y1);
      cb_undir_link(st, ca, i2, x2, y2);
      cb_undir_link(st, ca, i3, x3, y3);
      cb_idx_add(st, k1, (uint16_t)ca, i1);
      cb_idx_add(st, k2, (uint16_t)ca, i2);
      cb_idx_add(st, k3, (uint16_t)ca, i3);
      return 1;
    }
    if (f1 && f2 && f3 && fc1 != ca && fc1 == fc2 && fc2 == fc3) {
      if (splitmix64_next(rng_state) & 1ULL) return 0;
      int cb = fc1;
      int ou1 = st->e_u[ca][i1], ov1 = st->e_v[ca][i1];
      int ou2 = st->e_u[ca][i2], ov2 = st->e_v[ca][i2];
      int ou3 = st->e_u[ca][i3], ov3 = st->e_v[ca][i3];
      cb_undir_unlink(st, ca, i1); cb_undir_unlink(st, ca, i2); cb_undir_unlink(st, ca, i3);
      cb_undir_unlink(st, cb, j1); cb_undir_unlink(st, cb, j2); cb_undir_unlink(st, cb, j3);
      cb_idx_del(st, ok1, (uint16_t)ca, i1);
      cb_idx_del(st, ok2, (uint16_t)ca, i2);
      cb_idx_del(st, ok3, (uint16_t)ca, i3);
      cb_idx_del(st, k1,  (uint16_t)cb, j1);
      cb_idx_del(st, k2,  (uint16_t)cb, j2);
      cb_idx_del(st, k3,  (uint16_t)cb, j3);
      cb_undir_link(st, ca, i1, x1, y1);
      cb_undir_link(st, ca, i2, x2, y2);
      cb_undir_link(st, ca, i3, x3, y3);
      cb_undir_link(st, cb, j1, ou1, ov1);
      cb_undir_link(st, cb, j2, ou2, ov2);
      cb_undir_link(st, cb, j3, ou3, ov3);
      cb_idx_add(st, k1,  (uint16_t)ca, i1);
      cb_idx_add(st, k2,  (uint16_t)ca, i2);
      cb_idx_add(st, k3,  (uint16_t)ca, i3);
      cb_idx_add(st, ok1, (uint16_t)cb, j1);
      cb_idx_add(st, ok2, (uint16_t)cb, j2);
      cb_idx_add(st, ok3, (uint16_t)cb, j3);
      return 1;
    }
    return 0;
  }

  if (move == 2) {
    /* Move 2: Nishimura (2018) single- or cross-class 3-loop <-> triangle move (exact MH!) */
    int c = lp_cls[rng_bounded_int(rng_state, n_lp)];
    int Ec = st->E_cls[c];
    int L = st->n_loops[c];
    int M = Ec - L;
    if (splitmix64_next(rng_state) & 1ULL) {
      /* 3-loops -> simple triangle (into empty 0 or cross-class cb!) */
      if (L < 3) return 0;
      int r0 = rng_bounded_int(rng_state, L);
      int r1 = rng_bounded_int(rng_state, L - 1);
      if (r1 >= r0) r1++;
      int r2 = rng_bounded_int(rng_state, L - 2);
      int lo = (r0 < r1) ? r0 : r1, hi = (r0 < r1) ? r1 : r0;
      if (r2 >= lo) r2++;
      if (r2 >= hi) r2++;
      int idx[3] = { -1, -1, -1 };
      int seen = 0;
      for (int p = 0; p < Ec; p++) {
        if (st->e_u[c][p] == st->e_v[c][p]) {
          if (seen == r0) idx[0] = p;
          else if (seen == r1) idx[1] = p;
          else if (seen == r2) idx[2] = p;
          seen++;
          if (idx[0] >= 0 && idx[1] >= 0 && idx[2] >= 0) break;
        }
      }
      if (idx[0] < 0 || idx[1] < 0 || idx[2] < 0) return 0;
      int u = st->e_u[c][idx[0]], v = st->e_u[c][idx[1]], w = st->e_u[c][idx[2]];
      int a1 = (u < v) ? u : v, b1 = (u < v) ? v : u;
      int a2 = (v < w) ? v : w, b2 = (v < w) ? w : v;
      int a3 = (u < w) ? u : w, b3 = (u < w) ? w : u;
      uint64_t k1 = pack_edge_key(a1, b1, 1);
      uint64_t k2 = pack_edge_key(a2, b2, 1);
      uint64_t k3 = pack_edge_key(a3, b3, 1);
      int fc1 = -1, j1 = -1, fc2 = -1, j2 = -1, fc3 = -1, j3 = -1;
      int f1 = ht_occ_find_unique(st, k1, &fc1, &j1);
      int f2 = ht_occ_find_unique(st, k2, &fc2, &j2);
      int f3 = ht_occ_find_unique(st, k3, &fc3, &j3);
      if (!f1 && !f2 && !f3) {
        if (splitmix64_next(rng_state) & 1ULL) return 0;
        double mh = ((double)L * (double)(L - 1) * (double)(L - 2)) /
                    ((double)(M + 3) * (double)(M + 2));
        if (mh < 1.0 && rng_u01(rng_state) >= mh) return 0;
        cb_undir_unlink(st, c, idx[0]); cb_undir_unlink(st, c, idx[1]); cb_undir_unlink(st, c, idx[2]);
        cb_idx_del(st, pack_edge_key(u, u, 1), (uint16_t)c, idx[0]);
        cb_idx_del(st, pack_edge_key(v, v, 1), (uint16_t)c, idx[1]);
        cb_idx_del(st, pack_edge_key(w, w, 1), (uint16_t)c, idx[2]);
        cb_undir_link(st, c, idx[0], a1, b1);
        cb_undir_link(st, c, idx[1], a2, b2);
        cb_undir_link(st, c, idx[2], a3, b3);
        cb_idx_add(st, k1, (uint16_t)c, idx[0]);
        cb_idx_add(st, k2, (uint16_t)c, idx[1]);
        cb_idx_add(st, k3, (uint16_t)c, idx[2]);
        st->n_loops[c] -= 3;
        return 1;
      }
      if (f1 && f2 && f3 && fc1 != c && fc1 == fc2 && fc2 == fc3) {
        int cb = fc1;
        int Lb = st->n_loops[cb];
        int Mb = st->E_cls[cb] - Lb;
        if (splitmix64_next(rng_state) & 1ULL) return 0;
        double p_fwd = (1.0 / ((double)L * (double)(L - 1) * (double)(L - 2))) +
                       (1.0 / ((double)Mb * (double)(Mb - 1)));
        double p_rev = (1.0 / ((double)(M + 3) * (double)(M + 2))) +
                       (1.0 / ((double)(Lb + 3) * (double)(Lb + 2) * (double)(Lb + 1)));
        double mh = p_rev / p_fwd;
        if (mh < 1.0 && rng_u01(rng_state) >= mh) return 0;
        uint64_t kl1 = pack_edge_key(u, u, 1);
        uint64_t kl2 = pack_edge_key(v, v, 1);
        uint64_t kl3 = pack_edge_key(w, w, 1);
        cb_undir_unlink(st, c, idx[0]); cb_undir_unlink(st, c, idx[1]); cb_undir_unlink(st, c, idx[2]);
        cb_undir_unlink(st, cb, j1); cb_undir_unlink(st, cb, j2); cb_undir_unlink(st, cb, j3);
        cb_idx_del(st, kl1, (uint16_t)c,  idx[0]);
        cb_idx_del(st, kl2, (uint16_t)c,  idx[1]);
        cb_idx_del(st, kl3, (uint16_t)c,  idx[2]);
        cb_idx_del(st, k1,  (uint16_t)cb, j1);
        cb_idx_del(st, k2,  (uint16_t)cb, j2);
        cb_idx_del(st, k3,  (uint16_t)cb, j3);
        cb_undir_link(st, c, idx[0], a1, b1);
        cb_undir_link(st, c, idx[1], a2, b2);
        cb_undir_link(st, c, idx[2], a3, b3);
        cb_undir_link(st, cb, j1, u, u);
        cb_undir_link(st, cb, j2, v, v);
        cb_undir_link(st, cb, j3, w, w);
        cb_idx_add(st, k1,  (uint16_t)c,  idx[0]);
        cb_idx_add(st, k2,  (uint16_t)c,  idx[1]);
        cb_idx_add(st, k3,  (uint16_t)c,  idx[2]);
        cb_idx_add(st, kl1, (uint16_t)cb, j1);
        cb_idx_add(st, kl2, (uint16_t)cb, j2);
        cb_idx_add(st, kl3, (uint16_t)cb, j3);
        st->n_loops[c]  -= 3;
        st->n_loops[cb] += 3;
        return 1;
      }
      return 0;
    } else {
      /* simple triangle -> 3-loops (into empty 0 or cross-class cb!) */
      if (M < 3) return 0;
      int r0 = rng_bounded_int(rng_state, M);
      int r1 = rng_bounded_int(rng_state, M - 1);
      if (r1 >= r0) r1++;
      int i0 = -1, i1 = -1;
      int seen = 0;
      for (int p = 0; p < Ec; p++) {
        if (st->e_u[c][p] != st->e_v[c][p]) {
          if (seen == r0) i0 = p;
          else if (seen == r1) i1 = p;
          seen++;
          if (i0 >= 0 && i1 >= 0) break;
        }
      }
      if (i0 < 0 || i1 < 0) return 0;
      int a1 = st->e_u[c][i0], b1 = st->e_v[c][i0];
      int a2 = st->e_u[c][i1], b2 = st->e_v[c][i1];
      int u = -1, v = -1, w = -1;
      if (a1 == a2) { u = a1; v = b1; w = b2; }
      else if (a1 == b2) { u = a1; v = b1; w = a2; }
      else if (b1 == a2) { u = b1; v = a1; w = b2; }
      else if (b1 == b2) { u = b1; v = a1; w = a2; }
      else return 0;
      if (v == w) return 0;
      int v1 = (v < w) ? v : w, w1 = (v < w) ? w : v;
      uint64_t k3 = pack_edge_key(v1, w1, 1);
      int fc3 = -1, i2 = -1;
      if (!ht_occ_find_unique(st, k3, &fc3, &i2) || fc3 != c) return 0;
      uint64_t kl1 = pack_edge_key(u, u, 1);
      uint64_t kl2 = pack_edge_key(v, v, 1);
      uint64_t kl3 = pack_edge_key(w, w, 1);
      int lb1 = -1, j1 = -1, lb2 = -1, j2 = -1, lb3 = -1, j3 = -1;
      int f1 = ht_occ_find_unique(st, kl1, &lb1, &j1);
      int f2 = ht_occ_find_unique(st, kl2, &lb2, &j2);
      int f3 = ht_occ_find_unique(st, kl3, &lb3, &j3);
      if (!f1 && !f2 && !f3) {
        if (splitmix64_next(rng_state) & 1ULL) return 0;
        double mh = ((double)M * (double)(M - 1)) /
                    ((double)(L + 3) * (double)(L + 2) * (double)(L + 1));
        if (mh < 1.0 && rng_u01(rng_state) >= mh) return 0;
        cb_undir_unlink(st, c, i0); cb_undir_unlink(st, c, i1); cb_undir_unlink(st, c, i2);
        cb_idx_del(st, pack_edge_key(a1, b1, 1), (uint16_t)c, i0);
        cb_idx_del(st, pack_edge_key(a2, b2, 1), (uint16_t)c, i1);
        cb_idx_del(st, k3, (uint16_t)c, i2);
        cb_undir_link(st, c, i0, u, u);
        cb_undir_link(st, c, i1, v, v);
        cb_undir_link(st, c, i2, w, w);
        cb_idx_add(st, kl1, (uint16_t)c, i0);
        cb_idx_add(st, kl2, (uint16_t)c, i1);
        cb_idx_add(st, kl3, (uint16_t)c, i2);
        st->n_loops[c] += 3;
        return 1;
      }
      if (f1 && f2 && f3 && lb1 != c && lb1 == lb2 && lb2 == lb3) {
        int cb = lb1;
        int Lb = st->n_loops[cb];
        int Mb = st->E_cls[cb] - Lb;
        if (splitmix64_next(rng_state) & 1ULL) return 0;
        double p_fwd = (1.0 / ((double)M * (double)(M - 1))) +
                       (1.0 / ((double)Lb * (double)(Lb - 1) * (double)(Lb - 2)));
        double p_rev = (1.0 / ((double)(L + 3) * (double)(L + 2) * (double)(L + 1))) +
                       (1.0 / ((double)(Mb + 3) * (double)(Mb + 2)));
        double mh = p_rev / p_fwd;
        if (mh < 1.0 && rng_u01(rng_state) >= mh) return 0;
        uint64_t ko1 = pack_edge_key(a1, b1, 1);
        uint64_t ko2 = pack_edge_key(a2, b2, 1);
        cb_undir_unlink(st, c, i0); cb_undir_unlink(st, c, i1); cb_undir_unlink(st, c, i2);
        cb_undir_unlink(st, cb, j1); cb_undir_unlink(st, cb, j2); cb_undir_unlink(st, cb, j3);
        cb_idx_del(st, ko1, (uint16_t)c,  i0);
        cb_idx_del(st, ko2, (uint16_t)c,  i1);
        cb_idx_del(st, k3,  (uint16_t)c,  i2);
        cb_idx_del(st, kl1, (uint16_t)cb, j1);
        cb_idx_del(st, kl2, (uint16_t)cb, j2);
        cb_idx_del(st, kl3, (uint16_t)cb, j3);
        cb_undir_link(st, c, i0, u, u);
        cb_undir_link(st, c, i1, v, v);
        cb_undir_link(st, c, i2, w, w);
        cb_undir_link(st, cb, j1, a1, b1);
        cb_undir_link(st, cb, j2, a2, b2);
        cb_undir_link(st, cb, j3, v1, w1);
        cb_idx_add(st, kl1, (uint16_t)c,  i0);
        cb_idx_add(st, kl2, (uint16_t)c,  i1);
        cb_idx_add(st, kl3, (uint16_t)c,  i2);
        cb_idx_add(st, ko1, (uint16_t)cb, j1);
        cb_idx_add(st, ko2, (uint16_t)cb, j2);
        cb_idx_add(st, k3,  (uint16_t)cb, j3);
        st->n_loops[c]  += 3;
        st->n_loops[cb] -= 3;
        return 1;
      }
      return 0;
    }
  }

  if (move == 1) {
    /* Move 1: Unified undirected cross-class loopy/simple 2-edge swap with exact (Ea, Eb, loop) MH */
    int ia = rng_bounded_int(rng_state, n_sw);
    int ca = sw_cls[ia];
    int Ea = st->E_cls[ca];
    int i1 = rng_bounded_int(rng_state, Ea);
    int i2 = rng_bounded_int(rng_state, Ea - 1);
    if (i2 >= i1) i2++;
    int a = st->e_u[ca][i1], bb = st->e_v[ca][i1];
    int c0 = st->e_u[ca][i2], d0 = st->e_v[ca][i2];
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
    if (k1 == ok1 || k1 == ok2 || k2 == ok1 || k2 == ok2) return 0;

    int fc1 = -1, j1 = -1, fc2 = -1, j2 = -1;
    if (!ht_occ_find_unique(st, k1, &fc1, &j1)) return 0;
    if (!ht_occ_find_unique(st, k2, &fc2, &j2)) return 0;
    if (fc1 != fc2 || fc1 == ca) return 0;
    int cb = fc1;
    int Eb = st->E_cls[cb];

    if (splitmix64_next(rng_state) & 1ULL) return 0;
    int nl_old = (a == bb) + (c0 == d0);
    int nl_new = (x1 == y1) + (x2 == y2);
    /* Exact pairing multiplicity: 1-loop pair has 2 matching pairings, 0- or 2-loop has 1 */
    double f_a_old = (nl_old == 1) ? 2.0 : 1.0;
    double f_b_old = (nl_new == 1) ? 2.0 : 1.0;
    double f_a_new = f_b_old;
    double f_b_new = f_a_old;
    if (f_a_old != f_a_new) {
      double inv_a = 1.0 / ((double)Ea * (double)(Ea - 1));
      double inv_b = 1.0 / ((double)Eb * (double)(Eb - 1));
      double mh = (inv_a * f_a_new + inv_b * f_b_new) / (inv_a * f_a_old + inv_b * f_b_old);
      if (mh < 1.0 && rng_u01(rng_state) >= mh) return 0;
    }

    cb_undir_unlink(st, ca, i1); cb_undir_unlink(st, ca, i2);
    cb_undir_unlink(st, cb, j1); cb_undir_unlink(st, cb, j2);
    cb_idx_del(st, ok1, (uint16_t)ca, i1);
    cb_idx_del(st, ok2, (uint16_t)ca, i2);
    cb_idx_del(st, k1,  (uint16_t)cb, j1);
    cb_idx_del(st, k2,  (uint16_t)cb, j2);
    cb_undir_link(st, ca, i1, x1, y1);
    cb_undir_link(st, ca, i2, x2, y2);
    cb_undir_link(st, cb, j1, a,  bb);
    cb_undir_link(st, cb, j2, c0, d0);
    cb_idx_add(st, k1,  (uint16_t)ca, i1);
    cb_idx_add(st, k2,  (uint16_t)ca, i2);
    cb_idx_add(st, ok1, (uint16_t)cb, j1);
    cb_idx_add(st, ok2, (uint16_t)cb, j2);
    st->n_loops[ca] += (nl_new - nl_old);
    st->n_loops[cb] += (nl_old - nl_new);
    return 1;
  }

  /* Move 0: Fosdick et al. (2018) undirected simple-graph 2-edge swap with exact loopy MH ratio */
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
  if (k1 != ok1 && k1 != ok2 && ht_occ_contains(st, k1)) return 0;
  if (k2 != ok1 && k2 != ok2 && ht_occ_contains(st, k2)) return 0;

  int n_loop_old = (a == bb) + (c0 == d0);
  int n_loop_new = (x1 == y1) + (x2 == y2);
  if (n_loop_old == 1 && n_loop_new == 0) {
    if (splitmix64_next(rng_state) & 1ULL) return 0;
  }

  cb_undir_unlink(st, c, i1); cb_undir_unlink(st, c, i2);
  cb_idx_del(st, ok1, (uint16_t)c, i1);
  cb_idx_del(st, ok2, (uint16_t)c, i2);
  cb_undir_link(st, c, i1, x1, y1);
  cb_undir_link(st, c, i2, x2, y2);
  cb_idx_add(st, k1, (uint16_t)c, i1);
  cb_idx_add(st, k2, (uint16_t)c, i2);
  st->n_loops[c] += (n_loop_new - n_loop_old);
  return 1;
}

/*
 * Provably irreducible auxiliary-state kernel P_aux on product space \tilde{\Omega} = \prod_c F_c
 * with exact Boltzmann target \pi_\beta(G) \propto exp(-\beta * V(G)), where V(G) = sum max(0, occ - 1).
 * Each individual class G_c stays strictly simple (and respects exclude_self and exact degrees), while
 * cross-class cell overlaps may temporarily form and resolve via overlap-targeted proposals with exact
 * Hastings ratios. Watched strictly at V == 0, the embedded chain has exact unique stationary distribution
 * Unif(\Omega_0) for EVERY directed/undirected simple/loopy/self-excluded multi-class degree sequence.
 */
static int cb_step_aux_directed(
  CbRepState *st, int exclude_self,
  const int *self_col, const int *self_row,
  uint64_t *rng_state
) {
  if (st->E_tot < 2) return 0;
  int do_tri = (exclude_self && st->has_tri_cls && (splitmix64_next(rng_state) % 5ULL) == 0ULL);

  if (do_tri) {
    int s1 = cb_pick_first_slot(st, rng_state);
    int c = (int)st->pool_cls[s1];
    int p1 = st->pool_pos[s1];
    if (st->E_cls[c] < 3) return 0;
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

    uint64_t ko3 = pack_edge_key(rw, cu, 0);
    int p3 = -1;
    if (!ht_ck_find(st, ko3, (uint16_t)c, &p3)) return 0;

    uint64_t kn1 = pack_edge_key(ru, w,  0);
    uint64_t kn2 = pack_edge_key(rv, cu, 0);
    uint64_t kn3 = pack_edge_key(rw, v,  0);
    if (ht_ck_contains(st, kn1, (uint16_t)c) ||
        ht_ck_contains(st, kn2, (uint16_t)c) ||
        ht_ck_contains(st, kn3, (uint16_t)c)) return 0;

    uint64_t ko1 = pack_edge_key(ru, v, 0);
    uint64_t ko2 = pack_edge_key(rv, w, 0);
    int o1c = ht_occ_count(st, ko1);
    int o2c = ht_occ_count(st, ko2);
    int o3c = ht_occ_count(st, ko3);
    int n1c = ht_occ_count(st, kn1);
    int n2c = ht_occ_count(st, kn2);
    int n3c = ht_occ_count(st, kn3);

    int dV = -(o1c >= 2) - (o2c >= 2) - (o3c >= 2) + (n1c >= 1) + (n2c >= 1) + (n3c >= 1);
    int n_ov_new = st->n_ov + cb_nov_dec(o1c) + cb_nov_dec(o2c) + cb_nov_dec(o3c) +
                              cb_nov_inc(n1c) + cb_nov_inc(n2c) + cb_nov_inc(n3c);
    double du = (double)(st->row_off[c][ru + 1] - st->row_off[c][ru]);
    double dv = (double)(st->row_off[c][rv + 1] - st->row_off[c][rv]);
    double dw = (double)(st->row_off[c][rw + 1] - st->row_off[c][rw]);
    double q_fwd = cb_p1_slot(o1c >= 2, st->n_ov, st->E_tot) / dv +
                   cb_p1_slot(o2c >= 2, st->n_ov, st->E_tot) / dw +
                   cb_p1_slot(o3c >= 2, st->n_ov, st->E_tot) / du;
    double q_rev = cb_p1_slot(n1c >= 1, n_ov_new, st->E_tot) / dw +
                   cb_p1_slot(n3c >= 1, n_ov_new, st->E_tot) / dv +
                   cb_p1_slot(n2c >= 1, n_ov_new, st->E_tot) / du;
    double log_mh = log(q_rev / q_fwd) - st->beta * (double)dV;
    if (log_mh < 0.0 && rng_u01(rng_state) >= exp(log_mh)) return 0;

    cb_idx_del(st, ko1, (uint16_t)c, p1);
    cb_idx_del(st, ko2, (uint16_t)c, p2);
    cb_idx_del(st, ko3, (uint16_t)c, p3);
    cb_col_move(st, c, p1, v,  w);
    cb_col_move(st, c, p2, w,  cu);
    cb_col_move(st, c, p3, cu, v);
    st->adj_col[c][p1] = w;
    st->adj_col[c][p2] = cu;
    st->adj_col[c][p3] = v;
    cb_idx_add(st, kn1, (uint16_t)c, p1);
    cb_idx_add(st, kn2, (uint16_t)c, p2);
    cb_idx_add(st, kn3, (uint16_t)c, p3);
    return 1;
  }

  /* Overlap-targeted single-class directed 2-edge swap (50/50 Branch A + Branch B when n_ov > 0) */
  int s1, c, p1, Ec, p2;
  if (st->n_ov > 0 && (splitmix64_next(rng_state) & 1ULL)) {
    /* Branch B: both slots from ov_slots in the same class -> O(1) V=2 -> V=0 return */
    s1 = st->ov_slots[rng_bounded_int(rng_state, st->n_ov)];
    c = (int)st->pool_cls[s1];
    p1 = st->pool_pos[s1];
    Ec = st->E_cls[c];
    int kc = st->ov_cls_cnt[c];
    if (Ec < 2 || kc < 2) return 0;
    p2 = cb_pick_ov_partner_same_cls(st, s1, c, kc, rng_state);
    if (p2 < 0) return 0;
  } else {
    s1 = cb_pick_first_slot(st, rng_state);
    c = (int)st->pool_cls[s1];
    p1 = st->pool_pos[s1];
    Ec = st->E_cls[c];
    if (Ec < 2) return 0;
    p2 = rng_bounded_int(rng_state, Ec - 1);
    if (p2 >= p1) p2++;
  }
  int r1 = st->adj_row[c][p1], c1 = st->adj_col[c][p1];
  int r2 = st->adj_row[c][p2], c2 = st->adj_col[c][p2];
  if (r1 == r2 || c1 == c2) return 0;
  if (exclude_self && (c2 == self_col[r1] || c1 == self_col[r2])) return 0;

  uint64_t kn1 = pack_edge_key(r1, c2, 0);
  uint64_t kn2 = pack_edge_key(r2, c1, 0);
  if (ht_ck_contains(st, kn1, (uint16_t)c) || ht_ck_contains(st, kn2, (uint16_t)c)) return 0;

  uint64_t ko1 = pack_edge_key(r1, c1, 0);
  uint64_t ko2 = pack_edge_key(r2, c2, 0);
  int o1 = ht_occ_count(st, ko1);
  int o2 = ht_occ_count(st, ko2);
  int n1 = ht_occ_count(st, kn1);
  int n2 = ht_occ_count(st, kn2);

  int dV = -(o1 >= 2) - (o2 >= 2) + (n1 >= 1) + (n2 >= 1);
  int n_ov_new = st->n_ov + cb_nov_dec(o1) + cb_nov_dec(o2) + cb_nov_inc(n1) + cb_nov_inc(n2);
  int kc_old = st->ov_cls_cnt[c];
  int kc_new = kc_old - (o1 >= 2) - (o2 >= 2) + (n1 >= 1) + (n2 >= 1);
  double q_fwd = cb_q_pair(o1 >= 2, o2 >= 2, st->n_ov, kc_old, Ec, st->E_tot);
  double q_rev = cb_q_pair(n1 >= 1, n2 >= 1, n_ov_new, kc_new, Ec, st->E_tot);
  double log_mh = log(q_rev / q_fwd) - st->beta * (double)dV;
  if (log_mh < 0.0 && rng_u01(rng_state) >= exp(log_mh)) return 0;

  cb_idx_del(st, ko1, (uint16_t)c, p1);
  cb_idx_del(st, ko2, (uint16_t)c, p2);
  cb_col_move(st, c, p1, c1, c2);
  cb_col_move(st, c, p2, c2, c1);
  st->adj_col[c][p1] = c2;
  st->adj_col[c][p2] = c1;
  cb_idx_add(st, kn1, (uint16_t)c, p1);
  cb_idx_add(st, kn2, (uint16_t)c, p2);
  return 1;
}

static int cb_step_aux_undirected(
  CbRepState *st, int n_cls, int exclude_self,
  CbWork *wk, uint64_t *rng_state
) {
  if (st->E_tot < 2) return 0;
  int do_nish = (!exclude_self && st->has_tri_cls && (splitmix64_next(rng_state) % 5ULL) == 0ULL);

  if (do_nish) {
    int *lp_cls = wk->tri_cls;
    int n_lp = 0;
    for (int c = 0; c < n_cls; c++) {
      if (st->E_cls[c] >= 3) lp_cls[n_lp++] = c;
    }
    if (n_lp <= 0) return 0;
    int c = lp_cls[rng_bounded_int(rng_state, n_lp)];
    int Ec = st->E_cls[c];
    int L = st->n_loops[c];
    int M = Ec - L;
    if (splitmix64_next(rng_state) & 1ULL) {
      if (L < 3) return 0;
      int r0 = rng_bounded_int(rng_state, L);
      int r1 = rng_bounded_int(rng_state, L - 1);
      if (r1 >= r0) r1++;
      int r2 = rng_bounded_int(rng_state, L - 2);
      int lo = (r0 < r1) ? r0 : r1, hi = (r0 < r1) ? r1 : r0;
      if (r2 >= lo) r2++;
      if (r2 >= hi) r2++;
      int idx[3] = { -1, -1, -1 };
      int seen = 0;
      for (int p = 0; p < Ec; p++) {
        if (st->e_u[c][p] == st->e_v[c][p]) {
          if (seen == r0) idx[0] = p;
          else if (seen == r1) idx[1] = p;
          else if (seen == r2) idx[2] = p;
          seen++;
          if (idx[0] >= 0 && idx[1] >= 0 && idx[2] >= 0) break;
        }
      }
      if (idx[0] < 0 || idx[1] < 0 || idx[2] < 0) return 0;
      int u = st->e_u[c][idx[0]], v = st->e_u[c][idx[1]], w = st->e_u[c][idx[2]];
      int a1 = (u < v) ? u : v, b1 = (u < v) ? v : u;
      int a2 = (v < w) ? v : w, b2 = (v < w) ? w : v;
      int a3 = (u < w) ? u : w, b3 = (u < w) ? w : u;
      uint64_t k1 = pack_edge_key(a1, b1, 1);
      uint64_t k2 = pack_edge_key(a2, b2, 1);
      uint64_t k3 = pack_edge_key(a3, b3, 1);
      if (ht_ck_contains(st, k1, (uint16_t)c) ||
          ht_ck_contains(st, k2, (uint16_t)c) ||
          ht_ck_contains(st, k3, (uint16_t)c)) return 0;
      uint64_t kl1 = pack_edge_key(u, u, 1);
      uint64_t kl2 = pack_edge_key(v, v, 1);
      uint64_t kl3 = pack_edge_key(w, w, 1);
      int dV = -(ht_occ_count(st, kl1) >= 2) - (ht_occ_count(st, kl2) >= 2) - (ht_occ_count(st, kl3) >= 2) +
                (ht_occ_count(st, k1) >= 1)  + (ht_occ_count(st, k2) >= 1)  + (ht_occ_count(st, k3) >= 1);
      double log_mh = log(((double)L * (double)(L - 1) * (double)(L - 2)) /
                          ((double)(M + 3) * (double)(M + 2))) - st->beta * (double)dV;
      if (log_mh < 0.0 && rng_u01(rng_state) >= exp(log_mh)) return 0;
      cb_undir_unlink(st, c, idx[0]); cb_undir_unlink(st, c, idx[1]); cb_undir_unlink(st, c, idx[2]);
      cb_idx_del(st, kl1, (uint16_t)c, idx[0]);
      cb_idx_del(st, kl2, (uint16_t)c, idx[1]);
      cb_idx_del(st, kl3, (uint16_t)c, idx[2]);
      cb_undir_link(st, c, idx[0], a1, b1);
      cb_undir_link(st, c, idx[1], a2, b2);
      cb_undir_link(st, c, idx[2], a3, b3);
      cb_idx_add(st, k1, (uint16_t)c, idx[0]);
      cb_idx_add(st, k2, (uint16_t)c, idx[1]);
      cb_idx_add(st, k3, (uint16_t)c, idx[2]);
      st->n_loops[c] -= 3;
      return 1;
    } else {
      if (M < 3) return 0;
      int r0 = rng_bounded_int(rng_state, M);
      int r1 = rng_bounded_int(rng_state, M - 1);
      if (r1 >= r0) r1++;
      int i0 = -1, i1 = -1;
      int seen = 0;
      for (int p = 0; p < Ec; p++) {
        if (st->e_u[c][p] != st->e_v[c][p]) {
          if (seen == r0) i0 = p;
          else if (seen == r1) i1 = p;
          seen++;
          if (i0 >= 0 && i1 >= 0) break;
        }
      }
      if (i0 < 0 || i1 < 0) return 0;
      int a1 = st->e_u[c][i0], b1 = st->e_v[c][i0];
      int a2 = st->e_u[c][i1], b2 = st->e_v[c][i1];
      int u = -1, v = -1, w = -1;
      if (a1 == a2) { u = a1; v = b1; w = b2; }
      else if (a1 == b2) { u = a1; v = b1; w = a2; }
      else if (b1 == a2) { u = b1; v = a1; w = b2; }
      else if (b1 == b2) { u = b1; v = a1; w = a2; }
      else return 0;
      if (v == w) return 0;
      int v1 = (v < w) ? v : w, w1 = (v < w) ? w : v;
      uint64_t k3 = pack_edge_key(v1, w1, 1);
      int i2 = -1;
      if (!ht_ck_find(st, k3, (uint16_t)c, &i2)) return 0;
      uint64_t kl1 = pack_edge_key(u, u, 1);
      uint64_t kl2 = pack_edge_key(v, v, 1);
      uint64_t kl3 = pack_edge_key(w, w, 1);
      if (ht_ck_contains(st, kl1, (uint16_t)c) ||
          ht_ck_contains(st, kl2, (uint16_t)c) ||
          ht_ck_contains(st, kl3, (uint16_t)c)) return 0;
      uint64_t ko1 = pack_edge_key(a1, b1, 1);
      uint64_t ko2 = pack_edge_key(a2, b2, 1);
      int dV = -(ht_occ_count(st, ko1) >= 2) - (ht_occ_count(st, ko2) >= 2) - (ht_occ_count(st, k3) >= 2) +
                (ht_occ_count(st, kl1) >= 1) + (ht_occ_count(st, kl2) >= 1) + (ht_occ_count(st, kl3) >= 1);
      double log_mh = log(((double)M * (double)(M - 1)) /
                          ((double)(L + 3) * (double)(L + 2) * (double)(L + 1))) - st->beta * (double)dV;
      if (log_mh < 0.0 && rng_u01(rng_state) >= exp(log_mh)) return 0;
      cb_undir_unlink(st, c, i0); cb_undir_unlink(st, c, i1); cb_undir_unlink(st, c, i2);
      cb_idx_del(st, ko1, (uint16_t)c, i0);
      cb_idx_del(st, ko2, (uint16_t)c, i1);
      cb_idx_del(st, k3,  (uint16_t)c, i2);
      cb_undir_link(st, c, i0, u, u);
      cb_undir_link(st, c, i1, v, v);
      cb_undir_link(st, c, i2, w, w);
      cb_idx_add(st, kl1, (uint16_t)c, i0);
      cb_idx_add(st, kl2, (uint16_t)c, i1);
      cb_idx_add(st, kl3, (uint16_t)c, i2);
      st->n_loops[c] += 3;
      return 1;
    }
  }

  /* Overlap-targeted single-class Fosdick loopy/simple 2-edge swap (50/50 Branch A + Branch B when n_ov > 0) */
  int s1, c, i1, Ec, i2;
  if (st->n_ov > 0 && (splitmix64_next(rng_state) & 1ULL)) {
    s1 = st->ov_slots[rng_bounded_int(rng_state, st->n_ov)];
    c = (int)st->pool_cls[s1];
    i1 = st->pool_pos[s1];
    Ec = st->E_cls[c];
    int kc = st->ov_cls_cnt[c];
    if (Ec < 2 || kc < 2) return 0;
    i2 = cb_pick_ov_partner_same_cls(st, s1, c, kc, rng_state);
    if (i2 < 0) return 0;
  } else {
    s1 = cb_pick_first_slot(st, rng_state);
    c = (int)st->pool_cls[s1];
    i1 = st->pool_pos[s1];
    Ec = st->E_cls[c];
    if (Ec < 2) return 0;
    i2 = rng_bounded_int(rng_state, Ec - 1);
    if (i2 >= i1) i2++;
  }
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
  if (k1 == ok1 || k1 == ok2 || k2 == ok1 || k2 == ok2) return 0;
  if (ht_ck_contains(st, k1, (uint16_t)c) || ht_ck_contains(st, k2, (uint16_t)c)) return 0;

  int o1 = ht_occ_count(st, ok1);
  int o2 = ht_occ_count(st, ok2);
  int n1 = ht_occ_count(st, k1);
  int n2 = ht_occ_count(st, k2);
  int dV = -(o1 >= 2) - (o2 >= 2) + (n1 >= 1) + (n2 >= 1);
  int n_ov_new = st->n_ov + cb_nov_dec(o1) + cb_nov_dec(o2) + cb_nov_inc(n1) + cb_nov_inc(n2);
  int kc_old = st->ov_cls_cnt[c];
  int kc_new = kc_old - (o1 >= 2) - (o2 >= 2) + (n1 >= 1) + (n2 >= 1);
  int nl_old = (a == bb) + (c0 == d0);
  int nl_new = (x1 == y1) + (x2 == y2);
  double f_fwd = (nl_old == 1) ? 2.0 : 1.0;
  double f_rev = (nl_new == 1) ? 2.0 : 1.0;
  double q_fwd = cb_q_pair(o1 >= 2, o2 >= 2, st->n_ov, kc_old, Ec, st->E_tot) * f_fwd;
  double q_rev = cb_q_pair(n1 >= 1, n2 >= 1, n_ov_new, kc_new, Ec, st->E_tot) * f_rev;
  double log_mh = log(q_rev / q_fwd) - st->beta * (double)dV;
  if (log_mh < 0.0 && rng_u01(rng_state) >= exp(log_mh)) return 0;

  cb_undir_unlink(st, c, i1); cb_undir_unlink(st, c, i2);
  cb_idx_del(st, ok1, (uint16_t)c, i1);
  cb_idx_del(st, ok2, (uint16_t)c, i2);
  cb_undir_link(st, c, i1, x1, y1);
  cb_undir_link(st, c, i2, x2, y2);
  cb_idx_add(st, k1, (uint16_t)c, i1);
  cb_idx_add(st, k2, (uint16_t)c, i2);
  st->n_loops[c] += (nl_new - nl_old);
  return 1;
}

/*
 * Exact nested multi-shell fixed-degree-sequence (configuration-model) null kernel:
 *   - Partitions each replicate's active ranked edges up to max(T) into disjoint rank-shell
 *     tiers (refined over grid_k U T) x sign classes (up to 4,096 uint16_t classes) and
 *     evolves ONE coupled multi-class chain across all R replicates in lockstep per draw b:
 *       * Exact nesting across ALL grid cutoffs (0 monotonicity inversions in null_cum_hits)
 *       * Exact reciprocal intersection coherence across ALL R replicates
 *       * Exact shell & cumulative degree preservation at every grid cutoff
 *       * Directed: Curveball + row/col-pair unbounded H_core cycle trades + 3-edge col rotation
 *         + cross-class 4-cycle + directed 3-cycle (0/3,874 disconnected directed 3x3 signed groups)
 *       * Undirected: Fosdick loopy/simple single- & cross-class 2-edge swap + Nishimura single- &
 *         cross-class 3-loop<->triangle + vertex-pair unbounded H_core cycle trade + 3-edge 6-cycle
 *         (0/84 disconnected 3-vertex loopy & 0/12,573 disconnected 5-vertex simple signed groups)
 *       * Honest post-burnin accepted-swap, per-move attempt/accept, and constant-cell diagnostics.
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

  double *cutoffs = (double *) checked_r_alloc(checked_mul_size(2u, (size_t)G), sizeof(double));
  int n_cut_raw = 0;
  for (int g = 0; g < G; g++) cutoffs[n_cut_raw++] = grid_k[g];
  for (int g = 0; g < G; g++) cutoffs[n_cut_raw++] = T[g];
  for (int i = 1; i < n_cut_raw; i++) {
    double kv = cutoffs[i];
    int j = i - 1;
    while (j >= 0 && cutoffs[j] > kv) { cutoffs[j + 1] = cutoffs[j]; j--; }
    cutoffs[j + 1] = kv;
  }
  int n_tiers = 0;
  for (int i = 0; i < n_cut_raw; i++) {
    if (n_tiers == 0 || cutoffs[i] > cutoffs[n_tiers - 1]) {
      cutoffs[n_tiers++] = cutoffs[i];
    }
  }
  const int n_sgn = sign_aware ? 2 : 1;
  const int n_cls = n_tiers * n_sgn;
  if (n_cls > 4096) error("Too many grid/tier classes (%d > 4096) for nested Curveball null", n_cls);

  int *tier_to_ref_g = (int *) checked_r_alloc((size_t)n_tiers, sizeof(int));
  int *tier_to_ext_g = (int *) checked_r_alloc((size_t)n_tiers, sizeof(int));
  for (int t = 0; t < n_tiers; t++) {
    int gr = G;
    for (int g = 0; g < G; g++) { if (cutoffs[t] <= grid_k[g]) { gr = g; break; } }
    int ge = G;
    for (int g = 0; g < G; g++) { if (cutoffs[t] <= T[g]) { ge = g; break; } }
    tier_to_ref_g[t] = gr;
    tier_to_ext_g[t] = ge;
  }

  const size_t RM = checked_mul_size((size_t)R, (size_t)M);
  const size_t RG = checked_mul_size((size_t)R, (size_t)G);
  if (RG > (size_t)INT_MAX) error("R * G exceeds integer matrix column limit");
  uint16_t *g_ref    = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
  uint16_t *g_target = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));
  uint16_t *e_tier   = (uint16_t *) checked_r_alloc(RM, sizeof(uint16_t));

  double *sh_n_mat   = (double *) checked_r_alloc(RG, sizeof(double));
  double *cu_n_mat   = (double *) checked_r_alloc(RG, sizeof(double));
  double *obs_sh_sum = (double *) checked_r_alloc(RG, sizeof(double));
  double *obs_cu_sum = (double *) checked_r_alloc(RG, sizeof(double));
  int *rep_max_E     = (int *)    checked_r_alloc((size_t)R, sizeof(int));
  memset(sh_n_mat, 0, RG * sizeof(double));
  memset(cu_n_mat, 0, RG * sizeof(double));
  memset(obs_sh_sum, 0, RG * sizeof(double));
  memset(obs_cu_sum, 0, RG * sizeof(double));
  memset(rep_max_E, 0, (size_t)R * sizeof(int));

  const double max_cut = cutoffs[n_tiers - 1];
  for (int k = 0; k < R; k++) {
    const double *rk = ranks + (size_t)k * (size_t)M;
    const int *sk = signs + (size_t)k * (size_t)M;
    uint16_t *gr_k = g_ref + (size_t)k * (size_t)M;
    uint16_t *gt_k = g_target + (size_t)k * (size_t)M;
    uint16_t *et_k = e_tier + (size_t)k * (size_t)M;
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
      } else {
        int idx = lower_bound_dbl(T, G, rv);
        gt_k[e] = (uint16_t)idx;
      }
      if (!R_FINITE(rv) || rv > max_cut || (sign_aware && sk[e] == 0)) {
        et_k[e] = 65535u;
      } else {
        int ti = lower_bound_dbl(cutoffs, n_tiers, rv);
        if (ti < n_tiers) {
          et_k[e] = (uint16_t)ti;
          rep_max_E[k]++;
        } else {
          et_k[e] = 65535u;
        }
      }
    }
    double run = 0.0;
    for (int g = 0; g < G; g++) {
      run += sh_n_mat[(size_t)k * (size_t)G + g];
      cu_n_mat[(size_t)k * (size_t)G + g] = run;
    }
  }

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
  SEXP s_pb_swaps = PROTECT(allocVector(REALSXP, 1));
  SEXP s_nfrozen  = PROTECT(allocVector(INTSXP,  1));
  SEXP s_npop     = PROTECT(allocVector(INTSXP,  1));
  SEXP s_attempts = PROTECT(allocVector(REALSXP, 1));
  SEXP s_acc_mv   = PROTECT(allocVector(REALSXP, 6));
  SEXP s_ntiers   = PROTECT(allocVector(INTSXP,  1));
  SEXP s_aux_exc  = PROTECT(allocVector(REALSXP, 1));
  SEXP s_aux_acc  = PROTECT(allocVector(REALSXP, 1));
  REAL(s_swaps)[0] = 0.0;
  REAL(s_pb_swaps)[0] = 0.0;
  INTEGER(s_nfrozen)[0] = 0;
  INTEGER(s_npop)[0] = 0;
  REAL(s_attempts)[0] = 0.0;
  for (int mv = 0; mv < 6; mv++) REAL(s_acc_mv)[mv] = 0.0;
  INTEGER(s_ntiers)[0] = n_cls;
  REAL(s_aux_exc)[0] = 0.0;
  REAL(s_aux_acc)[0] = 0.0;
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

  CbRepState *reps = (CbRepState *) checked_r_alloc((size_t)R, sizeof(CbRepState));
  int max_dim = (n_row > n_col) ? n_row : n_col;
  if (max_dim < 1) max_dim = 1;
  CbWork wk;
  wk.pos_a     = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.pos_b     = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.pool      = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.e_u_col   = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.e_v_col   = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.e_nxt     = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(int));
  wk.orig_side = (uint8_t *) checked_r_alloc(checked_mul_size(2u, (size_t)max_dim), sizeof(uint8_t));
  wk.hc_head   = (int *) checked_r_alloc((size_t)(n_cls + 2), sizeof(int));
  wk.hc_outdeg = (int *) checked_r_alloc((size_t)(n_cls + 2), sizeof(int));
  wk.hc_indeg  = (int *) checked_r_alloc((size_t)(n_cls + 2), sizeof(int));
  wk.hc_cyc_e  = (int *) checked_r_alloc((size_t)(n_cls + 2), sizeof(int));
  wk.hc_vis    = (uint8_t *) checked_r_alloc((size_t)(n_cls + 2), sizeof(uint8_t));
  wk.cb_cls    = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
  wk.tri_cls   = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
  wk.xa_cls    = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
  wk.rot_cls   = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));

  unsigned char *row_seen_tmp = (unsigned char *) checked_r_alloc((size_t)n_row, sizeof(unsigned char));
  unsigned char *col_seen_tmp = (unsigned char *) checked_r_alloc((size_t)n_col, sizeof(unsigned char));
  int *fill_tmp = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));

  int any_active = 0;
  for (int r = 0; r < R; r++) {
    CbRepState *st = &reps[r];
    st->n_cls = n_cls;
    st->E_cls = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));
    st->cls_off = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));
    st->n_act = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));
    st->n_loops = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));
    memset(st->E_cls, 0, (size_t)n_cls * sizeof(int));
    memset(st->cls_off, 0, (size_t)n_cls * sizeof(int));
    memset(st->n_act, 0, (size_t)n_cls * sizeof(int));
    memset(st->n_loops, 0, (size_t)n_cls * sizeof(int));

    int cap_e = (rep_max_E[r] > 0) ? rep_max_E[r] : 1;
    st->ht_cap      = next_pow2(checked_mul_size((size_t)cap_e, 4u));
    st->ht_mask     = st->ht_cap - 1u;
    st->ht_ck_key   = (uint64_t *) checked_r_alloc(st->ht_cap, sizeof(uint64_t));
    st->ht_ck_cls   = (uint16_t *) checked_r_alloc(st->ht_cap, sizeof(uint16_t));
    st->ht_ck_pos   = (int *)      checked_r_alloc(st->ht_cap, sizeof(int));
    st->ht_occ_key  = (uint64_t *) checked_r_alloc(st->ht_cap, sizeof(uint64_t));
    st->ht_occ_cnt  = (uint16_t *) checked_r_alloc(st->ht_cap, sizeof(uint16_t));
    st->ht_occ_head = (int *)      checked_r_alloc(st->ht_cap, sizeof(int));
    memset(st->ht_ck_key,  0, st->ht_cap * sizeof(uint64_t));
    memset(st->ht_occ_key, 0, st->ht_cap * sizeof(uint64_t));
    memset(st->ht_occ_cnt, 0, st->ht_cap * sizeof(uint16_t));
    for (size_t hi = 0; hi < st->ht_cap; hi++) st->ht_occ_head[hi] = -1;
    st->occ_prev = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
    st->occ_next = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
    st->ov_slots = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
    st->ov_pos   = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
    st->ov_cls_cnt = (int *) checked_r_alloc((size_t)n_cls, sizeof(int));
    memset(st->ov_cls_cnt, 0, (size_t)n_cls * sizeof(int));
    for (int si = 0; si < cap_e; si++) {
      st->occ_prev[si] = -1; st->occ_next[si] = -1; st->ov_pos[si] = -1;
    }
    st->n_ov = 0;
    st->V = 0;
    st->E_tot = 0;
    st->has_tri_cls = 0;
    st->beta = 1.5;
    st->is_packed = 0;
    st->cb_cls  = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
    st->tri_cls = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
    st->xa_cls  = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
    st->rot_cls = (int *) checked_r_alloc((size_t)(n_cls + 1), sizeof(int));
    st->n_cb = 0; st->n_tri = 0; st->n_x4 = 0; st->n_rot = 0;
    st->pool_u   = (int *)      checked_r_alloc((size_t)cap_e, sizeof(int));
    st->pool_v   = (int *)      checked_r_alloc((size_t)cap_e, sizeof(int));
    st->pool_cls = (uint16_t *) checked_r_alloc((size_t)cap_e, sizeof(uint16_t));
    st->pool_pos = (int *)      checked_r_alloc((size_t)cap_e, sizeof(int));
    st->any_act_rows = NULL;
    st->n_any_act = 0;
    st->any_act_cols = NULL;
    st->n_any_act_cols = 0;
    st->row_head = NULL; st->row_next = NULL;
    st->col_head = NULL; st->col_prev = NULL; st->col_next = NULL;
    st->v_head = NULL; st->v_prev = NULL; st->v_next = NULL;

    if (rep_max_E[r] == 0) {
      st->can_move = 0; st->burn_in = 0; st->thin = 0;
      st->row_off = NULL; st->act_rows = NULL; st->adj_row = NULL; st->adj_col = NULL;
      st->e_u = NULL; st->e_v = NULL;
      continue;
    }
    any_active = 1;

    const uint16_t *et_r = e_tier + (size_t)r * (size_t)M;
    const int *sr = signs + (size_t)r * (size_t)M;
    for (int e = 0; e < M; e++) {
      if (et_r[e] == 65535u) continue;
      int s = sign_aware ? ((sr[e] > 0) ? 0 : 1) : 0;
      st->E_cls[(int)et_r[e] * n_sgn + s]++;
    }

    if (!symmetric) {
      st->row_off  = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->act_rows = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->adj_row  = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->adj_col  = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->e_u = NULL; st->e_v = NULL;
      st->any_act_rows = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      st->any_act_cols = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
      st->row_head = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      st->row_next = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
      st->col_head = (int *) checked_r_alloc((size_t)n_col, sizeof(int));
      st->col_prev = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
      st->col_next = (int *) checked_r_alloc((size_t)cap_e, sizeof(int));
      for (int i = 0; i < n_row; i++) st->row_head[i] = -1;
      for (int i = 0; i < n_col; i++) st->col_head[i] = -1;
      for (int i = 0; i < cap_e; i++) { st->row_next[i] = -1; st->col_prev[i] = -1; st->col_next[i] = -1; }
      memset(row_seen_tmp, 0, (size_t)n_row * sizeof(unsigned char));
      memset(col_seen_tmp, 0, (size_t)n_col * sizeof(unsigned char));

      int off_pool = 0;
      for (int c = 0; c < n_cls; c++) {
        st->cls_off[c] = off_pool;
        st->adj_row[c] = st->pool_u + off_pool;
        st->adj_col[c] = st->pool_v + off_pool;
        off_pool += st->E_cls[c];
        st->row_off[c]  = (int *) checked_r_alloc((size_t)(n_row + 1), sizeof(int));
        st->act_rows[c] = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
        memset(st->row_off[c], 0, (size_t)(n_row + 1) * sizeof(int));
      }
      for (int e = 0; e < M; e++) {
        if (et_r[e] == 65535u) continue;
        int s = sign_aware ? ((sr[e] > 0) ? 0 : 1) : 0;
        int c = (int)et_r[e] * n_sgn + s;
        int ru = from_id[e] - 1;
        int cv = to_id[e] - 1;
        st->row_off[c][ru + 1]++;
        if (!row_seen_tmp[ru]) {
          row_seen_tmp[ru] = 1u;
          st->any_act_rows[st->n_any_act++] = ru;
        }
        if (!col_seen_tmp[cv]) {
          col_seen_tmp[cv] = 1u;
          st->any_act_cols[st->n_any_act_cols++] = cv;
        }
      }
      int **cur_pos = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      for (int c = 0; c < n_cls; c++) {
        cur_pos[c] = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
        int acc = 0;
        for (int ru = 0; ru < n_row; ru++) {
          int deg = st->row_off[c][ru + 1];
          st->row_off[c][ru] = acc;
          cur_pos[c][ru] = acc;
          if (deg > 0) st->act_rows[c][st->n_act[c]++] = ru;
          acc += deg;
        }
        st->row_off[c][n_row] = acc;
      }
      for (int e = 0; e < M; e++) {
        if (et_r[e] == 65535u) continue;
        int s = sign_aware ? ((sr[e] > 0) ? 0 : 1) : 0;
        int c = (int)et_r[e] * n_sgn + s;
        int ru = from_id[e] - 1;
        int cv = to_id[e] - 1;
        int pos = cur_pos[c][ru]++;
        int slot = st->cls_off[c] + pos;
        st->adj_row[c][pos] = ru;
        st->adj_col[c][pos] = cv;
        st->pool_cls[slot] = (uint16_t)c;
        st->pool_pos[slot] = pos;
        st->row_next[slot] = st->row_head[ru];
        st->row_head[ru] = slot;
        cb_col_link(st, slot, cv);
        cb_idx_add(st, pack_edge_key(ru, cv, 0), (uint16_t)c, pos);
      }

      int sum_act = 0, can_mv = 0, n_nonempty_cls = 0, E_tot_r = 0, E_max_r = 0, has_tri = 0;
      int act_x = 0;
      for (int c = 0; c < n_cls; c++) {
        sum_act += st->n_act[c];
        E_tot_r += st->E_cls[c];
        if (st->E_cls[c] > E_max_r) E_max_r = st->E_cls[c];
        if (st->E_cls[c] > 0) n_nonempty_cls++;
        if (st->n_act[c] >= 2) st->cb_cls[st->n_cb++] = c;
        if (st->E_cls[c] >= 3) {
          has_tri = 1;
          st->rot_cls[st->n_rot++] = c;
          if (exclude_self) st->tri_cls[st->n_tri++] = c;
        }
        if (n_cls >= 2 && st->E_cls[c] >= 2) st->xa_cls[act_x++] = c;
        if (st->n_act[c] >= 2 || st->E_cls[c] >= 2) can_mv = 1;
      }
      st->n_x4 = (act_x >= 2) ? act_x : 0;
      if (n_nonempty_cls >= 2 && (st->n_any_act >= 2 || st->n_any_act_cols >= 2)) can_mv = 1;
      st->E_tot = E_tot_r;
      st->has_tri_cls = has_tri;
      /* Subcritical Boltzmann temperature: guarantees strict downward drift E[exc_steps] = O(1)
       * across all densities/sizes while keeping strong excursion mixing on small packed graphs. */
      st->beta = log(fmax(1.0, (double)E_tot_r / 4.0)) +
                 log(fmax(1.0, (double)E_max_r / 3.0)) +
                 ((E_max_r > 10) ? 4.0 : 2.0);
      st->can_move = can_mv;
      double mat_cap = (double)n_row * (double)n_col;
      int packed_r = (n_cls >= 2 && mat_cap > 0.0 && ((double)E_tot_r / mat_cap) >= 0.25) ? 1 : 0;
      st->is_packed = packed_r;
      int64_t base_mix = (int64_t)((sum_act > st->n_any_act) ? sum_act : st->n_any_act);
      int64_t bi_mult = packed_r ? (sign_aware ? 48LL : 36LL) : 12LL;
      int64_t bi64 = can_mv ? (bi_mult * base_mix) : 0LL;
      if (bi64 > 0LL && bi64 < 300LL) bi64 = 300LL;
      if (bi64 > 60000LL) bi64 = 60000LL;
      int64_t th_mult = packed_r ? (sign_aware ? 24LL : 16LL) : (sign_aware ? 6LL : 4LL);
      int64_t th_min  = packed_r ? (sign_aware ? 600LL : 400LL) : (sign_aware ? 160LL : 100LL);
      int64_t th_cap  = packed_r ? 16000LL : 4000LL;
      int64_t th64 = can_mv ? (th_mult * base_mix) : 0LL;
      if (th64 > 0LL && th64 < th_min) th64 = th_min;
      if (th64 > th_cap) th64 = th_cap;
      st->burn_in = (int)bi64;
      st->thin = (int)th64;
    } else {
      st->row_off = NULL; st->act_rows = NULL; st->adj_row = NULL; st->adj_col = NULL;
      st->e_u = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->e_v = (int **) checked_r_alloc((size_t)n_cls, sizeof(int *));
      st->any_act_rows = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      st->v_head = (int *) checked_r_alloc((size_t)n_row, sizeof(int));
      st->v_prev = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)cap_e), sizeof(int));
      st->v_next = (int *) checked_r_alloc(checked_mul_size(2u, (size_t)cap_e), sizeof(int));
      for (int i = 0; i < n_row; i++) st->v_head[i] = -1;
      for (int i = 0; i < 2 * cap_e; i++) { st->v_prev[i] = -2; st->v_next[i] = -2; }
      memset(row_seen_tmp, 0, (size_t)n_row * sizeof(unsigned char));

      int off_pool = 0;
      for (int c = 0; c < n_cls; c++) {
        st->cls_off[c] = off_pool;
        st->e_u[c] = st->pool_u + off_pool;
        st->e_v[c] = st->pool_v + off_pool;
        off_pool += st->E_cls[c];
        fill_tmp[c] = 0;
      }
      for (int e = 0; e < M; e++) {
        if (et_r[e] == 65535u) continue;
        int s = sign_aware ? ((sr[e] > 0) ? 0 : 1) : 0;
        int c = (int)et_r[e] * n_sgn + s;
        int u = from_id[e] - 1;
        int v = to_id[e] - 1;
        if (u > v) { int t = u; u = v; v = t; }
        int pos = fill_tmp[c]++;
        int slot = st->cls_off[c] + pos;
        st->pool_cls[slot] = (uint16_t)c;
        st->pool_pos[slot] = pos;
        cb_undir_link(st, c, pos, u, v);
        if (u == v) st->n_loops[c]++;
        if (!row_seen_tmp[u]) { row_seen_tmp[u] = 1u; st->any_act_rows[st->n_any_act++] = u; }
        if (!row_seen_tmp[v]) { row_seen_tmp[v] = 1u; st->any_act_rows[st->n_any_act++] = v; }
        cb_idx_add(st, pack_edge_key(u, v, 1), (uint16_t)c, pos);
      }
      int E_tot = 0, E_max_u = 0, can_mv = 0, n_nonempty_cls = 0, has_tri = 0;
      for (int c = 0; c < n_cls; c++) {
        E_tot += st->E_cls[c];
        if (st->E_cls[c] > E_max_u) E_max_u = st->E_cls[c];
        if (st->E_cls[c] > 0) n_nonempty_cls++;
        if (st->E_cls[c] >= 3) has_tri = 1;
        if (st->E_cls[c] >= 2) can_mv = 1;
      }
      if (n_nonempty_cls >= 2 && st->n_any_act >= 2) can_mv = 1;
      st->E_tot = E_tot;
      st->has_tri_cls = has_tri;
      st->beta = log(fmax(1.0, (double)E_tot / 4.0)) +
                 log(fmax(1.0, (double)E_max_u / 3.0)) +
                 ((E_max_u > 10) ? 4.0 : 2.0);
      st->can_move = can_mv;
      double mat_cap = 0.5 * (double)n_row * (double)(n_row + 1);
      int packed_u = (n_cls >= 2 && mat_cap > 0.0 && ((double)E_tot / mat_cap) >= 0.25) ? 1 : 0;
      st->is_packed = packed_u;
      int64_t bi64 = can_mv ? ((packed_u ? 30LL : 15LL) * (int64_t)E_tot) : 0LL;
      if (bi64 > 0LL && bi64 < (packed_u ? 400LL : 300LL)) bi64 = packed_u ? 400LL : 300LL;
      if (bi64 > 120000LL) bi64 = 120000LL;
      int64_t th_mult = packed_u ? (sign_aware ? 20LL : 12LL) : (sign_aware ? 6LL : 4LL);
      int64_t th_min  = packed_u ? (sign_aware ? 300LL : 200LL) : 100LL;
      int64_t th64 = can_mv ? (th_mult * (int64_t)E_tot) : 0LL;
      if (th64 > 0LL && th64 < th_min) th64 = th_min;
      if (th64 > 20000LL) th64 = 20000LL;
      st->burn_in = (int)bi64;
      st->thin = (int)th64;
    }
  }

  uint64_t rng_state = (uint64_t)(uint32_t)seed_in ^ 0x517cc1b727220a95ULL;
  if (rng_state == 0ULL) rng_state = 0x9e3779b97f4a7c15ULL;
  double total_accepted = 0.0;
  double post_burnin_accepted = 0.0;
  double total_attempts = 0.0;
  double acc_by_move[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  double n_aux_excursions = 0.0;
  double n_aux_accepted = 0.0;

  double *sh_row_h = (double *) checked_r_alloc((size_t)G, sizeof(double));
  double *cu_row_d = (double *) checked_r_alloc((size_t)G, sizeof(double));

  if (any_active) {
    for (int b = -1; b < B; b++) {
      for (int r = 0; r < R; r++) {
        CbRepState *st = &reps[r];
        if (!st->can_move) continue;
        int n_visits = (b == -1) ? st->burn_in : st->thin;
        int use_aux = (n_cls >= 2 && st->E_tot >= 2);
        uint64_t aux_thresh = (st->E_tot > 2000) ? 1ULL : (st->is_packed ? 10ULL : 4ULL);
        for (int vis = 0; vis < n_visits; vis++) {
          if ((vis & 1023) == 0) R_CheckUserInterrupt();
          if (use_aux && (splitmix64_next(&rng_state) % 20ULL) < aux_thresh) {
            int acc = symmetric
              ? cb_step_aux_undirected(st, n_cls, exclude_self, &wk, &rng_state)
              : cb_step_aux_directed(st, exclude_self, self_col, self_row, &rng_state);
            total_attempts += 1.0;
            if (acc) {
              total_accepted += 1.0;
              n_aux_accepted += 1.0;
              if (b >= 0) post_burnin_accepted += 1.0;
            }
            if (st->V > 0) {
              n_aux_excursions += 1.0;
              int exc_steps = 0;
              while (st->V > 0) {
                if ((++exc_steps & 1023) == 0) R_CheckUserInterrupt();
                int acc2 = symmetric
                  ? cb_step_aux_undirected(st, n_cls, exclude_self, &wk, &rng_state)
                  : cb_step_aux_directed(st, exclude_self, self_col, self_row, &rng_state);
                total_attempts += 1.0;
                if (acc2) {
                  total_accepted += 1.0;
                  n_aux_accepted += 1.0;
                  if (b >= 0) post_burnin_accepted += 1.0;
                }
              }
            }
          } else {
            int mv_used = -1;
            int acc = symmetric
              ? cb_step_undirected(st, n_cls, exclude_self, &wk, &rng_state, &mv_used)
              : cb_step_directed(st, n_cls, exclude_self, st->is_packed, self_col, self_row,
                                 &wk, &rng_state, &mv_used);
            total_attempts += 1.0;
            if (acc) {
              total_accepted += 1.0;
              if (mv_used >= 0 && mv_used < 6) acc_by_move[mv_used] += 1.0;
              if (b >= 0) post_burnin_accepted += 1.0;
            }
          }
        }
      }
      if (b < 0) continue;

      for (int j = 0; j < R; j++) {
        CbRepState *sj = &reps[j];
        memset(sh_row_h, 0, (size_t)G * sizeof(double));
        memset(cu_row_d, 0, (size_t)G * sizeof(double));
        if (rep_max_E[j] > 0) {
          for (int cj = 0; cj < n_cls; cj++) {
            int Ecj = sj->E_cls[cj];
            if (Ecj <= 0) continue;
            int tj = cj / n_sgn;
            int sj_sgn = cj % n_sgn;
            int g_ref_j = tier_to_ref_g[tj];
            if (g_ref_j >= G) continue;
            for (int p = 0; p < Ecj; p++) {
              uint64_t key = symmetric
                ? pack_edge_key(sj->e_u[cj][p], sj->e_v[cj][p], 1)
                : pack_edge_key(sj->adj_row[cj][p], sj->adj_col[cj][p], 0);
              for (int k = 0; k < R; k++) {
                if (k == j || rep_max_E[k] == 0) continue;
                int ck = -1;
                if (ht_occ_find_unique(&reps[k], key, &ck, NULL)) {
                  if (sign_aware && (ck % n_sgn) != sj_sgn) continue;
                  int tk = ck / n_sgn;
                  int g_ext_k = tier_to_ext_g[tk];
                  if (g_ext_k >= G) continue;
                  if (g_ext_k <= g_ref_j) sh_row_h[g_ref_j] += 1.0;
                  int g_enter = (g_ref_j > g_ext_k) ? g_ref_j : g_ext_k;
                  cu_row_d[g_enter] += 1.0;
                }
              }
            }
          }
        }
        double run_cu = 0.0;
        for (int g = 0; g < G; g++) {
          run_cu += cu_row_d[g];
          size_t col = (size_t)j * (size_t)G + (size_t)g;
          null_sh[col * (size_t)B + (size_t)b] = sh_row_h[g];
          null_cu[col * (size_t)B + (size_t)b] = run_cu;
        }
      }
    }
  }

  /* Summarize Monte Carlo null moments, Phipson-Smyth p-values, ESS & honest frozen diagnostics */
  const int R_other = R - 1;
  double *ess_list = (double *) checked_r_alloc(checked_mul_size(2u, RG), sizeof(double));
  int n_ess = 0;
  double min_ess = R_PosInf;
  double max_acf = R_NegInf;
  int n_pop_cells = 0;
  int n_frozen_cells = 0;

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
        if (B >= 4) {
          if (s2 <= 1e-12) {
            n_frozen_cells++;
          } else {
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
        if (B >= 4) {
          if (s2 <= 1e-12) {
            n_frozen_cells++;
          } else {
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
  REAL(s_pb_swaps)[0] = post_burnin_accepted;
  INTEGER(s_nfrozen)[0] = n_frozen_cells;
  INTEGER(s_npop)[0] = n_pop_cells;
  REAL(s_attempts)[0] = total_attempts;
  for (int mv = 0; mv < 6; mv++) REAL(s_acc_mv)[mv] = acc_by_move[mv];
  REAL(s_aux_exc)[0] = n_aux_excursions;
  REAL(s_aux_acc)[0] = n_aux_accepted;
  if (n_ess > 0) {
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
  LOGICAL(s_frozen)[0] = (n_pop_cells > 0 && (post_burnin_accepted == 0.0 || n_frozen_cells == n_pop_cells)) ? TRUE : FALSE;

  SEXP res = PROTECT(allocVector(VECSXP, 31));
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
  SET_VECTOR_ELT(res, 23, s_pb_swaps);
  SET_VECTOR_ELT(res, 24, s_nfrozen);
  SET_VECTOR_ELT(res, 25, s_npop);
  SET_VECTOR_ELT(res, 26, s_attempts);
  SET_VECTOR_ELT(res, 27, s_acc_mv);
  SET_VECTOR_ELT(res, 28, s_ntiers);
  SET_VECTOR_ELT(res, 29, s_aux_exc);
  SET_VECTOR_ELT(res, 30, s_aux_acc);
  SEXP nms = PROTECT(allocVector(STRSXP, 31));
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
  SET_STRING_ELT(nms, 23, mkChar("post_burnin_swaps"));
  SET_STRING_ELT(nms, 24, mkChar("n_frozen_cells"));
  SET_STRING_ELT(nms, 25, mkChar("n_populated_cells"));
  SET_STRING_ELT(nms, 26, mkChar("n_attempted_moves"));
  SET_STRING_ELT(nms, 27, mkChar("n_accepted_by_move"));
  SET_STRING_ELT(nms, 28, mkChar("n_tier_classes"));
  SET_STRING_ELT(nms, 29, mkChar("n_aux_excursions"));
  SET_STRING_ELT(nms, 30, mkChar("n_aux_accepted"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(33);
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

/* Helper: lookup value at sorted target index key_t in dgCMatrix column [p0..p1) */
static inline double sparse_col_lookup(const int *idx, const double *val, int p0, int p1, int key_t) {
  int lo = p0, hi = p1 - 1;
  while (lo <= hi) {
    int mid = lo + (hi - lo) / 2;
    int v = idx[mid];
    if (v == key_t) return val[mid];
    if (v < key_t) lo = mid + 1; else hi = mid - 1;
  }
  return 0.0;
}

/* Exact sparse pair similarity between regulator u in rep a and regulator v in rep b
 * (two-pointer linear merge on sorted dgCMatrix columns with exact common-support
 * self-coordinate exclusion so self-coordinate positions cannot manufacture similarity). */
static inline double sparse_pair_sim_uv(
  const int *ia, const double *xa, int pa0, int pa1,
  const int *ib, const double *xb, int pb0, int pb1,
  double sum_a, double ss_a, int sc_a, int ne_a,
  double sum_b, double ss_b, int sc_b, int ne_b,
  int nc, int is_pearson
) {
  if (!(ss_a > 0.0 && ss_b > 0.0)) return 0.0;
  double dot = 0.0;
  int p = pa0, q = pb0;
  while (p < pa1 && q < pb1) {
    int r1 = ia[p], r2 = ib[q];
    if (r1 == r2) {
      dot += xa[p] * xb[q];
      p++; q++;
    } else if (r1 < r2) {
      p++;
    } else {
      q++;
    }
  }
  double ss_a_c = ss_a;
  double ss_b_c = ss_b;
  double num;
  if (sc_a == sc_b) {
    if (is_pearson) {
      num = dot - (sum_a * sum_b) / (double)ne_a;
    } else {
      num = dot;
    }
  } else {
    int drop_a = (sc_b >= 0);
    int drop_b = (sc_a >= 0);
    int n_common = nc - (sc_a >= 0 ? 1 : 0) - (sc_b >= 0 ? 1 : 0);
    if (n_common < (is_pearson ? 2 : 1)) return 0.0;
    double va_scb = drop_a ? sparse_col_lookup(ia, xa, pa0, pa1, sc_b) : 0.0;
    double vb_sca = drop_b ? sparse_col_lookup(ib, xb, pb0, pb1, sc_a) : 0.0;
    if (is_pearson) {
      double sum_a_c = sum_a;
      double sum_b_c = sum_b;
      if (drop_a) {
        double ma = sum_a / (double)ne_a;
        double da = va_scb - ma;
        sum_a_c = sum_a - va_scb;
        ss_a_c = ss_a - da * da * ((double)ne_a / (double)(ne_a - 1));
      }
      if (drop_b) {
        double mb = sum_b / (double)ne_b;
        double db = vb_sca - mb;
        sum_b_c = sum_b - vb_sca;
        ss_b_c = ss_b - db * db * ((double)ne_b / (double)(ne_b - 1));
      }
      if (!(ss_a_c > 1e-24 && ss_b_c > 1e-24)) return 0.0;
      num = dot - (sum_a_c * sum_b_c) / (double)n_common;
    } else {
      if (drop_a) ss_a_c = ss_a - va_scb * va_scb;
      if (drop_b) ss_b_c = ss_b - vb_sca * vb_sca;
      if (!(ss_a_c > 1e-24 && ss_b_c > 1e-24)) return 0.0;
      num = dot;
    }
  }
  double sim = num / sqrt(ss_a_c * ss_b_c);
  if (sim > 1.0) sim = 1.0; else if (sim < -1.0) sim = -1.0;
  return R_FINITE(sim) ? sim : 0.0;
}

/* Comparator for exact midrank sorting in noisyr_spearman_common_c */
typedef struct {
  double val;
  int idx;
} sp_val_idx_t;

static int cmp_sp_val_idx(const void *a, const void *b) {
  const sp_val_idx_t *x = (const sp_val_idx_t *)a;
  const sp_val_idx_t *y = (const sp_val_idx_t *)b;
  if (x->val < y->val) return -1;
  if (x->val > y->val) return 1;
  return (x->idx < y->idx) ? -1 : ((x->idx > y->idx) ? 1 : 0);
}

static void fill_midranks_col(
  const double *col, int nc, int sc, sp_val_idx_t *buf, double *ranks_out
) {
  int k = 0;
  for (int t = 0; t < nc; t++) {
    ranks_out[t] = 0.0;
    if (t == sc) continue;
    double v = col[t];
    buf[k].val = R_FINITE(v) ? v : 0.0;
    buf[k].idx = t;
    k++;
  }
  if (k <= 0) return;
  qsort(buf, (size_t)k, sizeof(sp_val_idx_t), cmp_sp_val_idx);
  int i = 0;
  while (i < k) {
    int j = i + 1;
    while (j < k && buf[j].val == buf[i].val) j++;
    double mr = 0.5 * ((double)(i + 1) + (double)j);
    for (int u = i; u < j; u++) ranks_out[buf[u].idx] = mr;
    i = j;
  }
}

/*
 * Exact tie-aware common-support Spearman correlation matrix between two
 * (nc x na) and (nc x nb) matrices, genuinely excluding BOTH sc_a[a] and
 * sc_b[b] before ranking via exact O(1)-per-element tie-aware rank downdating.
 */
SEXP noisyr_spearman_common_c(
  SEXP xa_sexp,
  SEXP xb_sexp,
  SEXP sca_sexp,
  SEXP scb_sexp
) {
  const int nc = nrows(xa_sexp);
  const int na = ncols(xa_sexp);
  const int nb = ncols(xb_sexp);
  if (nrows(xb_sexp) != nc) error("xa and xb must have matching nrow");
  const double *xa = REAL(xa_sexp);
  const double *xb = REAL(xb_sexp);
  const int *sca = INTEGER(sca_sexp);
  const int *scb = INTEGER(scb_sexp);

  SEXP s_out = PROTECT(allocMatrix(REALSXP, na, nb));
  double *out = REAL(s_out);

  sp_val_idx_t *buf = (sp_val_idx_t *) checked_r_alloc((size_t)(nc > 0 ? nc : 1), sizeof(sp_val_idx_t));
  double *ra_mat = (double *) checked_r_alloc(checked_mul_size((size_t)(nc > 0 ? nc : 1), (size_t)(na > 0 ? na : 1)), sizeof(double));
  double *rb_mat = (double *) checked_r_alloc(checked_mul_size((size_t)(nc > 0 ? nc : 1), (size_t)(nb > 0 ? nb : 1)), sizeof(double));
  int *sa0 = (int *) checked_r_alloc((size_t)(na > 0 ? na : 1), sizeof(int));
  int *sb0 = (int *) checked_r_alloc((size_t)(nb > 0 ? nb : 1), sizeof(int));

  for (int a = 0; a < na; a++) {
    sa0[a] = (sca[a] == NA_INTEGER || sca[a] < 1 || sca[a] > nc) ? -1 : (sca[a] - 1);
    fill_midranks_col(xa + (size_t)a * (size_t)nc, nc, sa0[a], buf, ra_mat + (size_t)a * (size_t)nc);
  }
  for (int b = 0; b < nb; b++) {
    sb0[b] = (scb[b] == NA_INTEGER || scb[b] < 1 || scb[b] > nc) ? -1 : (scb[b] - 1);
    fill_midranks_col(xb + (size_t)b * (size_t)nc, nc, sb0[b], buf, rb_mat + (size_t)b * (size_t)nc);
  }

  for (int b = 0; b < nb; b++) {
    if ((b & 15) == 0) R_CheckUserInterrupt();
    const double *col_b = xb + (size_t)b * (size_t)nc;
    const double *rk_b  = rb_mat + (size_t)b * (size_t)nc;
    int s2 = sb0[b];
    for (int a = 0; a < na; a++) {
      const double *col_a = xa + (size_t)a * (size_t)nc;
      const double *rk_a  = ra_mat + (size_t)a * (size_t)nc;
      int s1 = sa0[a];
      int n_com = nc - (s1 >= 0 ? 1 : 0) - ((s2 >= 0 && s2 != s1) ? 1 : 0);
      if (n_com < 2) {
        out[(size_t)a + (size_t)b * (size_t)na] = 0.0;
        continue;
      }
      double mean_c = 0.5 * ((double)n_com + 1.0);
      double dot = 0.0, ssa = 0.0, ssb = 0.0;
      if (s1 == s2) {
        for (int t = 0; t < nc; t++) {
          if (t == s1) continue;
          double da = rk_a[t] - mean_c;
          double db = rk_b[t] - mean_c;
          dot += da * db;
          ssa += da * da;
          ssb += db * db;
        }
      } else {
        int drop_a = (s2 >= 0);
        int drop_b = (s1 >= 0);
        double va_d = drop_a ? (R_FINITE(col_a[s2]) ? col_a[s2] : 0.0) : 0.0;
        double vb_d = drop_b ? (R_FINITE(col_b[s1]) ? col_b[s1] : 0.0) : 0.0;
        for (int t = 0; t < nc; t++) {
          if (t == s1 || t == s2) continue;
          double ra = rk_a[t];
          if (drop_a) {
            double va = R_FINITE(col_a[t]) ? col_a[t] : 0.0;
            if (va > va_d) ra -= 1.0;
            else if (va == va_d) ra -= 0.5;
          }
          double rb = rk_b[t];
          if (drop_b) {
            double vb = R_FINITE(col_b[t]) ? col_b[t] : 0.0;
            if (vb > vb_d) rb -= 1.0;
            else if (vb == vb_d) rb -= 0.5;
          }
          double da = ra - mean_c;
          double db = rb - mean_c;
          dot += da * db;
          ssa += da * da;
          ssb += db * db;
        }
      }
      double sim = 0.0;
      if (ssa > 1e-24 && ssb > 1e-24) {
        sim = dot / sqrt(ssa * ssb);
        if (sim > 1.0) sim = 1.0; else if (sim < -1.0) sim = -1.0;
        if (!R_FINITE(sim)) sim = 0.0;
      }
      out[(size_t)a + (size_t)b * (size_t)na] = sim;
    }
  }

  UNPROTECT(1);
  return s_out;
}

/*
 * Fast O(nnz) C99 exact per-replicate degree-conditioned finite group G_deg =
 * prod_{r=1}^R prod_d S_{C_r(d)} regulator-identity permutation null (Hemerik &
 * Goeman 2018) with O(R * n_eval) memory (zero quadratic peer expansion!), exact
 * mixed-radix enumeration when prod_r |C_r(d_{i,r})| <= min(b_lim, 10000), and
 * exact Besag-Clifford (1991) sequential refinement on sparse dgCMatrix inputs.
 * perm_mode codes:
 *   0 = insufficient_null_support, 1 = exact_enumeration, 2 = fixed_mc,
 *   3 = adaptive_stopped, 4 = adaptive_max_budget.
 */
SEXP noisyr_sparse_regperm_c(
  SEXP p_list_sexp,
  SEXP i_list_sexp,
  SEXP x_list_sexp,
  SEXP eval_regs_sexp,
  SEXP cls_members_sexp,
  SEXP cls_start_sexp,
  SEXP cls_len_sexp,
  SEXP sum_u_sexp,
  SEXP ss_u_sexp,
  SEXP active_mat_sexp,
  SEXP self_col_sexp,
  SEXP n_elig_sexp,
  SEXP obs_sim_sexp,
  SEXP int_params_sexp
) {
  const int R = length(p_list_sexp);
  const int n_eval = length(eval_regs_sexp);
  const int nr = nrows(sum_u_sexp);
  const int *iprm = INTEGER(int_params_sexp);
  const int n_perm_init = iprm[0];
  const int adaptive    = iprm[1];
  const int max_perm    = iprm[2];
  const int h_stop      = iprm[3];
  const int seed_in     = iprm[4];
  const int is_pearson  = iprm[5];
  const int nc          = iprm[6];

  const int *cls_mem   = INTEGER(cls_members_sexp); /* (n_eval x R), 0-based reg IDs */
  const int *cls_start = INTEGER(cls_start_sexp);   /* (n_eval x R), 0-based offsets */
  const int *cls_len   = INTEGER(cls_len_sexp);     /* (n_eval x R), exact |C_r(d)| */
  const double *sum_u  = REAL(sum_u_sexp);
  const double *ss_u   = REAL(ss_u_sexp);
  const int *act_m     = LOGICAL(active_mat_sexp);
  const int *self_col  = INTEGER(self_col_sexp);
  const int *n_elig    = INTEGER(n_elig_sexp);
  const double *obs_sim = REAL(obs_sim_sexp);

  const int **p_arr = (const int **) checked_r_alloc((size_t)R, sizeof(int *));
  const int **i_arr = (const int **) checked_r_alloc((size_t)R, sizeof(int *));
  const double **x_arr = (const double **) checked_r_alloc((size_t)R, sizeof(double *));
  for (int r = 0; r < R; r++) {
    p_arr[r] = INTEGER(VECTOR_ELT(p_list_sexp, r));
    i_arr[r] = INTEGER(VECTOR_ELT(i_list_sexp, r));
    x_arr[r] = REAL(VECTOR_ELT(x_list_sexp, r));
  }

  SEXP s_exc  = PROTECT(allocVector(INTSXP, n_eval));
  SEXP s_drw  = PROTECT(allocVector(INTSXP, n_eval));
  SEXP s_bc   = PROTECT(allocVector(LGLSXP, n_eval));
  SEXP s_m_ex = PROTECT(allocVector(REALSXP, n_eval));
  SEXP s_mode = PROTECT(allocVector(INTSXP, n_eval));
  int *out_exc  = INTEGER(s_exc);
  int *out_drw  = INTEGER(s_drw);
  int *out_bc   = LOGICAL(s_bc);
  double *out_mex = REAL(s_m_ex);
  int *out_mode = INTEGER(s_mode);

  int *chosen   = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *enum_idx = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *st_r     = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *ln_r     = (int *) checked_r_alloc((size_t)R, sizeof(int));
  const double inv_pairs = 2.0 / ((double)R * (double)(R - 1));

  for (int ei = 0; ei < n_eval; ei++) {
    if ((ei & 63) == 0) R_CheckUserInterrupt();
    double m_exact = 1.0;
    int valid_cls = 1;
    for (int r = 0; r < R; r++) {
      size_t off = (size_t)ei + (size_t)r * (size_t)n_eval;
      st_r[r] = cls_start[off];
      ln_r[r] = cls_len[off];
      if (ln_r[r] < 1) { valid_cls = 0; m_exact = 0.0; break; }
      m_exact *= (double)ln_r[r];
      if (m_exact > 1e18) m_exact = 1e18;
    }
    out_mex[ei] = m_exact;
    if (!valid_cls || m_exact < 20.0) {
      out_exc[ei]  = NA_INTEGER;
      out_drw[ei]  = 0;
      out_bc[ei]   = FALSE;
      out_mode[ei] = 0;
      continue;
    }

    int b_lim = adaptive ? max_perm : n_perm_init;
    if (b_lim < n_perm_init) b_lim = n_perm_init;
    int use_exact_enum = (m_exact <= (double)b_lim && m_exact <= 10000.0);
    double obs = obs_sim[ei];
    uint64_t rng = ((uint64_t)(uint32_t)seed_in * 0x9e3779b97f4a7c15ULL) ^
                   ((uint64_t)(ei + 1) * 0xbf58476d1ce4e5b9ULL);
    if (rng == 0ULL) rng = 0x517cc1b727220a95ULL;

    int exc = 0, drw = 0, bc_stopped = 0, mode = 2;
    if (use_exact_enum) {
      /* Exact mixed-radix enumeration of ALL prod_r |C_r(d_{i,r})| group elements */
      mode = 1;
      for (int r = 0; r < R; r++) enum_idx[r] = 0;
      for (;;) {
        if ((drw & 4095) == 0) R_CheckUserInterrupt();
        for (int r = 0; r < R; r++) {
          chosen[r] = cls_mem[(size_t)(st_r[r] + enum_idx[r]) + (size_t)r * (size_t)n_eval];
        }
        double s_sum = 0.0;
        for (int a = 0; a < R - 1; a++) {
          int u = chosen[a];
          if (!act_m[u + (size_t)a * (size_t)nr]) continue;
          int pa0 = p_arr[a][u], pa1 = p_arr[a][u + 1];
          double su_a = sum_u[u + (size_t)a * (size_t)nr];
          double ssu_a = ss_u[u + (size_t)a * (size_t)nr];
          int sc_a = (self_col[u] == NA_INTEGER) ? -1 : (self_col[u] - 1);
          int ne_a = n_elig[u];
          for (int c = a + 1; c < R; c++) {
            int vv = chosen[c];
            if (!act_m[vv + (size_t)c * (size_t)nr]) continue;
            s_sum += sparse_pair_sim_uv(
              i_arr[a], x_arr[a], pa0, pa1,
              i_arr[c], x_arr[c], p_arr[c][vv], p_arr[c][vv + 1],
              su_a, ssu_a, sc_a, ne_a,
              sum_u[vv + (size_t)c * (size_t)nr], ss_u[vv + (size_t)c * (size_t)nr],
              (self_col[vv] == NA_INTEGER) ? -1 : (self_col[vv] - 1), n_elig[vv],
              nc, is_pearson
            );
          }
        }
        double sim_b = s_sum * inv_pairs;
        drw++;
        if (sim_b >= obs - 1e-12) exc++;

        int pos = R - 1;
        while (pos >= 0 && ++enum_idx[pos] >= ln_r[pos]) {
          enum_idx[pos] = 0;
          pos--;
        }
        if (pos < 0) break;
      }
    } else {
      mode = adaptive ? 4 : 2;
      for (int b = 0; b < b_lim; b++) {
        if ((b & 4095) == 0) R_CheckUserInterrupt();
        for (int r = 0; r < R; r++) {
          int pick = (ln_r[r] > 1) ? rng_bounded_int(&rng, ln_r[r]) : 0;
          chosen[r] = cls_mem[(size_t)(st_r[r] + pick) + (size_t)r * (size_t)n_eval];
        }
        double s_sum = 0.0;
        for (int a = 0; a < R - 1; a++) {
          int u = chosen[a];
          if (!act_m[u + (size_t)a * (size_t)nr]) continue;
          int pa0 = p_arr[a][u], pa1 = p_arr[a][u + 1];
          double su_a = sum_u[u + (size_t)a * (size_t)nr];
          double ssu_a = ss_u[u + (size_t)a * (size_t)nr];
          int sc_a = (self_col[u] == NA_INTEGER) ? -1 : (self_col[u] - 1);
          int ne_a = n_elig[u];
          for (int c = a + 1; c < R; c++) {
            int v = chosen[c];
            if (!act_m[v + (size_t)c * (size_t)nr]) continue;
            s_sum += sparse_pair_sim_uv(
              i_arr[a], x_arr[a], pa0, pa1,
              i_arr[c], x_arr[c], p_arr[c][v], p_arr[c][v + 1],
              su_a, ssu_a, sc_a, ne_a,
              sum_u[v + (size_t)c * (size_t)nr], ss_u[v + (size_t)c * (size_t)nr],
              (self_col[v] == NA_INTEGER) ? -1 : (self_col[v] - 1), n_elig[v],
              nc, is_pearson
            );
          }
        }
        double sim_b = s_sum * inv_pairs;
        drw++;
        if (sim_b >= obs - 1e-12) exc++;

        if (adaptive) {
          if (drw == n_perm_init) {
            if (exc >= h_stop) { mode = 2; break; }
          } else if (drw > n_perm_init && exc >= h_stop) {
            bc_stopped = 1;
            mode = 3;
            break;
          }
        }
      }
    }
    out_exc[ei]  = exc;
    out_drw[ei]  = drw;
    out_bc[ei]   = bc_stopped ? TRUE : FALSE;
    out_mode[ei] = mode;
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(ans, 0, s_exc);
  SET_VECTOR_ELT(ans, 1, s_drw);
  SET_VECTOR_ELT(ans, 2, s_bc);
  SET_VECTOR_ELT(ans, 3, s_m_ex);
  SET_VECTOR_ELT(ans, 4, s_mode);
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(nms, 0, mkChar("exceed"));
  SET_STRING_ELT(nms, 1, mkChar("n_draws"));
  SET_STRING_ELT(nms, 2, mkChar("bc_stopped"));
  SET_STRING_ELT(nms, 3, mkChar("m_exact"));
  SET_STRING_ELT(nms, 4, mkChar("perm_mode"));
  setAttrib(ans, R_NamesSymbol, nms);
  UNPROTECT(7);
  return ans;
}

/*
 * Fast C99 exact per-replicate degree-conditioned finite group G_deg permutation null
 * using precomputed dense pairwise cross-regulator similarity matrices C_list
 * (with exact common-support self-exclusion / Spearman re-ranking already applied)
 * and O(R * n_eval) per-replicate class indices matching noisyr_sparse_regperm_c bit-for-bit.
 */
SEXP noisyr_dense_regperm_c(
  SEXP c_list_sexp,
  SEXP eval_regs_sexp,
  SEXP cls_members_sexp,
  SEXP cls_start_sexp,
  SEXP cls_len_sexp,
  SEXP obs_sim_sexp,
  SEXP int_params_sexp
) {
  const int n_pairs = length(c_list_sexp);
  const int n_eval  = length(eval_regs_sexp);
  const int *iprm   = INTEGER(int_params_sexp);
  const int n_perm_init = iprm[0];
  const int adaptive    = iprm[1];
  const int max_perm    = iprm[2];
  const int h_stop      = iprm[3];
  const int seed_in     = iprm[4];
  const int R           = iprm[5];
  const int nr          = iprm[6];
  const int ei_offset   = (length(int_params_sexp) >= 8) ? iprm[7] : 0;

  const int *cls_mem   = INTEGER(cls_members_sexp); /* (n_eval x R), 0-based local indices */
  const int *cls_start = INTEGER(cls_start_sexp);
  const int *cls_len   = INTEGER(cls_len_sexp);
  const double *obs_sim = REAL(obs_sim_sexp);

  const double **c_arr = (const double **) checked_r_alloc((size_t)n_pairs, sizeof(double *));
  for (int p = 0; p < n_pairs; p++) c_arr[p] = REAL(VECTOR_ELT(c_list_sexp, p));

  SEXP s_exc  = PROTECT(allocVector(INTSXP, n_eval));
  SEXP s_drw  = PROTECT(allocVector(INTSXP, n_eval));
  SEXP s_bc   = PROTECT(allocVector(LGLSXP, n_eval));
  SEXP s_m_ex = PROTECT(allocVector(REALSXP, n_eval));
  SEXP s_mode = PROTECT(allocVector(INTSXP, n_eval));
  int *out_exc  = INTEGER(s_exc);
  int *out_drw  = INTEGER(s_drw);
  int *out_bc   = LOGICAL(s_bc);
  double *out_mex = REAL(s_m_ex);
  int *out_mode = INTEGER(s_mode);

  int *chosen   = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *enum_idx = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *st_r     = (int *) checked_r_alloc((size_t)R, sizeof(int));
  int *ln_r     = (int *) checked_r_alloc((size_t)R, sizeof(int));
  const double inv_pairs = 1.0 / (double)n_pairs;

  for (int ei = 0; ei < n_eval; ei++) {
    if ((ei & 63) == 0) R_CheckUserInterrupt();
    double m_exact = 1.0;
    int valid_cls = 1;
    for (int r = 0; r < R; r++) {
      size_t off = (size_t)ei + (size_t)r * (size_t)n_eval;
      st_r[r] = cls_start[off];
      ln_r[r] = cls_len[off];
      if (ln_r[r] < 1) { valid_cls = 0; m_exact = 0.0; break; }
      m_exact *= (double)ln_r[r];
      if (m_exact > 1e18) m_exact = 1e18;
    }
    out_mex[ei] = m_exact;
    if (!valid_cls || m_exact < 20.0) {
      out_exc[ei]  = NA_INTEGER;
      out_drw[ei]  = 0;
      out_bc[ei]   = FALSE;
      out_mode[ei] = 0;
      continue;
    }

    int b_lim = adaptive ? max_perm : n_perm_init;
    if (b_lim < n_perm_init) b_lim = n_perm_init;
    int use_exact_enum = (m_exact <= (double)b_lim && m_exact <= 10000.0);
    double obs = obs_sim[ei];
    int g_ei = ei_offset + ei;
    uint64_t rng = ((uint64_t)(uint32_t)seed_in * 0x9e3779b97f4a7c15ULL) ^
                   ((uint64_t)(g_ei + 1) * 0xbf58476d1ce4e5b9ULL);
    if (rng == 0ULL) rng = 0x517cc1b727220a95ULL;

    int exc = 0, drw = 0, bc_stopped = 0, mode = 2;
    if (use_exact_enum) {
      mode = 1;
      for (int r = 0; r < R; r++) enum_idx[r] = 0;
      for (;;) {
        if ((drw & 8191) == 0) R_CheckUserInterrupt();
        for (int r = 0; r < R; r++) {
          chosen[r] = cls_mem[(size_t)(st_r[r] + enum_idx[r]) + (size_t)r * (size_t)n_eval];
        }
        double s_sum = 0.0;
        int pidx = 0;
        for (int a = 0; a < R - 1; a++) {
          int u = chosen[a];
          for (int c = a + 1; c < R; c++) {
            int vv = chosen[c];
            s_sum += c_arr[pidx][(size_t)u + (size_t)vv * (size_t)nr];
            pidx++;
          }
        }
        double sim_b = s_sum * inv_pairs;
        drw++;
        if (sim_b >= obs - 1e-12) exc++;

        int pos = R - 1;
        while (pos >= 0 && ++enum_idx[pos] >= ln_r[pos]) {
          enum_idx[pos] = 0;
          pos--;
        }
        if (pos < 0) break;
      }
    } else {
      mode = adaptive ? 4 : 2;
      for (int b = 0; b < b_lim; b++) {
        if ((b & 8191) == 0) R_CheckUserInterrupt();
        for (int r = 0; r < R; r++) {
          int pick = (ln_r[r] > 1) ? rng_bounded_int(&rng, ln_r[r]) : 0;
          chosen[r] = cls_mem[(size_t)(st_r[r] + pick) + (size_t)r * (size_t)n_eval];
        }
        double s_sum = 0.0;
        int pidx = 0;
        for (int a = 0; a < R - 1; a++) {
          int u = chosen[a];
          for (int c = a + 1; c < R; c++) {
            int v = chosen[c];
            s_sum += c_arr[pidx][(size_t)u + (size_t)v * (size_t)nr];
            pidx++;
          }
        }
        double sim_b = s_sum * inv_pairs;
        drw++;
        if (sim_b >= obs - 1e-12) exc++;
        if (adaptive) {
          if (drw == n_perm_init) {
            if (exc >= h_stop) { mode = 2; break; }
          } else if (drw > n_perm_init && exc >= h_stop) {
            bc_stopped = 1;
            mode = 3;
            break;
          }
        }
      }
    }
    out_exc[ei]  = exc;
    out_drw[ei]  = drw;
    out_bc[ei]   = bc_stopped ? TRUE : FALSE;
    out_mode[ei] = mode;
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(ans, 0, s_exc);
  SET_VECTOR_ELT(ans, 1, s_drw);
  SET_VECTOR_ELT(ans, 2, s_bc);
  SET_VECTOR_ELT(ans, 3, s_m_ex);
  SET_VECTOR_ELT(ans, 4, s_mode);
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(nms, 0, mkChar("exceed"));
  SET_STRING_ELT(nms, 1, mkChar("n_draws"));
  SET_STRING_ELT(nms, 2, mkChar("bc_stopped"));
  SET_STRING_ELT(nms, 3, mkChar("m_exact"));
  SET_STRING_ELT(nms, 4, mkChar("perm_mode"));
  setAttrib(ans, R_NamesSymbol, nms);
  UNPROTECT(7);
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
  {"noisyr_spearman_common_c",      (DL_FUNC) &noisyr_spearman_common_c,      4},
  {"noisyr_sparse_regperm_c",       (DL_FUNC) &noisyr_sparse_regperm_c,      14},
  {"noisyr_dense_regperm_c",        (DL_FUNC) &noisyr_dense_regperm_c,        7},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
