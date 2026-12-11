#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  double val;
  int idx;
} idx_val_t;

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

/*
 * Exact two-pass sliding-window Pearson correlation for one reference column.
 * mat: double matrix (nrow x ncol), already sorted ascending by ref_col_1based.
 * Averages across all (ncol - 1) comparison columns (including genuine 0 correlations),
 * detects constant windows directly via min == max (exact for non-power-of-two constants),
 * and rejects non-finite entries.
 */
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

    double sum_x = 0.0;
    double min_x = x[0], max_x = x[0];
    int x_bad = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (!R_FINITE(v)) { x_bad = 1; break; }
      if (v < min_x) min_x = v;
      if (v > max_x) max_x = v;
      sum_x += v;
    }
    if (x_bad || !R_FINITE(sum_x)) {
      levels[idx] = NA_REAL;
      sim[idx] = NA_REAL;
      continue;
    }
    const double mean_x = sum_x * inv_w;
    levels[idx] = mean_x;
    if (min_x == max_x) {
      sim[idx] = NA_REAL;
      continue;
    }

    double ssx = 0.0;
    for (int t = 0; t < w; t++) {
      double d = x[t] - mean_x;
      dx[t] = d;
      ssx += d * d;
    }
    if (ssx <= 0.0 || !R_FINITE(ssx)) {
      sim[idx] = NA_REAL;
      continue;
    }

    double sum_r = 0.0;
    int any_na = 0;
    const double sqrt_ssx = sqrt(ssx);

    for (int k = 0; k < ncol; k++) {
      if (k == ref_col) continue;
      const double *y = mat + (size_t)k * (size_t)nrow + s;

      double sum_y = 0.0;
      double min_y = y[0], max_y = y[0];
      int y_bad = 0;
      for (int t = 0; t < w; t++) {
        double v = y[t];
        if (!R_FINITE(v)) { y_bad = 1; break; }
        if (v < min_y) min_y = v;
        if (v > max_y) max_y = v;
        sum_y += v;
      }
      if (y_bad || !R_FINITE(sum_y) || min_y == max_y) {
        any_na = 1;
        break;
      }
      const double mean_y = sum_y * inv_w;

      double ssy = 0.0;
      double sxy = 0.0;
      for (int t = 0; t < w; t++) {
        double dy = y[t] - mean_y;
        ssy += dy * dy;
        sxy += dx[t] * dy;
      }
      if (ssy <= 0.0 || !R_FINITE(ssy) || !R_FINITE(sxy)) {
        any_na = 1;
        break;
      }

      double r = sxy / (sqrt_ssx * sqrt(ssy));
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
 * O(w + step log step) per window with exact tie-aware ranks (< 1e-13 vs stats::cor).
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
 * metric_id:
 *   0=euclidean, 1=manhattan, 2=chebyshev, 3=squared_euclidean, 4=cosine,
 *   5=canberra, 6=sorensen, 7=jaccard, 8=hellinger, 9=jensen-shannon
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

    /* Scale-safe finite check + sum via max-abs scaling to avoid overflow */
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

      const double scale_y = inv_max_y / sum_y_scaled;
      double val = 0.0;

      switch (metric) {
        case 0: { /* euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double diff = p_buf[t] - y[t] * scale_y;
            acc += diff * diff;
          }
          val = sqrt(acc);
          break;
        }
        case 1: { /* manhattan */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            acc += fabs(p_buf[t] - y[t] * scale_y);
          }
          val = acc;
          break;
        }
        case 2: { /* chebyshev */
          double mx = 0.0;
          for (int t = 0; t < w; t++) {
            double ad = fabs(p_buf[t] - y[t] * scale_y);
            if (ad > mx) mx = ad;
          }
          val = mx;
          break;
        }
        case 3: { /* squared_euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double diff = p_buf[t] - y[t] * scale_y;
            acc += diff * diff;
          }
          val = acc;
          break;
        }
        case 4: { /* cosine */
          double dot = 0.0, q_sq = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = y[t] * scale_y;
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
            double qt = y[t] * scale_y;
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
            double qt = y[t] * scale_y;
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
            double qt = y[t] * scale_y;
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
            double qt = y[t] * scale_y;
            if (qt < 0.0) { neg = 1; break; }
            double diff = sqrt_p[t] - sqrt(qt);
            acc += diff * diff;
          }
          val = neg ? NA_REAL : (2.0 * sqrt(0.5 * acc));
          break;
        }
        case 9: { /* jensen-shannon (natural log, matching philentropy default unit="log") */
          double acc = 0.0;
          int neg = 0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = y[t] * scale_y;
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

/* Safe double -> int64 conversion helper */
static int safe_double_to_i64(double v, int64_t *out) {
  if (!R_FINITE(v) || v < -4.5e18 || v > 4.5e18) return 0;
  *out = (int64_t)v;
  return 1;
}

/*
 * Exact C99 difference-array + prefix-sum base coverage over 1..len (ungapped fallback).
 * Uses 64-bit interval arithmetic to avoid signed int overflow.
 */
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
    int64_t s = p < 1 ? 1 : p;
    int64_t e = p + qw - 1;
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
 * genomic coordinates [region_start, region_start + len - 1].
 * M, =, X, D emit covered reference blocks; N skips introns; I, S, H, P do not
 * consume reference. Falls back to qwidth if cigar is NA or "*".
 */
SEXP noisyr_coverage_from_cigar_c(
  SEXP pos_sexp,
  SEXP cigar_sexp,
  SEXP qwidth_sexp,
  SEXP region_start_sexp,
  SEXP len_sexp
) {
  const int len = asInteger(len_sexp);
  const int reg_start_i = asInteger(region_start_sexp);
  if (len == NA_INTEGER || len < 0) error("len must be >= 0");
  if (reg_start_i == NA_INTEGER) error("region_start must be finite integer");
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
            while (*ptr) {
              int64_t op_len = 0;
              while (*ptr >= '0' && *ptr <= '9') {
                op_len = op_len * 10 + (*ptr - '0');
                ptr++;
              }
              char op = *ptr;
              if (!op) break;
              ptr++;
              if (op_len <= 0) continue;
              if (op == 'M' || op == '=' || op == 'X' || op == 'D') {
                int64_t b_s = cur;
                int64_t b_e = cur + op_len - 1;
                if (b_s <= reg_end && b_e >= reg_start) {
                  int64_t rel_s = (b_s < reg_start) ? 1 : (b_s - reg_start + 1);
                  int64_t rel_e = (b_e > reg_end) ? len64 : (b_e - reg_start + 1);
                  cov[rel_s - 1] += 1.0;
                  if (rel_e < len64) cov[rel_e] -= 1.0;
                  read_hit = 1;
                }
                cur += op_len;
              } else if (op == 'N') {
                cur += op_len;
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
          int64_t b_e = p + qw - 1;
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
 * Exact per-exon read counts for a reduced T16 genomic region using SAMv1 CIGAR blocks.
 * Each read is counted at most once per exon it overlaps via an M/=/X/D block.
 */
SEXP noisyr_cigar_exon_counts_c(
  SEXP pos_sexp,
  SEXP cigar_sexp,
  SEXP qwidth_sexp,
  SEXP ex_starts_sexp,
  SEXP ex_ends_sexp
) {
  if (!isInteger(ex_starts_sexp) || !isInteger(ex_ends_sexp)) {
    error("ex_starts and ex_ends must be integer vectors");
  }
  const int n_ex = length(ex_starts_sexp);
  if (length(ex_ends_sexp) != n_ex) error("ex_starts and ex_ends length mismatch");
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
  int *last_hit = (int *) R_alloc((size_t)n_ex, sizeof(int));
  for (int e = 0; e < n_ex; e++) last_hit[e] = -1;

  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);

  for (int r = 0; r < n; r++) {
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
          while (*ptr) {
            int64_t op_len = 0;
            while (*ptr >= '0' && *ptr <= '9') {
              op_len = op_len * 10 + (*ptr - '0');
              ptr++;
            }
            char op = *ptr;
            if (!op) break;
            ptr++;
            if (op_len <= 0) continue;
            if (op == 'M' || op == '=' || op == 'X' || op == 'D') {
              int64_t b_s = cur;
              int64_t b_e = cur + op_len - 1;
              for (int e = 0; e < n_ex; e++) {
                if (last_hit[e] != r && b_s <= (int64_t)ex_e[e] && b_e >= (int64_t)ex_s[e]) {
                  counts[e]++;
                  last_hit[e] = r;
                }
              }
              cur += op_len;
            } else if (op == 'N') {
              cur += op_len;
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
        int64_t b_e = p + qw - 1;
        for (int e = 0; e < n_ex; e++) {
          if (b_s <= (int64_t)ex_e[e] && b_e >= (int64_t)ex_s[e]) {
            counts[e]++;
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
  SEXP reg_ends_sexp
) {
  if (!isInteger(reg_starts_sexp) || !isInteger(reg_ends_sexp)) {
    error("reg_starts and reg_ends must be integer vectors");
  }
  const int n_reg = length(reg_starts_sexp);
  if (length(reg_ends_sexp) != n_reg) error("reg_starts and reg_ends length mismatch");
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
  const int is_pos_int = isInteger(pos_sexp);
  const int is_qw_int  = isInteger(qwidth_sexp);
  const int *pos_i = is_pos_int ? INTEGER(pos_sexp) : NULL;
  const double *pos_d = is_pos_int ? NULL : REAL(pos_sexp);
  const int *qw_i = is_qw_int ? INTEGER(qwidth_sexp) : NULL;
  const double *qw_d = is_qw_int ? NULL : REAL(qwidth_sexp);

  for (int r = 0; r < n; r++) {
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
          while (*ptr) {
            int64_t op_len = 0;
            while (*ptr >= '0' && *ptr <= '9') {
              op_len = op_len * 10 + (*ptr - '0');
              ptr++;
            }
            char op = *ptr;
            if (!op) break;
            ptr++;
            if (op_len <= 0) continue;
            if (op == 'M' || op == '=' || op == 'X' || op == 'D') {
              if (block_overlaps_sorted(cur, cur + op_len - 1, reg_s, reg_e, n_reg)) {
                hit[r] = 1;
                break;
              }
              cur += op_len;
            } else if (op == 'N') {
              cur += op_len;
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
      if (qw > 0 && block_overlaps_sorted(p, p + qw - 1, reg_s, reg_e, n_reg)) {
        hit[r] = 1;
      }
    }
  }

  UNPROTECT(1);
  return out;
}

/*
 * Zero-allocation O(n * R) edge concordance prefix sums for one replicate column.
 * Handles missing/non-finite entries with per-window valid-count prefix sums so
 * one NA never contaminates subsequent windows.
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

  double *cs = (double *) R_alloc((size_t)(nrow + 1), sizeof(double));
  double *cx = (double *) R_alloc((size_t)(nrow + 1), sizeof(double));
  int    *cn = (int *)    R_alloc((size_t)(nrow + 1), sizeof(int));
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
 * Fast O(M * R^2 * log G) geometric-K local-shell and cumulative top-set overlap
 * with exact tie-aware hypergeometric null (unsigned or empirical sign-aware) and
 * exact conditional null standard error given reference replicate j.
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

  /* Precompute exact tie-aware target set sizes m_k(T_g) (and signed splits) */
  const size_t RG = (size_t)R * (size_t)G;
  double *m_tot = (double *) R_alloc(RG, sizeof(double));
  double *m_pos = (double *) R_alloc(RG, sizeof(double));
  double *m_neg = (double *) R_alloc(RG, sizeof(double));
  memset(m_tot, 0, RG * sizeof(double));
  memset(m_pos, 0, RG * sizeof(double));
  memset(m_neg, 0, RG * sizeof(double));

  /* Cache per-edge target entry grid index g_target[k * M + e] in [0..G] */
  int *g_target = (int *) R_alloc((size_t)R * (size_t)M, sizeof(int));
  for (int k = 0; k < R; k++) {
    const double *rk = ranks + (size_t)k * (size_t)M;
    const int *sk = signs + (size_t)k * (size_t)M;
    int *gt_k = g_target + (size_t)k * (size_t)M;
    double *mt = m_tot + (size_t)k * (size_t)G;
    double *mp = m_pos + (size_t)k * (size_t)G;
    double *mn = m_neg + (size_t)k * (size_t)G;
    for (int e = 0; e < M; e++) {
      double rv = rk[e];
      if (!R_FINITE(rv) || rv > T[G - 1]) {
        gt_k[e] = G;
        continue;
      }
      int idx = lower_bound_dbl(T, G, rv);
      gt_k[e] = idx;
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

  SEXP s_shell_ov  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_ex  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_p0  = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_z   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_shell_n   = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ov    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_ex    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_p0    = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_z     = PROTECT(allocMatrix(REALSXP, G, R));
  SEXP s_cum_n     = PROTECT(allocMatrix(REALSXP, G, R));

  double *shell_ov = REAL(s_shell_ov);
  double *shell_ex = REAL(s_shell_ex);
  double *shell_p0 = REAL(s_shell_p0);
  double *shell_z  = REAL(s_shell_z);
  double *shell_n  = REAL(s_shell_n);
  double *cum_ov   = REAL(s_cum_ov);
  double *cum_ex   = REAL(s_cum_ex);
  double *cum_p0   = REAL(s_cum_p0);
  double *cum_z    = REAL(s_cum_z);
  double *cum_n    = REAL(s_cum_n);

  double *sh_cnt   = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_pos   = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_neg   = (double *) R_alloc((size_t)G, sizeof(double));
  double *sh_hits  = (double *) R_alloc(RG, sizeof(double));
  double *cu_hits  = (double *) R_alloc(RG, sizeof(double));

  const double inv_other = 1.0 / (double)(R - 1);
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
        int gtk = g_target[(size_t)k * (size_t)M + e];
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
      c_cnt += m_sh;
      c_pos += sh_pos[g];
      c_neg += sh_neg[g];

      shell_n[col_off + g] = m_sh;
      cum_n[col_off + g]   = c_cnt;

      /* Shell statistics */
      if (m_sh <= 0.0) {
        shell_ov[col_off + g] = NA_REAL;
        shell_ex[col_off + g] = NA_REAL;
        shell_p0[col_off + g] = NA_REAL;
        shell_z[col_off + g]  = NA_REAL;
      } else {
        double qpos = sh_pos[g] / m_sh;
        double qneg = sh_neg[g] / m_sh;
        double fpc = (n_total > m_sh) ? ((n_total - m_sh) / (n_total - 1.0)) : 0.0;
        double acc_ov = 0.0, acc_p0 = 0.0, acc_var = 0.0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          double ov = sh_hits[(size_t)k * (size_t)G + g] / m_sh;
          double p0;
          if (sign_aware) {
            p0 = (qpos * m_pos[(size_t)k * (size_t)G + g] +
                  qneg * m_neg[(size_t)k * (size_t)G + g]) * inv_n;
          } else {
            p0 = m_tot[(size_t)k * (size_t)G + g] * inv_n;
          }
          if (p0 > 1.0) p0 = 1.0;
          if (p0 < 0.0) p0 = 0.0;
          acc_ov += ov;
          acc_p0 += p0;
          acc_var += (p0 * (1.0 - p0) / m_sh) * fpc;
        }
        double mean_ov = acc_ov * inv_other;
        double mean_p0 = acc_p0 * inv_other;
        double ex = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        double se = sqrt(acc_var * inv_other * inv_other);
        shell_ov[col_off + g] = mean_ov;
        shell_p0[col_off + g] = mean_p0;
        shell_ex[col_off + g] = ex;
        shell_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0) ? R_PosInf : 0.0);
      }

      /* Cumulative statistics */
      if (c_cnt <= 0.0) {
        cum_ov[col_off + g] = NA_REAL;
        cum_ex[col_off + g] = NA_REAL;
        cum_p0[col_off + g] = NA_REAL;
        cum_z[col_off + g]  = NA_REAL;
      } else {
        double qpos = c_pos / c_cnt;
        double qneg = c_neg / c_cnt;
        double fpc = (n_total > c_cnt) ? ((n_total - c_cnt) / (n_total - 1.0)) : 0.0;
        double acc_ov = 0.0, acc_p0 = 0.0, acc_var = 0.0;
        for (int k = 0; k < R; k++) {
          if (k == j) continue;
          double ov = cu_hits[(size_t)k * (size_t)G + g] / c_cnt;
          double p0;
          if (sign_aware) {
            p0 = (qpos * m_pos[(size_t)k * (size_t)G + g] +
                  qneg * m_neg[(size_t)k * (size_t)G + g]) * inv_n;
          } else {
            p0 = m_tot[(size_t)k * (size_t)G + g] * inv_n;
          }
          if (p0 > 1.0) p0 = 1.0;
          if (p0 < 0.0) p0 = 0.0;
          acc_ov += ov;
          acc_p0 += p0;
          acc_var += (p0 * (1.0 - p0) / c_cnt) * fpc;
        }
        double mean_ov = acc_ov * inv_other;
        double mean_p0 = acc_p0 * inv_other;
        double ex = null_adjust ? (mean_ov - mean_p0) : mean_ov;
        double se = sqrt(acc_var * inv_other * inv_other);
        cum_ov[col_off + g] = mean_ov;
        cum_p0[col_off + g] = mean_p0;
        cum_ex[col_off + g] = ex;
        cum_z[col_off + g]  = (se > 0.0) ? ((mean_ov - mean_p0) / se) : ((mean_ov > mean_p0) ? R_PosInf : 0.0);
      }
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 10));
  SET_VECTOR_ELT(res, 0, s_shell_ov);
  SET_VECTOR_ELT(res, 1, s_shell_ex);
  SET_VECTOR_ELT(res, 2, s_shell_p0);
  SET_VECTOR_ELT(res, 3, s_shell_z);
  SET_VECTOR_ELT(res, 4, s_shell_n);
  SET_VECTOR_ELT(res, 5, s_cum_ov);
  SET_VECTOR_ELT(res, 6, s_cum_ex);
  SET_VECTOR_ELT(res, 7, s_cum_p0);
  SET_VECTOR_ELT(res, 8, s_cum_z);
  SET_VECTOR_ELT(res, 9, s_cum_n);
  SEXP nms = PROTECT(allocVector(STRSXP, 10));
  SET_STRING_ELT(nms, 0, mkChar("shell_overlap"));
  SET_STRING_ELT(nms, 1, mkChar("shell_excess"));
  SET_STRING_ELT(nms, 2, mkChar("shell_p0"));
  SET_STRING_ELT(nms, 3, mkChar("shell_z"));
  SET_STRING_ELT(nms, 4, mkChar("shell_n"));
  SET_STRING_ELT(nms, 5, mkChar("cum_overlap"));
  SET_STRING_ELT(nms, 6, mkChar("cum_excess"));
  SET_STRING_ELT(nms, 7, mkChar("cum_p0"));
  SET_STRING_ELT(nms, 8, mkChar("cum_z"));
  SET_STRING_ELT(nms, 9, mkChar("cum_n"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(12);
  return res;
}

static const R_CallMethodDef CallEntries[] = {
  {"noisyr_sliding_pearson_c",      (DL_FUNC) &noisyr_sliding_pearson_c,      4},
  {"noisyr_sliding_spearman_c",     (DL_FUNC) &noisyr_sliding_spearman_c,     4},
  {"noisyr_sliding_dist_c",         (DL_FUNC) &noisyr_sliding_dist_c,         5},
  {"noisyr_coverage_from_reads_c",  (DL_FUNC) &noisyr_coverage_from_reads_c,  3},
  {"noisyr_coverage_from_cigar_c",  (DL_FUNC) &noisyr_coverage_from_cigar_c,  5},
  {"noisyr_cigar_exon_counts_c",    (DL_FUNC) &noisyr_cigar_exon_counts_c,    5},
  {"noisyr_cigar_overlaps_sorted_c",(DL_FUNC) &noisyr_cigar_overlaps_sorted_c,5},
  {"noisyr_concordance_col_c",      (DL_FUNC) &noisyr_concordance_col_c,      8},
  {"noisyr_topset_overlap_c",       (DL_FUNC) &noisyr_topset_overlap_c,       7},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
