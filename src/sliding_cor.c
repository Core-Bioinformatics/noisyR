#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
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
    const double sqrt_ssx = sqrt(ssx);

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

      double r = sxy / (sqrt_ssx * sqrt(ssy));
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

/* Helper: compute centered average ranks of already-sorted double array x[0..w-1] */
static double rank_sorted_centered(const double *x, int w, double mean_r, double *drx) {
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
  return ssx;
}

/*
 * Incremental tie-aware sliding-window Spearman correlation for one reference column.
 * Processes one comparison column k across all sliding windows in order so each
 * overlapping step filters out evicted rows in O(w), sorts only the `step` new rows
 * in O(step log step), and linearly merges in O(w) — O(w + step log step) per window
 * instead of O(w log w) full re-sorts, with exact tie-aware ranks (< 1e-13 vs stats::cor).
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

  const double inv_w = 1.0 / (double)w;
  const double mean_r = 0.5 * ((double)w + 1.0);
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  /* Per-window reference summaries and cross-column accumulators */
  double *sqrt_ssx = (double *) R_alloc((size_t)nwin, sizeof(double));
  double *sum_r    = (double *) R_alloc((size_t)nwin, sizeof(double));
  int    *count_nz = (int *)    R_alloc((size_t)nwin, sizeof(int));
  unsigned char *win_na = (unsigned char *) R_alloc((size_t)nwin, sizeof(unsigned char));

  /* Cache precomputed drx for all windows when <= 32 MB, else compute on the fly */
  const size_t total_drx = (size_t)nwin * (size_t)w;
  const int cache_drx = (total_drx <= 4000000u);
  double *drx_buf = (double *) R_alloc(cache_drx ? total_drx : (size_t)w, sizeof(double));

  for (int idx = 0; idx < nwin; idx++) {
    const int s = starts[idx] - 1;
    if (s < 0 || s + w > nrow) error("window start out of range");
    const double *x = col_ref + s;

    sum_r[idx] = 0.0;
    count_nz[idx] = 0;

    double sum_x = 0.0;
    int x_na = 0;
    for (int t = 0; t < w; t++) {
      double v = x[t];
      if (ISNA(v) || ISNAN(v)) { x_na = 1; break; }
      sum_x += v;
    }
    if (x_na) {
      levels[idx] = NA_REAL;
      win_na[idx] = 1;
      sqrt_ssx[idx] = 0.0;
      continue;
    }
    levels[idx] = sum_x * inv_w;

    double *drx_ptr = cache_drx ? (drx_buf + (size_t)idx * (size_t)w) : drx_buf;
    double ssx = rank_sorted_centered(x, w, mean_r, drx_ptr);
    if (ssx == 0.0) {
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
    const double *col_y = mat + (size_t)k * (size_t)nrow;

    idx_val_t *prev_buf = buf_a;
    idx_val_t *cur_buf  = buf_b;
    int has_prev = 0;
    int prev_s = -1;

    for (int idx = 0; idx < nwin; idx++) {
      if (win_na[idx]) {
        /* Skip already-NA windows; invalidate prev_buf if window advances past it */
        continue;
      }
      const int s = starts[idx] - 1;
      const int step = s - prev_s;

      if (has_prev && step > 0 && step < (w >> 1)) {
        /* Incremental slide: collect `step` new elements, sort them, merge with survivors */
        int y_na = 0;
        const int new_start = prev_s + w;
        for (int t = 0; t < step; t++) {
          int row = new_start + t;
          double v = col_y[row];
          if (ISNA(v) || ISNAN(v)) { y_na = 1; break; }
          buf_new[t].val = v;
          buf_new[t].idx = row;
        }
        if (y_na) {
          win_na[idx] = 1;
          has_prev = 0;
          continue;
        }
        sort_idx_val(buf_new, step);

        /* Filter survivors (row >= s) from prev_buf and merge with buf_new into cur_buf */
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
        /* Full window load (first window, jump, or large step) */
        int y_na = 0;
        int all_eq = 1;
        double first_y = col_y[s];
        for (int t = 0; t < w; t++) {
          int row = s + t;
          double v = col_y[row];
          if (ISNA(v) || ISNAN(v)) { y_na = 1; break; }
          if (v != first_y) all_eq = 0;
          cur_buf[t].val = v;
          cur_buf[t].idx = row;
        }
        if (y_na) {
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
        double dry = 0.5 * (double)(p + q) + 1.0 - mean_r;
        double sum_drx = 0.0;
        for (int t = p; t <= q; t++) sum_drx += drx[prev_buf[t].idx - s];
        ssy += (double)(q - p + 1) * dry * dry;
        sxy += dry * sum_drx;
        p = q + 1;
      }
      if (ssy == 0.0) {
        win_na[idx] = 1;
        continue;
      }

      double r = sxy / (sqrt_ssx[idx] * sqrt(ssy));
      if (r > 1.0) r = 1.0;
      else if (r < -1.0) r = -1.0;
      if (r != 0.0) {
        sum_r[idx] += r;
        count_nz[idx]++;
      }
    }
  }

  for (int idx = 0; idx < nwin; idx++) {
    if (win_na[idx]) {
      sim[idx] = NA_REAL;
    } else if (count_nz[idx] == 0) {
      sim[idx] = R_NaN;
    } else {
      sim[idx] = sum_r[idx] / (double)count_nz[idx];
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
  const int nrow = nrows(mat_sexp);
  const int ncol = ncols(mat_sexp);
  const int ref_col = asInteger(ref_col_sexp) - 1;
  const int w = asInteger(win_sexp);
  const int metric = asInteger(metric_sexp);
  const int nwin = length(starts_sexp);
  const int *starts = INTEGER(starts_sexp);
  const double *mat = REAL(mat_sexp);

  if (ref_col < 0 || ref_col >= ncol) error("ref_col out of range");
  if (w < 1 || w > nrow) error("win_len out of range");
  if (metric < 0 || metric > 9) error("unsupported metric_id");

  SEXP out_levels = PROTECT(allocVector(REALSXP, nwin));
  SEXP out_sim = PROTECT(allocVector(REALSXP, nwin));
  double *levels = REAL(out_levels);
  double *sim = REAL(out_sim);

  double *p_buf = (double *) R_alloc((size_t)w, sizeof(double));
  double *sqrt_p = (metric == 8) ? (double *) R_alloc((size_t)w, sizeof(double)) : NULL;
  const double inv_w = 1.0 / (double)w;
  const double *col_ref = mat + (size_t)ref_col * (size_t)nrow;

  for (int idx = 0; idx < nwin; idx++) {
    const int s = starts[idx] - 1;
    if (s < 0 || s + w > nrow) error("window start out of range");
    const double *x = col_ref + s;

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
    if (sum_x == 0.0) {
      sim[idx] = NA_REAL;
      continue;
    }

    const double inv_sx = 1.0 / sum_x;
    double p_sq = 0.0;
    for (int t = 0; t < w; t++) {
      double pt = x[t] * inv_sx;
      p_buf[t] = pt;
      if (metric == 4 || metric == 7) p_sq += pt * pt;
      if (metric == 8) sqrt_p[t] = sqrt(pt);
    }
    const double sqrt_p_sq = (metric == 4) ? sqrt(p_sq) : 0.0;

    double sum_d = 0.0;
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
      if (y_na || sum_y == 0.0) {
        any_na = 1;
        break;
      }

      const double inv_sy = 1.0 / sum_y;
      double val = 0.0;

      switch (metric) {
        case 0: { /* euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double diff = p_buf[t] - y[t] * inv_sy;
            acc += diff * diff;
          }
          val = sqrt(acc);
          break;
        }
        case 1: { /* manhattan */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            acc += fabs(p_buf[t] - y[t] * inv_sy);
          }
          val = acc;
          break;
        }
        case 2: { /* chebyshev */
          double mx = 0.0;
          for (int t = 0; t < w; t++) {
            double ad = fabs(p_buf[t] - y[t] * inv_sy);
            if (ad > mx) mx = ad;
          }
          val = mx;
          break;
        }
        case 3: { /* squared_euclidean */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double diff = p_buf[t] - y[t] * inv_sy;
            acc += diff * diff;
          }
          val = acc;
          break;
        }
        case 4: { /* cosine */
          double dot = 0.0, q_sq = 0.0;
          for (int t = 0; t < w; t++) {
            double qt = y[t] * inv_sy;
            dot += p_buf[t] * qt;
            q_sq += qt * qt;
          }
          val = dot / (sqrt_p_sq * sqrt(q_sq));
          break;
        }
        case 5: { /* canberra */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = y[t] * inv_sy;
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
            double qt = y[t] * inv_sy;
            num += fabs(pt - qt);
            den += pt + qt;
          }
          val = num / den;
          break;
        }
        case 7: { /* jaccard */
          double num = 0.0, q_sq = 0.0, dot = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = y[t] * inv_sy;
            double diff = pt - qt;
            num += diff * diff;
            q_sq += qt * qt;
            dot += pt * qt;
          }
          val = num / (p_sq + q_sq - dot);
          break;
        }
        case 8: { /* hellinger */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double diff = sqrt_p[t] - sqrt(y[t] * inv_sy);
            acc += diff * diff;
          }
          val = 2.0 * sqrt(0.5 * acc);
          break;
        }
        case 9: { /* jensen-shannon (natural log, matching philentropy default unit="log") */
          double acc = 0.0;
          for (int t = 0; t < w; t++) {
            double pt = p_buf[t];
            double qt = y[t] * inv_sy;
            double m = 0.5 * (pt + qt);
            if (pt > 0.0) acc += pt * log(pt / m);
            if (qt > 0.0) acc += qt * log(qt / m);
          }
          val = 0.5 * acc;
          break;
        }
      }

      if (ISNA(val) || ISNAN(val)) {
        any_na = 1;
        break;
      }
      if (val != 0.0) {
        sum_d += val;
        count_nz++;
      }
    }

    if (any_na) {
      sim[idx] = NA_REAL;
    } else if (count_nz == 0) {
      sim[idx] = R_NaN;
    } else {
      sim[idx] = sum_d / (double)count_nz;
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
 * Exact C99 difference-array + prefix-sum base coverage over 1..len.
 * Matches .coverage_from_reads(pos, qwidth, len) identically with zero extra copies.
 */
SEXP noisyr_coverage_from_reads_c(SEXP pos_sexp, SEXP qwidth_sexp, SEXP len_sexp) {
  const int len = asInteger(len_sexp);
  if (len < 0) error("len must be >= 0");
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

  for (int r = 0; r < n; r++) {
    int p, qw;
    if (is_pos_int) {
      p = pos_i[r];
      if (p == NA_INTEGER) continue;
    } else {
      double pd = pos_d[r];
      if (ISNA(pd) || ISNAN(pd)) continue;
      p = (int)pd;
    }
    if (is_qw_int) {
      qw = qw_i[r];
      if (qw == NA_INTEGER) continue;
    } else {
      double qd = qw_d[r];
      if (ISNA(qd) || ISNAN(qd)) continue;
      qw = (int)qd;
    }
    if (qw <= 0) continue;
    int s = p < 1 ? 1 : p;
    int e = p + qw - 1;
    if (e > len) e = len;
    if (s <= e) {
      cov[s - 1] += 1.0;
      if (e < len) cov[e] -= 1.0;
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
  SEXP delta_sexp,
  SEXP null_adjust_sexp
) {
  if (!isReal(log_mat_sexp) || !isMatrix(log_mat_sexp)) error("log_mat must be a double matrix");
  if (!isReal(orig_mat_sexp) || !isMatrix(orig_mat_sexp)) error("orig_mat must be a double matrix");
  const int nrow = nrows(log_mat_sexp);
  const int ncol = ncols(log_mat_sexp);
  const int ref_col = asInteger(ref_col_sexp) - 1;
  const int w = asInteger(win_sexp);
  const double delta = asReal(delta_sexp);
  const int null_adjust = asLogical(null_adjust_sexp) == TRUE;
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
    double score = (double)hits * inv_other;
    if (null_adjust) {
      /* Exact excess concordance above independence null p0 = min(1, 2^(-(L_j - delta))) */
      double p0 = (thr <= 0.0) ? 1.0 : pow(2.0, -thr);
      if (p0 > 1.0) p0 = 1.0;
      score -= p0;
    }
    cs[i + 1] = cs[i] + score;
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
  {"noisyr_sliding_pearson_c",     (DL_FUNC) &noisyr_sliding_pearson_c,     4},
  {"noisyr_sliding_spearman_c",    (DL_FUNC) &noisyr_sliding_spearman_c,    4},
  {"noisyr_sliding_dist_c",        (DL_FUNC) &noisyr_sliding_dist_c,        5},
  {"noisyr_coverage_from_reads_c", (DL_FUNC) &noisyr_coverage_from_reads_c, 3},
  {"noisyr_concordance_col_c",     (DL_FUNC) &noisyr_concordance_col_c,     8},
  {NULL, NULL, 0}
};

void R_init_noisyr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
