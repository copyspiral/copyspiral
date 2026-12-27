#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <string.h>

/* Marginal likelihood of one item under the two-component distractor model.
   Responses are ordered by class, then booklet. Alternatives are 0..D-1.
   eta  : n x D linear predictors (fixed part, column 0 is the reference)
   gs   : start index of each class-by-booklet group (length ng + 1)
   cs   : first group of each class cell (length nc + 1)
   S,w  : M x D node shifts and M weights
   Returns list(cell log-likelihoods, n x D posterior mean probabilities,
   nc x 2 scores for the shared and booklet-specific SDs). */
SEXP C_item(SEXP Eta, SEXP Y, SEXP Gs, SEXP Cs, SEXP S_, SEXP W_, SEXP Sig)
{
  int n = nrows(Eta), D = ncols(Eta), M = nrows(S_);
  int nc = length(Cs) - 1;
  int *y = INTEGER(Y), *gs = INTEGER(Gs), *cs = INTEGER(Cs);
  double *eta = REAL(Eta), *S = REAL(S_), *w = REAL(W_);
  double su = REAL(Sig)[0], sv = REAL(Sig)[1];
  int Mu = su > 0 ? M : 1, Mv = sv > 0 ? M : 1;
  SEXP out = PROTECT(allocVector(VECSXP, 3));
  SEXP LL = PROTECT(allocVector(REALSXP, nc));
  SEXP PB = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP SC = PROTECT(allocMatrix(REALSXP, nc, 2));
  double *ll = REAL(LL), *pb = REAL(PB), *sc = REAL(SC);
  memset(pb, 0, sizeof(double) * (size_t) n * D);
  double *ee = (double *) R_alloc((size_t) n * D, sizeof(double));
  for (int i = 0; i < n; i++) {
    double m = eta[i];
    for (int k = 1; k < D; k++) if (eta[i + (size_t) n * k] > m) m = eta[i + (size_t) n * k];
    for (int k = 0; k < D; k++) ee[(size_t) i * D + k] = exp(eta[i + (size_t) n * k] - m);
  }
  double *eu = (double *) R_alloc((size_t) M * D, sizeof(double));
  for (int a = 0; a < M; a++) for (int k = 0; k < D; k++) {
    eu[a * D + k] = su > 0 ? exp(su * S[a + M * k]) : 1.0;
  }
  int nmax = 0;
  for (int c = 0; c < nc; c++) { int m = gs[cs[c + 1]] - gs[cs[c]]; if (m > nmax) nmax = m; }
  double *pa = (double *) R_alloc((size_t) nmax * D * Mu, sizeof(double));
  double *la = (double *) R_alloc(Mu, sizeof(double));
  double *ga = (double *) R_alloc(Mu, sizeof(double));
  double *pr = (double *) R_alloc((size_t) nmax * D * M, sizeof(double));
  double *Lb = (double *) R_alloc(M, sizeof(double)), *db = (double *) R_alloc(M, sizeof(double));
  double *sb = (double *) R_alloc(M, sizeof(double)), *evt = (double *) R_alloc((size_t) M * D, sizeof(double));
  for (int b = 0; b < M; b++) for (int k = 0; k < D; k++) evt[b + M * k] = sv > 0 ? exp(sv * S[b + M * k]) : 1.0;
  for (int c = 0; c < nc; c++) {
    int i0 = gs[cs[c]], m = gs[cs[c + 1]] - i0;
    memset(pa, 0, sizeof(double) * (size_t) nmax * D * Mu);
    double best = R_NegInf;
    for (int a = 0; a < Mu; a++) {
      double lp = Mu > 1 ? log(w[a]) : 0.0, gv = 0.0;
      double *P = pa + (size_t) nmax * D * a;
      for (int g = cs[c]; g < cs[c + 1]; g++) {
        int j0 = gs[g], mg = gs[g + 1] - j0;
        double I = 0.0, dv = 0.0;
        /* node loop innermost so that the compiler can vectorise it */
        for (int b = 0; b < Mv; b++) { Lb[b] = Mv > 1 ? w[b] : 1.0; db[b] = 0.0; }
        for (int i = 0; i < mg; i++) {
          double *e = ee + (size_t) (j0 + i) * D, *Q = pr + (size_t) i * D * M;
          for (int b = 0; b < Mv; b++) sb[b] = 0.0;
          for (int k = 0; k < D; k++) {
            double f = e[k] * eu[a * D + k], *q = Q + k * M, *v = evt + k * M;
            for (int b = 0; b < Mv; b++) { q[b] = f * v[b]; sb[b] += q[b]; }
          }
          for (int b = 0; b < Mv; b++) sb[b] = 1.0 / sb[b];
          for (int k = 0; k < D; k++) {
            double *q = Q + k * M;
            for (int b = 0; b < Mv; b++) q[b] *= sb[b];
          }
          double *q = Q + y[j0 + i] * M;
          for (int b = 0; b < Mv; b++) Lb[b] *= q[b];
          if (Mv > 1) {
            double *t = S + M * y[j0 + i];
            for (int b = 0; b < Mv; b++) db[b] += t[b];
            for (int k = 0; k < D; k++) {
              double *u = Q + k * M, *r = S + M * k;
              for (int b = 0; b < Mv; b++) db[b] -= u[b] * r[b];
            }
          }
        }
        for (int b = 0; b < Mv; b++) { I += Lb[b]; dv += Lb[b] * db[b]; }
        double *T = P + (size_t) (j0 - i0) * D;
        for (int i = 0; i < mg; i++) for (int k = 0; k < D; k++) {
          double *q = pr + ((size_t) i * D + k) * M, v = 0.0;
          for (int b = 0; b < Mv; b++) v += Lb[b] * q[b];
          T[(size_t) i * D + k] = v / I;
        }
        lp += log(I); gv += dv / I;
      }
      la[a] = lp; ga[a] = gv;
      if (lp > best) best = lp;
    }
    double tot = 0.0, su_ = 0.0, sv_ = 0.0;
    for (int a = 0; a < Mu; a++) { la[a] = exp(la[a] - best); tot += la[a]; }
    for (int a = 0; a < Mu; a++) {
      double pw = la[a] / tot, *P = pa + (size_t) nmax * D * a, d = 0.0;
      for (int i = 0; i < m; i++) for (int k = 0; k < D; k++) {
        double v = P[(size_t) i * D + k];
        pb[i0 + i + (size_t) n * k] += pw * v;
        if (Mu > 1) d += ((y[i0 + i] == k) - v) * S[a + M * k];
      }
      su_ += pw * d; sv_ += pw * ga[a];
    }
    ll[c] = best + log(tot); sc[c] = su_; sc[c + nc] = sv_;
  }
  SET_VECTOR_ELT(out, 0, LL); SET_VECTOR_ELT(out, 1, PB); SET_VECTOR_ELT(out, 2, SC);
  UNPROTECT(4);
  return out;
}

/* solve A x = B in place, A q x q, B q x r, column-major, partial pivoting */
static void solve_small(double *A, double *B, int q, int r)
{
  for (int c = 0; c < q; c++) {
    int p = c;
    for (int i = c + 1; i < q; i++) if (fabs(A[i + q * c]) > fabs(A[p + q * c])) p = i;
    if (p != c) {
      for (int k = 0; k < q; k++) { double t = A[c + q * k]; A[c + q * k] = A[p + q * k]; A[p + q * k] = t; }
      for (int k = 0; k < r; k++) { double t = B[c + q * k]; B[c + q * k] = B[p + q * k]; B[p + q * k] = t; }
    }
    for (int i = 0; i < q; i++) if (i != c) {
      double f = A[i + q * c] / A[c + q * c];
      for (int k = c; k < q; k++) A[i + q * k] -= f * A[c + q * k];
      for (int k = 0; k < r; k++) B[i + q * k] -= f * B[c + q * k];
    }
  }
  for (int c = 0; c < q; c++) for (int k = 0; k < r; k++) B[c + q * k] /= A[c + q * c];
}

/* Remove a random effect with covariance phi (I + 11') from one block:
   G (q x q weight), H (q x r cross-product), A (r x r information). */
static void absorb(double *G, double *H, double *A, int q, int r, double phi, double *w)
{
  double *M = w, *K = w + q * q, *G0 = K + q * (q + r);
  memcpy(G0, G, sizeof(double) * q * q);
  for (int i = 0; i < q; i++) for (int k = 0; k < q; k++) {   /* I + phi G P */
    double v = 0.0;
    for (int l = 0; l < q; l++) v += G0[i + q * l] * (1.0 + (l == k));
    M[i + q * k] = (i == k) + phi * v;
  }
  memcpy(K, G, sizeof(double) * q * q); memcpy(K + q * q, H, sizeof(double) * q * r);
  solve_small(M, K, q, q + r);                                /* starred G and H */
  double *Hs = K + q * q;
  for (int a = 0; a < r; a++) for (int b = 0; b < r; b++) {   /* A - phi H' P H* */
    double v = 0.0;
    for (int i = 0; i < q; i++) for (int l = 0; l < q; l++)
      v += H[i + q * a] * (1.0 + (i == l)) * Hs[l + q * b];
    A[a + r * b] -= phi * v;
  }
  memcpy(G, K, sizeof(double) * q * q); memcpy(H, Hs, sizeof(double) * q * r);
}

/* Working information of the item coefficients given the variances, in the
   population-averaged parametrisation: a single response has the same variance
   whatever phi is, so phi enters through covariances between responses only. */
SEXP C_info(SEXP P_, SEXP X_, SEXP Gs, SEXP Cs, SEXP Phi)
{
  int n = nrows(P_), D = ncols(P_), p = ncols(X_), q = D - 1, r = p * q;
  int nc = length(Cs) - 1, *gs = INTEGER(Gs), *cs = INTEGER(Cs);
  double *P = REAL(P_), *X = REAL(X_), pu = REAL(Phi)[0], pv = REAL(Phi)[1];
  SEXP out = PROTECT(allocMatrix(REALSXP, r, r));
  double *O = REAL(out); memset(O, 0, sizeof(double) * r * r);
  int sz = q * q + q * r + r * r;
  double *c1 = (double *) R_alloc(sz, sizeof(double)), *g1 = (double *) R_alloc(sz, sizeof(double));
  double *w = (double *) R_alloc(2 * q * q + q * (q + r), sizeof(double));
  double *W = (double *) R_alloc(q * q, sizeof(double));
  for (int c = 0; c < nc; c++) {
    memset(c1, 0, sizeof(double) * sz);
    for (int g = cs[c]; g < cs[c + 1]; g++) {
      double *G = g1, *H = g1 + q * q, *A = H + q * r;
      memset(g1, 0, sizeof(double) * sz);
      for (int i = gs[g]; i < gs[g + 1]; i++) {
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++)
          W[a + q * b] = P[i + (size_t) n * (a + 1)] * ((a == b) - P[i + (size_t) n * (b + 1)]);
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
          double v = 0.0;                       /* W + (phi_u + phi_v) W (I + 11') W */
          for (int k = 0; k < q; k++) for (int l = 0; l < q; l++)
            v += W[a + q * k] * (1.0 + (k == l)) * W[l + q * b];
          v = W[a + q * b] + (pu + pv) * v;
          G[a + q * b] += v;
          for (int k = 0; k < p; k++) {
            double vk = v * X[i + (size_t) n * k];
            H[a + q * (b * p + k)] += vk;
            for (int l = 0; l < p; l++) A[a * p + l + r * (b * p + k)] += vk * X[i + (size_t) n * l];
          }
        }
      }
      absorb(G, H, A, q, r, pv, w);
      for (int k = 0; k < sz; k++) c1[k] += g1[k];
    }
    absorb(c1, c1 + q * q, c1 + q * q + q * r, q, r, pu, w);
    double *A = c1 + q * q + q * r;
    for (int k = 0; k < r * r; k++) O[k] += A[k];
  }
  UNPROTECT(1);
  return out;
}

static const R_CallMethodDef calls[] = {{"C_info", (DL_FUNC) &C_info, 5}, {"C_item", (DL_FUNC) &C_item, 7}, {NULL, NULL, 0}};
void R_init_copyspiral(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
