/* Exact area or volume, its gradient, and a search, for the Kakeya needle problems.
 *
 * At height t needle i covers [x_i + s_i t, x_i + s_i t + L(t)] with L(t) = L0 + L1 t
 * (L = (1-t)/n for triangles, 1/n for parallelograms and for the factors of prisms).
 * All intervals have the same length, so the length of their union is
 *     U(t) = L(t) + sum over neighbours in sorted order of min(L(t), gap(t)).
 * The code sweeps t from 0 to 1 and keeps the sorted order. Between two events
 * (two needles swap, or a gap passes the value L) U is linear, so
 *     area   = int U dt             (triangles, parallelograms)
 *     volume = int U_f U_g dt       (prisms with x_ij = f_i, y_ij = g_j)
 * are exact up to rounding. The derivative with respect to x_i is the total time
 * the gap below needle i is shorter than L minus the total time the gap above is
 * (weighted with the other factor's width for prisms).
 *
 *   gcc -O3 -march=native -ffast-math -fno-finite-math-only -o kakeya kakeya.c -lm
 *   ./kakeya eval   KIND N < positions        value, size of the gradient, speed
 *   ./kakeya polish KIND N < positions        L-BFGS from there; prints the positions
 *   ./kakeya run    KIND N SECONDS SEED OUT [START ...]    basin hopping
 *
 * KIND is tri, para, prism (positions f_0..f_{n-1} g_0..g_{n-1}) or sym (prisms whose
 * second factor is the first one upside down, positions f_0..f_{n-1}) or general (all
 * n^2 prisms free, positions x_00..x_{n-1,n-1} y_00..; heights are sampled, GM of them).
 * Environment for run: EPOCH seconds per restart, PRAND share of random restarts,
 * MIRROR=1 to search mirror-symmetric positions only.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 512
#define INF 1e300

typedef struct {
  int n, N2;
  double L0, L1, U, S, W;
  const double *x; double *g;
  double s[MAXN], A[MAXN], B[MAXN], W0[MAXN], te[2 * MAXN];
  unsigned char act[MAXN], sw[MAXN];
  int p[MAXN], tr[2 * MAXN];
} Sweep;

static inline void tr_up(Sweep *w, int k) {
  int i = (w->N2 + k) >> 1;
  while (i) { int l = w->tr[2 * i], r = w->tr[2 * i + 1]; w->tr[i] = w->te[l] <= w->te[r] ? l : r; i >>= 1; }
}
static inline void tr_range(Sweep *w, int lo, int hi) {
  int a = (w->N2 + lo) >> 1, b = (w->N2 + hi) >> 1;
  while (a) { for (int i = a; i <= b; i++) { int l = w->tr[2 * i], r = w->tr[2 * i + 1]; w->tr[i] = w->te[l] <= w->te[r] ? l : r; } a >>= 1; b >>= 1; }
}
static inline void setpair(Sweep *w, int k, double t, double Wo) {
  int a = w->p[k], b = w->p[k + 1];
  double A = w->x[b] - w->x[a], B = w->s[b] - w->s[a];
  double hA = A - w->L0, hB = B - w->L1, h = hA + hB * t;
  int act = h < 0 || (h == 0 && hB < 0);
  double tt = INF, ts = INF;
  if (act ? hB > 0 : hB < 0) { tt = -hA / hB; if (tt < t) tt = t; }
  if (B < 0) { ts = -A / B; if (ts < t) ts = t; }
  w->A[k] = A; w->B[k] = B; w->act[k] = act; w->W0[k] = Wo;
  w->sw[k] = ts <= tt;
  double e = ts <= tt ? ts : tt;
  w->te[k] = e < 1 ? e : INF;
  w->S += act ? B : w->L1;
}
static inline void closepair(Sweep *w, int k, double Wo) {
  if (w->act[k]) { double d = Wo - w->W0[k]; w->g[w->p[k + 1]] += d; w->g[w->p[k]] -= d; w->S -= w->B[k]; }
  else w->S -= w->L1;
}
static const Sweep *cmpw;
static int cmpidx(const void *a, const void *b) {
  int i = *(const int *)a, j = *(const int *)b;
  double d = cmpw->x[i] - cmpw->x[j];
  if (d < 0) return -1; if (d > 0) return 1;
  return cmpw->s[i] < cmpw->s[j] ? -1 : 1;
}
static void start(Sweep *w, const double *x, double *g, int n, double L0, double L1, double s0) {
  w->n = n; w->L0 = L0; w->L1 = L1; w->x = x; w->g = g;
  for (int i = 0; i < n; i++) { w->s[i] = s0 + (double)i / n; w->p[i] = i; g[i] = 0; }
  cmpw = w; qsort(w->p, n, sizeof(int), cmpidx);
  int N2 = 1; while (N2 < n) N2 <<= 1; w->N2 = N2;
  w->S = L1; w->U = L0; w->W = 0;
  for (int k = 0; k < N2; k++) w->te[k] = INF;
  for (int k = 0; k + 1 < n; k++) {
    setpair(w, k, 0, 0);
    w->U += w->act[k] ? w->A[k] : L0;
  }
  for (int k = 0; k < N2; k++) w->tr[N2 + k] = k;
  for (int i = N2 - 1; i; i--) { int l = w->tr[2 * i], r = w->tr[2 * i + 1]; w->tr[i] = w->te[l] <= w->te[r] ? l : r; }
}
static inline void event(Sweep *w, int k, double t, double Wo) {
  if (w->sw[k]) {
    int lo = k > 0 ? k - 1 : k, hi = k + 2 < w->n ? k + 1 : k;
    for (int q = lo; q <= hi; q++) closepair(w, q, Wo);
    int a = w->p[k]; w->p[k] = w->p[k + 1]; w->p[k + 1] = a;
    for (int q = lo; q <= hi; q++) setpair(w, q, t, Wo);
    tr_range(w, lo, hi);
  } else {
    closepair(w, k, Wo);
    double B = w->B[k];
    if (w->act[k]) { w->act[k] = 0; w->S += w->L1; w->te[k] = INF; }
    else {
      w->act[k] = 1; w->W0[k] = Wo; w->S += B;
      double ts = INF; if (B < 0) { ts = -w->A[k] / B; if (ts < t) ts = t; }
      w->te[k] = ts < 1 ? ts : INF; w->sw[k] = 1;
    }
    tr_up(w, k);
  }
}
static Sweep F, G;
static long nev = 0, neval = 0;
static double eval2d(const double *x, double *g, int n, int tri) {
  neval++;
  start(&F, x, g, n, 1.0 / n, tri ? -1.0 / n : 0.0, 1.0 / n);
  double t = 0, V = 0;
  for (;;) {
    int k = F.tr[1]; double e = F.te[k]; int end = e >= 1; if (end) e = 1;
    double d = e - t; V += F.U * d + 0.5 * F.S * d * d; F.U += F.S * d; t = e;
    if (end) break;
    nev++; event(&F, k, t, t);
  }
  for (int k = 0; k + 1 < n; k++) closepair(&F, k, 1.0);
  return V;
}
static double eval3d(const double *z, double *g, int n) {
  neval++;
  start(&F, z, g, n, 1.0 / n, 0.0, 0.0);
  start(&G, z + n, g + n, n, 1.0 / n, 0.0, 0.0);
  double t = 0, V = 0;
  for (;;) {
    int kf = F.tr[1], kg = G.tr[1]; double ef = F.te[kf], eg = G.te[kg];
    double e = ef <= eg ? ef : eg; int end = e >= 1; if (end) e = 1;
    double d = e - t;
    if (d > 0) {
      V += d * (F.U * G.U + d * (0.5 * (F.U * G.S + G.U * F.S) + d * F.S * G.S / 3));
      F.W += d * (F.U + 0.5 * d * F.S); G.W += d * (G.U + 0.5 * d * G.S);
      F.U += F.S * d; G.U += G.S * d; t = e;
    }
    if (end) break;
    nev++;
    if (ef <= eg) event(&F, kf, t, G.W); else event(&G, kg, t, F.W);
  }
  for (int k = 0; k + 1 < n; k++) { closepair(&F, k, G.W); closepair(&G, k, F.W); }
  return V;
}
static int KIND, N, D; /* 0 tri, 1 para, 2 prism, 3 sym; D = number of variables */
/* sym: prisms with g = f turned upside down, g_k = f_{n-1-k} - k/n, so U_g(t) = U_f(1-t) */
static double evalsym(const double *f, double *gr) {
  static double z[2 * MAXN], h[2 * MAXN];
  for (int k = 0; k < N; k++) { z[k] = f[k]; z[N + k] = f[N - 1 - k] - (double)k / N; }
  double v = eval3d(z, h, N);
  for (int k = 0; k < N; k++) gr[k] = h[k] + h[N + N - 1 - k];
  return v;
}
/* general: n^2 prisms with free positions, variables x_00..x_{n-1,n-1}, y_00..; midpoint rule in height */
static int GM = 256;
static double evalgen(const double *z, double *g) {
  int K = N * N; double w = 1.0 / N, V = 0; static double px[MAXN], py[MAXN];
  for (int i = 0; i < 2 * K; i++) g[i] = 0;
  neval++;
  for (int q = 0; q < GM; q++) {
    double c = (q + 0.5) / GM;
    for (int k = 0; k < K; k++) { px[k] = z[k] + c * (k / N) * w; py[k] = z[K + k] + c * (k % N) * w; }
    for (int k = 0; k < K; k++) {
      double a = py[k], b = px[k], xr = b + w, xl = b, yt = a + w;
      double lr = a, ur = a + w, ll = a, ul = a + w, lt = b, ut = b + w, lb = b, ub = b + w;
      for (int l = 0; l < K; l++) if (l != k) {
        double X = px[l], Y = py[l]; int later = l > k;
        if (fabs(Y - a) < w) {
          if (X <= xr && (X + w > xr || (X + w == xr && later))) { if (Y <= a) { if (Y + w > lr) lr = Y + w; } else if (Y < ur) ur = Y; }
          if (X + w >= xl && (X < xl || (X == xl && later))) { if (Y <= a) { if (Y + w > ll) ll = Y + w; } else if (Y < ul) ul = Y; }
        }
        if (fabs(X - b) < w) {
          if (Y <= yt && (Y + w > yt || (Y + w == yt && later))) { if (X <= b) { if (X + w > lt) lt = X + w; } else if (X < ut) ut = X; }
          if (Y + w >= a && (Y < a || (Y == a && later))) { if (X <= b) { if (X + w > lb) lb = X + w; } else if (X < ub) ub = X; }
        }
      }
      double er = ur > lr ? ur - lr : 0, el = ul > ll ? ul - ll : 0, et = ut > lt ? ut - lt : 0, eb = ub > lb ? ub - lb : 0;
      V += xr * er - xl * el; g[k] += er - el; g[K + k] += et - eb;
    }
  }
  for (int i = 0; i < 2 * K; i++) g[i] /= GM;
  return V / GM;
}
static int MIR = 0; /* 1: only left-right mirror-symmetric positions, x_k = -x_{n-1-k} */
static void project(double *x) { /* onto the mirror-symmetric subspace */
  for (int q = 0; q < D; q += N) for (int k = 0; k < N / 2; k++) { double t = 0.5 * (x[q + k] - x[q + N - 1 - k]); x[q + k] = t; x[q + N - 1 - k] = -t; }
}
static double eval(const double *x, double *g) {
  if (KIND == 4) return evalgen(x, g);
  double v = KIND == 3 ? evalsym(x, g) : KIND == 2 ? eval3d(x, g, N) : eval2d(x, g, N, KIND == 0);
  if (MIR) project(g);
  return v;
}

/* L-BFGS with a weak-Wolfe bisection line search */
#define MEM 16
static double dot(const double *a, const double *b) { double s = 0; for (int i = 0; i < D; i++) s += a[i] * b[i]; return s; }
static double giveup = 0; /* if > 0: value to beat; hops far above it are abandoned early */
static double lbfgs(double *x, int maxit, double ftol) {
  static double g[2 * MAXN], xn[2 * MAXN], gn[2 * MAXN], d[2 * MAXN], Sm[MEM][2 * MAXN], Ym[MEM][2 * MAXN], rho[MEM], al[MEM];
  int cnt = 0, head = 0, small = 0;
  double f = eval(x, g);
  for (int it = 0; it < maxit; it++) {
    if (giveup > 0 && ((it == 12 && f > giveup * 1.008) || (it == 30 && f > giveup * 1.0025) || (it == 70 && f > giveup * 1.0008))) break;
    double gg = dot(g, g); if (gg < 1e-26) break;
    for (int i = 0; i < D; i++) d[i] = -g[i];
    for (int q = 0; q < cnt; q++) { int h = (head - 1 - q + 2 * MEM) % MEM; al[h] = rho[h] * dot(Sm[h], d); for (int i = 0; i < D; i++) d[i] -= al[h] * Ym[h][i]; }
    if (cnt) { int h = (head - 1 + MEM) % MEM; double ga = 1 / (rho[h] * dot(Ym[h], Ym[h])); for (int i = 0; i < D; i++) d[i] *= ga; }
    else { double sc = 0.05 / (N * sqrt(gg / D) + 1e-300) ; if (sc > 1) sc = 1; for (int i = 0; i < D; i++) d[i] *= sc; }
    for (int q = cnt - 1; q >= 0; q--) { int h = (head - 1 - q + 2 * MEM) % MEM; double be = rho[h] * dot(Ym[h], d); for (int i = 0; i < D; i++) d[i] += (al[h] - be) * Sm[h][i]; }
    double gd = dot(g, d);
    if (gd >= 0) { cnt = 0; for (int i = 0; i < D; i++) d[i] = -g[i] * 0.01; gd = -0.01 * gg; }
    double mx = 0; for (int i = 0; i < D; i++) if (fabs(d[i]) > mx) mx = fabs(d[i]);
    double lo = 0, hi = INF, st = 1; if (mx * st > 0.25) st = 0.25 / mx;
    double fn = f; int ok = 0;
    for (int ls = 0; ls < 25; ls++) {
      for (int i = 0; i < D; i++) xn[i] = x[i] + st * d[i];
      fn = eval(xn, gn);
      if (fn > f + 1e-4 * st * gd) hi = st;
      else if (dot(gn, d) < 0.9 * gd) lo = st;
      else { ok = 1; break; }
      st = hi < INF ? 0.5 * (lo + hi) : 2 * lo;
    }
    if (!ok && fn >= f) { if (cnt) { cnt = 0; continue; } break; }
    double sy = 0;
    for (int i = 0; i < D; i++) { Sm[head][i] = xn[i] - x[i]; Ym[head][i] = gn[i] - g[i]; sy += Sm[head][i] * Ym[head][i]; }
    if (sy > 1e-30) { rho[head] = 1 / sy; head = (head + 1) % MEM; if (cnt < MEM) cnt++; }
    double df = f - fn;
    memcpy(x, xn, D * sizeof(double)); memcpy(g, gn, D * sizeof(double)); f = fn;
    if (df < ftol) { if (++small >= 3) break; } else small = 0;
  }
  return f;
}

/* random numbers */
static uint64_t rs[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rnext(void) { uint64_t r = rotl(rs[1] * 5, 7) * 9, t = rs[1] << 17; rs[2] ^= rs[0]; rs[3] ^= rs[1]; rs[1] ^= rs[2]; rs[0] ^= rs[3]; rs[2] ^= t; rs[3] = rotl(rs[3], 45); return r; }
static double ru(void) { return (rnext() >> 11) * 0x1.0p-53; }
static int ri(int n) { return (int)(ru() * n); }
static double rn(void) { double u = ru() + 1e-300; return sqrt(-2 * log(u)) * cos(2 * M_PI * ru()); }
static void rseed(uint64_t s) { for (int i = 0; i < 4; i++) { s += 0x9e3779b97f4a7c15ULL; uint64_t z = s; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; rs[i] = z ^ (z >> 31); } }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static void keich(double *x, int n) {
  int k = 0; while ((1 << k) < n) k++;
  for (int i = 0; i < n; i++) { double s = 0; for (int j = 1; j <= k; j++) if (i >> (k - j) & 1) s += (1 - j) * pow(2, -j) / k; x[i] = s; }
}
static void block(int *s, int *l) { /* random block of consecutive slopes, often dyadic */
  if (ru() < 0.5) { int r = 1; while ((2 << r) < N) r++; int e = 1 + ri(r); *l = 1 << e; *s = ri((N + *l - 1) / *l) * *l; if (*s + *l > N) *l = N - *s; }
  else { *l = 2 + ri(N / 2 > 1 ? N / 2 - 1 : 1); if (*l > N) *l = N; *s = ri(N - *l + 1); }
}
static void movegen(double *z) {
  int K = N * N; double r = ru(), sc = exp(log(0.05) + ru() * log(60.0)) / N;
  if (r < 0.4) { int k = 1 + ri(4); while (k--) z[ri(2 * K)] += sc * rn(); }
  else if (r < 0.6) { int i = ri(N), h = ri(2); double d = sc * rn(); for (int j = 0; j < N; j++) z[h ? i * N + j : j * N + i] += d; }
  else if (r < 0.8) { int i = ri(N), h = ri(2); double d = sc * rn(); for (int j = 0; j < N; j++) z[K + (h ? i * N + j : j * N + i)] += d; }
  else if (r < 0.9) { for (int k = 0; k < 2 * K; k++) z[k] += 0.3 * sc * rn(); }
  else { int a = ri(K), b = ri(K); double t = z[a]; z[a] = z[b]; z[b] = t; t = z[K + a]; z[K + a] = z[K + b]; z[K + b] = t; }
}
static void move1(double *z) {
  if (KIND == 4) { movegen(z); return; }
  double *x = z, r = ru(), sc = exp(log(0.1) + ru() * log(60.0)) / N;
  if (KIND == 2) { if (ru() < 0.5) x = z + N; }
  int s, l;
  if (r < 0.28) { int k = 1 + ri(4); while (k--) x[ri(N)] += sc * rn(); }
  else if (r < 0.46) { block(&s, &l); double d = sc * rn(); for (int i = 0; i < l; i++) x[s + i] += d; }
  else if (r < 0.62) { block(&s, &l); double a = 0.25 * rn(), m = 0.5 * (l - 1); for (int i = 0; i < l; i++) x[s + i] += a * (i - m) / N; }
  else if (r < 0.70) { int i = ri(N), j = ri(N); double t = x[i]; x[i] = x[j]; x[j] = t; }
  else if (r < 0.76) { block(&s, &l); if (l > 16) l = 16; for (int i = 0; i < l / 2; i++) { double t = x[s + i]; x[s + i] = x[s + l - 1 - i]; x[s + l - 1 - i] = t; } }
  else if (r < 0.84) { double a = sc * 0.3; for (int i = 0; i < N; i++) x[i] += a * rn(); }
  else if (r < 0.96) { /* copy the shape of one block onto another, keeping position and tilt */
    block(&s, &l); int q = ri(N - l + 1); const double *y = KIND == 2 && ru() < 0.5 ? (x == z ? z + N : z) : x;
    double c[MAXN], m = 0.5 * (l - 1), a = 0, b = 0, v = 0;
    for (int i = 0; i < l; i++) { c[i] = y[q + i] - x[s + i]; a += c[i]; b += c[i] * (i - m); v += (i - m) * (i - m); }
    a /= l; b = v > 0 ? b / v : 0;
    double yy[MAXN]; for (int i = 0; i < l; i++) yy[i] = y[q + i] - a - b * (i - m);
    for (int i = 0; i < l; i++) x[s + i] = yy[i];
  }
  else if (KIND == 2 && ru() < 0.5) { for (int i = 0; i < N; i++) x[i] = -x[i] - (double)i / N; } /* turn one factor upside down */
  else { double a = 0.2 * rn(); for (int i = 0; i < N; i++) x[i] += a * (i - 0.5 * N) / N; }
}
static void move(double *z) {
  move1(z);
  if (MIR) for (int q = 0; q < D; q += N) { int side = ru() < 0.5; for (int k = 0; k < N / 2; k++) if (side) z[q + N - 1 - k] = -z[q + k]; else z[q + k] = -z[q + N - 1 - k]; }
}
static void save(const char *fn, const double *x, double v) {
  char tmp[600]; snprintf(tmp, sizeof tmp, "%s.tmp", fn);
  FILE *o = fopen(tmp, "w"); if (!o) return;
  for (int i = 0; i < D; i++) fprintf(o, "%.17g\n", x[i]);
  fclose(o); rename(tmp, fn); (void)v;
}
static void randinit(double *x) {
  if (KIND == 4) { int K = N * N; for (int k = 0; k < K; k++) { x[k] = 0.5 - ru() * (k / N) / (double)N + 0.3 * rn() * ru(); x[K + k] = 0.5 - ru() * (k % N) / (double)N + 0.3 * rn() * ru(); } return; }
  double K[MAXN]; keich(K, N);
  int parts = KIND == 2 ? 2 : 1;
  for (int q = 0; q < parts; q++, x += N) {
    double r = ru();
    if (r < 0.25) for (int i = 0; i < N; i++) x[i] = -0.6 + 0.8 * ru();
    else if (r < 0.5) { double h = ru(); for (int i = 0; i < N; i++) x[i] = -h * i / N + 0.15 * rn() * ru(); }
    else if (r < 0.75) { double a = 0.02 + 0.1 * ru(), h = 0.5 * ru(); for (int i = 0; i < N; i++) x[i] = K[i] - h * i / N + a * rn(); }
    else { double h = ru(); int b = 1 << ri(6); for (int i = 0; i < N; i++) x[i] = -h * i / N + 0.1 * sin(i / b * 12.9898 + 78.233 * h * 100); }
  }
}
int main(int argc, char **argv) {
  if (argc < 4) return 1;
  KIND = !strcmp(argv[2], "tri") ? 0 : !strcmp(argv[2], "para") ? 1 : !strcmp(argv[2], "sym") ? 3 : !strcmp(argv[2], "general") ? 4 : 2; N = atoi(argv[3]); D = KIND == 4 ? 2 * N * N : KIND == 2 ? 2 * N : N; if (getenv("GM")) GM = atoi(getenv("GM"));
  static double x[2 * MAXN], c[2 * MAXN], y[2 * MAXN], b[2 * MAXN], g[2 * MAXN], sb[2 * MAXN];
  if (!strcmp(argv[1], "eval") || !strcmp(argv[1], "polish")) {
    for (int i = 0; i < D; i++) if (scanf("%lf", x + i) != 1) return 1;
    double v = argv[1][0] == 'e' ? eval(x, g) : lbfgs(x, 20000, 0);
    double t0 = now(); long e0 = nev, k0 = neval; for (int q = 0; q < 200; q++) v = eval(x, g); double t1 = now();
    double gn = sqrt(dot(g, g));
    fprintf(stderr, "value %.15f  |grad| %.2e  %.1f us per evaluation, %ld events\n", v, gn, 1e6 * (t1 - t0) / 200, (nev - e0) / (neval - k0));
    if (argv[1][0] == 'p') for (int i = 0; i < D; i++) printf("%.17g\n", x[i]);
    if (argc > 4) { /* finite-difference check of the gradient */
      double w = 0; for (int i = 0; i < D; i++) { double h = 1e-6, s = x[i], g2[2 * MAXN]; x[i] = s + h; double p = eval(x, g2); x[i] = s - h; double m = eval(x, g2); x[i] = s; double e = fabs((p - m) / (2 * h) - g[i]); if (e > w) w = e; }
      fprintf(stderr, "largest gradient error against finite differences %.1e\n", w);
    }
    return 0;
  }
  MIR = getenv("MIRROR") && atoi(getenv("MIRROR"));
  double secs = atof(argv[4]); rseed(strtoull(argv[5], 0, 10)); const char *out = argv[6];
  double best = INF, t0 = now(); int ninit = argc - 7; long hops = 0; int epoch = 0;
  double elen = getenv("EPOCH") ? atof(getenv("EPOCH")) : 20, prand = getenv("PRAND") ? atof(getenv("PRAND")) : 0.5, temp = getenv("TEMP0") ? atof(getenv("TEMP0")) : 1e-3;
  int maxit = getenv("MAXIT") ? atoi(getenv("MAXIT")) : 150;
  while (now() - t0 < secs) {
    int fromfile = epoch < ninit;
    if (fromfile) { FILE *f = fopen(argv[7 + epoch], "r"); if (!f) { epoch++; ninit = ninit; continue; } for (int i = 0; i < D; i++) if (fscanf(f, "%lf", c + i) != 1) { fprintf(stderr, "bad init\n"); return 1; } fclose(f); }
    else if (best < INF && ru() >= prand) { memcpy(c, b, sizeof c); if (ru() < 0.5) { int k = 1 + ri(4); while (k--) move(c); } }
    else randinit(c);
    if (MIR) project(c);
    double cur = lbfgs(c, 3000, 1e-11), e0 = now(), sbest = cur; memcpy(sb, c, sizeof sb);
    if (cur < best) { best = cur; memcpy(b, c, sizeof b); save(out, b, best); if (fromfile) printf("init %s: %.10f\n", argv[7 + epoch], cur); }
    while (now() - e0 < elen && now() - t0 < secs) {
      double fr = (now() - e0) / elen, T = temp * cur * pow(1e-3, fr);
      memcpy(y, c, sizeof y); move(y); if (ru() < 0.2) move(y);
      giveup = cur; double v = lbfgs(y, maxit, 1e-10); giveup = 0; hops++;
      if (v < cur || ru() < exp(-(v - cur) / T)) { cur = v; memcpy(c, y, sizeof c); }
      if (cur < sbest - 1e-12) { sbest = cur; memcpy(sb, c, sizeof sb); }
      if (cur < best - 1e-11) { memcpy(y, c, sizeof y); double v2 = lbfgs(y, 3000, 1e-14); if (v2 < cur) { cur = v2; memcpy(c, y, sizeof c); } best = cur; memcpy(b, c, sizeof b); save(out, b, best); }
    }
    epoch++;
    sbest = lbfgs(sb, 3000, 1e-14);
    { char pn[600]; snprintf(pn, sizeof pn, "%s.pool", out); FILE *o = fopen(pn, "a"); if (o) { fprintf(o, "%.15f", sbest); for (int i = 0; i < D; i++) fprintf(o, " %.17g", sb[i]); fprintf(o, "\n"); fclose(o); } }
    printf("t=%.0f epoch %d ended %.10f (its best %.10f)  best %.10f  hops %ld\n", now() - t0, epoch, cur, sbest, best, hops); fflush(stdout);
  }
  memcpy(y, b, sizeof y); double v = lbfgs(y, 20000, 0); if (v <= best) { best = v; memcpy(b, y, sizeof b); } save(out, b, best);
  printf("FINAL %s %d best %.12f\n", argv[2], N, best);
  return 0;
}
