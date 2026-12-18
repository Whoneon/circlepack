/* circlepack C engine: fixed-radius local search for equal circles in a convex container.
 *
 * Build (one command, gcc 13/14, any x86-64 with or without AVX2):
 *   gcc -O3 -march=native -ffp-contract=fast -fPIC -shared -o _engine.so _engine.c -lm
 *
 * The container is an intersection of half-planes a.x <= b (|a| = 1) and disks |x - c| <= R.
 * Energy at the target radius r (exactly the one of circlepack/localsearch.py):
 *   E = sum_{i<j} (2r - d_ij)_+^2 + sum_i sum_k (a_k.x_i + r - b_k)_+^2 + sum_i sum_k (|x_i - c_k| + r - R_k)_+^2
 * Every energy that crosses the API is in units of r^2.
 *
 * Contents: cell grid with incremental updates, Verlet pair lists with a skin, L-BFGS and FIRE
 * minimisers working in place on a subset of circles (the rest frozen), exact local energy
 * differences, hole detection on a fixed probe lattice kept up to date incrementally, the moves of
 * localsearch.anneal (circle -> hole, melt a patch) with greedy / Metropolis / threshold acceptance.
 * No global state: every call is re-entrant and deterministic for a given seed and move budget.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CP_VERSION 3
#define TINY 1e-300
#define NPARAM 40
#define NSTAT 32

/* ------------------------------------------------------------------ RNG (xoshiro256**) */
typedef struct { uint64_t s[4]; int spare_ok; double spare; } Rng;

static uint64_t splitmix(uint64_t *x)
{
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static void rng_seed(Rng *g, uint64_t seed)
{
    for (int i = 0; i < 4; i++) g->s[i] = splitmix(&seed);
    g->spare_ok = 0; g->spare = 0.0;
}
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(Rng *g)
{
    uint64_t *s = g->s, res = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return res;
}
static inline double rng_u(Rng *g) { return (double)(rng_u64(g) >> 11) * 0x1.0p-53; }
static inline int rng_int(Rng *g, int n) { int v = (int)(rng_u(g) * n); return v >= n ? n - 1 : v; }
static inline double rng_range(Rng *g, double a, double b) { return a + (b - a) * rng_u(g); }
static double rng_normal(Rng *g)
{
    if (g->spare_ok) { g->spare_ok = 0; return g->spare; }
    double u, v, s;
    do { u = 2.0 * rng_u(g) - 1.0; v = 2.0 * rng_u(g) - 1.0; s = u * u + v * v; } while (s >= 1.0 || s == 0.0);
    s = sqrt(-2.0 * log(s) / s);
    g->spare = v * s; g->spare_ok = 1;
    return u * s;
}

/* ------------------------------------------------------------------ state */
typedef struct {
    int n; double r;
    int nh, nd; const double *A, *b, *C, *R;
    double *X;                                   /* 2n working centres */
    /* cell grid (linked lists) */
    double gx0, gy0, ginv; int gw, gh; int *head, *nxt, *prv, *cid;
    /* energies, raw units */
    double *e; double E;
    /* local problem */
    int k; int *mov, *loc; int *flag, *touch; int ntouch;
    double *y, *g, *yl, *ysave, *d, *xn, *gn, *vel;
    int nmm, capmm, *mm; int nmf, capmf, *mf;
    int m; double *Sm, *Ym, *rho, *alpha;
    double skin;
    long nfev, nrebuild, niter;
    int err;
    /* hole probes */
    int pw, ph, np; double px0, py0, ps;
    double *pclr, *pnd, *pdepth; int *pnear; double *psync;
    int nholes, maxholes; double *hx, *hy, *hdep; int holes_dirty; long nholebuild;
    int ncand; double *cdep; int *cidx;
} State;

static inline int gcell(const State *S, double v, double v0, int w)
{
    double t = (v - v0) * S->ginv;
    if (!(t > 0.0)) return 0;
    if (t >= (double)(w - 1)) return w - 1;
    return (int)t;
}
static inline void grid_insert(State *S, int i, int c)
{
    S->cid[i] = c; S->prv[i] = -1; S->nxt[i] = S->head[c];
    if (S->head[c] >= 0) S->prv[S->head[c]] = i;
    S->head[c] = i;
}
static inline void grid_remove(State *S, int i)
{
    int p = S->prv[i], q = S->nxt[i];
    if (p >= 0) S->nxt[p] = q; else S->head[S->cid[i]] = q;
    if (q >= 0) S->prv[q] = p;
}
static inline void grid_move(State *S, int i)
{
    int c = gcell(S, S->X[2 * i], S->gx0, S->gw) + S->gw * gcell(S, S->X[2 * i + 1], S->gy0, S->gh);
    if (c != S->cid[i]) { grid_remove(S, i); grid_insert(S, i, c); }
}
static void grid_rebuild(State *S)
{
    for (int c = 0; c < S->gw * S->gh; c++) S->head[c] = -1;
    for (int i = 0; i < S->n; i++)
        grid_insert(S, i, gcell(S, S->X[2 * i], S->gx0, S->gw) + S->gw * gcell(S, S->X[2 * i + 1], S->gy0, S->gh));
}

/* ------------------------------------------------------------------ walls */
static inline double wall_e(const State *S, double x, double y)
{
    double e = 0.0, r = S->r;
    for (int q = 0; q < S->nh; q++) {
        double v = S->A[2 * q] * x + S->A[2 * q + 1] * y + (r - S->b[q]);
        if (v > 0.0) e += v * v;
    }
    for (int q = 0; q < S->nd; q++) {
        double dx = x - S->C[2 * q], dy = y - S->C[2 * q + 1];
        double v = sqrt(dx * dx + dy * dy) + TINY + r - S->R[q];
        if (v > 0.0) e += v * v;
    }
    return e;
}
static inline double wall_eg(const State *S, double x, double y, double *gx, double *gy)
{
    double e = 0.0, r = S->r, ax = 0.0, ay = 0.0;
    for (int q = 0; q < S->nh; q++) {
        double a0 = S->A[2 * q], a1 = S->A[2 * q + 1];
        double v = a0 * x + a1 * y + (r - S->b[q]);
        if (v > 0.0) { e += v * v; ax += 2.0 * v * a0; ay += 2.0 * v * a1; }
    }
    for (int q = 0; q < S->nd; q++) {
        double dx = x - S->C[2 * q], dy = y - S->C[2 * q + 1];
        double d = sqrt(dx * dx + dy * dy) + TINY, v = d + r - S->R[q];
        if (v > 0.0) { e += v * v; double f = 2.0 * v / d; ax += f * dx; ay += f * dy; }
    }
    *gx = ax; *gy = ay;
    return e;
}
static inline double clearance(const State *S, double x, double y)
{
    double c = INFINITY;
    for (int q = 0; q < S->nh; q++) {
        double v = S->b[q] - S->A[2 * q] * x - S->A[2 * q + 1] * y;
        if (v < c) c = v;
    }
    for (int q = 0; q < S->nd; q++) {
        double dx = x - S->C[2 * q], dy = y - S->C[2 * q + 1];
        double v = S->R[q] - sqrt(dx * dx + dy * dy);
        if (v < c) c = v;
    }
    return c;
}

/* ------------------------------------------------------------------ energies from the grid */
/* energy of all terms of circle i (walls + every pair) */
static double circle_energy(const State *S, int i)
{
    const double *X = S->X; double x = X[2 * i], y = X[2 * i + 1], r2 = 2.0 * S->r, c2 = r2 * r2;
    double e = wall_e(S, x, y);
    int cx0 = gcell(S, x - r2, S->gx0, S->gw), cx1 = gcell(S, x + r2, S->gx0, S->gw);
    int cy0 = gcell(S, y - r2, S->gy0, S->gh), cy1 = gcell(S, y + r2, S->gy0, S->gh);
    for (int cy = cy0; cy <= cy1; cy++)
        for (int cx = cx0; cx <= cx1; cx++)
            for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                if (j == i) continue;
                double dx = x - X[2 * j], dy = y - X[2 * j + 1], d2 = dx * dx + dy * dy;
                if (d2 < c2) { double v = r2 - sqrt(d2); e += v * v; }
            }
    return e;
}
/* total energy, each pair once; fills e[] (per circle, pairs counted for both) if not NULL */
static double full_energy(const State *S, double *e)
{
    const double *X = S->X; double r2 = 2.0 * S->r, c2 = r2 * r2, E = 0.0;
    if (e) memset(e, 0, sizeof(double) * S->n);
    for (int i = 0; i < S->n; i++) {
        double x = X[2 * i], y = X[2 * i + 1], w = wall_e(S, x, y);
        E += w; if (e) e[i] += w;
        int cx0 = gcell(S, x - r2, S->gx0, S->gw), cx1 = gcell(S, x + r2, S->gx0, S->gw);
        int cy0 = gcell(S, y - r2, S->gy0, S->gh), cy1 = gcell(S, y + r2, S->gy0, S->gh);
        for (int cy = cy0; cy <= cy1; cy++)
            for (int cx = cx0; cx <= cx1; cx++)
                for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                    if (j <= i) continue;
                    double dx = x - X[2 * j], dy = y - X[2 * j + 1], d2 = dx * dx + dy * dy;
                    if (d2 < c2) { double v = r2 - sqrt(d2), v2 = v * v; E += v2; if (e) { e[i] += v2; e[j] += v2; } }
                }
    }
    return E;
}
/* energy of all terms that involve the movable set (each pair once); X and grid must be in sync.
 * With mark != 0 the frozen circles in contact range are appended to the touch list. */
static double region_energy(State *S, int mark)
{
    const double *X = S->X; double r2 = 2.0 * S->r, c2 = r2 * r2, E = 0.0;
    for (int a = 0; a < S->k; a++) {
        int i = S->mov[a]; double x = X[2 * i], y = X[2 * i + 1];
        E += wall_e(S, x, y);
        int cx0 = gcell(S, x - r2, S->gx0, S->gw), cx1 = gcell(S, x + r2, S->gx0, S->gw);
        int cy0 = gcell(S, y - r2, S->gy0, S->gh), cy1 = gcell(S, y + r2, S->gy0, S->gh);
        for (int cy = cy0; cy <= cy1; cy++)
            for (int cx = cx0; cx <= cx1; cx++)
                for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                    if (j == i) continue;
                    int bm = S->loc[j] >= 0;
                    if (bm && j < i) continue;
                    double dx = x - X[2 * j], dy = y - X[2 * j + 1], d2 = dx * dx + dy * dy;
                    if (d2 < c2) {
                        double v = r2 - sqrt(d2); E += v * v;
                        if (mark && !bm && !S->flag[j]) { S->flag[j] = 1; S->touch[S->ntouch++] = j; }
                    }
                }
    }
    return E;
}

/* ------------------------------------------------------------------ pair lists */
static int push_pair(int **buf, int *cnt, int *cap, int a, int b)
{
    if (*cnt >= *cap) {
        int nc = *cap < 256 ? 512 : 2 * *cap;
        int *nb = (int *)realloc(*buf, sizeof(int) * 2 * (size_t)nc);
        if (!nb) return -1;
        *buf = nb; *cap = nc;
    }
    (*buf)[2 * *cnt] = a; (*buf)[2 * *cnt + 1] = b; (*cnt)++;
    return 0;
}
/* write y to X, update the grid, rebuild the pair lists with cutoff (2 + skin) r */
static void build_list(State *S, const double *y)
{
    double *X = S->X; int k = S->k;
    for (int a = 0; a < k; a++) {
        int i = S->mov[a];
        X[2 * i] = y[2 * a]; X[2 * i + 1] = y[2 * a + 1];
        S->yl[2 * a] = y[2 * a]; S->yl[2 * a + 1] = y[2 * a + 1];
        grid_move(S, i);
    }
    double cut = (2.0 + S->skin) * S->r, cut2 = cut * cut;
    S->nmm = S->nmf = 0;
    for (int a = 0; a < k; a++) {
        int i = S->mov[a]; double x = X[2 * i], yy = X[2 * i + 1];
        int cx0 = gcell(S, x - cut, S->gx0, S->gw), cx1 = gcell(S, x + cut, S->gx0, S->gw);
        int cy0 = gcell(S, yy - cut, S->gy0, S->gh), cy1 = gcell(S, yy + cut, S->gy0, S->gh);
        for (int cy = cy0; cy <= cy1; cy++)
            for (int cx = cx0; cx <= cx1; cx++)
                for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                    int bl = S->loc[j];
                    if (bl >= 0 && bl <= a) continue;
                    double dx = x - X[2 * j], dy = yy - X[2 * j + 1];
                    if (dx * dx + dy * dy < cut2) {
                        int rc = bl >= 0 ? push_pair(&S->mm, &S->nmm, &S->capmm, a, bl)
                                         : push_pair(&S->mf, &S->nmf, &S->capmf, a, j);
                        if (rc) { S->err = -3; return; }
                    }
                }
    }
    S->nrebuild++;
}
static void sync_state(State *S, const double *y)
{
    for (int a = 0; a < S->k; a++) {
        int i = S->mov[a];
        S->X[2 * i] = y[2 * a]; S->X[2 * i + 1] = y[2 * a + 1];
        grid_move(S, i);
    }
}
static double fg(State *S, const double *y, double *g)
{
    int k = S->k; double r2 = 2.0 * S->r, c2 = r2 * r2, E = 0.0;
    for (int a = 0; a < k; a++) E += wall_eg(S, y[2 * a], y[2 * a + 1], &g[2 * a], &g[2 * a + 1]);
    const int *mm = S->mm;
    for (int p = 0; p < S->nmm; p++) {
        int a = mm[2 * p], b = mm[2 * p + 1];
        double dx = y[2 * a] - y[2 * b], dy = y[2 * a + 1] - y[2 * b + 1], d2 = dx * dx + dy * dy;
        if (d2 < c2) {
            double d = sqrt(d2) + TINY, v = r2 - d, f = -2.0 * v / d;
            E += v * v;
            g[2 * a] += f * dx; g[2 * a + 1] += f * dy; g[2 * b] -= f * dx; g[2 * b + 1] -= f * dy;
        }
    }
    const int *mf = S->mf; const double *X = S->X;
    for (int p = 0; p < S->nmf; p++) {
        int a = mf[2 * p], j = mf[2 * p + 1];
        double dx = y[2 * a] - X[2 * j], dy = y[2 * a + 1] - X[2 * j + 1], d2 = dx * dx + dy * dy;
        if (d2 < c2) {
            double d = sqrt(d2) + TINY, v = r2 - d, f = -2.0 * v / d;
            E += v * v;
            g[2 * a] += f * dx; g[2 * a + 1] += f * dy;
        }
    }
    return E;
}
static inline double fg_checked(State *S, const double *y, double *g)
{
    double lim = 0.5 * S->skin * S->r, lim2 = 0.98 * lim * lim;
    for (int a = 0; a < S->k; a++) {
        double dx = y[2 * a] - S->yl[2 * a], dy = y[2 * a + 1] - S->yl[2 * a + 1];
        if (!(dx * dx + dy * dy <= lim2)) { build_list(S, y); break; }
    }
    S->nfev++;
    return fg(S, y, g);
}
static inline double dot(const double *a, const double *b, int n)
{
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

/* ------------------------------------------------------------------ minimisers (in place on S->y) */
/* gtol: max |g| in units of r; ftol: absolute decrease per iteration relative to max(|f|, r^2). */
static double minimise_lbfgs(State *S, int maxiter, double gtol, double ftol)
{
    int n2 = 2 * S->k, m = S->m, hist = 0, head = 0, it;
    double r = S->r, *x = S->y, *g = S->g, *d = S->d, *xn = S->xn, *gn = S->gn;
    build_list(S, x);
    if (S->err) return 0.0;
    double f = fg(S, x, g); S->nfev++;
    double gtr = gtol * r, r2 = r * r, gamma = 0.25;
    for (it = 0; it < maxiter; it++) {
        double gmax = 0.0;
        for (int q = 0; q < n2; q++) { double a = fabs(g[q]); if (a > gmax) gmax = a; }
        if (!(gmax > gtr)) break;
        for (int q = 0; q < n2; q++) d[q] = -g[q];
        if (hist > 0) {
            for (int i = 0; i < hist; i++) {
                int idx = (head - 1 - i + 2 * m) % m; const double *s = S->Sm + (size_t)idx * n2, *yv = S->Ym + (size_t)idx * n2;
                double al = S->rho[idx] * dot(s, d, n2); S->alpha[idx] = al;
                for (int q = 0; q < n2; q++) d[q] -= al * yv[q];
            }
            for (int q = 0; q < n2; q++) d[q] *= gamma;
            for (int i = hist - 1; i >= 0; i--) {
                int idx = (head - 1 - i + 2 * m) % m; const double *s = S->Sm + (size_t)idx * n2, *yv = S->Ym + (size_t)idx * n2;
                double be = S->alpha[idx] - S->rho[idx] * dot(yv, d, n2);
                for (int q = 0; q < n2; q++) d[q] += be * s[q];
            }
        } else
            for (int q = 0; q < n2; q++) d[q] *= 0.25;
        double gd = dot(g, d, n2);
        if (!(gd < 0.0)) {
            if (hist == 0) break;
            hist = 0; it--; continue;
        }
        double dmax = 0.0, t = 1.0;
        for (int q = 0; q < n2; q++) { double a = fabs(d[q]); if (a > dmax) dmax = a; }
        if (dmax > 0.5 * r) t = 0.5 * r / dmax;
        double fn = f; int ok = 0;
        for (int ls = 0; ls < 30; ls++) {
            for (int q = 0; q < n2; q++) xn[q] = x[q] + t * d[q];
            fn = fg_checked(S, xn, gn);
            if (S->err) return f;
            if (fn <= f + 1e-4 * t * gd) { ok = 1; break; }
            double tq = -gd * t * t / (2.0 * (fn - f - gd * t));
            if (!(tq > 0.1 * t)) tq = 0.1 * t;
            if (tq > 0.5 * t) tq = 0.5 * t;
            t = tq;
        }
        if (!ok) {
            if (hist == 0) break;
            hist = 0; continue;
        }
        double *s = S->Sm + (size_t)head * n2, *yv = S->Ym + (size_t)head * n2, sy = 0.0, yy = 0.0, ss = 0.0;
        for (int q = 0; q < n2; q++) {
            s[q] = xn[q] - x[q]; yv[q] = gn[q] - g[q];
            sy += s[q] * yv[q]; yy += yv[q] * yv[q]; ss += s[q] * s[q];
        }
        if (sy > 1e-10 * sqrt(ss * yy) && yy > 0.0) {
            S->rho[head] = 1.0 / sy; gamma = sy / yy;
            head = (head + 1) % m; if (hist < m) hist++;
        }
        double df = f - fn, fa = fabs(f) > fabs(fn) ? fabs(f) : fabs(fn);
        memcpy(x, xn, sizeof(double) * n2); memcpy(g, gn, sizeof(double) * n2); f = fn;
        if (df <= ftol * (fa > r2 ? fa : r2)) { it++; break; }
    }
    S->niter += it;
    sync_state(S, x);                     /* X and the grid hold the final point */
    return f;
}
static double minimise_fire(State *S, int maxiter, double gtol, double ftol)
{
    int n2 = 2 * S->k, it, npos = 0, calm = 0;
    double r = S->r, *x = S->y, *g = S->g, *v = S->vel, *xb = S->xn;
    build_list(S, x);
    if (S->err) return 0.0;
    double f = fg(S, x, g), fb = f, fprev = f; S->nfev++;
    double dt = 0.15, dtmax = 0.45, alpha = 0.1, gtr = gtol * r, r2 = r * r;
    memset(v, 0, sizeof(double) * n2); memcpy(xb, x, sizeof(double) * n2);
    for (it = 0; it < maxiter; it++) {
        double gmax = 0.0, P = 0.0, vv = 0.0, gg = 0.0;
        for (int q = 0; q < n2; q++) { double a = fabs(g[q]); if (a > gmax) gmax = a; }
        if (!(gmax > gtr)) break;
        for (int q = 0; q < n2; q++) { v[q] -= dt * g[q]; P -= g[q] * v[q]; vv += v[q] * v[q]; gg += g[q] * g[q]; }
        if (P > 0.0) {
            double sc = alpha * sqrt(vv / (gg + TINY));
            for (int q = 0; q < n2; q++) v[q] = (1.0 - alpha) * v[q] - sc * g[q];
            if (++npos > 5) { dt *= 1.1; if (dt > dtmax) dt = dtmax; alpha *= 0.99; }
        } else {
            memset(v, 0, sizeof(double) * n2); dt *= 0.5; alpha = 0.1; npos = 0;
        }
        double smax = 0.0;
        for (int q = 0; q < n2; q++) { double a = fabs(v[q]) * dt; if (a > smax) smax = a; }
        double sc = smax > 0.5 * r ? 0.5 * r / smax : 1.0;
        for (int q = 0; q < n2; q++) x[q] += sc * dt * v[q];
        f = fg_checked(S, x, g);
        if (S->err) return f;
        if (f < fb) { fb = f; memcpy(xb, x, sizeof(double) * n2); }
        if (fabs(fprev - f) <= ftol * r2) { if (++calm >= 8) { it++; break; } } else calm = 0;
        fprev = f;
    }
    S->niter += it;
    if (fb < f) { memcpy(x, xb, sizeof(double) * n2); f = fg_checked(S, x, g); }
    sync_state(S, x);
    return f;
}
static double minimise(State *S, int method, int maxiter, double gtol, double ftol)
{
    if (S->k <= 0) return 0.0;
    return method == 1 ? minimise_fire(S, maxiter, gtol, ftol) : minimise_lbfgs(S, maxiter, gtol, ftol);
}
/* relax every circle; returns the exact total energy (raw) and refreshes e[] */
static double relax_all(State *S, int method, int maxiter, double gtol, double ftol)
{
    int n = S->n;
    for (int i = 0; i < n; i++) { S->mov[i] = i; S->loc[i] = i; }
    S->k = n;
    memcpy(S->y, S->X, sizeof(double) * 2 * n);
    if (maxiter > 0) minimise(S, method, maxiter, gtol, ftol);
    for (int i = 0; i < n; i++) S->loc[i] = -1;
    S->k = 0;
    S->E = full_energy(S, S->e);
    return S->E;
}

/* ------------------------------------------------------------------ allocation */
static void state_free(State *S)
{
    free(S->X); free(S->head); free(S->nxt); free(S->prv); free(S->cid); free(S->e); free(S->mov); free(S->loc);
    free(S->flag); free(S->touch); free(S->y); free(S->g); free(S->yl); free(S->ysave); free(S->d); free(S->xn);
    free(S->gn); free(S->vel); free(S->mm); free(S->mf); free(S->Sm); free(S->Ym); free(S->rho); free(S->alpha);
    free(S->pclr); free(S->pnd); free(S->pdepth); free(S->pnear); free(S->psync); free(S->hx); free(S->hy);
    free(S->hdep); free(S->cdep); free(S->cidx);
}
static int finite_all(const double *v, long n)
{
    for (long i = 0; i < n; i++) if (!isfinite(v[i])) return 0;
    return 1;
}
static int check_args(int n, const double *X, double r, int nh, const double *A, const double *b, int nd,
                      const double *C, const double *R, const double *bbox)
{
    if (n < 1 || n > 20000000 || !X || !bbox || nh < 0 || nd < 0 || nh + nd < 1) return -1;
    if ((nh && (!A || !b)) || (nd && (!C || !R))) return -1;
    if (!(r > 0.0) || !isfinite(r)) return -1;
    if (!finite_all(X, 2L * n) || !finite_all(bbox, 4)) return -2;
    if (nh && (!finite_all(A, 2L * nh) || !finite_all(b, nh))) return -2;
    if (nd && (!finite_all(C, 2L * nd) || !finite_all(R, nd))) return -2;
    for (int q = 0; q < nd; q++) if (!(R[q] > 0.0)) return -1;
    if (!(bbox[2] > bbox[0]) || !(bbox[3] > bbox[1])) return -1;
    return 0;
}
/* bbox = (xlo, ylo, xhi, yhi) of the container */
static int state_init(State *S, int n, const double *X, double r, int nh, const double *A, const double *b, int nd,
                      const double *C, const double *R, const double *bbox, int m, double skin)
{
    memset(S, 0, sizeof *S);
    S->n = n; S->r = r; S->nh = nh; S->nd = nd; S->A = A; S->b = b; S->C = C; S->R = R;
    S->m = m < 1 ? 1 : (m > 32 ? 32 : m);
    S->skin = !(skin >= 0.05) ? 0.05 : (skin > 4.0 ? 4.0 : skin);
    double w = bbox[2] - bbox[0], h = bbox[3] - bbox[1], cell = 2.0 * r * (1.0 + 1e-9);
    if (cell < w / 1500.0) cell = w / 1500.0;
    if (cell < h / 1500.0) cell = h / 1500.0;
    S->ginv = 1.0 / cell; S->gx0 = bbox[0] - cell; S->gy0 = bbox[1] - cell;
    S->gw = (int)ceil(w / cell) + 3; S->gh = (int)ceil(h / cell) + 3;
    size_t N = (size_t)n, n2 = 2 * N;
    S->X = malloc(sizeof(double) * n2); S->head = malloc(sizeof(int) * (size_t)S->gw * S->gh);
    S->nxt = malloc(sizeof(int) * N); S->prv = malloc(sizeof(int) * N); S->cid = malloc(sizeof(int) * N);
    S->e = calloc(N, sizeof(double)); S->mov = malloc(sizeof(int) * N); S->loc = malloc(sizeof(int) * N);
    S->flag = calloc(N, sizeof(int)); S->touch = malloc(sizeof(int) * N);
    S->y = malloc(sizeof(double) * n2); S->g = malloc(sizeof(double) * n2); S->yl = malloc(sizeof(double) * n2);
    S->ysave = malloc(sizeof(double) * n2); S->d = malloc(sizeof(double) * n2); S->xn = malloc(sizeof(double) * n2);
    S->gn = malloc(sizeof(double) * n2); S->vel = malloc(sizeof(double) * n2);
    S->Sm = malloc(sizeof(double) * n2 * S->m); S->Ym = malloc(sizeof(double) * n2 * S->m);
    S->rho = malloc(sizeof(double) * S->m); S->alpha = malloc(sizeof(double) * S->m);
    if (!S->X || !S->head || !S->nxt || !S->prv || !S->cid || !S->e || !S->mov || !S->loc || !S->flag || !S->touch ||
        !S->y || !S->g || !S->yl || !S->ysave || !S->d || !S->xn || !S->gn || !S->vel || !S->Sm || !S->Ym ||
        !S->rho || !S->alpha) { state_free(S); return -3; }
    memcpy(S->X, X, sizeof(double) * n2);
    for (int i = 0; i < n; i++) S->loc[i] = -1;
    grid_rebuild(S);
    return 0;
}

/* ------------------------------------------------------------------ holes: fixed probe lattice */
/* depth of a probe = min(distance to the nearest centre / r, 1 + clearance / r), capped at 2:
 * 2 is a hole that takes a whole circle. Probes are a square lattice of spacing ps; values are
 * refreshed only around circles that moved more than a tolerance since their last sync. */
static void probe_eval(State *S, int q)
{
    if (S->pclr[q] < 0.0) return;
    double x = S->px0 + (q % S->pw) * S->ps, y = S->py0 + (q / S->pw) * S->ps, r2 = 2.0 * S->r, best = r2 * r2;
    int bi = -1;
    int cx0 = gcell(S, x - r2, S->gx0, S->gw), cx1 = gcell(S, x + r2, S->gx0, S->gw);
    int cy0 = gcell(S, y - r2, S->gy0, S->gh), cy1 = gcell(S, y + r2, S->gy0, S->gh);
    for (int cy = cy0; cy <= cy1; cy++)
        for (int cx = cx0; cx <= cx1; cx++)
            for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                double dx = x - S->X[2 * j], dy = y - S->X[2 * j + 1], d2 = dx * dx + dy * dy;
                if (d2 < best) { best = d2; bi = j; }
            }
    S->pnd[q] = sqrt(best) / S->r; S->pnear[q] = bi;
    S->pdepth[q] = S->pnd[q] < S->pclr[q] ? S->pnd[q] : S->pclr[q];
}
static int probes_init(State *S, const double *bbox, double spacing, int maxholes)
{
    double ps = spacing * S->r, w = bbox[2] - bbox[0], h = bbox[3] - bbox[1];
    if (ps < w / 3000.0) ps = w / 3000.0;
    if (ps < h / 3000.0) ps = h / 3000.0;
    S->ps = ps; S->px0 = bbox[0] + 0.5 * ps; S->py0 = bbox[1] + 0.5 * ps;
    S->pw = (int)ceil(w / ps); S->ph = (int)ceil(h / ps);
    if (S->pw < 1) S->pw = 1;
    if (S->ph < 1) S->ph = 1;
    S->np = S->pw * S->ph; S->maxholes = maxholes < 1 ? 1 : maxholes;
    S->ncand = 12 * S->maxholes; if (S->ncand > S->np) S->ncand = S->np;
    size_t P = (size_t)S->np;
    S->pclr = malloc(sizeof(double) * P); S->pnd = malloc(sizeof(double) * P); S->pdepth = malloc(sizeof(double) * P);
    S->pnear = malloc(sizeof(int) * P); S->psync = malloc(sizeof(double) * 2 * S->n);
    S->hx = malloc(sizeof(double) * S->maxholes); S->hy = malloc(sizeof(double) * S->maxholes);
    S->hdep = malloc(sizeof(double) * S->maxholes);
    S->cdep = malloc(sizeof(double) * (S->ncand + 1)); S->cidx = malloc(sizeof(int) * (S->ncand + 1));
    if (!S->pclr || !S->pnd || !S->pdepth || !S->pnear || !S->psync || !S->hx || !S->hy || !S->hdep || !S->cdep ||
        !S->cidx) return -3;
    for (int q = 0; q < S->np; q++) {
        double x = S->px0 + (q % S->pw) * ps, y = S->py0 + (q / S->pw) * ps, c = clearance(S, x, y);
        S->pclr[q] = c > 0.8 * S->r ? 1.0 + c / S->r : -1.0;
        S->pdepth[q] = -1.0; S->pnd[q] = 2.0; S->pnear[q] = -1;
        probe_eval(S, q);
    }
    memcpy(S->psync, S->X, sizeof(double) * 2 * S->n);
    S->holes_dirty = 1;
    return 0;
}
static inline int pcell(double v, double v0, double ps, int w)
{
    double t = (v - v0) / ps;
    if (!(t > 0.0)) return 0;
    if (t >= (double)(w - 1)) return w - 1;
    return (int)t;
}
/* circle i has moved from its synced position to X[i] */
static void probes_sync_circle(State *S, int i, double tol2)
{
    double ax = S->psync[2 * i], ay = S->psync[2 * i + 1], bx = S->X[2 * i], by = S->X[2 * i + 1];
    double dx = bx - ax, dy = by - ay;
    if (!(dx * dx + dy * dy > tol2)) return;
    double r2 = 2.0 * S->r, ps = S->ps;
    int x0 = pcell(ax - r2, S->px0, ps, S->pw), x1 = pcell(ax + r2, S->px0, ps, S->pw) + 1;
    int y0 = pcell(ay - r2, S->py0, ps, S->ph), y1 = pcell(ay + r2, S->py0, ps, S->ph) + 1;
    if (x1 >= S->pw) x1 = S->pw - 1;
    if (y1 >= S->ph) y1 = S->ph - 1;
    for (int py = y0; py <= y1; py++)
        for (int px = x0; px <= x1; px++) {
            int q = px + S->pw * py;
            if (S->pnear[q] == i) probe_eval(S, q);
        }
    x0 = pcell(bx - r2, S->px0, ps, S->pw); x1 = pcell(bx + r2, S->px0, ps, S->pw) + 1;
    y0 = pcell(by - r2, S->py0, ps, S->ph); y1 = pcell(by + r2, S->py0, ps, S->ph) + 1;
    if (x1 >= S->pw) x1 = S->pw - 1;
    if (y1 >= S->ph) y1 = S->ph - 1;
    for (int py = y0; py <= y1; py++)
        for (int px = x0; px <= x1; px++) {
            int q = px + S->pw * py;
            if (S->pclr[q] < 0.0) continue;
            double ex = S->px0 + px * ps - bx, ey = S->py0 + py * ps - by, d = sqrt(ex * ex + ey * ey) / S->r;
            if (d < S->pnd[q]) {
                S->pnd[q] = d; S->pnear[q] = i;
                S->pdepth[q] = d < S->pclr[q] ? d : S->pclr[q];
            }
        }
    S->psync[2 * i] = bx; S->psync[2 * i + 1] = by;
    S->holes_dirty = 1;
}
/* the deepest distinct probes (at least 0.8 r apart), deepest first */
static void holes_build(State *S)
{
    int M = S->ncand, cnt = 0; double *cd = S->cdep; int *ci = S->cidx;
    /* min-heap on (depth, -index) of the M deepest probes */
#define LESS(a, b) (cd[a] < cd[b] || (cd[a] == cd[b] && ci[a] > ci[b]))
    for (int q = 0; q < S->np; q++) {
        double dq = S->pdepth[q];
        if (dq < 0.0) continue;
        if (cnt < M) {
            int c = cnt++; cd[c] = dq; ci[c] = q;
            while (c > 0) {
                int p = (c - 1) / 2;
                if (!LESS(c, p)) break;
                double td = cd[c]; cd[c] = cd[p]; cd[p] = td; int ti = ci[c]; ci[c] = ci[p]; ci[p] = ti; c = p;
            }
        } else if (dq > cd[0]) {
            cd[0] = dq; ci[0] = q;
            int c = 0;
            for (;;) {
                int l = 2 * c + 1, rr = l + 1, s = c;
                if (l < cnt && LESS(l, s)) s = l;
                if (rr < cnt && LESS(rr, s)) s = rr;
                if (s == c) break;
                double td = cd[c]; cd[c] = cd[s]; cd[s] = td; int ti = ci[c]; ci[c] = ci[s]; ci[s] = ti; c = s;
            }
        }
    }
    /* heap sort: repeatedly remove the minimum to the end -> array sorted deepest first */
    for (int end = cnt - 1; end > 0; end--) {
        double td = cd[0]; cd[0] = cd[end]; cd[end] = td; int ti = ci[0]; ci[0] = ci[end]; ci[end] = ti;
        int c = 0;
        for (;;) {
            int l = 2 * c + 1, rr = l + 1, s = c;
            if (l < end && LESS(l, s)) s = l;
            if (rr < end && LESS(rr, s)) s = rr;
            if (s == c) break;
            td = cd[c]; cd[c] = cd[s]; cd[s] = td; ti = ci[c]; ci[c] = ci[s]; ci[s] = ti; c = s;
        }
    }
#undef LESS
    double sep2 = 0.64 * S->r * S->r;
    S->nholes = 0;
    for (int c = 0; c < cnt && S->nholes < S->maxholes; c++) {
        double x = S->px0 + (ci[c] % S->pw) * S->ps, y = S->py0 + (ci[c] / S->pw) * S->ps;
        int ok = 1;
        for (int h = 0; h < S->nholes; h++) {
            double dx = x - S->hx[h], dy = y - S->hy[h];
            if (!(dx * dx + dy * dy > sep2)) { ok = 0; break; }
        }
        if (ok) { S->hx[S->nholes] = x; S->hy[S->nholes] = y; S->hdep[S->nholes] = cd[c]; S->nholes++; }
    }
    S->holes_dirty = 0; S->nholebuild++;
}
/* local ascent of min(nearest centre distance, r + clearance) from (x, y): the centre of the hole */
static double hole_value(const State *S, double x, double y, double band, double *ux, double *uy)
{
    double r = S->r, r2 = 2.0 * r, best = r2;
    int cx0 = gcell(S, x - r2, S->gx0, S->gw), cx1 = gcell(S, x + r2, S->gx0, S->gw);
    int cy0 = gcell(S, y - r2, S->gy0, S->gh), cy1 = gcell(S, y + r2, S->gy0, S->gh);
    double dn[64], vx[64], vy[64]; int na = 0;
    for (int cy = cy0; cy <= cy1; cy++)
        for (int cx = cx0; cx <= cx1; cx++)
            for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                double dx = x - S->X[2 * j], dy = y - S->X[2 * j + 1], d = sqrt(dx * dx + dy * dy);
                if (d < r2 && na < 64) { dn[na] = d; vx[na] = dx / (d + TINY); vy[na] = dy / (d + TINY); na++; }
                if (d < best) best = d;
            }
    for (int q = 0; q < S->nh && na < 64; q++) {
        double v = r + S->b[q] - S->A[2 * q] * x - S->A[2 * q + 1] * y;
        if (v < r2) { dn[na] = v; vx[na] = -S->A[2 * q]; vy[na] = -S->A[2 * q + 1]; na++; }
        if (v < best) best = v;
    }
    for (int q = 0; q < S->nd && na < 64; q++) {
        double dx = x - S->C[2 * q], dy = y - S->C[2 * q + 1], d = sqrt(dx * dx + dy * dy), v = r + S->R[q] - d;
        if (v < r2) { dn[na] = v; vx[na] = -dx / (d + TINY); vy[na] = -dy / (d + TINY); na++; }
        if (v < best) best = v;
    }
    double sx = 0.0, sy = 0.0;
    for (int a = 0; a < na; a++) if (dn[a] < best + band) { sx += vx[a]; sy += vy[a]; }
    double nn = sqrt(sx * sx + sy * sy);
    if (nn > 1e-9) { *ux = sx / nn; *uy = sy / nn; } else { *ux = 0.0; *uy = 0.0; }
    return best;
}
static void hole_refine(const State *S, double *hx, double *hy)
{
    double x = *hx, y = *hy, step = 0.2 * S->r, ux, uy, f = hole_value(S, x, y, step, &ux, &uy);
    for (int it = 0; it < 24 && step > 0.01 * S->r; it++) {
        if (ux == 0.0 && uy == 0.0) break;
        double tx, ty, x1 = x + step * ux, y1 = y + step * uy, f1 = hole_value(S, x1, y1, 0.5 * step, &tx, &ty);
        if (f1 > f) { x = x1; y = y1; f = f1; f1 = hole_value(S, x, y, step, &ux, &uy); }
        else { step *= 0.5; f1 = hole_value(S, x, y, step, &ux, &uy); }
    }
    *hx = x; *hy = y;
}

/* ------------------------------------------------------------------ moves */
static inline void add_mov(State *S, int i)
{
    if (S->loc[i] < 0) { S->loc[i] = S->k; S->mov[S->k++] = i; }
}
static void add_disc(State *S, double x, double y, double R)
{
    int cx0 = gcell(S, x - R, S->gx0, S->gw), cx1 = gcell(S, x + R, S->gx0, S->gw);
    int cy0 = gcell(S, y - R, S->gy0, S->gh), cy1 = gcell(S, y + R, S->gy0, S->gh);
    double R2 = R * R;
    for (int cy = cy0; cy <= cy1; cy++)
        for (int cx = cx0; cx <= cx1; cx++)
            for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                double dx = x - S->X[2 * j], dy = y - S->X[2 * j + 1];
                if (dx * dx + dy * dy < R2) add_mov(S, j);
            }
}
/* uniformly random circle within R of (x, y), or -1 */
static int pick_near(State *S, Rng *g, double x, double y, double R)
{
    int cx0 = gcell(S, x - R, S->gx0, S->gw), cx1 = gcell(S, x + R, S->gx0, S->gw);
    int cy0 = gcell(S, y - R, S->gy0, S->gh), cy1 = gcell(S, y + R, S->gy0, S->gh);
    double R2 = R * R; int cnt = 0, pick = -1;
    for (int cy = cy0; cy <= cy1; cy++)
        for (int cx = cx0; cx <= cx1; cx++)
            for (int j = S->head[cx + S->gw * cy]; j >= 0; j = S->nxt[j]) {
                double dx = x - S->X[2 * j], dy = y - S->X[2 * j + 1];
                if (dx * dx + dy * dy < R2) S->touch[cnt++] = j;
            }
    if (cnt) {                                  /* order-independent choice: the idx-th smallest index */
        int idx = rng_int(g, cnt), best;
        for (int a = 0; a <= idx; a++) {
            int mpos = a;
            for (int b2 = a + 1; b2 < cnt; b2++) if (S->touch[b2] < S->touch[mpos]) mpos = b2;
            best = S->touch[mpos]; S->touch[mpos] = S->touch[a]; S->touch[a] = best;
        }
        pick = S->touch[idx];
    }
    return pick;
}
/* circle drawn with probability proportional to e_i + floor * mean(e) + tiny */
static int pick_weighted(State *S, Rng *g, double wfloor)
{
    int n = S->n; double sum = 0.0;
    for (int i = 0; i < n; i++) sum += S->e[i];
    double add = wfloor * sum / n + 1e-12 * S->r * S->r, tot = sum + add * n, u = rng_u(g) * tot, acc = 0.0;
    for (int i = 0; i < n; i++) { acc += S->e[i] + add; if (u < acc) return i; }
    return n - 1;
}
static double now(int cpu)
{
    struct timespec ts;
    clock_gettime(cpu ? CLOCK_THREAD_CPUTIME_ID : CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

enum { P_MODE, P_TEMP0, P_TEMP1, P_HOLE_E, P_HOLE_NEAR, P_MELT_E, P_MELT_HOLE, P_RH_LO, P_RH_HI, P_RM_LO, P_RM_HI,
       P_AMP_LO, P_AMP_HI, P_NHOLES, P_HOLE_EXP, P_HOLE_SPACING, P_HOLE_REFINE, P_NEAR_R, P_RELAX_EVERY,
       P_RELAX_ITERS, P_LOC_ITERS, P_LOC_GTOL, P_LOC_FTOL, P_SKIN, P_METHOD, P_LBFGS_M, P_INIT_ITERS, P_FINAL_ITERS,
       P_MAX_FAILS, P_E_STOP, P_CPU_CLOCK, P_CHECK_EVERY, P_PROBE_TOL, P_WFLOOR, P_GLOB_GTOL, P_GLOB_FTOL,
       P_RELAX_METHOD, P_ACC_EPS, P_TEMP_REL, P_RESTART };
enum { S_TRIED, S_ACC, S_SWEEPS, S_NFEV, S_REBUILD, S_E0, S_EBEST, S_EFINAL, S_SECONDS, S_T0, S_T1, S_T2, S_T3,
       S_A0, S_A1, S_A2, S_A3, S_CHK_E, S_CHK_e, S_NCHK, S_NITER, S_SUMK, S_STOP, S_HOLEBUILDS, S_ELAST, S_NPROBE,
       S_NULL, S_RESTARTS };

int cp_version(void) { return CP_VERSION; }
int cp_nparam(void) { return NPARAM; }
int cp_nstat(void) { return NSTAT; }

/* Local search at fixed radius. X (2n) is replaced by the best state found, relaxed.
 * seconds <= 0: no time limit; max_moves <= 0: no move limit (one of them must be positive).
 * Returns 0, or a negative error code (-1 bad argument, -2 non-finite input, -3 out of memory). */
int cp_anneal(int n, double *X, double r, int nh, const double *A, const double *b, int nd, const double *C,
              const double *R, const double *bbox, uint64_t seed, double seconds, long max_moves,
              const double *par, double *stats)
{
    int rc = check_args(n, X, r, nh, A, b, nd, C, R, bbox);
    if (rc) return rc;
    if (!par || !stats || !finite_all(par, NPARAM)) return -1;
    if (!(seconds > 0.0) && max_moves <= 0) return -1;
    State S_, *S = &S_;
    rc = state_init(S, n, X, r, nh, A, b, nd, C, R, bbox, (int)par[P_LBFGS_M], par[P_SKIN]);
    if (rc) return rc;
    double *best = malloc(sizeof(double) * 2 * (size_t)n);
    if (!best) { state_free(S); return -3; }
    memset(stats, 0, sizeof(double) * NSTAT);
    Rng G; rng_seed(&G, seed);
    int mode = (int)par[P_MODE], method = (int)par[P_METHOD], rmethod = (int)par[P_RELAX_METHOD], cpu = par[P_CPU_CLOCK] != 0.0;
    int loc_iters = (int)par[P_LOC_ITERS], relax_every = (int)par[P_RELAX_EVERY], relax_iters = (int)par[P_RELAX_ITERS];
    long check_every = (long)par[P_CHECK_EVERY], max_fails = (long)par[P_MAX_FAILS], fails = 0, acc_since = 0;
    double r2 = r * r, t_start = now(cpu), ggtol = par[P_GLOB_GTOL], gftol = par[P_GLOB_FTOL];
    double pc[4] = { par[P_HOLE_E], par[P_HOLE_NEAR], par[P_MELT_E], par[P_MELT_HOLE] }, psum = 0.0;
    for (int q = 0; q < 4; q++) { if (!(pc[q] > 0.0)) pc[q] = 0.0; psum += pc[q]; }
    if (!(psum > 0.0)) { pc[2] = 1.0; psum = 1.0; }
    double acc_eps = par[P_ACC_EPS] * r2, e_stop = par[P_E_STOP] * r2, tol2 = par[P_PROBE_TOL] * r; tol2 *= tol2;
    double T0 = par[P_TEMP0], T1 = par[P_TEMP1] > 0.0 ? par[P_TEMP1] : par[P_TEMP0];
    double trel = par[P_TEMP_REL] > 0.0 ? par[P_TEMP_REL] : 0.0;
    long restart_after = (long)par[P_RESTART], last_best = 0;
    int stop = 0;

    relax_all(S, rmethod, (int)par[P_INIT_ITERS], ggtol, gftol);
    if (S->err) goto fail;
    stats[S_E0] = S->E / r2;
    double bestE = S->E; memcpy(best, S->X, sizeof(double) * 2 * n);
    rc = probes_init(S, bbox, par[P_HOLE_SPACING] > 0.05 ? par[P_HOLE_SPACING] : 0.05, (int)par[P_NHOLES]);
    if (rc) { S->err = rc; goto fail; }
    stats[S_NPROBE] = S->np;
    long tried = 0; double el = 0.0;
    for (;;) {
        if (!(bestE > e_stop)) { stop = 2; break; }
        if (max_moves > 0 && tried >= max_moves) { stop = 1; break; }
        if (seconds > 0.0 && (tried & 7) == 0) { el = now(cpu) - t_start; if (el >= seconds) { stop = 0; break; } }
        double prog = max_moves > 0 ? (double)tried / (double)max_moves : 0.0;
        if (seconds > 0.0 && el / seconds > prog) prog = el / seconds;
        double T = (T0 > 0.0 ? T0 * pow(T1 / T0, prog) : 0.0) + trel * bestE / r2;
        tried++;
        /* ---- choose the move and the movable set ---- */
        double u = rng_u(&G) * psum; int type = 0;
        while (type < 3 && u >= pc[type]) { u -= pc[type]; type++; }
        if (type != 2 && S->holes_dirty) holes_build(S);
        if (type != 2 && S->nholes == 0) type = 2;
        S->k = 0; S->ntouch = 0;
        int jump = -1; double hx = 0.0, hy = 0.0, amp = 0.0;
        if (type <= 1) {
            double ex = -log(1.0 - rng_u(&G)) * par[P_HOLE_EXP];
            int hi = ex >= (double)(S->nholes - 1) ? S->nholes - 1 : (int)ex;
            hx = S->hx[hi]; hy = S->hy[hi];
            if (par[P_HOLE_REFINE] != 0.0) hole_refine(S, &hx, &hy);
            if (type == 0) jump = pick_weighted(S, &G, par[P_WFLOOR]);
            else { jump = pick_near(S, &G, hx, hy, par[P_NEAR_R] * r); if (jump < 0) jump = rng_int(&G, n); }
            double Rr = rng_range(&G, par[P_RH_LO], par[P_RH_HI]) * r;
            add_disc(S, hx, hy, Rr); add_disc(S, S->X[2 * jump], S->X[2 * jump + 1], Rr); add_mov(S, jump);
        } else {
            double ox, oy;
            if (type == 2) { int i = pick_weighted(S, &G, par[P_WFLOOR]); ox = S->X[2 * i]; oy = S->X[2 * i + 1]; }
            else { int hi = rng_int(&G, S->nholes); ox = S->hx[hi]; oy = S->hy[hi]; }
            double Rr = rng_range(&G, par[P_RM_LO], par[P_RM_HI]) * r;
            add_disc(S, ox, oy, Rr);
            amp = rng_range(&G, par[P_AMP_LO], par[P_AMP_HI]) * r;
            if (S->k == 0) { stats[S_T0 + type] += 1.0; continue; }
        }
        /* canonical order of the movable set (independent of the cell-list history) */
        {
            int k = S->k, *mv = S->mov;
            for (int a = 1; a < k; a++) { int v = mv[a], c = a - 1; while (c >= 0 && mv[c] > v) { mv[c + 1] = mv[c]; c--; } mv[c + 1] = v; }
            for (int a = 0; a < k; a++) S->loc[mv[a]] = a;
        }
        stats[S_T0 + type] += 1.0; stats[S_SUMK] += S->k;
        /* ---- old energy, perturbation, relaxation, new energy ---- */
        double e0 = region_energy(S, 1);
        for (int a = 0; a < S->k; a++) {
            int i = S->mov[a];
            S->ysave[2 * a] = S->y[2 * a] = S->X[2 * i]; S->ysave[2 * a + 1] = S->y[2 * a + 1] = S->X[2 * i + 1];
        }
        if (type <= 1) { S->y[2 * S->loc[jump]] = hx; S->y[2 * S->loc[jump] + 1] = hy; }
        else for (int q = 0; q < 2 * S->k; q++) S->y[q] += amp * rng_normal(&G);
        minimise(S, method, loc_iters, par[P_LOC_GTOL], par[P_LOC_FTOL]);
        if (S->err) goto fail;
        double e1 = region_energy(S, 1), dE = e1 - e0;
        int accept = dE < -acc_eps;
        if (!accept && mode == 1 && T > 0.0) accept = rng_u(&G) < exp(-(dE > 0.0 ? dE : 0.0) / (T * r2));
        if (!accept && mode == 2) accept = dE < T * r2;
        if (accept) {
            S->E += dE;
            for (int a = 0; a < S->k; a++) S->e[S->mov[a]] = circle_energy(S, S->mov[a]);
            for (int a = 0; a < S->ntouch; a++) S->e[S->touch[a]] = circle_energy(S, S->touch[a]);
            for (int a = 0; a < S->k; a++) probes_sync_circle(S, S->mov[a], tol2);
            double mv2 = 0.0;
            for (int a = 0; a < S->k; a++) {
                double dx = S->X[2 * S->mov[a]] - S->ysave[2 * a], dy = S->X[2 * S->mov[a] + 1] - S->ysave[2 * a + 1];
                if (dx * dx + dy * dy > mv2) mv2 = dx * dx + dy * dy;
            }
            if (mv2 < 1e-6 * r2 && !(dE < -acc_eps)) { stats[S_NULL] += 1.0; fails++; }   /* relaxed back: nothing changed */
            else { stats[S_ACC] += 1.0; stats[S_A0 + type] += 1.0; fails = 0; acc_since++; }
        } else {
            for (int a = 0; a < S->k; a++) {
                int i = S->mov[a];
                S->X[2 * i] = S->ysave[2 * a]; S->X[2 * i + 1] = S->ysave[2 * a + 1];
                grid_move(S, i);
            }
            fails++;
        }
        for (int a = 0; a < S->k; a++) S->loc[S->mov[a]] = -1;
        for (int a = 0; a < S->ntouch; a++) S->flag[S->touch[a]] = 0;
        S->k = 0; S->ntouch = 0;
        if (check_every > 0 && tried % check_every == 0) {       /* self-check of the incremental bookkeeping */
            double Ef = full_energy(S, S->d), de = fabs(Ef - S->E) / r2, dm = 0.0;
            for (int i = 0; i < n; i++) { double a = fabs(S->d[i] - S->e[i]) / r2; if (a > dm) dm = a; }
            if (de > stats[S_CHK_E]) stats[S_CHK_E] = de;
            if (dm > stats[S_CHK_e]) stats[S_CHK_e] = dm;
            stats[S_NCHK] += 1.0;
        }
        if (relax_every > 0 && acc_since >= relax_every) {
            relax_all(S, rmethod, relax_iters, ggtol, gftol);
            if (S->err) goto fail;
            for (int i = 0; i < n; i++) probes_sync_circle(S, i, tol2);
            acc_since = 0; stats[S_SWEEPS] += 1.0;
        }
        if (accept && S->E < bestE - 1e-14 * r2) { bestE = S->E; memcpy(best, S->X, sizeof(double) * 2 * n); last_best = tried; }
        if (restart_after > 0 && tried - last_best >= restart_after) {     /* wandered off: back to the best state */
            last_best = tried;
            if (S->E > bestE) {
                memcpy(S->X, best, sizeof(double) * 2 * n);
                grid_rebuild(S);
                S->E = full_energy(S, S->e);
                for (int i = 0; i < n; i++) probes_sync_circle(S, i, tol2);
                acc_since = 0; stats[S_RESTARTS] += 1.0;
            }
        }
        if (mode == 0 && max_fails > 0 && fails > max_fails) { stop = 3; break; }
    }
    stats[S_ELAST] = S->E / r2; stats[S_EBEST] = bestE / r2;
    /* final: the best state, relaxed globally; kept only if it is not worse */
    memcpy(S->X, best, sizeof(double) * 2 * n);
    grid_rebuild(S);
    relax_all(S, rmethod, (int)par[P_FINAL_ITERS], ggtol, gftol);
    if (S->err) goto fail;
    if (S->E <= bestE) { bestE = S->E; memcpy(best, S->X, sizeof(double) * 2 * n); }
    else { memcpy(S->X, best, sizeof(double) * 2 * n); grid_rebuild(S); bestE = full_energy(S, NULL); }
    memcpy(X, best, sizeof(double) * 2 * n);
    stats[S_TRIED] = (double)tried; stats[S_EFINAL] = bestE / r2; stats[S_NFEV] = (double)S->nfev;
    stats[S_REBUILD] = (double)S->nrebuild; stats[S_NITER] = (double)S->niter; stats[S_STOP] = stop;
    stats[S_HOLEBUILDS] = (double)S->nholebuild; stats[S_SECONDS] = now(cpu) - t_start;
    free(best); state_free(S);
    return 0;
fail:
    rc = S->err ? S->err : -3;
    free(best); state_free(S);
    return rc;
}

/* Minimise the energy over the circles mov[0..k) (all circles if mov == NULL) with the rest frozen.
 * out[0] = energy of the terms that involve the movable circles, out[1] = total energy (units r^2),
 * out[2] = iterations, out[3] = function evaluations, out[4] = list rebuilds. */
int cp_relax(int n, double *X, double r, int nh, const double *A, const double *b, int nd, const double *C,
             const double *R, const double *bbox, const int *mov, int k, int maxiter, double gtol, double ftol,
             double skin, int method, int lbfgs_m, double *out)
{
    int rc = check_args(n, X, r, nh, A, b, nd, C, R, bbox);
    if (rc) return rc;
    if (!out || !isfinite(gtol) || !isfinite(ftol) || !isfinite(skin) || (mov && (k < 0 || k > n))) return -1;
    State S_, *S = &S_;
    rc = state_init(S, n, X, r, nh, A, b, nd, C, R, bbox, lbfgs_m, skin);
    if (rc) return rc;
    if (mov) {
        for (int a = 0; a < k; a++) {
            if (mov[a] < 0 || mov[a] >= n || S->loc[mov[a]] >= 0) { state_free(S); return -1; }
            add_mov(S, mov[a]);
        }
    } else
        for (int i = 0; i < n; i++) add_mov(S, i);
    for (int a = 0; a < S->k; a++) { S->y[2 * a] = S->X[2 * S->mov[a]]; S->y[2 * a + 1] = S->X[2 * S->mov[a] + 1]; }
    if (maxiter > 0) minimise(S, method, maxiter, gtol, ftol);
    if (S->err) { rc = S->err; state_free(S); return rc; }
    out[0] = region_energy(S, 0) / (r * r); out[1] = full_energy(S, NULL) / (r * r);
    out[2] = (double)S->niter; out[3] = (double)S->nfev; out[4] = (double)S->nrebuild;
    memcpy(X, S->X, sizeof(double) * 2 * (size_t)n);
    state_free(S);
    return 0;
}

/* Total energy (units r^2, each pair once) in *E; per-circle energies in e (n, may be NULL). */
int cp_energy(int n, const double *X, double r, int nh, const double *A, const double *b, int nd, const double *C,
              const double *R, const double *bbox, double *E, double *e)
{
    int rc = check_args(n, X, r, nh, A, b, nd, C, R, bbox);
    if (rc) return rc;
    if (!E) return -1;
    State S_, *S = &S_;
    rc = state_init(S, n, X, r, nh, A, b, nd, C, R, bbox, 1, 1.0);
    if (rc) return rc;
    *E = full_energy(S, e) / (r * r);
    if (e) for (int i = 0; i < n; i++) e[i] /= r * r;
    state_free(S);
    return 0;
}

/* The deepest holes: out (3 * maxholes) receives x, y, depth; returns their number or an error code. */
int cp_holes(int n, const double *X, double r, int nh, const double *A, const double *b, int nd, const double *C,
             const double *R, const double *bbox, double spacing, int refine, int maxholes, double *out)
{
    int rc = check_args(n, X, r, nh, A, b, nd, C, R, bbox);
    if (rc) return rc;
    if (!out || maxholes < 1 || !(spacing > 0.0)) return -1;
    State S_, *S = &S_;
    rc = state_init(S, n, X, r, nh, A, b, nd, C, R, bbox, 1, 1.0);
    if (rc) return rc;
    rc = probes_init(S, bbox, spacing > 0.05 ? spacing : 0.05, maxholes);
    if (rc) { state_free(S); return rc; }
    holes_build(S);
    int nhole = S->nholes;
    for (int h = 0; h < nhole; h++) {
        double x = S->hx[h], y = S->hy[h], ux, uy;
        if (refine) hole_refine(S, &x, &y);
        double dc = hole_value(S, x, y, 0.0, &ux, &uy) / r;
        out[3 * h] = x; out[3 * h + 1] = y; out[3 * h + 2] = refine ? dc : S->hdep[h];
    }
    state_free(S);
    return nhole;
}
