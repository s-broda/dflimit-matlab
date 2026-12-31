/* dfl_test_tree.c: the fast route of the formula along parabolas (dfl_det_tree.c: the transforms by merged blocks of regimes;
 * dfl_par_batch.c: Psi at sixteen arguments at a time; the values from the finished table in one loop) against the engine as
 * it was before (par_fast_set(0)), and the functions that take many laws (dfl_det_dist_each, dfl_det_quantile_each) against
 * the calls one by one; the checks of test/extensions/tree.jl of DFLimit.jl, and laws drawn at random.  No reference file.
 *   ./dfl_test_tree [number of random laws, 150] */
#include "dfl_par_int.h"
#include "dfl_det_tree.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int NC = 0, NF = 0; static double WORST = 0; static char ERR[2048];
static void sec(const char *s)
{
    static int n0 = 0, f0 = 0; static char last[200] = "";
    if (*last) printf("%-84s %5d checks, %d failed, largest %.2e\n", last, NC - n0, NF - f0, WORST);
    snprintf(last, sizeof last, "%s", s); n0 = NC; f0 = NF; WORST = 0; fflush(stdout);
}
static void chk(double d, double tol, const char *what) { NC++; if (!(d <= WORST)) WORST = d; if (!(d < tol)) { NF++; printf("FAIL %s: %.3g, tolerance %.1g\n", what, d, tol); } }
static void ok(int c, const char *what) { NC++; if (!c) { NF++; printf("FAIL %s (%s)\n", what, ERR); } }

typedef struct { char kind; int p; double lam[2]; int nl, first; double gls; } dspec;
static void mk(const dspec *s, dfl_design *D)
{
    dfl_design T;
    if (s->kind == 'T') dfl_design_trend(s->p, &T, ERR, sizeof ERR); else dfl_design_perron(s->kind, s->nl, s->lam, &T, ERR, sizeof ERR);
    if (s->first) { dfl_design_detrend_first(&T, D, ERR, sizeof ERR); dfl_design_free(&T); } else *D = T;
}
static void onepr(double r, double *out, void *ctx) { (void) ctx; out[0] = 1 + r; }
#define BMAX 420
typedef struct { dfl_vol v; double b[BMAX], om[BMAX]; } path;
static void treepath(path *P, int B)
{
    P->v.nreg = B; P->v.breaks = P->b; P->v.omega = P->om; P->v.c = NULL;
    for (int k = 1; k <= B; k++) { P->om[k - 1] = exp(1.3 * sin(1.7 * k) + 0.6 * cos(0.37 * k * k)); if (k < B) P->b[k - 1] = (double) k / B; }
}
/* the largest relative differences of D_V and of the coefficients, merged blocks against the two sweeps, over z */
static void treediff(const char *what, const dfl_design *D, const path *P, double c, int start, double gls, const double *creg, double tol)
{
    static const double zs[7] = {1e-2, 0.4, 1.5, 3, 7, 15, 30}; double cr[BMAX], a = 0, b = 0; int B = P->v.nreg;
    for (int i = 0; i < B; i++) cr[i] = creg ? creg[i] : c;
    det_vmodel *M = det_step_model(D, &P->v, cr, start, gls, ERR, sizeof ERR), *N = NULL;
    if (!M || det_tree_model(D, &P->v, cr, start, 0.0, gls, &N, ERR, sizeof ERR) || !N) { ok(0, what); if (M) det_vol_release(M); return; }
    det_tree *T = det_tree_new(N, tol); det_twork W; det_swork S;
    if (!T || det_twork_init(&W, T) || det_swork_init(&S, M)) { ok(0, what); return; }
    for (int l = 0; l < 7; l++) W.tau[l] = zs[l] * zs[l];
    ok(!det_tree_eval(&W, T, 7), what);
    int r = M->r; ok(r == W.r && r <= 64, "the number of roots"); if (r > 64) return;
    for (int l = 0; l < 7; l++) {
        cdouble ld, mu[64], C[65]; ok(!det_step_parts(&S, CPX(0, zs[l] * zs[l]), &ld, mu), what);
        for (int m = 0; m <= r; m++) C[m] = CPX(m == 0, 0);
        for (int k = 0; k < r; k++) for (int m = k + 1; m >= 1; m--) C[m] = csub(C[m], cmul(mu[k], C[m - 1]));
        a = fmax(a, cabs(csub(cexp(csub(CPX(W.lD.re[l], W.lD.im[l]), ld)), CPX(1, 0))));
        for (int m = 0; m <= r; m++) b = fmax(b, cabs(csub(W.C[(r + 1) * l + m], C[m])) / cabs(C[m]));
    }
    chk(a, 1e-10, what); chk(b, 1e-10, what);
    det_swork_free(&S); det_twork_free(&W); det_tree_free(T); det_vol_release(M); det_vol_release(N);
}
static int both(int fast, const dfl_design *D, int n, const double *x, double c, const dfl_det_opts *o, double *F, double *f)
{
    par_fast_set(fast); dfl_det_empty_caches();
    int rc = dfl_det_dist(2, D, n, x, c, o, F, ERR, sizeof ERR) || dfl_det_dist(1, D, n, x, c, o, f, ERR, sizeof ERR);
    par_fast_set(-1); dfl_det_empty_caches();
    return rc;
}
static double maxdiff(int n, const double *a, const double *b)
{
    double m = 0;
    for (int i = 0; i < n; i++) { if (a[i] == b[i] || (isnan(a[i]) && isnan(b[i]))) continue; double d = fabs(a[i] - b[i]); if (!(d <= m)) m = d; }
    return m;
}
/* new against old, F within tF and f within tf max(1, f) */
static void oldnew(const char *what, const dfl_design *D, int n, const double *x, double c, const dfl_det_opts *o, double tF, double tf)
{
    double *F = malloc(4 * n * sizeof(double)), *f = F + n, *F0 = f + n, *f0 = F0 + n; char w[400];
    int r1 = both(-1, D, n, x, c, o, F, f), r0 = both(0, D, n, x, c, o, F0, f0);
    ok(r1 == r0, what);
    if (!r1 && !r0) {
        snprintf(w, sizeof w, "F, %s", what); chk(maxdiff(n, F, F0), tF, w);
        for (int i = 0; i < n; i++) if (fabs(f0[i]) > 1 && isfinite(f0[i])) { f[i] /= fabs(f0[i]); f0[i] /= fabs(f0[i]); }
        snprintf(w, sizeof w, "f, %s", what); chk(maxdiff(n, f, f0), tf, w);
    }
    free(F);
}
static unsigned long long RS = 88172645463325252ULL;
static double rnd(void) { RS ^= RS << 13; RS ^= RS >> 7; RS ^= RS << 17; return (double) (RS >> 11) / 9007199254740992.0; }
typedef struct { const dfl_design *D; const path *P; const double *x; double *u; } tctx;
static void tbody(int i, void *v)
{
    tctx *t = v; char e[512]; dfl_det_opts o; dfl_det_defaults(&o); o.vol = &t->P[i].v;
    if (dfl_det_dist(2, t->D, 1, &t->x[i], 0, &o, &t->u[i], e, sizeof e)) t->u[i] = NAN;
}
static path P[13];

/* the same law at the same argument: the same bits from empty caches, in any order, after other values, on any number of threads
 * (public functions only, so that the check can be built against any version of the engine) */
#include "test/history_check.h"
#include "test/infinite_check.h"
static void history(void) { int n; ok(history_check(&n, stdout) == 0, "a value depends on the calls before it"); NC += n; }
int main(int argc, char **argv)
{
    dfl_set_shortcuts(0);                            /* (the routes of the method are compared: dfl_test_short.c has the shortcuts) */
    int nrand = argc > 1 ? atoi(argv[1]) : 150; char w[300]; dfl_design D;
    ok(par_fast_get() == PAR_FAST_ALL, "the fast route is the default");
    sec("merged blocks: the transform against the two sweeps");
    {
        static const struct { dspec d; double c; int st; } K[10] = {{{'T', 0, {0}, 0, 0, 0}, 0, 0}, {{'T', 1, {0}, 0, 0, 0}, 0, 0}, {{'T', 3, {0}, 0, 0, 0}, -4, 0}, {{'C', 0, {0.4871}, 1, 0, 0}, 0, 0},
            {{'C', 0, {1.0 / 3}, 1, 0, 0}, -10, 0}, {{'B', 0, {0.4871}, 1, 1, 0}, 0, 0}, {{'B', 0, {0.4871}, 1, 0, -17.85}, 0, 0}, {{'T', 1, {0}, 0, 0, 0}, -5, DFL_START_STAT},
            {{'C', 0, {0.4871}, 1, 0, 0}, -8, DFL_START_STAT}, {{'T', 1, {0}, 0, 0, 0}, -200, 0}};
        static const int BB[3] = {6, 55, 400};
        for (int b = 0; b < 3; b++) for (int k = 0; k < 10; k++) {
            mk(&K[k].d, &D); treepath(&P[0], BB[b]); snprintf(w, sizeof w, "case %d, %d regimes", k, BB[b]);
            treediff(w, &D, &P[0], K[k].c, K[k].st, K[k].d.gls != 0 ? K[k].d.gls : NAN, NULL, 1e-13); dfl_design_free(&D);
        }
        dspec s = {'C', 0, {0.4871}, 1, 0, 0}; double cr[18]; for (int i = 0; i < 18; i++) cr[i] = i % 3 == 0 ? -3 : i % 3 == 1 ? 0 : -10;
        mk(&s, &D); treepath(&P[0], 18); treediff("a c by regime", &D, &P[0], 0, 0, NAN, cr, 1e-13); dfl_design_free(&D);
        dfl_design_trend(1, &D, ERR, sizeof ERR); treepath(&P[0], 55); treediff("beyond the |t| the tree was built for", &D, &P[0], 0, 0, NAN, NULL, 1e-1); dfl_design_free(&D);
    }
    sec("a path of variances: the values, new against old");
    {
        static const struct { dspec d; double x; } K[4] = {{{'T', 1, {0}, 0, 0, 0}, -3.8}, {{'C', 0, {0.4871}, 1, 0, 0}, -5}, {{'B', 0, {0.4871}, 1, 0, -17.85}, -4}, {{'B', 0, {0.4871}, 1, 1, 0}, -4.3}};
        static const struct { int B; double c, c0; } R[5] = {{9, 0, 0}, {300, 0, 0}, {300, -10, 0}, {300, -10, -10}, {300, -5, 4}};
        for (int k = 0; k < 4; k++) for (int j = 0; j < 5; j++) {
            mk(&K[k].d, &D); treepath(&P[0], R[j].B); dfl_det_opts o; dfl_det_defaults(&o); o.vol = &P[0].v; o.c0 = R[j].c0; if (K[k].d.gls != 0) o.gls = K[k].d.gls;
            double x[9]; for (int i = 0; i < 9; i++) x[i] = K[k].x - 3 + 7 * i / 8.0;
            snprintf(w, sizeof w, "design %d, %d regimes, c %g, c0 %g", k, R[j].B, R[j].c, R[j].c0); oldnew(w, &D, 9, x, R[j].c, &o, 1e-11, 1e-10); dfl_design_free(&D);
        }
    }
    sec("one and three regimes, every start: the values, new against old");
    {
        static const dspec K[5] = {{'T', -1, {0}, 0, 0, 0}, {'T', 1, {0}, 0, 0, 0}, {'T', 1, {0}, 0, 0, -13.5}, {'C', 0, {0.3}, 1, 0, 0}, {'B', 0, {0.4}, 1, 1, 0}};
        static const struct { double c, c0; int st; double g0; } R[6] = {{0, 0, 0, 0}, {-10, 0, 0, 0}, {-10, -10, 0, 0}, {-10, 0, DFL_START_STAT, 0}, {-5, 0, DFL_START_FIXED, 1.5}, {-5, -4, DFL_START_FIXED, 0.7}};
        double x[62], b3[2] = {0.3, 0.7}, o3[3] = {1, 2, 0.5}; dfl_vol V = {3, b3, o3, NULL}; for (int i = 0; i < 60; i++) x[i] = -8 + 11.0 * i / 59;
        x[60] = 0; x[61] = 1e-3;
        for (int k = 0; k < 5; k++) for (int v = 0; v < 2; v++) for (int j = 0; j < 6; j++) {
            if (R[j].st == DFL_START_FIXED && K[k].gls != 0) continue;
            mk(&K[k], &D); dfl_det_opts o; dfl_det_defaults(&o); o.c0 = R[j].c0; o.start = R[j].st; o.gamma0 = R[j].g0; if (K[k].gls != 0) o.gls = K[k].gls; o.vol = v ? &V : NULL;
            snprintf(w, sizeof w, "design %d, %d regimes, c %g, c0 %g, start %d", k, v ? 3 : 1, R[j].c, R[j].c0, R[j].st);
            oldnew(w, &D, 62, x, R[j].c, &o, R[j].st == DFL_START_FIXED ? 1e-11 : 1e-12, 1e-9); dfl_design_free(&D);
        }
    }
    sec("batches with a large fixed start against one argument at a time");
    {
        /* (the start's own phase turns the panels' phase positive, and may reach Filon's range on the first panel) */
        static const struct { int d; double c, g0, gls; } K[5] = {{0, -5, 2.36, -13.5}, {0, -5, 2.43, -13.5}, {0, -5, 2.5, -13.5}, {1, -5, 4, 0}, {2, -4, 5, 0}};
        double L[80], l3 = 0.3; for (int i = 0; i < 80; i++) L[i] = -20 + 34.0 * i / 79;
        for (int k = 0; k < 5; k++) {
            int rc = K[k].d == 0 ? dfl_design_fdesign(onepr, NULL, 1, 0, NULL, 0, 0, 0, &D, ERR, sizeof ERR) : K[k].d == 1 ? dfl_design_trend(1, &D, ERR, sizeof ERR) : dfl_design_perron('C', 1, &l3, &D, ERR, sizeof ERR);
            par_args_t a = {0, DFL_START_FIXED, 0, NAN, NULL}; a.gamma0 = K[k].g0; if (K[k].gls != 0) a.gls = K[k].gls;
            par_law *Q; if (rc || par_law_build(&D, K[k].c, &a, &Q, ERR, sizeof ERR)) { ok(0, "a large fixed start"); continue; }
            for (int sg = 1; sg >= -1; sg -= 2) {
                cdouble v[80], d[80], v1, d1; double m = 0; int none = par_psibatch(Q, 80, L, sg, v, d); ok(!none, "the batches apply"); if (none) continue;
                for (int i = 0; i < 80; i++) { par_psid(Q, L[i], sg, &v1, &d1); double e = cabs(csub(v1, v[i])); if (!(e <= m)) m = e; }
                snprintf(w, sizeof w, "Psi, case %d, side %d", k, sg); chk(m, 1e-7, w);                /* (the scatter of psid itself is up to 2e-9) */
            }
            par_law_free(Q); dfl_design_free(&D);
        }
    }
    sec("laws at random: the values, new against old");
    for (int k = 0; k < nrand; k++) {
        dspec s = {'T', 0, {0}, 0, 0, 0}; int d = (int) (6 * rnd()); double x[40];
        if (d < 3) { s.p = d - 1; if (rnd() < 0.2) s.p += 2; }
        else { s.kind = "ABC"[d - 3]; s.nl = rnd() < 0.25 ? 2 : 1; s.lam[0] = 0.15 + 0.3 * rnd(); s.lam[1] = 0.55 + 0.3 * rnd(); }
        int st = (int) (3 * rnd()); if (d != 0 && st != DFL_START_FIXED && rnd() < 0.2) s.gls = -7 - 15 * rnd(); else if (d > 2 && rnd() < 0.3) s.first = 1;
        double c = -40 * rnd() * rnd(); if (rnd() < 0.2) c = 0; if (st == DFL_START_STAT && c > -0.5) c = -3;
        dfl_det_opts o; dfl_det_defaults(&o); o.start = st; if (st == DFL_START_FIXED) o.gamma0 = 3 * rnd(); if (s.gls != 0) o.gls = s.gls;
        double u = rnd(); o.c0 = u < 0.5 ? 0 : u < 0.75 ? c : 8 * rnd() - 6;
        int B = 1; u = rnd(); if (u > 0.5) B = 2 + (int) ((u < 0.75 ? 4 : 60) * rnd()); if (st == DFL_START_FIXED && B > 6) B = 3;
        if (B > 1) { treepath(&P[0], B); o.vol = &P[0].v; }
        mk(&s, &D); for (int i = 0; i < 40; i++) x[i] = -9 + 12.0 * i / 39 + 0.05 * rnd();
        snprintf(w, sizeof w, "%c%d%s %.3f %.3f, gls %.3f, c %.4f, c0 %.4f, start %d, g0 %.4f, %d regimes", s.kind, s.kind == 'T' ? s.p : s.nl, s.first ? " first" : "", s.lam[0], s.lam[1], s.gls, c, o.c0, st, o.gamma0, B);
        oldnew(w, &D, 40, x, c, &o, 1e-10, 1e-9); dfl_design_free(&D);
    }
    sec("a fixed start far out keeps the route before, and its guard");
    {
        /* (no deterministic terms, gamma0 = 6: F by an independent computation with 400 bits, no engine code.  The formula is off there by
         * 2e-7 to 1e-5 on every route; the guard hands the values to the old engine, with its warning, and must go on doing so) */
        static const double c[3] = {-60, -80, -100}, x[3][3] = {{-34.3, -33.3, -32.3}, {-39.5, -38.5, -37.5}, {-44.05, -43.01, -42.0}},
            R[3][3] = {{0.02677342037011264, 0.51628331345873472, 0.98087593796395487}, {0.021446321643389113, 0.47929186733769198, 0.97573591457374051},
                       {0.020371433455648488, 0.50361616145937053, 0.97996650774943216}};
        dfl_det_opts o; dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 6; double F[3];
        dfl_design_trend(-1, &D, ERR, sizeof ERR);
        for (int k = 0; k < 3; k++) {
            dfl_det_empty_caches(); dfl_det_warning_clear();
            ok(!dfl_det_dist(2, &D, 3, x[k], c[k], &o, F, ERR, sizeof ERR), "the values");
            ok(dfl_det_warning() != NULL && dfl_det_par_handed(&D, c[k], &o) == 3, "the guard trips, with its warning");
            chk(maxdiff(3, F, R[k]), 1e-10, "F, gamma0 = 6, against the independent values");
        }
        dfl_design_free(&D); dfl_det_empty_caches();
    }
    sec("quantiles: F(q) = p whatever the starting point and the tolerance");
    {
        dfl_design T; double l = 0.6, b = 0.35, om[2] = {3, 1}, cr[2] = {-5, -10}, q, F; dfl_vol V = {2, &b, om, cr};
        dfl_design_perron('C', 1, &l, &T, ERR, sizeof ERR); dfl_design_weight_first(&T, &D, ERR, sizeof ERR); dfl_design_free(&T);
        dfl_det_opts o; dfl_det_defaults(&o); o.start = DFL_START_STAT; o.gls = -15; o.vol = &V;
        for (int i = 0; i < 40; i++) {
            double p = i % 2 ? 0.05 : 0.95, tol = i % 4 < 2 ? 1e-9 : 1e-11; ok(!dfl_det_quantile(&D, 1, &p, -5, -6 + 0.2 * i, tol, &o, &q, ERR, sizeof ERR), "a quantile");
            ok(!dfl_det_dist(2, &D, 1, &q, -5, &o, &F, ERR, sizeof ERR), "F at it"); chk(fabs(F - p), 1e-12, "F(q) - p");
        }
        dfl_design_free(&D);
    }
    sec("an argument of a batch gets the bits it gets alone, and psid's value");
    for (int k = 0; k < 8; k++) {
        double l = 0.4, br[2] = {0.3, 0.55}, om[3] = {1, 2, 1.3}; dfl_vol V = {3, br, om, NULL}; par_law *Q;
        if (k % 4 == 3) dfl_design_perron('C', 1, &l, &D, ERR, sizeof ERR); else dfl_design_trend(k % 4 - 1, &D, ERR, sizeof ERR);
        par_args_t A = {k & 1 ? -3 : 0, k == 5 ? DFL_START_FIXED : DFL_START_ZERO, k == 5 ? 2 : 0, NAN, k >= 6 ? &V : NULL}; double c = k < 2 ? 0 : -10.0 * k + 10, alone = 0, ps = 0;
        if (par_law_build(&D, c, &A, &Q, ERR, sizeof ERR)) { ok(0, "a law"); dfl_design_free(&D); continue; }
        for (double L0 = -24; L0 < 34; L0 += 1.3) {
            static const int size[5] = {1, 2, 15, 16, 17}; double L[17]; cdouble v[17], d[17], w[17], e[17], v1, d1;
            for (int i = 0; i < 17; i++) { L[i] = L0 + 0.3 * i; par_psibatch(Q, 1, &L[i], 1, &v[i], &d[i]); }
            for (int m = 0; m < 5; m++) for (int f = 0; f + size[m] <= 17; f++) {   /* (batches that are not full, and one too many) */
                if (par_psibatch(Q, size[m], L + f, 1, w, e)) { ok(0, "a batch"); continue; }
                for (int i = 0; i < size[m]; i++) if (memcmp(&w[i], &v[f + i], sizeof v1) || memcmp(&e[i], &d[f + i], sizeof d1)) alone++;
            }
            for (int i = 0; i < 17; i++) {
                par_psid(Q, L[i], 1, &v1, &d1); ps = fmax(ps, fmax(cabs(csub(v1, v[i])), cabs(csub(d1, d[i]))));
            }
        }
        chk(alone, 0.5, "arguments with other bits than alone"); chk(ps, k == 5 ? 1e-8 : 1e-11, "a batch against psid");
        par_law_free(Q); dfl_design_free(&D);
    }
    sec("a value does not depend on what was computed before (bit for bit)");
    history();
    { int n; ok(infinite_check(&n, stdout) == 0, "a quantile is wrong where the density is infinite"); NC += n; }
    sec("the results do not depend on the threads (bit for bit)");
    {
        double x[300], F[4][300], q[2], p = 0.05; for (int i = 0; i < 300; i++) x[i] = -8 + 11.0 * i / 299;
        dspec s = {'C', 0, {0.3}, 1, 0, 0}; mk(&s, &D); treepath(&P[0], 40); int nw = dfl_nworkers();
        for (int j = 0; j < 3; j++) {
            dfl_det_opts o; dfl_det_defaults(&o); if (j == 1) o.vol = &P[0].v; if (j == 2) { o.start = DFL_START_FIXED; o.gamma0 = 2; }
            for (int t = 0; t < 2; t++) { dfl_set_nworkers(t ? 4 : 1); ok(!both(-1, &D, 300, x, -6, &o, F[2 * t], F[2 * t + 1]), "threads"); ok(!dfl_det_quantile(&D, 1, &p, -6, NAN, NAN, &o, &q[t], ERR, sizeof ERR), "threads"); }
            chk(maxdiff(300, F[0], F[2]), 1e-300, "F, 1 and 4 threads"); chk(maxdiff(300, F[1], F[3]), 1e-300, "f, 1 and 4 threads"); chk(fabs(q[0] - q[1]), 1e-300, "a quantile, 1 and 4 threads");
        }
        dfl_set_nworkers(nw); dfl_design_free(&D);
    }
    sec("many laws in one call against one at a time (bit for bit)");
    {
        int nw = dfl_nworkers(); dfl_set_nworkers(4);
        dfl_design T0; dfl_design_trend(1, &D, ERR, sizeof ERR); dfl_design_trend(0, &T0, ERR, sizeof ERR);
        const dfl_design *Ds[13]; double x[13], v[13], u[13], c[13] = {0}, p[13], q[13]; dfl_det_opts o[13];
        for (int i = 0; i < 12; i++) { treepath(&P[i], 90 + i); Ds[i] = &D; x[i] = -4 + 2.5 * i / 11; p[i] = 0.05; dfl_det_defaults(&o[i]); o[i].vol = &P[i].v; }
        for (int i = 0; i < 12; i++) {
            dfl_det_empty_caches(); ok(!dfl_det_dist(2, &D, 1, &x[i], 0, &o[i], &v[i], ERR, sizeof ERR), "one at a time");
            dfl_det_empty_caches(); ok(!dfl_det_quantile(&D, 1, &p[i], 0, NAN, NAN, &o[i], &q[i], ERR, sizeof ERR), "one at a time");
        }
        dfl_det_empty_caches();
        ok(!dfl_det_dist_each(2, 12, Ds, x, c, o, u, ERR, sizeof ERR) && !memcmp(u, v, 12 * sizeof(double)), "12 paths"); ok(par_cache_size() == 0, "more laws than the cache holds do not enter it");
        ok(!dfl_det_quantile_each(12, Ds, p, c, o, u, ERR, sizeof ERR) && !memcmp(u, q, 12 * sizeof(double)), "12 quantiles");
        ok(!dfl_det_dist_each(2, 3, Ds, x, c, o, u, ERR, sizeof ERR) && !memcmp(u, v, 3 * sizeof(double)) && par_cache_size() == 3, "3 paths, kept");
        ok(!dfl_det_dist_each(2, 3, Ds, x, c, o, u, ERR, sizeof ERR) && !memcmp(u, v, 3 * sizeof(double)), "3 paths, from the cache");
        dfl_det_empty_caches(); tctx t = {&D, P, x, u}; dfl_parfor(12, tbody, &t); ok(!memcmp(u, v, 12 * sizeof(double)), "a caller's own threads, each a new law");
        Ds[0] = &T0; x[0] = -2; x[1] = -3; x[2] = -3.5;
        for (int i = 0; i < 3; i++) dfl_det_dist(1, Ds[i], 1, &x[i], 0, NULL, &v[i], ERR, sizeof ERR);
        dfl_det_empty_caches(); ok(!dfl_det_dist_each(1, 3, Ds, x, c, NULL, u, ERR, sizeof ERR) && !memcmp(u, v, 3 * sizeof(double)) && par_cache_size() == 2, "equal laws together, the density, no options");
        ok(dfl_det_dist_each(3, 1, Ds, x, c, NULL, u, ERR, sizeof ERR) && strstr(ERR, "kind"), "a wrong kind");
        p[1] = 1.5; ok(dfl_det_quantile_each(3, Ds, p, c, NULL, u, ERR, sizeof ERR) && strstr(ERR, "law 2 of 3"), "p outside (0, 1)");
        c[2] = 50; ok(dfl_det_dist_each(2, 3, Ds, x, c, NULL, u, ERR, sizeof ERR) && strstr(ERR, "law 3 of 3"), "c out of range"); c[2] = 0;
        for (int i = 0; i < 3; i++) dfl_det_defaults(&o[i]);
        o[1].rho = 0.5; ok(dfl_det_dist_each(2, 3, Ds, x, c, o, u, ERR, sizeof ERR) && strstr(ERR, "rho"), "rho");
        ok(!dfl_det_dist_each(2, 0, Ds, x, c, NULL, u, ERR, sizeof ERR), "no laws");
        dfl_design_free(&D); dfl_design_free(&T0); dfl_set_nworkers(nw);
    }
    sec("");
    dfl_det_empty_caches();
    printf("%d checks, %d failed\n", NC, NF);
    return NF > 0;
}
