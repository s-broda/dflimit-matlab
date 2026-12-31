/* par_timing.c: the t-ratio's distribution function by the formula along parabolas (dfl_par.c) from scratch, for the cases
 * of dev/parabola/thousand2.jl and dev/parabola_src/speed4.jl of DFLimit.jl: one value from scratch (at the 5% quantile;
 * the caches emptied: dfl_det_empty_caches, which empties the laws and the prepared designs, and the classical engine's
 * layouts), 1,000 values from scratch (900 on a uniform grid over the central 99.9% of the law, 50 in each tail out to
 * probability 1e-6), and a loop of 1,000 scalar calls with the law cached; the public function of a design (the router,
 * dfl_engine_dist_ext).  Minima of 3 (one value) and of 2 (the others), after a warm-up of each case.
 *   cc -std=c11 -O2 -I. test/par_timing.c <the engine's objects> -lm -lpthread -o par_timing && ./par_timing <workers>
 * Prints one line per case, the times in ms.  The shortcuts are switched off (dfl_set_shortcuts), so that every value
 * comes from the formula.
 *
 *   ./par_timing <workers> open [k]   the paths of the four fixes after the turning side (see openbench).
 *   ./par_timing <workers> nohand [k] the laws of the fixes so that nothing is handed to the old engines (see nohbench).
 *   ./par_timing <workers> turn [k]   the turning side (and six monotone cases as a guard): thirteen laws with c0 != 0, timed as
 * DFLimit.jl times them, on the law itself as there (par_law_build, par_values: P.parab2, P.pcdf): one value from
 * scratch (the 5% point + 0.1 for c0 > 0, the 97.5% point + 0.1 for c0 < 0; the caches emptied), a further value (the mean
 * of 50 values x1 (1 + 0.002 k) on the filled table), 181 values from scratch (the 1e-4 to 1 - 1e-4 points) and 1,000 values
 * from scratch (the grid of thousand2.jl); each after a warm-up, minima of 3.  Case k alone (from 0), or all; one line per
 * case: "TURN k ms us ms ms checksum name", so that a script can run the builds of two engines case by case.
 *   ./par_timing <workers> shift [k]  a normal component by the shift of the argument (dfl_det_dist with rho, method auto):
 * the twelve laws of DFLimit.jl's timing of the route (dev/companion/s9_time.jl of its branch companion-route): F at
 * x = -1.2 from empty caches (the minimum of 3 after a warm-up of the law), and a further value at x = -0.4 on the cached
 * law (the mean of 200 calls, the minimum of 5 such blocks); one line per law: "SHIFT k ms us F name". */
#include "../dflimit.h"
#include "../dfl_par_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void scratch(void) { dfl_det_empty_caches(); dfl_batch_empty_cache(); }
typedef struct { const char *name; int dkind; int p; char pm; int q; double lam[2]; double c, c0; int start; double g0, gls; int vol; } tcase;
static double vb1[1] = {0.3}, vo1[2] = {1.0, 3.0}, vb200[199], vo200[200];
static int cdf(const tcase *T, const dfl_design *D, int n, const double *x, double *out, char *err)
{
    dfl_spec S = {D, 0, T->start, T->g0, T->gls};
    dfl_vol v1 = {2, vb1, vo1, NULL}, v200 = {200, vb200, vo200, NULL};
    return dfl_engine_dist_ext(2, n, x, &S, T->c, T->c0, 0, 0, 0, T->vol == 1 ? &v1 : T->vol == 2 ? &v200 : NULL, 1.0, out, err, 1024);
}
static int icdf(const tcase *T, const dfl_design *D, int n, const double *p, double *q, char *err)
{
    dfl_spec S = {D, 0, T->start, T->g0, T->gls};
    dfl_vol v1 = {2, vb1, vo1, NULL}, v200 = {200, vb200, vo200, NULL};
    return dfl_engine_icdf_ext(n, p, &S, T->c, T->c0, 0, 0, NAN, T->vol == 1 ? &v1 : T->vol == 2 ? &v200 : NULL, 1.0, q, err, 1024);
}
/* ---- the turning side ---- */
typedef struct { const char *name; int dkind, p; char pm; double lam; double c, c0; int start; double g0, gls; int vol; double pfirst; } bcase;
static double vb3[2] = {0.2, 0.7}, vo3[3] = {1.0, 0.4, 2.5};
static int bbuild(const bcase *B, const dfl_design *D, par_law **Q, char *err)
{
    dfl_vol v3 = {3, vb3, vo3, NULL};
    par_args_t a = {B->c0, B->start, B->g0, B->gls, B->vol ? &v3 : NULL};
    return par_law_build(D, B->c, &a, Q, err, 1024);
}
static int turnbench(int nw, int only)
{
    bcase C[] = {
        {"intercept, c = 0, c0 = 1.2", 0, 0, 0, 0, 0.0, 1.2, 0, 0, NAN, 0, 0.05},
        {"linear trend, c = -11, c0 = 3.3", 0, 1, 0, 0, -11.0, 3.3, 0, 0, NAN, 0, 0.05},
        {"no det, c = -2, c0 = 8", 0, -1, 0, 0, -2.0, 8.0, 0, 0, NAN, 0, 0.05},
        {"intercept, c = -35, c0 = 6", 0, 0, 0, 0, -35.0, 6.0, 0, 0, NAN, 0, 0.05},
        {"cubic trend, c = -7, c0 = 0.8", 0, 3, 0, 0, -7.0, 0.8, 0, 0, NAN, 0, 0.05},
        {"level break 0.62, c = -3, c0 = 2.7", 1, 0, 'A', 0.62, -3.0, 2.7, 0, 0, NAN, 0, 0.05},
        {"trend GLS -13.5, c = -13.5, c0 = 1.6", 0, 1, 0, 0, -13.5, 1.6, 0, 0, -13.5, 0, 0.05},
        {"intercept, stat, c = -6, c0 = 4", 0, 0, 0, 0, -6.0, 4.0, DFL_START_STAT, 0, NAN, 0, 0.05},
        {"intercept, fixed 0.6, c = -8, c0 = 2.4", 0, 0, 0, 0, -8.0, 2.4, DFL_START_FIXED, 0.6, NAN, 0, 0.05},
        {"trend, 3 regimes, c = -9, c0 = 1.1", 0, 1, 0, 0, -9.0, 1.1, 0, 0, NAN, 1, 0.05},
        {"intercept, c = c0 = -7 (upper)", 0, 0, 0, 0, -7.0, -7.0, 0, 0, NAN, 0, 0.975},
        {"trend, c = -2, c0 = -15 (upper)", 0, 1, 0, 0, -2.0, -15.0, 0, 0, NAN, 0, 0.975},
        {"DU, c = -7, c0 = 2", 0, 0, 0, 0, -7.0, 2.0, 0, 0, NAN, 0, 0.05},
        {"(mono) no det, c = 0", 0, -1, 0, 0, 0.0, 0.0, 0, 0, NAN, 0, 0.05},
        {"(mono) intercept, c = 0", 0, 0, 0, 0, 0.0, 0.0, 0, 0, NAN, 0, 0.05},
        {"(mono) linear trend, c = -10", 0, 1, 0, 0, -10.0, 0.0, 0, 0, NAN, 0, 0.05},
        {"(mono) linear trend, c = -80", 0, 1, 0, 0, -80.0, 0.0, 0, 0, NAN, 0, 0.05},
        {"(mono) intercept, fixed 1, c = -10", 0, 0, 0, 0, -10.0, 0.0, DFL_START_FIXED, 1.0, NAN, 0, 0.05},
        {"(mono) intercept, c = 0, c0 = -2", 0, 0, 0, 0, 0.0, -2.0, 0, 0, NAN, 0, 0.05},
    };
    int nc = sizeof C / sizeof C[0]; char err[1024];
    double *xs = malloc(181 * sizeof(double)), *g = malloc(1000 * sizeof(double)), *out = malloc(1000 * sizeof(double));
    for (int k = 0; k < nc; k++) {
        if (only >= 0 && k != only) continue;
        bcase *B = &C[k]; dfl_design D; par_law *Q;
        if (B->dkind == 0) dfl_design_trend(B->p, &D, err, sizeof err); else dfl_design_perron(B->pm, 1, &B->lam, &D, err, sizeof err);
        /* the arguments (from this engine's quantiles) */
        if (bbuild(B, &D, &Q, err)) { printf("TURN %d ERROR %s\n", k, err); continue; }
        double qq[7], ps[7] = {B->pfirst, 1e-4, 1 - 1e-4, 1e-6, 5e-4, 1 - 5e-4, 1 - 1e-6};
        for (int i = 0; i < 7; i++) if (par_quantile1(Q, ps[i], -1.5, 1e-11, &qq[i], err, sizeof err)) { printf("TURN %d ERROR %s\n", k, err); break; }
        par_law_free(Q);
        double x1 = qq[0] + 0.1, nb50[50];
        for (int i = 0; i < 181; i++) xs[i] = qq[1] + (qq[2] - qq[1]) * i / 180.0;
        int m = 0;
        for (int i = 0; i < 50; i++) g[m++] = qq[3] + (qq[4] - qq[3]) * i / 50.0;
        for (int i = 0; i < 900; i++) g[m++] = qq[4] + (qq[5] - qq[4]) * i / 899.0;
        for (int i = 1; i <= 50; i++) g[m++] = qq[5] + (qq[6] - qq[5]) * i / 50.0;
        for (int i = 0; i < 50; i++) nb50[i] = x1 * (1 + 0.002 * (i + 1));
        double t1 = 1e9, tf = 1e9, t181 = 1e9, t1000 = 1e9, v, ck = 0;
        /* one value from scratch */
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err); t = dfl_wtime() - t;
            par_law_free(Q); if (r > 0 && t < t1) t1 = t;
        }
        ck += v;
        /* a further value: the mean of 50 on the filled table */
        scratch(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err);
        for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err);
        for (int r = 0; r < 3; r++) {
            double t = dfl_wtime(); for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err); t = (dfl_wtime() - t) / 50;
            if (t < tf) tf = t;
        }
        par_law_free(Q); ck += v;
        /* 181 and 1,000 values from scratch */
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime(); bbuild(B, &D, &Q, err); par_values(Q, 2, 181, xs, out, err, sizeof err); t = dfl_wtime() - t;
            par_law_free(Q); if (r > 0 && t < t181) t181 = t;
        }
        for (int i = 0; i < 181; i++) ck += out[i];
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1000, g, out, err, sizeof err); t = dfl_wtime() - t;
            par_law_free(Q); if (r > 0 && t < t1000) t1000 = t;
        }
        for (int i = 0; i < 1000; i++) ck += out[i];
        printf("TURN %d %.3f %.2f %.2f %.2f %.15g %s\n", k, 1e3 * t1, 1e6 * tf, 1e3 * t181, 1e3 * t1000, ck, B->name);
        fflush(stdout);
        dfl_design_free(&D);
    }
    free(xs); free(g); free(out);
    (void) nw;
    return 0;
}
/* ---- the paths of the four fixes after the turning side (DFLimit.jl, src/DFPar.jl): the monotone side above the unit root with
 * c0 = c - 1 (first value at the 50% point, a further value near it), near x* (first value and a further value at
 * x*(1 + 1e-3)), a fixed start with |c g0| >= 80 (first value at the 1% point, a further value near the 50% point); each after
 * a warm-up, minima of 3; one line per law: "OPEN k ms us F name" ---- */
static int openbench(int only)
{
    bcase C[] = {
        {"no det, c = 10, c0 = 9 (q > 0)", 0, -1, 0, 0, 10.0, 9.0, 0, 0, NAN, 0, 0.5},
        {"intercept, c = 12, c0 = 11 (q > 0)", 0, 0, 0, 0, 12.0, 11.0, 0, 0, NAN, 0, 0.5},
        {"linear trend, c = 10, c0 = 9 (q > 0)", 0, 1, 0, 0, 10.0, 9.0, 0, 0, NAN, 0, 0.5},
        {"no det, c = 0, c0 = 2, x*(1 + 1e-3)", 0, -1, 0, 0, 0.0, 2.0, 0, 0, NAN, 0, -1},
        {"intercept, c = -7, c0 = 2, x*(1 + 1e-3)", 0, 0, 0, 0, -7.0, 2.0, 0, 0, NAN, 0, -1},
        {"linear trend, c = -11, c0 = 3.3, x*(1 + 1e-3)", 0, 1, 0, 0, -11.0, 3.3, 0, 0, NAN, 0, -1},
        {"no det, c = -80, c0 = 2, x*(1 + 1e-3)", 0, -1, 0, 0, -80.0, 2.0, 0, 0, NAN, 0, -1},
        {"intercept, fixed 1, c = -80, c0 = 2", 0, 0, 0, 0, -80.0, 2.0, DFL_START_FIXED, 1.0, NAN, 0, 0.01},
        {"linear trend, fixed 3, c = -40", 0, 1, 0, 0, -40.0, 0.0, DFL_START_FIXED, 3.0, NAN, 0, 0.01},
        {"no det, fixed 1, c = -100, c0 = 2", 0, -1, 0, 0, -100.0, 2.0, DFL_START_FIXED, 1.0, NAN, 0, 0.01},
    };
    int nc = sizeof C / sizeof C[0]; char err[1024];
    for (int k = 0; k < nc; k++) {
        if (only >= 0 && k != only) continue;
        bcase *B = &C[k]; dfl_design D; par_law *Q;
        dfl_design_trend(B->p, &D, err, sizeof err);
        if (bbuild(B, &D, &Q, err)) { printf("OPEN %d ERROR %s\n", k, err); continue; }
        double x1, xf, nb50[50], v = NAN, t1 = 1e9, tf = 1e9;
        if (B->pfirst < 0) {                         /* (near x*) */
            int nz, r, nd; double lam, Rt, taum; par_law_info(Q, &nz, &r, &lam, &Rt, &taum, &nd);
            double xst = -2 * sqrt(lam * B->c0); x1 = xst * (1 + 1e-3);
            for (int i = 0; i < 50; i++) nb50[i] = xst * (1 + 1e-3 + 1e-5 * (i + 1));
        } else {
            if (par_quantile1(Q, B->pfirst, -1.5, 1e-11, &x1, err, sizeof err)) { printf("OPEN %d ERROR %s\n", k, err); par_law_free(Q); continue; }
            xf = x1;
            if (B->pfirst != 0.5 && par_quantile1(Q, 0.5, -1.5, 1e-11, &xf, err, sizeof err)) { printf("OPEN %d ERROR %s\n", k, err); par_law_free(Q); continue; }
            for (int i = 0; i < 50; i++) nb50[i] = xf * (1 + 0.002 * (i + 1));
        }
        par_law_free(Q);
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err); t = dfl_wtime() - t;
            par_law_free(Q); if (r > 0 && t < t1) t1 = t;
        }
        double F1 = v;
        scratch(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err);
        for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err);
        for (int r = 0; r < 3; r++) {
            double t = dfl_wtime(); for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err); t = (dfl_wtime() - t) / 50;
            if (t < tf) tf = t;
        }
        printf("OPEN %d %.3f %.2f %.15g %d %s\n", k, 1e3 * t1, 1e6 * tf, F1, par_law_neng(Q), B->name);
        fflush(stdout);
        par_law_free(Q); dfl_design_free(&D);
    }
    return 0;
}
/* ---- the laws the fixes "nothing handed to the old engines" touch (DFLimit.jl, src/DFPar.jl), with four zero-start laws as a
 * guard: one value from scratch at the p point, a further value (the mean of 50 at x (1 + 1e-3 k/50)), each after a warm-up,
 * minima of 3; the guard as it is (main's build hands some of these on); one line per law: "NOH k ms us F handed name" ---- */
static int nohbench(int only)
{
    bcase C[] = {
        {"DU zero c=-5 c0=2", 0, 0, 0, 0, -5.0, 2.0, 0, 0, NAN, 0, 0.05},
        {"DT zero c=0", 0, 1, 0, 0, 0.0, 0.0, 0, 0, NAN, 0, 0.5},
        {"DK zero c=-80 c0=2", 0, -1, 0, 0, -80.0, 2.0, 0, 0, NAN, 0, 0.5},
        {"DK zero c=0 c0=15", 0, -1, 0, 0, 0.0, 15.0, 0, 0, NAN, 0, 1e-4},
        {"DU fixed 3 c=-60 c0=2", 0, 0, 0, 0, -60.0, 2.0, DFL_START_FIXED, 3.0, NAN, 0, 0.5},
        {"cubic fixed 5 c=3 c0=2", 0, 3, 0, 0, 3.0, 2.0, DFL_START_FIXED, 5.0, NAN, 0, 0.5},
        {"DU fixed 5 c=3 c0=2.75", 0, 0, 0, 0, 3.0, 2.75, DFL_START_FIXED, 5.0, NAN, 0, 0.5},
        {"DT fixed 5 c=3 c0=0", 0, 1, 0, 0, 3.0, 0.0, DFL_START_FIXED, 5.0, NAN, 0, 0.5},
        {"DU fixed 5 c=4 c0=0", 0, 0, 0, 0, 4.0, 0.0, DFL_START_FIXED, 5.0, NAN, 0, 0.5},
        {"DK fixed 5 c=-300 c0=7", 0, -1, 0, 0, -300.0, 7.0, DFL_START_FIXED, 5.0, NAN, 0, 0.5},
    };
    int nc = sizeof C / sizeof C[0]; char err[1024];
    for (int k = 0; k < nc; k++) {
        if (only >= 0 && k != only) continue;
        bcase *B = &C[k]; dfl_design D; par_law *Q;
        dfl_design_trend(B->p, &D, err, sizeof err);
        if (bbuild(B, &D, &Q, err)) { printf("NOH %d ERROR %s\n", k, err); continue; }
        double x1, nb50[50], v = NAN, t1 = 1e9, tf = 1e9;
        if (par_quantile1(Q, B->pfirst, -1.5, 1e-11, &x1, err, sizeof err)) { printf("NOH %d ERROR %s\n", k, err); par_law_free(Q); continue; }
        par_law_free(Q);
        for (int i = 0; i < 50; i++) nb50[i] = x1 * (1 + 1e-3 * (i + 1) / 50);
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err); t = dfl_wtime() - t;
            par_law_free(Q); if (r > 0 && t < t1) t1 = t;
        }
        double F1 = v;
        scratch(); bbuild(B, &D, &Q, err); par_values(Q, 2, 1, &x1, &v, err, sizeof err);
        for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err);
        for (int r = 0; r < 3; r++) {
            double t = dfl_wtime(); for (int i = 0; i < 50; i++) par_values(Q, 2, 1, &nb50[i], &v, err, sizeof err); t = (dfl_wtime() - t) / 50;
            if (t < tf) tf = t;
        }
        printf("NOH %d %.3f %.2f %.15g %d %s\n", k, 1e3 * t1, 1e6 * tf, F1, par_law_neng(Q), B->name);
        fflush(stdout);
        par_law_free(Q); dfl_design_free(&D);
    }
    return 0;
}
/* ---- a normal component by the shift of the argument ---- */
static int shiftbench(int only)
{
    struct { const char *name; int p; double c, rho, c0; int start; double g0; } C[] = {
        {"DU c=-5 rho=0.5 c0=15 (cadf)", 0, -5.0, 0.5, 15.0, 0, 0.0},
        {"DU c=0 rho=-0.95 c0=0", 0, 0.0, -0.95, 0.0, 0, 0.0},
        {"DT c=-10 rho=0.7 c0=10.4 (cadf)", 1, -10.0, 0.7, NAN, 0, 0.0},
        {"DT c=-5 rho=-0.5 c0=-1", 1, -5.0, -0.5, -1.0, 0, 0.0},
        {"DK c=-20 rho=0.3 c0=-20", -1, -20.0, 0.3, -20.0, 0, 0.0},
        {"DU c=-5 rho=0.99 c0=0.10 (cadf)", 0, -5.0, 0.99, NAN, 0, 0.0},
        {"DK c=-10 rho=0.99 c0=-10", -1, -10.0, 0.99, -10.0, 0, 0.0},
        {"DT c=0 rho=0.1 c0=0", 1, 0.0, 0.1, 0.0, 0, 0.0},
        {"DU c=-10 rho=0.999 c0=-10", 0, -10.0, 0.999, -10.0, 0, 0.0},
        {"DU c=2 rho=0.6 c0=1", 0, 2.0, 0.6, 1.0, 0, 0.0},
        {"DT c=-10 fixed 1 rho=0.5 c0=-12", 1, -10.0, 0.5, -12.0, DFL_START_FIXED, 1.0},
        {"DU c=10 rho=0.8 c0=9", 0, 10.0, 0.8, 9.0, 0, 0.0},
    };
    int nc = sizeof C / sizeof C[0]; char err[1024];
    for (int k = 0; k < nc; k++) {
        if (only >= 0 && k != only) continue;
        dfl_design D; dfl_design_trend(C[k].p, &D, err, sizeof err);
        dfl_det_opts o; dfl_det_defaults(&o); o.rho = C[k].rho; o.start = C[k].start; o.gamma0 = C[k].g0;
        o.c0 = C[k].c0; if (isnan(o.c0)) dfl_cadf_c0(C[k].c, C[k].rho, NAN, &o.c0, err, sizeof err);
        double x1 = -1.2, xf = -0.4, v = NAN, t1 = 1e9, tf = 1e9;
        for (int r = 0; r <= 3; r++) {
            scratch(); double t = dfl_wtime();
            if (dfl_det_dist(2, &D, 1, &x1, C[k].c, &o, &v, err, sizeof err)) { printf("SHIFT %d ERROR %s\n", k, err); break; }
            t = dfl_wtime() - t; if (r > 0 && t < t1) t1 = t;
        }
        double F1 = v;
        for (int r = 0; r < 5; r++) {           /* (200 calls a block, the minimum of 5 blocks: dfl_wtime ticks in microseconds) */
            double t = dfl_wtime(); for (int i = 0; i < 200; i++) dfl_det_dist(2, &D, 1, &xf, C[k].c, &o, &v, err, sizeof err); t = (dfl_wtime() - t) / 200;
            if (t < tf) tf = t;
        }
        printf("SHIFT %d %.3f %.2f %.15g %s\n", k, 1e3 * t1, 1e6 * tf, F1, C[k].name);
        fflush(stdout);
        dfl_design_free(&D);
    }
    return 0;
}
int main(int argc, char **argv)
{
    int nw = argc > 1 ? atoi(argv[1]) : 1;
    dfl_set_nworkers(nw);
    dfl_set_shortcuts(0);    /* the times are the formula's: no fixed coefficients, no polynomials fitted in long calls */
    if (argc > 2 && !strcmp(argv[2], "turn")) return turnbench(nw, argc > 3 ? atoi(argv[3]) : -1);
    if (argc > 2 && !strcmp(argv[2], "open")) return openbench(argc > 3 ? atoi(argv[3]) : -1);
    if (argc > 2 && !strcmp(argv[2], "nohand")) return nohbench(argc > 3 ? atoi(argv[3]) : -1);
    if (argc > 2 && !strcmp(argv[2], "shift")) return shiftbench(argc > 3 ? atoi(argv[3]) : -1);
    for (int i = 0; i < 199; i++) vb200[i] = 0.005 + (0.995 - 0.005) * i / 198.0;
    for (int k = 1; k <= 200; k++) vo200[k - 1] = 1.0 + 0.5 * sin(6.0 * k / 200);
    FILE *pm = popen("pmset -g batt | head -1", "r"); char batt[256] = "";
    if (pm) { if (!fgets(batt, sizeof batt, pm)) batt[0] = 0; pclose(pm); batt[strcspn(batt, "\n")] = 0; }
    printf("%d worker(s); %s.  Times in ms\n", nw, batt);
    printf("%-46s | %-22s | %-24s | %-26s\n", "model", "one value from scratch", "1,000 values from scratch", "1,000 scalar calls (cached)");
    tcase C[] = {
        {"no deterministic terms, c = 0", 0, -1, 0, 0, {0}, 0.0, 0, 0, 0, NAN, 0},
        {"intercept, c = 0", 0, 0, 0, 0, {0}, 0.0, 0, 0, 0, NAN, 0},
        {"linear trend, c = 0", 0, 1, 0, 0, {0}, 0.0, 0, 0, 0, NAN, 0},
        {"linear trend, c = -10", 0, 1, 0, 0, {0}, -10.0, 0, 0, 0, NAN, 0},
        {"linear trend, c = -80", 0, 1, 0, 0, {0}, -80.0, 0, 0, 0, NAN, 0},
        {"intercept, c = 2", 0, 0, 0, 0, {0}, 2.0, 0, 0, 0, NAN, 0},
        {"intercept, stationary start, c = -10", 0, 0, 0, 0, {0}, -10.0, 0, DFL_START_STAT, 0, NAN, 0},
        {"intercept, fixed start 1, c = -10", 0, 0, 0, 0, {0}, -10.0, 0, DFL_START_FIXED, 1.0, NAN, 0},
        {"linear trend, GLS at -13.5, c = -10", 0, 1, 0, 0, {0}, -10.0, 0, 0, 0, -13.5, 0},
        {"level and slope break at 0.5, c = 0", 1, 0, 'C', 1, {0.5}, 0.0, 0, 0, 0, NAN, 0},
        {"level and slope break at 0.5, c = -10", 1, 0, 'C', 1, {0.5}, -10.0, 0, 0, 0, NAN, 0},
        {"two breaks at 0.3 and 0.7, c = -20", 1, 0, 'C', 2, {0.3, 0.7}, -20.0, 0, 0, 0, NAN, 0},
        {"linear trend, sd triples at 0.3, c = -10", 0, 1, 0, 0, {0}, -10.0, 0, 0, 0, NAN, 1},
        {"linear trend, 200 variance regimes, c = -10", 0, 1, 0, 0, {0}, -10.0, 0, 0, 0, NAN, 2},
        {"intercept, c = c0 = -5", 0, 0, 0, 0, {0}, -5.0, -5.0, 0, 0, NAN, 0},
        {"linear trend, c = c0 = -10", 0, 1, 0, 0, {0}, -10.0, -10.0, 0, 0, NAN, 0},
    };
    char err[1024];
    double *grid = malloc(1000 * sizeof(double)), *out = malloc(1000 * sizeof(double));
    for (size_t k = 0; k < sizeof C / sizeof C[0]; k++) {
        tcase *T = &C[k]; dfl_design D;
        if (T->dkind == 0) dfl_design_trend(T->p, &D, err, sizeof err); else dfl_design_perron(T->pm, T->q, T->lam, &D, err, sizeof err);
        double ps[5] = {1e-6, 5e-4, 1 - 5e-4, 1 - 1e-6, 0.05}, qq[5];
        if (icdf(T, &D, 5, ps, qq, err)) { printf("%-46s | ERROR %s\n", T->name, err); continue; }
        int m = 0;
        for (int i = 0; i < 50; i++) grid[m++] = qq[0] + (qq[1] - qq[0]) * i / 50.0;
        for (int i = 0; i < 900; i++) grid[m++] = qq[1] + (qq[2] - qq[1]) * i / 899.0;
        for (int i = 1; i <= 50; i++) grid[m++] = qq[2] + (qq[3] - qq[2]) * i / 50.0;
        double q5 = qq[4], v, t1 = 1e9, t2 = 1e9, t3 = 1e9;
        scratch(); cdf(T, &D, 1, &q5, &v, err);                       /* (warm-up) */
        for (int r = 0; r < 3; r++) { scratch(); double t = dfl_wtime(); cdf(T, &D, 1, &q5, &v, err); t = dfl_wtime() - t; if (t < t1) t1 = t; }
        for (int r = 0; r < 2; r++) { scratch(); double t = dfl_wtime(); cdf(T, &D, 1000, grid, out, err); t = dfl_wtime() - t; if (t < t2) t2 = t; }
        cdf(T, &D, 1000, grid, out, err);
        for (int r = 0; r < 2; r++) { double t = dfl_wtime(); for (int i = 0; i < 1000; i++) cdf(T, &D, 1, &grid[i], &v, err); t = dfl_wtime() - t; if (t < t3) t3 = t; }
        printf("%-46s | %10.2f             | %10.1f               | %10.1f\n", T->name, 1e3 * t1, 1e3 * t2, 1e3 * t3);
        fflush(stdout);
        dfl_design_free(&D);
    }
    free(grid); free(out);
    return 0;
}
