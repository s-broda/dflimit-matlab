/* par_timing.c: the t-ratio's distribution function by the formula along parabolas (dfl_par.c) from scratch, for the cases
 * of dev/parabola/thousand2.jl and dev/parabola_src/speed4.jl of DFLimit.jl: one value from scratch (at the 5% quantile;
 * the caches emptied: dfl_det_empty_caches, which empties the laws and the prepared designs, and the classical engine's
 * layouts), 1,000 values from scratch (900 on a uniform grid over the central 99.9% of the law, 50 in each tail out to
 * probability 1e-6), and a loop of 1,000 scalar calls with the law cached; the public function of a design (the router,
 * dfl_engine_dist_ext).  Minima of 3 (one value) and of 2 (the others), after a warm-up of each case.
 *   cc -std=c11 -O2 -I. test/par_timing.c <the engine's objects> -lm -lpthread -o par_timing && ./par_timing <workers>
 * Prints one line per case, the times in ms. */
#include "../dflimit.h"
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
int main(int argc, char **argv)
{
    int nw = argc > 1 ? atoi(argv[1]) : 1;
    dfl_set_nworkers(nw);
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
