/* each_timing.c: many laws in one call (dfl_det_dist_each) on 1, 2 and 4 threads: a power curve of 61 values of c, and 200
 * variance paths of 681 regimes; and the same paths from a caller's own threads that call dfl_det_dist.  Run in c/:
 *   cc -std=c11 -O2 -I. test/each_timing.c <the engine's objects> -lm -lpthread -o each_timing   (minima of five) */
#include "../dflimit.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define NP 200
#define NR 681
static double B[NP][NR], O[NP][NR], U[NP]; static dfl_vol V[NP]; static dfl_design D;
static void one(int i, void *v) { (void) v; char e[512]; dfl_det_opts o; dfl_det_defaults(&o); o.vol = &V[i]; double x = -3; dfl_det_dist(2, &D, 1, &x, 0, &o, &U[i], e, sizeof e); }
int main(void)
{
    char e[1024]; double l = 0.3; const char *nm[4] = {"no terms", "intercept", "trend", "break C"};
    static const dfl_design *Dp[NP]; static double x[NP], c[NP], F[NP]; static dfl_det_opts o[NP];
    for (int i = 0; i < NP; i++) {
        for (int k = 0; k < NR; k++) { B[i][k] = (k + 1.0) / NR; O[i][k] = exp(0.5 * sin(0.01 * k + i) + 0.3 * cos(0.37 * k * k + i)); }
        V[i].nreg = NR; V[i].breaks = B[i]; V[i].omega = O[i]; V[i].c = NULL; dfl_det_defaults(&o[i]); o[i].vol = &V[i]; Dp[i] = &D; x[i] = -3;
    }
    for (int d = 0; d < 5; d++) {
        int paths = d == 4, n = paths ? NP : 61;
        if (d == 3) dfl_design_perron('C', 1, &l, &D, e, sizeof e); else dfl_design_trend(paths ? 1 : d - 1, &D, e, sizeof e);
        printf("%-34s", paths ? "200 paths of 681 regimes, trend" : nm[d]);
        for (int w = 1; w <= 4; w *= 2) {
            dfl_set_nworkers(w); double t1 = 1e9, t2 = 1e9; int rc = 0;
            for (int i = 0; i < n; i++) c[i] = paths ? 0 : -30 + 0.5 * i;
            for (int r = 0; r < 5; r++) {
                dfl_det_empty_caches(); double t = dfl_wtime(); rc |= dfl_det_dist_each(2, n, Dp, x, c, paths ? o : NULL, F, e, sizeof e); t = dfl_wtime() - t; if (t < t1) t1 = t;
                if (paths) { dfl_det_empty_caches(); t = dfl_wtime(); dfl_parfor(n, one, NULL); t = dfl_wtime() - t; if (t < t2) t2 = t; }
            }
            printf("  %d thr %7.1f ms", w, 1e3 * t1); if (paths) printf(" (own loop %.1f)", 1e3 * t2);
            if (rc) printf(" ERROR %s", e);
        }
        printf("\n"); dfl_design_free(&D);
    }
    return 0;
}
