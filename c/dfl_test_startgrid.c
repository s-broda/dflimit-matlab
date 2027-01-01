/* dfl_test_startgrid.c: a fixed start: laws that were refused although the formula computes them (the break of the turning side, the
 * turning side's leaves above it), and far starts above the unit root, where the grid follows the joint transform of U and V; beyond the
 * range of double precision no value, and a warning.  The checks of test/startgrid.jl of DFLimit.jl; the values, and what each is, in
 * test/startgrid_ref.txt (test/startgrid.jl).
 *   ./dfl_test_startgrid test/startgrid_ref.txt */
#include "dfl_par_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int NC = 0, NF = 0; static double WORST = 0; static char ERR[2048];
static void chk(double d, double tol, const char *what) { NC++; if (!(d <= WORST)) WORST = d; if (!(d <= tol)) { NF++; printf("FAIL %s: %.3g, tolerance %.1g\n", what, d, tol); } }
static void ok(int c, const char *law, const char *what) { NC++; if (!c) { NF++; printf("FAIL %s: %s (%s)\n", law, what, ERR); } }
static double B1[1] = {0.35}, O1[2] = {3, 1}, C1[2];
static int design(const char *s, dfl_design *D)
{
    if (*s == 't') return dfl_design_trend(atoi(s + 1), D, ERR, sizeof ERR);
    double l = atof(s + 2); return dfl_design_perron(*s, 1, &l, D, ERR, sizeof ERR);
}
/* F of a law at 161 points of [-8, 8]: the largest fall */
static double fall(const dfl_design *D, double c, const dfl_det_opts *o)
{
    double x[161], F[161], m = -1, d = 0; for (int i = 0; i < 161; i++) x[i] = -8 + 0.1 * i;
    if (dfl_det_dist(2, D, 161, x, c, o, F, ERR, sizeof ERR)) return NAN;
    for (int i = 0; i < 161; i++) { if (isnan(F[i])) return NAN; d = fmax(d, m - F[i]); m = fmax(m, F[i]); }
    return d;
}
int main(int argc, char **argv)
{
    FILE *f = fopen(argc > 1 ? argv[1] : "test/startgrid_ref.txt", "r"); char line[2048]; int nl = 0, nr = 0;
    dfl_set_shortcuts(0);                            /* (the method is tested) */
    if (!f) { printf("no reference file\n"); return 1; }
    while (fgets(line, sizeof line, f)) {
        char tag, d[40], key[200]; double c, c0, g, cb, tol, x[16], F[16], G[16]; int reg, n, at; dfl_design D; dfl_det_opts o; dfl_det_defaults(&o);
        if (*line == '#' || sscanf(line, "%c %39s %lf %lf %lf %lf %d %lf %d%n", &tag, d, &c, &c0, &g, &cb, &reg, &tol, &n, &at) != 9 || n > 16 || design(d, &D)) continue;
        char *p = line + at; for (int i = 0; i < 2 * n; i++) { double v = strtod(p, &p); if (i < n) x[i] = v; else F[i - n] = v; }
        snprintf(key, sizeof key, "%c %s c = %g, c0 = %g, gamma0 = %g, cbar = %g", tag, d, c, c0, g, cb); nl++;
        dfl_vol V = {2, B1, O1, C1}; C1[0] = c; C1[1] = 2 * c;
        o.start = DFL_START_FIXED; o.gamma0 = g; o.c0 = c0; if (cb != 0) o.gls = cb; if (reg) o.vol = &V;
        par_args_t a = {c0, DFL_START_FIXED, g, cb != 0 ? cb : NAN, reg ? &V : NULL}; par_law *Q = NULL;
        dfl_det_empty_caches(); dfl_det_warning_clear();
        if (tag == 'R') {
            /* (at once, whatever the argument, in vectors too: no table is made) */
            double y[100], H[100]; static const double z[3] = {-1, 0, 2}; nr++; for (int i = 0; i < 100; i++) y[i] = -3 + 6.0 * i / 99;
            ok(!dfl_det_dist(2, &D, 3, z, c, &o, G, ERR, sizeof ERR) && isnan(G[0]) && isnan(G[1]) && isnan(G[2]), key, "NaN");
            const char *w = dfl_det_warning(); ok(w && strstr(w, "range of double precision") && strstr(w, "NaN is returned"), key, "the warning");
            o.shortcuts = 1; int nan = 1;
            for (int kind = 1; kind < 3; kind++) { if (dfl_det_dist(kind, &D, 100, y, c, &o, H, ERR, sizeof ERR)) nan = 0; for (int i = 0; i < 100; i++) nan = nan && isnan(H[i]); }
            ok(nan, key, "NaN of a vector");
            ok(!dfl_det_quantile(&D, 1, &(double) {0.5}, c, NAN, NAN, &o, G, ERR, sizeof ERR) && isnan(G[0]), key, "NaN of a quantile");
            ok(!par_law_build(&D, c, &a, &Q, ERR, sizeof ERR) && !par_nodesok(Q) && !par_values(Q, 2, 100, y, H, ERR, sizeof ERR) && par_unres(Q, 1) == 0 && par_unres(Q, -1) == 0, key, "no table");
            par_law_free(Q); dfl_design_free(&D); continue;
        }
        if (tag == 'I' || tag == 'L') {              /* (the public functions take a fixed start up to c = 4) */
            ok(!par_law_build(&D, c, &a, &Q, ERR, sizeof ERR) && !par_values(Q, 2, n, x, G, ERR, sizeof ERR), key, "the law");
            if (Q) { for (int i = 0; i < n; i++) chk(fabs(G[i] - F[i]), tol, key); }
            if (Q && tag == 'L') { ok(par_leaves65(Q, c0 > 0 ? 1 : -1) > 0, key, "leaves of 65 points"); ok(par_unres(Q, c0 > 0 ? 1 : -1) < 1e-10, key, "a table resolved"); }
            par_law_free(Q);
        }
        if (tag != 'I') {
            ok(!dfl_det_dist(2, &D, n, x, c, &o, G, ERR, sizeof ERR), key, "the values"); for (int i = 0; i < n; i++) chk(fabs(G[i] - F[i]), tol, key);
            if (tag == 'M') { double v = fall(&D, c, &o); NC++; if (!(v < 1e-9)) { NF++; printf("FAIL %s: F falls by %.3g\n", key, v); } }
            ok(!dfl_det_warning(), key, "a warning");
        }
        dfl_design_free(&D);
    }
    fclose(f); ok(nl >= 24 && nr >= 4, "the file", "the number of laws");
    dfl_det_empty_caches(); printf("%d checks, %d failed, largest %.2e\n", NC, NF, WORST);
    return NF > 0;
}
