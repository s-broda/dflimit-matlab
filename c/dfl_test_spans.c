/* dfl_test_spans.c: the law depends on the span of the trend functions alone; the checks of test/spans.jl of DFLimit.jl.
 * Polynomial trends of high order in powers and in Legendre polynomials against the stored values of the same polynomials cut
 * into eight pieces with coefficients made in 256 bits (test/spans_ref.txt), with regimes, GLS detrending and a fixed start;
 * then dependent, zero and nearly dependent trend functions, with the warning where the span is not resolved.
 *   ./dfl_test_spans test/spans_ref.txt */
#include "dfl_det_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int NC = 0, NF = 0; static char ERR[1024];
static void sec(const char *s)
{
    static int n0 = 0, f0 = 0; static char last[200] = "";
    if (*last) printf("%-90s %4d checks, %d failed\n", last, NC - n0, NF - f0);
    snprintf(last, sizeof last, "%s", s); n0 = NC; f0 = NF; fflush(stdout);
}
static void chk(double d, double tol, const char *what) { NC++; if (!(d < tol)) { NF++; printf("FAIL %s: %.3g, tolerance %.1g\n", what, d, tol); } }
static void ok(int c, const char *what) { NC++; if (!c) { NF++; printf("FAIL %s (%s)\n", what, ERR); } }

static double B2[1] = {0.4}, O2[2] = {1, 2.5};
static dfl_vol V2 = {2, B2, O2, NULL};
static double dist(int kind, const dfl_design *D, double x, double c, int reg, double cbar, double g0)
{
    dfl_det_opts o; dfl_det_defaults(&o); double v;
    if (reg) o.vol = &V2;
    if (cbar != 0) o.gls = cbar;
    if (g0 != 0) { o.start = DFL_START_FIXED; o.gamma0 = g0; }
    return dfl_det_dist(kind, D, 1, &x, c, &o, &v, ERR, sizeof ERR) ? NAN : v;
}
static void mat(int m, int K, const double *C, dfl_design *D)     /* one piece on [0, 1], the coefficients by columns */
{
    memset(D, 0, sizeof *D); D->K = K; D->np = 1; D->deg = m - 1;
    D->br = malloc(2 * sizeof(double)); D->br[0] = 0; D->br[1] = 1;
    D->C = malloc((size_t) m * K * sizeof(double)); memcpy(D->C, C, (size_t) m * K * sizeof(double));
}
static void f_sc(double r, double *d, void *x) { (void) x; double s = sin(8 * M_PI * r), c = cos(8 * M_PI * r); d[0] = 1; d[1] = s * s; d[2] = c * c; }
static void f_c(double r, double *d, void *x) { (void) x; d[0] = 1; d[1] = cos(16 * M_PI * r); }
static void f_e(double r, double *d, void *x) { (void) x; d[0] = 1; d[1] = r; d[2] = exp(3 * r); d[3] = exp(3.0000001 * r); }
static void f_re(double r, double *d, void *x) { (void) x; d[0] = 1; d[1] = r; d[2] = exp(3 * r); d[3] = r * exp(3 * r); }

int main(int argc, char **argv)
{
    FILE *f = argc > 1 ? fopen(argv[1], "r") : NULL; char line[1024], w[20], key[80];
    if (!f) { puts("usage: dfl_test_spans test/spans_ref.txt"); return 2; }
    sec("polynomial trends in powers and in Legendre polynomials, orders 3 to 12");
    while (fgets(line, sizeof line, f)) {
        int k, reg; double c, cbar, g0, x, v;
        if (*line == '#') continue;
        if (sscanf(line, "%19s %d %lf %d %lf %lf %lf %lf", w, &k, &c, &reg, &cbar, &g0, &x, &v) != 8) { ok(0, line); continue; }
        snprintf(key, sizeof key, "%s trend(%d) c %g reg %d gls %g g %g x %g", w, k, c, reg, cbar, g0, x);
        for (int l = 0; l < 2; l++) {
            dfl_design D, T;
            if (*w == 'f' && w[1] == 'i' && l) break;
            if (l ? dfl_design_ltrend(k, &D, ERR, sizeof ERR) : dfl_design_trend(k, &D, ERR, sizeof ERR)) { ok(0, key); continue; }
            if (!strcmp(w, "first")) { ok(!dfl_design_detrend_first(&D, &T, ERR, sizeof ERR), key); dfl_design_free(&D); D = T; }
            dfl_det_warning_clear();
            chk(fabs(dist(!strcmp(w, "f") ? 1 : 2, &D, x, c, reg, cbar, g0) - v), !strcmp(w, "f") ? 1e-8 : 1e-10, key);
            ok(!dfl_det_warning(), key);
            dfl_design_free(&D);
        }
    }
    fclose(f);
    dfl_design D, E, R;
    sec("the value that was wrong until version 0.6.0, and the other statistics");
    dfl_design_trend(8, &D, ERR, sizeof ERR); dfl_design_ltrend(8, &E, ERR, sizeof ERR);
    chk(fabs(dist(2, &D, -4, 0, 0, 0, 0) - 0.7051), 5e-5, "trend(8), c = 0, x = -4");
    { double x[2] = {10, 20}, y[2] = {-5, -4.5}, z = 0.1, a[2], b[2];
      ok(!dfl_det_pt_x(2, &D, 2, x, -20, 0, 0, 0, 0, 0, a, NULL, ERR, sizeof ERR) && !dfl_det_pt_x(2, &E, 2, x, -20, 0, 0, 0, 0, 0, b, NULL, ERR, sizeof ERR), "pt");
      for (int i = 0; i < 2; i++) chk(fabs(a[i] - b[i]), 1e-6, "pt_cdf");
      ok(!dfl_det_lm_cdf(&D, 2, y, 0, a, ERR, sizeof ERR) && !dfl_det_lm_cdf(&E, 2, y, 0, b, ERR, sizeof ERR), "lm");
      for (int i = 0; i < 2; i++) chk(fabs(a[i] - b[i]), 1e-6, "lm_cdf");
      ok(!dfl_det_msb_cdf(&D, 1, &z, 0, -20, a, ERR, sizeof ERR) && !dfl_det_msb_cdf(&E, 1, &z, 0, -20, b, ERR, sizeof ERR), "msb");
      chk(fabs(a[0] - b[0]), 1e-6, "msb_cdf"); }
    dfl_design_free(&D); dfl_design_free(&E);
    sec("dependent and zero trend functions");
    {
        double C1[8] = {1, 0, 0, 1, 1, 0, 2, 3}, C2[6] = {1, 0, 0, 1, 0, 0}, C3[4] = {1e-9, 0, 0, 1e9}, C4[4] = {0, 0, 1, 0};
        dfl_design A[5], Z[5];
        mat(2, 4, C1, &A[0]); mat(2, 3, C2, &A[1]); mat(2, 2, C3, &A[2]); mat(2, 2, C4, &A[3]);
        for (int i = 0; i < 4; i++) dfl_design_trend(i < 3, &Z[i], ERR, sizeof ERR);
        ok(!dfl_design_fdesign(f_sc, NULL, 3, 0, NULL, 1e-14, 96, 0, &A[4], ERR, sizeof ERR) && !dfl_design_fdesign(f_c, NULL, 2, 0, NULL, 1e-14, 96, 0, &Z[4], ERR, sizeof ERR), "fdesign");
        for (int i = 0; i < 5; i++) {
            for (int m = 0; m < 3; m++) for (int q = 0; q < 2; q++) {
                snprintf(key, sizeof key, "design %d, variant %d", i, m);
                chk(fabs(dist(2, &A[i], q - 3.0, -5, m == 1, m == 2 ? -10 : 0, 0) - dist(2, &Z[i], q - 3.0, -5, m == 1, m == 2 ? -10 : 0, 0)), 1e-11, key);
            }
            dfl_design_free(&A[i]); dfl_design_free(&Z[i]);
        }
    }
    sec("nearly dependent trend functions, with a warning; low orders left as they are");
    ok(!dfl_design_fdesign(f_e, NULL, 4, 0, NULL, 1e-14, 96, 0, &D, ERR, sizeof ERR) && !dfl_design_fdesign(f_re, NULL, 4, 0, NULL, 1e-14, 96, 0, &E, ERR, sizeof ERR), "fdesign");
    for (int q = 0; q < 2; q++) {
        dfl_det_empty_caches(); dfl_det_warning_clear();
        double v = dist(2, &D, q - 3.0, -5, 0, 0, 0);
        ok(dfl_det_warning() && strstr(dfl_det_warning(), "nearly linearly dependent"), "the warning (exp(3r) and exp(3.0000001r))");
        chk(fabs(v - dist(2, &E, q - 3.0, -5, 0, 0, 0)), 1e-7, "exp(3r) and exp(3.0000001r)");
    }
    dfl_design_free(&D); dfl_design_free(&E);
    dfl_design_trend(15, &D, ERR, sizeof ERR); dfl_design_ltrend(15, &E, ERR, sizeof ERR);
    for (int q = 0; q < 2; q++) {
        dfl_det_empty_caches(); dfl_det_warning_clear();
        double v = dist(2, &D, q - 6.0, 0, 0, 0, 0);
        ok(dfl_det_warning() && strstr(dfl_det_warning(), "ltrend"), "the warning (trend(15))");
        chk(fabs(v - dist(2, &E, q - 6.0, 0, 0, 0, 0)), 1e-9, "trend(15)");
    }
    dfl_design_free(&D); dfl_design_free(&E);
    dfl_design_trend(4, &D, ERR, sizeof ERR); ok(!det_resolved(&D, &R) && R.C == D.C, "trend(4) as it is"); dfl_design_free(&D);
    dfl_design_trend(20, &D, ERR, sizeof ERR); ok(det_resolved(&D, &R) && R.K >= 20, "the rank of trend(20)"); dfl_design_free(&R); dfl_design_free(&D);
    sec("");
    printf("dfl_test_spans: %d checks, %d failed\n", NC, NF);
    return NF > 0;
}
