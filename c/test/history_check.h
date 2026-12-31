/* history_check.h: the same law at the same argument returns the same bits whatever was computed before, in whatever order and on
 * however many threads; and one regime is no path at all, bit for bit.  Only functions of dflimit.h, to be included before.  Included by dfl_test_tree.c. */
#include <stdio.h>
#include <string.h>
#include <math.h>
typedef struct { const char *name; const dfl_design *D; double c; dfl_det_opts o; } hist_law;
#define HIST_NX 11
static int hist_vals(const hist_law *L, int order, double *v)   /* F and f at eleven arguments one at a time, and two quantiles */
{
    static const double x[HIST_NX] = {-9.3, -4.1, -2.8613, -1.2, -0.03, 0.7, 2.9, -60, 45, -1e-5, 3e-4}, p[2] = {0.05, 0.9}; char err[512]; int rc = 0;
    for (int k = 0; k < 2 * HIST_NX + 2; k++) {
        int i = order ? (5 * k + 3) % (2 * HIST_NX + 2) : k;    /* (5 and 24 have no common factor) */
        if (i < 2 * HIST_NX) rc |= dfl_det_dist(i < HIST_NX ? 2 : 1, L->D, 1, &x[i % HIST_NX], L->c, &L->o, &v[i], err, sizeof err);
        else rc |= dfl_det_quantile(L->D, 1, &p[i - 2 * HIST_NX], L->c, NAN, NAN, &L->o, &v[i], err, sizeof err);
    }
    return rc;
}
static int history_check(int *count, FILE *out)
{
    enum { NV = 2 * HIST_NX + 2, NM = 200 };
    static double br3[2] = {0.3, 0.55}, om3[3] = {1, 2, 1.3}, br30[29], om30[30], one[1] = {1.7};
    dfl_design D[5]; char err[512]; double lb = 0.4, l2[2] = {0.3, 0.7}; int bad = 0, n = 0, nw = dfl_nworkers(), rc = 0;
    rc |= dfl_design_trend(-1, &D[0], err, sizeof err) | dfl_design_trend(0, &D[1], err, sizeof err) | dfl_design_trend(1, &D[2], err, sizeof err);
    rc |= dfl_design_perron('C', 1, &lb, &D[3], err, sizeof err) | dfl_design_perron('A', 2, l2, &D[4], err, sizeof err);
    for (int i = 0; i < 30; i++) { om30[i] = 1 + 0.6 * sin(1.7 * i); if (i < 29) br30[i] = (i + 1) / 30.0; }
    dfl_vol V3 = {3, br3, om3, NULL}, V30 = {30, br30, om30, NULL}, V1 = {1, NULL, one, NULL};
    hist_law L[20]; int nl = 0;
#define LAW(nm, d, cc) dfl_det_defaults(&L[nl].o); L[nl].name = nm; L[nl].D = &D[d]; L[nl].c = cc; nl++
    LAW("no terms", 0, 0.0); LAW("intercept", 1, -5.0); LAW("trend", 2, 0.0); LAW("break C", 3, -20.0); LAW("two breaks A", 4, -60.0);
    LAW("trend, c0 = -10", 2, -5.0); L[nl - 1].o.c0 = -10;
    LAW("intercept, c0 = 2", 1, -7.0); L[nl - 1].o.c0 = 2;
    LAW("trend, fixed start 1", 2, -5.0); L[nl - 1].o.start = DFL_START_FIXED; L[nl - 1].o.gamma0 = 1;
    LAW("no terms, fixed start 2.5, c0 = -4", 0, -12.0); L[nl - 1].o.start = DFL_START_FIXED; L[nl - 1].o.gamma0 = 2.5; L[nl - 1].o.c0 = -4;
    LAW("intercept, stationary", 1, -5.0); L[nl - 1].o.start = DFL_START_STAT;
    LAW("trend, three regimes", 2, -5.0); L[nl - 1].o.vol = &V3;
    LAW("break C, three regimes, c0 = -3", 3, -5.0); L[nl - 1].o.vol = &V3; L[nl - 1].o.c0 = -3;
    LAW("intercept, 30 regimes", 1, 0.0); L[nl - 1].o.vol = &V30;
    LAW("trend, GLS", 2, -7.0); L[nl - 1].o.gls = -13.5;
    LAW("no terms, c = 2", 0, 2.0);
    LAW("no terms, fixed start 50", 0, -10.0); L[nl - 1].o.start = DFL_START_FIXED; L[nl - 1].o.gamma0 = 50;       /* (far out: a longer rule in y) */
    LAW("trend, three regimes, fixed start 15, c0 = -4", 2, -10.0); L[nl - 1].o.vol = &V3; L[nl - 1].o.start = DFL_START_FIXED; L[nl - 1].o.gamma0 = 15; L[nl - 1].o.c0 = -4;
    LAW("trend, c = 3, c0 = 2, fixed start 20", 2, 3.0); L[nl - 1].o.start = DFL_START_FIXED; L[nl - 1].o.gamma0 = 20; L[nl - 1].o.c0 = 2;     /* (NaN on one side) */
#undef LAW
    if (rc) { fprintf(out, "history: %s\n", err); return 1; }
    for (int l = 0; l < nl; l++) {
        double r[NV], v[NV], xm[NM], w[NM], wr[NM]; const char *what[14] = {"in another order", "after 200 values one at a time", "after 200 values in one call, one thread", "after 200 values in one call, four threads", "after clearing the caches",
            "after F at -2.345", "after f at -2.345", "after F at -500", "after F at 1e-7", "after F at 0.4", "after f at 7", "after F at 300", "after a quantile at 0.5", "after a quantile at 0.999"};
        for (int i = 0; i < NM; i++) xm[i] = -11 + 15.0 * ((i * 77) % NM) / NM;       /* (77 and 200 have no common factor: shuffled) */
        dfl_set_nworkers(1); dfl_det_empty_caches();
        if (hist_vals(&L[l], 0, r)) { fprintf(out, "history: %s: refused\n", L[l].name); bad++; continue; }
        for (int m = 0; m < 14; m++) {
            dfl_det_empty_caches(); dfl_set_nworkers(m == 3 ? 4 : 1);
            if (m == 1) for (int i = 0; i < NM; i++) dfl_det_dist(2, L[l].D, 1, &xm[i], L[l].c, &L[l].o, &w[i], err, sizeof err);
            if (m == 2 || m == 3) dfl_det_dist(2, L[l].D, NM, xm, L[l].c, &L[l].o, w, err, sizeof err);
            if (m == 1) memcpy(wr, w, sizeof w);
            if (m > 1 && m < 4) { n++; if (memcmp(w, wr, sizeof w)) { bad++; fprintf(out, "history: %s: 200 values in one call, not those one at a time\n", L[l].name); } }
            if (m >= 5) {                            /* (another first argument) */
                static const double x1[9] = {-2.345, -2.345, -500, 1e-7, 0.4, 7, 300, 0.5, 0.999}; double y;
                if (m < 12) dfl_det_dist(m == 6 || m == 10 ? 1 : 2, L[l].D, 1, &x1[m - 5], L[l].c, &L[l].o, &y, err, sizeof err);
                else dfl_det_quantile(L[l].D, 1, &x1[m - 5], L[l].c, NAN, NAN, &L[l].o, &y, err, sizeof err);
            }
            hist_vals(&L[l], m == 0, v); n++;
            if (memcmp(v, r, sizeof v)) { double d = 0; for (int i = 0; i < NV; i++) if (fabs(v[i] - r[i]) > d) d = fabs(v[i] - r[i]); bad++; fprintf(out, "history: %s: other bits %s (largest %.1e)\n", L[l].name, what[m], d); }
        }
        if (!L[l].o.vol && L[l].o.start != DFL_START_FIXED) {      /* one regime and no path */
            hist_law O = L[l]; O.o.vol = &V1; dfl_det_empty_caches(); hist_vals(&O, 0, v); n++;
            if (memcmp(v, r, sizeof v)) { bad++; fprintf(out, "history: %s: one regime, not the bits without a path\n", L[l].name); }
        }
    }
    dfl_set_nworkers(nw); dfl_det_empty_caches();
    for (int i = 0; i < 5; i++) dfl_design_free(&D[i]);
    *count = n; return bad;
}
