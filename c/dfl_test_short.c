/* dfl_test_short.c: the two shortcuts of the t-ratio's functions and their switch (a port of test/extensions/shortcuts.jl of
 * DFLimit.jl): the fixed coefficients of the three laws without a parameter against 110-bit values (test/classical_D?.txt: q,
 * and F(q) for q < 0, 1 - F(q) for q > 0) and against the method; F and the density of one law by polynomials in q, and the
 * quantiles from them, against the method; that what a call returns does not depend on the calls before; and the switch.
 *   dfl_test_short [directory of the reference files, test] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "dfl_par_int.h"
#include "test/history_check.h"
#include "test/infinite_check.h"

static int NC = 0, NF = 0; static char ERR[1024];
static void ok(int good, const char *what) { NC++; if (!good) { NF++; printf("FAILED: %s\n", what); } }
static void chk(double d, double tol, const char *what) { NC++; if (!(d <= tol)) { NF++; printf("FAILED: %s: %.3g > %.3g\n", what, d, tol); } }
/* F (kind 2), the density (1) or the quantiles (0) with the shortcuts on, off or as set (sc) */
static void val(int kind, const dfl_design *D, int n, const double *x, double c, const dfl_det_opts *o0, int sc, double *y)
{
    dfl_det_opts o; if (o0) o = *o0; else dfl_det_defaults(&o);
    o.shortcuts = sc;
    int rc = kind ? dfl_det_dist(kind, D, n, x, c, &o, y, ERR, sizeof ERR) : dfl_det_quantile(D, n, x, c, NAN, NAN, &o, y, ERR, sizeof ERR);
    if (rc) { ok(0, ERR); for (int i = 0; i < n; i++) y[i] = NAN; }
}
static double maxdiff(int n, const double *a, const double *b)
{
    double m = 0; for (int i = 0; i < n; i++) { if (isnan(a[i]) != isnan(b[i])) return INFINITY; if (a[i] != b[i] && !isnan(a[i])) m = fmax(m, fabs(a[i] - b[i])); }
    return m;
}
/* the quantiles a against b: within 1e-9 in q, or within tolF in F where the density is small */
static void quantcmp(int n, const double *a, const double *b, const double *f, double tolF, const char *what)
{
    double m = 0; for (int i = 0; i < n; i++) { double d = fabs(a[i] - b[i]); if (!(d <= 1e-9)) m = fmax(m, isnan(d) ? INFINITY : d * f[i]); }
    chk(m, tolF, what);
}
static double unif(unsigned long long *s) { *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17; return (double) (*s >> 11) / 9007199254740992.0; }

static void classical(const char *dir)
{
    const char *nm[3] = {"DK", "DU", "DT"};
    for (int l = 0; l < 3; l++) {
        static double q[1000], v[1000], F[1000], G[1000], f[1000], g[1000], x[1000], y[1000]; int n = 0; char path[600], w[80]; dfl_design D;
        dfl_design_trend(l - 1, &D, ERR, sizeof ERR);
        snprintf(path, sizeof path, "%s/classical_%s.txt", dir, nm[l]);
        FILE *fp = fopen(path, "r"); if (!fp) { ok(0, path); continue; }
        while (n < 1000 && fscanf(fp, "%lf %79s", &q[n], w) == 2) v[n++] = strtod(w, NULL);
        fclose(fp); ok(n >= 200, "the reference file");
        dfl_det_empty_caches();
        val(2, &D, n, q, 0.0, NULL, 1, F); ok(par_cache_size() == 0, "no table is built");
        double e = 0, r = 0; for (int i = 0; i < n; i++) { e = fmax(e, fabs(q[i] < 0 ? F[i] - v[i] : 1 - F[i] - v[i])); if (q[i] < 0) r = fmax(r, fabs(F[i] / v[i] - 1)); }
        chk(e, 1e-15, "F against 110 bits"); chk(r, 2e-14, "F relative in the lower tail");
        val(2, &D, n, q, 0.0, NULL, 0, G); ok(par_cache_size() == 1, "the method builds its table"); chk(maxdiff(n, F, G), 1e-13, "F against the method");
        unsigned long long s = 88172645463325252ULL;
        for (int i = 0; i < 700; i++) x[i] = i < n ? q[i] : -9 + 14 * unif(&s);
        val(1, &D, 700, x, 0.0, NULL, 0, g); val(1, &D, 700, x, 0.0, NULL, 1, f); chk(maxdiff(700, f, g), 2e-11, "the density against the method");
        int pos = 1; for (int i = 0; i < 700; i++) pos &= f[i] >= 0;
        ok(pos, "the density is not negative");
        static double z[90001], Fz[90001]; for (int i = 0; i <= 90000; i++) z[i] = -45 + 0.001 * i;
        val(2, &D, 90001, z, 0.0, NULL, 1, Fz); int inc = 1; for (int i = 1; i <= 90000; i++) inc &= Fz[i] >= Fz[i - 1];
        ok(inc, "F increases");
        double xs[5] = {-INFINITY, INFINITY, -1e300, 1e300, NAN}, a[5];
        val(2, &D, 5, xs, 0.0, NULL, 1, a); ok(a[0] == 0 && a[1] == 1 && a[2] == 0 && a[3] == 1 && isnan(a[4]), "F at the ends");
        val(1, &D, 5, xs, 0.0, NULL, 1, a); ok(a[0] == 0 && a[1] == 0 && a[2] == 0 && a[3] == 0 && isnan(a[4]), "the density at the ends");
        val(2, &D, 700, x, 0.0, NULL, 1, F); for (int i = 0; i < 700; i++) val(2, &D, 1, &x[i], 0.0, NULL, 1, &y[i]);
        ok(!memcmp(F, y, 700 * sizeof(double)), "a vector: the scalar calls bit for bit");
        const double p[13] = {1e-10, 1e-8, 1e-5, 0.001, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 0.9999, 1 - 1e-7, 1 - 1e-10}; double zq[13], b[13], Fq[13], fq[13], me = 0;
        val(0, &D, 13, p, 0.0, NULL, 1, zq); val(2, &D, 13, zq, 0.0, NULL, 1, Fq); val(1, &D, 13, zq, 0.0, NULL, 1, fq);
        for (int i = 0; i < 13; i++) me = fmax(me, fabs(Fq[i] - p[i]) - 1e-10 * fq[i]);
        chk(me, 4e-16, "F at the quantiles");
        val(0, &D, 9, p + 2, 0.0, NULL, 0, b); quantcmp(9, zq + 2, b, fq + 2, 1e-12, "the quantiles against the method");
        /* many laws in one call; the classical names */
        const dfl_design *Ds[13]; double cs[13] = {0}; for (int i = 0; i < 13; i++) Ds[i] = &D;
        ok(!dfl_det_dist_each(2, 13, Ds, x, cs, NULL, y, ERR, sizeof ERR) && !memcmp(y, F, sizeof zq), "dfl_det_dist_each");
        ok(!dfl_det_quantile_each(13, Ds, p, cs, NULL, y, ERR, sizeof ERR) && !memcmp(y, zq, sizeof zq), "dfl_det_quantile_each");
        /* (only these: any parameter leads to the method) */
        double br[1] = {0.5}, om[2] = {1, 1}; dfl_vol V = {2, br, om, NULL}, V1 = {1, NULL, om, NULL};
        par_args_t A = {0, DFL_START_ZERO, 0, NAN, NULL}, B; ok(par_classic(&D, 0.0, &A) == l + 1, "the law is recognized"); ok(par_classic(&D, -1e-9, &A) == 0, "c");
        B = A; B.c0 = 1e-9; ok(!par_classic(&D, 0.0, &B), "c0"); B = A; B.start = DFL_START_FIXED; B.gamma0 = 1e-9; ok(!par_classic(&D, 0.0, &B), "a fixed start");
        B = A; B.gls = -7; ok(!par_classic(&D, 0.0, &B), "GLS"); B = A; B.vol = &V; ok(!par_classic(&D, 0.0, &B), "a path"); B.vol = &V1; ok(par_classic(&D, 0.0, &B) == l + 1, "one regime is no path");
        dfl_design_free(&D);
    }
    double half = 0.5; dfl_design D; par_args_t A = {0, DFL_START_ZERO, 0, NAN, NULL}; dfl_design_perron('B', 1, &half, &D, ERR, sizeof ERR);
    ok(!par_classic(&D, 0.0, &A), "a break"); dfl_design_free(&D);
}

#define NX 3005
static void fits(void)
{
    static double x[NX], G[NX], g[NX], F[NX], f[NX], F2[NX]; double l3 = 0.3, l5 = 0.5, br = 0.4, om[2] = {1, 3}; dfl_vol V = {2, &br, om, NULL};
    for (int i = 0; i < 3000; i++) x[i] = -9 + 14.0 * i / 2999;
    x[3000] = NAN; x[3001] = INFINITY; x[3002] = -INFINITY; x[3003] = -2; x[3004] = -60;
    for (int k = 0; k < 9; k++) {
        dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); double c = 0;
        if (k == 1) dfl_design_perron('C', 1, &l3, &D, ERR, sizeof ERR); else if (k == 2) dfl_design_perron('A', 1, &l5, &D, ERR, sizeof ERR);
        else dfl_design_trend(k == 4 ? 0 : k == 6 ? -1 : 1, &D, ERR, sizeof ERR);
        if (k == 0) c = -10; else if (k == 1) c = -20; else if (k == 3) o.c0 = 5; else if (k == 4) { c = -5; o.c0 = -5; } else if (k == 5) { c = -5; o.start = DFL_START_FIXED; o.gamma0 = 1; }
        else if (k == 6) { c = 1; o.c0 = 2; } else if (k == 7) o.gls = -13.5; else if (k == 8) o.vol = &V;
        val(2, &D, NX, x, c, &o, 0, G); val(1, &D, NX, x, c, &o, 0, g); dfl_det_empty_caches();
        val(2, &D, NX, x, c, &o, 1, F); val(1, &D, NX, x, c, &o, 1, f);
        ok(isnan(F[3000]) && F[3001] == 1 && F[3002] == 0, "F at the ends"); chk(maxdiff(NX, F, G), 2e-12, "F against the method"); ok(memcmp(F, G, sizeof F) != 0, "the fit is used");
        double m = 0; for (int i = 0; i < NX; i++) if (isfinite(g[i]) || isfinite(f[i])) m = fmax(m, fabs(f[i] - g[i]) >= 0 ? fabs(f[i] - g[i]) : INFINITY);
        chk(m, 2e-11, "the density against the method");
        val(2, &D, NX, x, c, &o, 1, F2); ok(!memcmp(F, F2, sizeof F), "again: the same bits");
        /* few arguments a panel: the method bit for bit, also after a fit; and the same call after others */
        double u[60], a[60], b[60], q[60], p[60], fq[60]; for (int i = 0; i < 60; i++) { u[i] = x[50 * i]; p[i] = 0.001 + 0.998 * i / 59; }
        val(2, &D, 60, u, c, &o, 1, a); val(2, &D, 60, u, c, &o, 0, b); ok(!memcmp(a, b, sizeof a), "few arguments: the method");
        for (int i = 0; i < 60; i++) val(2, &D, 1, &u[i], c, &o, 1, &b[i]);
        ok(!memcmp(a, b, sizeof a), "few arguments: the scalar calls");
        val(0, &D, 60, p, c, &o, 1, a); val(0, &D, 60, p, c, &o, 0, b); val(1, &D, 60, b, c, &o, 0, fq); quantcmp(60, a, b, fq, 2e-12, "the quantiles against the method"); 
        /* (a panel in their range is not good, and they come from the method, where the density has its singular point there, laws 3
         * and 6, or misses the check, law 7) */
        ok((memcmp(a, b, sizeof a) != 0) == (k != 3 && k != 6 && k != 7), "the quantiles from the fit where every panel is good");
        dfl_det_empty_caches(); val(0, &D, 60, p, c, &o, 1, q); ok(!memcmp(a, q, sizeof a), "the quantiles from empty caches: the same bits");
        val(1, &D, 3, u, c, &o, 1, b); val(2, &D, NX, x, c, &o, 1, F2); ok(!memcmp(F, F2, sizeof F), "after other calls: the same bits");
        int nw = dfl_nworkers(); dfl_set_nworkers(4); dfl_det_empty_caches(); val(2, &D, NX, x, c, &o, 1, F2); dfl_set_nworkers(nw); ok(!memcmp(F, F2, sizeof F), "four threads: the same bits");
        dfl_design_free(&D);
    }
}
static void inner(int j, void *v) { ((int *) v)[j] = dfl_shortcuts(); }
static void theswitch(void)
{
    dfl_design D, T; double x = -2.86, a, b, d, p = 0.05, q1, q2, q3; dfl_design_trend(0, &D, ERR, sizeof ERR); dfl_design_trend(-1, &T, ERR, sizeof ERR);
    val(2, &D, 1, &x, 0.0, NULL, 1, &a); val(2, &D, 1, &x, 0.0, NULL, 0, &b);
    ok(dfl_shortcuts() == 1, "on by default");
    dfl_set_shortcuts(0); ok(dfl_shortcuts() == 0, "off"); val(2, &D, 1, &x, 0.0, NULL, -1, &d); ok(d == b, "off: the method"); val(2, &D, 1, &x, 0.0, NULL, 1, &d); ok(d == a, "a call may say so itself");
    dfl_shortcuts_thread(1); ok(dfl_shortcuts() == 1, "on for this thread"); val(2, &D, 1, &x, 0.0, NULL, -1, &d); ok(d == a, "on for this thread: the coefficients");
    int w[64], n = 0; dfl_set_nworkers(4); dfl_parfor(64, inner, w); for (int i = 0; i < 64; i++) n += w[i]; ok(n == 64, "the workers follow the calling thread");
    dfl_shortcuts_thread(-1); ok(dfl_shortcuts() == 0, "as set for all"); dfl_parfor(64, inner, w); n = 0; for (int i = 0; i < 64; i++) n += w[i]; ok(n == 0, "the workers too");
    dfl_set_shortcuts(1); val(2, &D, 1, &x, 0.0, NULL, -1, &d); ok(d == a, "on again");
    /* a quantile with another start or tolerance, and verified = 1: the method */
    dfl_det_opts o; dfl_det_defaults(&o); o.shortcuts = 0; dfl_det_quantile(&D, 1, &p, 0.0, -2.0, NAN, &o, &q1, ERR, sizeof ERR); o.shortcuts = 1; dfl_det_quantile(&D, 1, &p, 0.0, -2.0, NAN, &o, &q2, ERR, sizeof ERR); ok(q1 == q2, "x0: the method");
    dfl_det_quantile(&D, 1, &p, 0.0, NAN, NAN, &o, &q3, ERR, sizeof ERR); chk(fabs(q3 - q1), 1e-9, "the quantile");
    o.verified = 1; dfl_det_dist(2, &D, 1, &x, 0.0, &o, &d, ERR, sizeof ERR); ok(d == b, "verified = 1: the method");
    /* two elements of one law in one call, one with and one without */
    const dfl_design *Ds[2] = {&D, &D}; double xs[2] = {x, x}, cs[2] = {0, 0}, y[2]; dfl_det_opts oo[2]; dfl_det_defaults(&oo[0]); oo[1] = oo[0]; oo[0].shortcuts = 0;
    ok(!dfl_det_dist_each(2, 2, Ds, xs, cs, oo, y, ERR, sizeof ERR) && y[0] == b && y[1] == a, "one law with and without in one call");
    dfl_design_free(&D); dfl_design_free(&T);
}
/* laws whose guard hands on a part of their values (a fixed start and c > 1; one side of the law): a long vector from empty caches,
 * and after a value that was handed on, the same bits.  Until 31 December 2026 one value handed on, of whatever argument, sent
 * the later calls of its law to the method (1.4e-12 in F for the first law) */
static void handed(void)
{
    static const struct { int d; double c, c0, g0, z, lo; } L[4] = {
        {4, 3.2861705049872398, 13.299029264599085, -29.609855579017719, -6, 5},
        {2, 2.9650011771358549, 0, -7.9187025833501332, 2, -4},
        {3, 3.3284726461861283, 0, 12.197686142840801, 2, -4},
        {1, 3.0408808638807385, -5.764862266369164, -22.76754044915802, 2, -4}};
    static double x[450], a[450], b[450]; double l = 0.5, F; char e[512], w[700]; int nh = 0;
    for (int t = 0; t < 4; t++) {
        dfl_design D; dfl_det_opts o;
        if (L[t].d < 4 ? dfl_design_trend(L[t].d - 1, &D, e, sizeof e) : dfl_design_perron('A', 1, &l, &D, e, sizeof e)) { ok(0, e); continue; }
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.c0 = L[t].c0; o.gamma0 = L[t].g0; o.shortcuts = 1;
        for (int i = 0; i < 450; i++) x[i] = L[t].lo + 2.0 * i / 449;
        for (int kind = 1; kind < 3; kind++) {
            dfl_det_empty_caches();
            int rc = dfl_det_dist(kind, &D, 450, x, L[t].c, &o, a, e, sizeof e);
            dfl_det_empty_caches();
            rc = rc || dfl_det_dist(2, &D, 1, &L[t].z, L[t].c, &o, &F, e, sizeof e);
            nh += dfl_det_par_handed(&D, L[t].c, &o) > 0;
            rc = rc || dfl_det_dist(kind, &D, 450, x, L[t].c, &o, b, e, sizeof e);
            snprintf(w, sizeof w, "handed on: law %d, kind %d: %s", t, kind, rc ? e : "a long vector depends on a value asked before"); ok(!rc && !memcmp(a, b, sizeof a), w);
        }
        dfl_design_free(&D);
    }
    ok(nh == 8, "handed on: the value asked first was not handed on");
}
int main(int argc, char **argv)
{
    classical(argc > 1 ? argv[1] : "test"); fits(); theswitch();
    { int n; dfl_set_shortcuts(1); ok(history_check(&n, stdout) == 0, "a value depends on the calls before it"); NC += n; }
    { int n; dfl_set_shortcuts(1); ok(infinite_check(&n, stdout) == 0, "a quantile is wrong where the density is infinite"); NC += n; }
    handed();
    printf("%d checks, %d failed\n", NC, NF);
    return NF > 0;
}
