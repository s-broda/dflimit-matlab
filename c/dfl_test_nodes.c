/* dfl_test_nodes.c: the transform a panel of sixteen nodes at a time (dfl_par_nodes.h) against node after node: the turning side and the
 * peak above the unit root; the laws of one regime by blocks against their closed form; the checks of test/nodes.jl of DFLimit.jl.  Then
 * the distribution function and the density against stored values of that package (test/nodes_ref.txt), and the thread counts.
 *   ./dfl_test_nodes test/nodes_ref.txt */
#include "dfl_par_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int NC = 0, NF = 0; static double WORST = 0; static char ERR[1024];
static void sec(const char *s)
{
    static int n0 = 0, f0 = 0; static char last[200] = "";
    if (*last) printf("%-84s %5d checks, %d failed, largest %.2e\n", last, NC - n0, NF - f0, WORST);
    snprintf(last, sizeof last, "%s", s); n0 = NC; f0 = NF; WORST = 0; fflush(stdout);
}
static void chk(double d, double tol, const char *what) { NC++; if (!(d <= WORST)) WORST = d; if (!(d < tol)) { NF++; printf("FAIL %s: %.3g, tolerance %.1g\n", what, d, tol); } }
static void ok(int c, const char *what) { NC++; if (!c) { NF++; printf("FAIL %s (%s)\n", what, ERR); } }

static double VB[2] = {0.3, 0.7}, VO[3] = {1.0, 2.0, 0.6};
static dfl_vol V3 = {3, VB, VO, NULL};
/* t2 trend(2), L9 ltrend(9), C:0.3,0.5 Perron's model C with its breaks */
static int design(const char *s, dfl_design *D)
{
    if (*s == 't') return dfl_design_trend(atoi(s + 1), D, ERR, sizeof ERR);
    if (*s == 'L') return dfl_design_ltrend(atoi(s + 1), D, ERR, sizeof ERR);
    double l[32]; int q = 0; const char *p = s + 2;
    while (*p && q < 32) { char *e; l[q++] = strtod(p, &e); p = *e == ',' ? e + 1 : e; }
    return dfl_design_perron(*s, q, l, D, ERR, sizeof ERR);
}
typedef struct { const char *d; double c; int start; double g0, c0, gls; int reg; } law_t;
static int build(const law_t *l, dfl_design *D, par_law **Q)
{
    if (design(l->d, D)) return 1;
    par_args_t a = {l->c0, l->start, l->g0, l->gls == 0 ? NAN : l->gls, l->reg ? &V3 : NULL};
    return par_law_build(D, l->c, &a, Q, ERR, sizeof ERR);
}
static const law_t NL[] = {{"t-1", -10, 0, 0, -10, 0, 0}, {"t1", -5, 0, 0, -5, 0, 0}, {"C:0.4", -20, 0, 0, -20, 0, 0}, {"t0", -10, 0, 0, -10, 0, 1}, {"t0", -10, 1, 2, -10, 0, 0}, {"t0", -10, 2, 0, -10, 0, 0},
    {"t1", -10, 0, 0, -10, -13.5, 0}, {"t-1", 1, 0, 0, 0, 0, 0}, {"t1", 5, 0, 0, 0, 0, 0}, {"t0", 2, 0, 0, 2, 0, 0}, {"t0", 2, 0, 0, 5, 0, 0}, {"t0", 4, 1, 2, 1, 0, 0}, {"t1", 2, 0, 0, 3, -13.5, 0}, {"t0", -10, 0, 0, 5, 0, 0}};
static const law_t BL[] = {{"t0", 1, 0, 0, 0, 0, 0}, {"t1", 6, 0, 0, 6, 0, 0}, {"C:0.3", 3, 0, 0, -5, 0, 0}, {"t0", 2, 1, 2, 0, 0, 0}, {"t1", 3, 0, 0, 0, -13.5, 0}, {"t0", 10, 0, 0, 0, 0, 0}, {"t1", -5, 1, 3, 0, -10, 0},
    {"t0", -10, 1, 2, -10, -7, 0}, {"L9", -5, 0, 0, 0, 0, 0}, {"t12", 0, 0, 0, 0, -13.5, 0}, {"B:0.1,0.22,0.34,0.46,0.58,0.7,0.82", -5, 0, 0, -5, 0, 0}, {"B:0.05,0.1,0.15,0.2,0.25", 2, 1, 2, 0, 0, 0},
    {"C:0.05,0.1,0.15,0.2,0.25,0.3,0.35", -5, 1, 2, 0, 0, 0}};

int main(int argc, char **argv)
{
    FILE *f = argc > 1 ? fopen(argv[1], "r") : NULL; char line[1024], d[200], key[260];
    if (!f) { puts("usage: dfl_test_nodes test/nodes_ref.txt"); return 2; }
    dfl_set_shortcuts(0);
    sec("the panels of sixteen nodes against node after node");
    for (size_t k = 0; k < sizeof NL / sizeof *NL; k++) {
        dfl_design D; par_law *Q; if (build(&NL[k], &D, &Q)) { ok(0, NL[k].d); continue; }
        for (int sg = 1; sg >= -1; sg -= 2) {
            cdouble v, w, a, b; if (par_npsid(Q, 0, sg, &v, &w)) continue;
            snprintf(key, sizeof key, "%s c %g c0 %g g %g gls %g, side %d", NL[k].d, NL[k].c, NL[k].c0, NL[k].g0, NL[k].gls, sg);
            if (sg * NL[k].c0 > 0) ok(par_break2(Q, sg, 1) == par_break2(Q, sg, 0), "the break");
            for (double L = -9; L < 13.1; L += 1.3) {
                par_psid(Q, L, sg, &a, &b); ok(!par_npsid(Q, L, sg, &v, &w), key);
                chk(hypot(creal(a) - creal(v), cimag(a) - cimag(v)), 1e-12, key); chk(hypot(creal(b) - creal(w), cimag(b) - cimag(w)), 1e-12, key);
            }
        }
        par_law_free(Q); dfl_design_free(&D);
    }
    sec("one regime by blocks against the closed form");
    for (size_t k = 0; k < sizeof BL / sizeof *BL; k++) {
        dfl_design D; par_law *Q, *C; double p[3] = {0.01, 0.4, 0.97}, x[3], a[3], b[3]; char o[3];
        if (build(&BL[k], &D, &Q)) { ok(0, BL[k].d); continue; }
        dfl_design_free(&D); par_fast_set(PAR_FAST_ALL & ~PAR_FAST_BLOCKS); int rc = build(&BL[k], &D, &C); par_fast_set(-1); ok(!rc, BL[k].d); if (rc) continue;
        snprintf(key, sizeof key, "%s c %g c0 %g g %g gls %g", BL[k].d, BL[k].c, BL[k].c0, BL[k].g0, BL[k].gls);
        for (int i = 0; i < 3; i++) ok(!par_quantile1(Q, p[i], -1.5, 1e-3, &x[i], ERR, sizeof ERR), key);
        for (int kind = 2; kind >= 1; kind--) {
            par_values_own(Q, kind, 3, x, a, o); par_values_own(C, kind, 3, x, b, o);
            for (int i = 0; i < 3; i++) chk(fabs(a[i] - b[i]), kind == 2 ? 1e-11 : 1e-10, key);
        }
        par_law_free(Q); par_law_free(C); dfl_design_free(&D);
    }
    for (int th = 1; th <= 4; th += 3) {
        rewind(f); dfl_set_nworkers(th); dfl_det_empty_caches();
        sec(th == 1 ? "stored values of DFLimit.jl, one thread" : "the same, four threads");
        while (fgets(line, sizeof line, f)) {
            law_t l; double x, F, g, v; if (*line == '#') continue;
            if (sscanf(line, "%199s %lf %d %lf %lf %lf %d %lf %lf %lf", d, &l.c, &l.start, &l.g0, &l.c0, &l.gls, &l.reg, &x, &F, &g) != 10) { ok(0, line); continue; }
            dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); if (design(d, &D)) { ok(0, d); continue; }
            o.start = l.start; o.gamma0 = l.g0; o.c0 = l.c0; if (l.gls != 0) o.gls = l.gls; if (l.reg) o.vol = &V3;
            line[strcspn(line, "\n")] = 0;
            for (int kind = 2; kind >= 1; kind--) { ok(!dfl_det_dist(kind, &D, 1, &x, l.c, &o, &v, ERR, sizeof ERR), line); chk(fabs(v - (kind == 2 ? F : g)), 1e-9, line); }
            dfl_design_free(&D);
        }
    }
    fclose(f); sec("");
    printf("dfl_test_nodes: %d checks, %d failed\n", NC, NF);
    return NF > 0;
}
