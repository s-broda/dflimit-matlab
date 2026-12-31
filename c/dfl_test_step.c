/* dfl_test_step.c: the regimes by two sweeps (dfl_det_step.c, the model det_step_model of dfl_det_path.c: the transform whose
 * cost is linear in the number of regimes, which det_vol_args takes from DFL_STEP_MIN regimes on) and the variance profile
 * estimated from a series (dfl_variance_profile), against the Julia engine (reference values of c/test/step_ref.jl in
 * test/step_ref.txt, first argument; the tags in the header of that file; the Treasury bill series of the lead paper's
 * illustration is test/tb3ms.txt beside it), and the checks of test/extensions/order_n.jl and test/extensions/profile.jl of
 * DFLimit.jl: the two routes against each other at 18 and 55 regimes (the determinant at complex and real arguments, also
 * with the terminal value b_1 = 0, t_*, the distribution function, the density and the 5% point; at 55 regimes the model
 * with a functional per regime with the thinned Nystrom estimate of t_*, DET_NYSTROM_M = 5, as there), the choice of the
 * model (the threshold, the seasonal statistic, the refusals), many regimes of equal variance against the engine without
 * regimes and a path written with every regime cut in two, a regime of negligible variance, the checked computation and the
 * router; the profile against the values of the Julia engine, its p-values and 5% points at the Treasury bill series, its
 * rule (the observation after a jump, the first observations, the share of the months from October 1979) and its
 * refusals.  Each value line carries its tolerance; the program reports the number of comparisons and the largest deviation
 * of each group, and fails if any value is outside its tolerance.  "noroutes" as an argument skips the model with a
 * functional per regime (the routes against each other), which takes most of the time. */
#include "dflimit.h"
#include "dfl_det_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

typedef struct { const char *name; int n, fail; double worst, worst_rel_tol; } group_t;
static group_t G[64]; static int NG = 0; static char GNAMES[64][48];
static group_t *grp(const char *name)
{
    for (int i = 0; i < NG; i++) if (!strcmp(G[i].name, name)) return &G[i];
    snprintf(GNAMES[NG], sizeof GNAMES[NG], "%s", name); G[NG].name = GNAMES[NG];
    return &G[NG++];
}
static int VERB = 0, ROUTES = 1;
static void check(const char *gname, double got, double want, double tol, const char *what)
{
    group_t *g = grp(gname); g->n++;
    double d = fabs(got - want);
    if (isnan(want) && isnan(got)) d = 0;
    if (isinf(want) && got == want) d = 0;
    if (!(d <= tol)) { g->fail++; printf("FAIL %-10s %s: %.17g vs %.17g (diff %.2e, tol %.1e)\n", gname, what, got, want, d, tol); }
    else if (VERB) printf("ok   %-10s %s: %.17g (diff %.2e)\n", gname, what, got, d);
    if (d > g->worst) g->worst = d;
    if (tol > 0 && d / tol > g->worst_rel_tol) g->worst_rel_tol = d / tol;
}
static void checkerr(const char *gname, int rc, const char *err, const char *frag, const char *what)
{
    int ok = rc != 0 && strstr(err, frag) != NULL;
    group_t *g = grp(gname); g->n++;
    if (!ok) { g->fail++; printf("FAIL %-10s %s: rc %d, \"%s\" without \"%s\"\n", gname, what, rc, rc ? err : "", frag); }
    else if (VERB) printf("ok   %-10s %s: %s\n", gname, what, err);
}
static double now(void) { struct timespec ts; timespec_get(&ts, TIME_UTC); return ts.tv_sec + 1e-9 * ts.tv_nsec; }      /* (C11; MSVC has it too) */

#define MAXD 16
static dfl_design DS[MAXD], DF[MAXD]; static int HAVEDF[MAXD];
static double num(char **p)
{
    while (**p == ' ') (*p)++;
    if (!strncmp(*p, "NaN", 3)) { *p += 3; return NAN; }
    if (!strncmp(*p, "Inf", 3)) { *p += 3; return INFINITY; }
    if (!strncmp(*p, "-Inf", 4)) { *p += 4; return -INFINITY; }
    return strtod(*p, p);
}
static int inum(char **p) { return (int) num(p); }
static int word(char **p, char *w, int len) { int k = 0; while (**p == ' ') (*p)++; while (**p && **p != ' ' && **p != '\n' && k < len - 1) w[k++] = *(*p)++; w[k] = 0; return k; }
static int read_design(char *p, int id)
{
    char err[512], kind[32]; word(&p, kind, sizeof kind);
    int rc = 1;
    if (!strcmp(kind, "trend")) rc = dfl_design_trend(inum(&p), &DS[id], err, sizeof err);
    else if (!strcmp(kind, "perron")) {
        char m[4]; word(&p, m, sizeof m); int q = inum(&p); double lam[8];
        for (int i = 0; i < q; i++) lam[i] = num(&p);
        rc = dfl_design_perron(m[0], q, lam, &DS[id], err, sizeof err);
    }
    if (rc) printf("FAIL design %d: %s\n", id, err);
    return rc;
}
static const dfl_design *design_of(int did, int first)
{
    if (!first) return &DS[did];
    if (!HAVEDF[did]) { char e[256]; if (dfl_design_detrend_first(&DS[did], &DF[did], e, sizeof e)) { printf("FAIL detrend_first of design %d: %s\n", did, e); return NULL; } HAVEDF[did] = 1; }
    return &DF[did];
}
/* the paths: B regimes of equal length, breaks k/B */
typedef struct { int B; double *b, *om; } path_t;
static path_t PS[8];
/* <var> = did pid nc c.. start gls first */
typedef struct { int did, pid, nc, start, first; double gls; const dfl_design *D; double *cs; } rvar;
static void read_var(char **p, rvar *rv, dfl_vol *v)
{
    rv->did = inum(p); rv->pid = inum(p); rv->nc = inum(p);
    rv->cs = malloc(rv->nc * sizeof(double));
    for (int i = 0; i < rv->nc; i++) rv->cs[i] = num(p);
    v->nreg = PS[rv->pid].B; v->breaks = PS[rv->pid].b; v->omega = PS[rv->pid].om; v->c = rv->cs;
    rv->start = inum(p); rv->gls = num(p); rv->first = inum(p);
    rv->D = design_of(rv->did, rv->first);
}
static void var_str(char *buf, size_t len, const rvar *rv)
{
    snprintf(buf, len, "design %d%s, %d regimes, c[0] %g, %s start%s", rv->did, rv->first ? " (detrended first)" : "", rv->nc, rv->cs[0],
             rv->start == 2 ? "stationary" : "zero", isnan(rv->gls) ? "" : ", GLS");
}
static void var_opts(const rvar *rv, dfl_vol *v, double c0, dfl_det_opts *o) { dfl_det_defaults(o); o->vol = v; o->c0 = c0; o->start = rv->start; o->gls = rv->gls; }
/* the model by two sweeps and the model with a functional per regime of a variant (the latter with the Nystrom estimate of
 * DET_NYSTROM_M = 16 at 18 regimes and 5 beyond, as in test/extensions/order_n.jl) */
static det_vmodel *step_of(const rvar *rv, dfl_vol *v, char *err, size_t errlen) { return det_step_model(rv->D, v, rv->cs, rv->start, rv->gls, err, errlen); }
static det_vmodel *vol_of(const rvar *rv, dfl_vol *v, char *err, size_t errlen) { return det_vol_model(rv->D, v, rv->cs, rv->start, 0.0, rv->gls, NAN, err, errlen); }
static int nys_of(int B) { return B <= 18 ? 16 : 5; }

/* a path of B regimes of equal length with the standard deviations of test/extensions/order_n.jl (roughpath) */
static void roughpath(int B, double *br, double *om)
{
    for (int k = 1; k <= B; k++) om[k - 1] = exp(1.3 * sin(1.7 * k) + 0.6 * cos(0.37 * k * k));
    for (int k = 1; k < B; k++) br[k - 1] = (double) k / B;
}

/* the series of the profile tests */
static double *SER[8]; static int NSER[8];
static int read_tb3ms(const char *ref, int sid)
{
    char path[1024]; snprintf(path, sizeof path, "%s", ref);
    char *sl = strrchr(path, '/'), *bs = strrchr(path, '\\');      /* either separator: the Windows job passes test\step_ref.txt */
    if (bs && (!sl || bs > sl)) sl = bs;
    if (sl) sl[1] = 0; else path[0] = 0;
    strncat(path, "tb3ms.txt", sizeof path - strlen(path) - 1);
    FILE *f = fopen(path, "r"); if (!f) { printf("FAIL no %s\n", path); return 1; }
    char line[256]; double *y = malloc(2000 * sizeof(double)); int n = 0;
    while (fgets(line, sizeof line, f) && n < 2000) { if (line[0] == '#' || line[0] == '\n') continue; y[n++] = atof(line); }
    fclose(f);
    SER[sid] = y; NSER[sid] = n;
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */
/* the checks of test/extensions/order_n.jl that need no reference values */
static void choice_checks(void)
{
    char err[1024]; dfl_design T1, B4; double l4 = 0.4;
    dfl_design_trend(1, &T1, err, sizeof err); dfl_design_perron('B', 1, &l4, &B4, err, sizeof err);
    double br[64], om[64];
    check("choice", DFL_STEP_MIN, 6, 0, "DFL_STEP_MIN is 6");
    int Bs[4] = {5, 6, 40, 9};
    for (int i = 0; i < 4; i++) {
        int B = Bs[i]; roughpath(B, br, om); dfl_vol v = {B, br, om, NULL};
        dfl_det_opts o; dfl_det_defaults(&o); o.vol = &v; det_vmodel *VM = NULL; double c1;
        int rc = det_vol_args("f", &T1, 0.0, &o, 0, 0, &VM, &c1, err, sizeof err);
        char w[96]; snprintf(w, sizeof w, "trend(1), %d regimes: the model %s", B, B >= 6 ? "by two sweeps" : "with a functional per regime");
        check("choice", rc ? -1 : VM ? VM->step : -2, B >= 6 ? 1 : 0, 0, w);
        det_vol_release(VM); VM = NULL;
        if (B == 40) {
            rc = det_vol_args("f", &T1, 0.0, &o, 1, 0, &VM, &c1, err, sizeof err);
            check("choice", rc ? -1 : VM ? VM->step : -2, 0, 0, "40 regimes with dense = 1 (the seasonal statistic): the model with a functional per regime");
            det_vol_release(VM); VM = NULL;
            int s0 = DFL_STEP_MIN; DFL_STEP_MIN = INT_MAX;
            rc = det_vol_args("f", &T1, 0.0, &o, 0, 0, &VM, &c1, err, sizeof err);
            DFL_STEP_MIN = s0;
            check("choice", rc ? -1 : VM ? VM->step : -2, 0, 0, "40 regimes with DFL_STEP_MIN = INT_MAX: the model with a functional per regime");
            det_vol_release(VM); VM = NULL;
        }
        if (B == 9) {
            dfl_det_opts os = o; os.start = DFL_START_STAT;
            rc = det_vol_args("f", &T1, -3.0, &os, 0, 0, &VM, &c1, err, sizeof err);
            check("choice", rc ? -1 : VM ? VM->step : -2, 1, 0, "9 regimes, a stationary start: by two sweeps");
            det_vol_release(VM); VM = NULL;
            dfl_det_opts og = o; og.gls = -17;
            rc = det_vol_args("f", &B4, 0.0, &og, 0, 0, &VM, &c1, err, sizeof err);
            check("choice", rc ? -1 : VM ? VM->step : -2, 1, 0, "9 regimes, GLS detrending: by two sweeps");
            det_vol_release(VM); VM = NULL;
            double x = -3, out;
            dfl_det_opts of = o; of.start = DFL_START_FIXED; of.gamma0 = 1;
            checkerr("choice", dfl_det_dist_old(2, &T1, 1, &x, -2.0, &of, &out, err, sizeof err), err, "fixed start", "9 regimes: a fixed start is refused");
            checkerr("choice", dfl_det_dist_old(2, &T1, 1, &x, 0.0, &os, &out, err, sizeof err), err, "c < 0", "9 regimes: the stationary start needs c < 0 on the first regime");
            /* the seasonal statistic keeps its model whatever the threshold */
            dfl_design T0; dfl_design_trend(0, &T0, err, sizeof err);
            double h1 = NAN, h2 = NAN;
            dfl_hegy_t3(2, &T0, 1, &x, 0.0, &o, &h1, err, sizeof err);
            int s0 = DFL_STEP_MIN; DFL_STEP_MIN = INT_MAX; dfl_det_empty_caches();
            dfl_hegy_t3(2, &T0, 1, &x, 0.0, &o, &h2, err, sizeof err);
            DFL_STEP_MIN = s0;
            check("choice", h1, h2, 0, "the seasonal t-ratio at 9 regimes: the same value whatever the threshold");
            dfl_design_free(&T0);
        }
    }
    dfl_vol v1 = {1, NULL, NULL, NULL}; dfl_det_opts o1; dfl_det_defaults(&o1); o1.vol = &v1; det_vmodel *VM = (det_vmodel *) 1; double c1 = NAN;
    int rc = det_vol_args("f", &T1, -2.0, &o1, 0, 0, &VM, &c1, err, sizeof err);
    check("choice", rc || VM != NULL, 0, 0, "one regime: no model (the engine itself)");
    dfl_design_free(&T1); dfl_design_free(&B4);
}
static void many_checks(void)
{
    char err[1024]; dfl_design D[3]; double l4 = 0.4, l5 = 0.4871;
    dfl_design_trend(1, &D[0], err, sizeof err); dfl_design_perron('C', 1, &l4, &D[1], err, sizeof err); dfl_design_trend(0, &D[2], err, sizeof err);
    double xs[3] = {-3.41, -4.2, -2.86};
    double *br = malloc(1000 * sizeof(double));
    /* equal variances: the engine without regimes */
    for (int d = 0; d < 3; d++) for (int bi = 0; bi < 2; bi++) {
        int B = bi ? 661 : 240;
        for (int k = 1; k < B; k++) br[k - 1] = (double) k / B;
        dfl_vol v = {B, br, NULL, NULL};
        for (int st = 0; st < 2; st++) {
            double c = st ? -7.0 : 0.0, F1 = NAN, F0 = NAN;
            dfl_det_opts o; dfl_det_defaults(&o); o.start = st ? DFL_START_STAT : DFL_START_ZERO;
            dfl_det_opts ov = o; ov.vol = &v; det_vmodel *VM = NULL; double c1;
            if (!st) { det_vol_args("f", &D[d], c, &ov, 0, 0, &VM, &c1, err, sizeof err); check("many", VM ? VM->step : -1, 1, 0, "equal variances: by two sweeps"); det_vol_release(VM); }
            int rc = dfl_det_dist_old(2, &D[d], 1, &xs[d], c, &ov, &F1, err, sizeof err);
            if (rc) printf("  (%s)\n", err);
            dfl_det_dist_old(2, &D[d], 1, &xs[d], c, &o, &F0, err, sizeof err);
            char w[128]; snprintf(w, sizeof w, "design %d, %d regimes of equal variance, %s start: against the engine without regimes", d, B, st ? "stationary" : "zero");
            check("many", F1, F0, 1e-10, w);
        }
    }
    {
        int B = 661; for (int k = 1; k < B; k++) br[k - 1] = (double) k / B;
        dfl_vol v = {B, br, NULL, NULL}; double p = 0.05, q1 = NAN, q0 = NAN;
        dfl_det_opts o; dfl_det_defaults(&o); dfl_det_opts ov = o; ov.vol = &v;
        dfl_det_quantile_old(&D[0], 1, &p, 0.0, -3.4, 1e-10, &ov, &q1, err, sizeof err);
        dfl_det_quantile_old(&D[0], 1, &p, 0.0, -3.4, 1e-10, &o, &q0, err, sizeof err);
        check("many", q1, q0, 1e-8, "trend(1), 661 regimes of equal variance: the 5% point against the engine without regimes");
    }
    /* one regime per observation with unequal variances: the path written with every regime cut in two is the same path */
    {
        double *om = malloc(400 * sizeof(double)), *om2 = malloc(800 * sizeof(double)), *b1 = malloc(400 * sizeof(double)), *b2 = malloc(800 * sizeof(double));
        roughpath(400, b1, om); for (int k = 0; k < 800; k++) om2[k] = om[k / 2]; for (int k = 1; k < 800; k++) b2[k - 1] = (double) k / 800;
        dfl_vol v1 = {400, b1, om, NULL}, v2 = {800, b2, om2, NULL};
        dfl_design C5; dfl_design_perron('C', 1, &l5, &C5, err, sizeof err);
        const dfl_design *Ds[2] = {&D[0], &C5}; double x0[2] = {-3.6, -5.0};
        for (int d = 0; d < 2; d++) {
            double x[3] = {x0[d] - 1, x0[d], x0[d] + 1}, F1[3], F2[3];
            dfl_det_opts o; dfl_det_defaults(&o); o.vol = &v1; dfl_det_dist_old(2, Ds[d], 3, x, 0.0, &o, F1, err, sizeof err);
            o.vol = &v2; dfl_det_dist_old(2, Ds[d], 3, x, 0.0, &o, F2, err, sizeof err);
            for (int i = 0; i < 3; i++) check("many", F1[i], F2[i], 1e-11, d ? "perron C at 0.4871: 400 regimes against the same path written with 800" : "trend(1): 400 regimes against the same path written with 800");
            check("many", 0 < F1[0] && F1[0] < F1[1] && F1[1] < F1[2] && F1[2] < 1, 1, 0, "the distribution function increases in (0, 1)");
        }
        dfl_design_free(&C5); free(om); free(om2); free(b1); free(b2);
    }
    free(br);
    for (int d = 0; d < 3; d++) dfl_design_free(&D[d]);
}
static void negligible_checks(void)
{
    /* (the model with a functional per regime loses the value from a ratio of standard deviations of about 1e7; here an
     * interior, a break-date and the last regime with a standard deviation of 1e-8 and of 1e-14 times its own give the value
     * of the limit 1e-6, to which the transform converges, without a warning) */
    char err[1024]; dfl_design D[2]; double l4 = 0.4;
    dfl_design_trend(1, &D[0], err, sizeof err); dfl_design_perron('C', 1, &l4, &D[1], err, sizeof err);
    double om0[120], om[120], br[119], x0[2] = {-3.6, -5.0}, eps[3] = {1e-6, 1e-8, 1e-14};
    roughpath(120, br, om0);
    int pos[3] = {37, 49, 120};
    for (int d = 0; d < 2; d++) for (int ip = 0; ip < 3; ip++) {
        double F[3];
        for (int e = 0; e < 3; e++) {
            memcpy(om, om0, sizeof om); om[pos[ip] - 1] *= eps[e];
            dfl_vol v = {120, br, om, NULL}; dfl_det_opts o; dfl_det_defaults(&o); o.vol = &v;
            int rc = dfl_det_dist_old(2, &D[d], 1, &x0[d], 0.0, &o, &F[e], err, sizeof err);
            if (rc) F[e] = NAN;
            char w[128]; snprintf(w, sizeof w, "design %d, regime %d of 120 at %g of its standard deviation: no warning", d, pos[ip], eps[e]);
            check("negligible", dfl_det_warning() != NULL, 0, 0, w);
        }
        char w[128]; snprintf(w, sizeof w, "design %d, regime %d of 120 at 1e-8 and 1e-14 of its standard deviation against 1e-6", d, pos[ip]);
        check("negligible", F[1], F[0], 1e-9, w); check("negligible", F[2], F[0], 1e-9, w);
        check("negligible", 0 < F[0] && F[0] < 1, 1, 0, "the value lies in (0, 1)");
    }
    for (int d = 0; d < 2; d++) dfl_design_free(&D[d]);
}
static void checked_checks(void)
{
    char err[1024]; dfl_design T1; dfl_design_trend(1, &T1, err, sizeof err);
    double br[29], om[30], x = -3.5, F = NAN, Fv = NAN, f = NAN;
    roughpath(30, br, om);
    dfl_vol v = {30, br, om, NULL}; dfl_det_opts o; dfl_det_defaults(&o); o.vol = &v;
    dfl_det_dist_old(2, &T1, 1, &x, 0.0, &o, &F, err, sizeof err);
    dfl_det_dist_old(1, &T1, 1, &x, 0.0, &o, &f, err, sizeof err);
    dfl_det_opts ov = o; ov.verified = 1;
    dfl_det_dist_old(2, &T1, 1, &x, 0.0, &ov, &Fv, err, sizeof err);
    check("checked", Fv, F, 1e-9, "30 regimes: the checked computation against one evaluation");
    check("checked", dfl_det_warning() != NULL, 0, 0, "the checked computation does not warn");
    /* the router (ltratio_cdf, ltratio_pdf, ltratio_icdf with a design and vol) */
    dfl_spec S = {&T1, 0, DFL_START_ZERO, 0, NAN};
    double Fr = NAN, fr = NAN, q = NAN;
    dfl_engine_dist_ext_old(2, 1, &x, &S, 0.0, 0.0, DFL_ENGINE_AUTO, 0, 0, &v, 1.0, &Fr, err, sizeof err);
    dfl_engine_dist_ext_old(1, 1, &x, &S, 0.0, 0.0, DFL_ENGINE_AUTO, 0, 0, &v, 1.0, &fr, err, sizeof err);
    dfl_engine_icdf_ext_old(1, &F, &S, 0.0, 0.0, DFL_ENGINE_AUTO, 0, 1e-10, &v, 1.0, &q, err, sizeof err);
    check("checked", Fr, F, 0, "the router's distribution function is dist_cdf's");
    check("checked", fr, f, 1e-14, "the router's density");
    check("checked", q, x, 1e-7, "the router's quantile at F(-3.5)");
    /* the density is the derivative of the distribution function */
    double h = 1e-4, xd[2] = {x - h, x + h}, Fd[2];
    dfl_det_dist_old(2, &T1, 2, xd, 0.0, &o, Fd, err, sizeof err);
    check("checked", (Fd[1] - Fd[0]) / (2 * h), f, 1e-6, "the density against the central difference of the distribution function");
    dfl_design_free(&T1);
}
/* the rule of the profile and its refusals (test/extensions/profile.jl) */
static void profile_checks(void)
{
    char err[1024]; double br[2000], om[2000], om2[2000];
    int n = NSER[2]; const double *y = SER[2];
    double lam = 342.0 / 681; dfl_design T1, C, B;
    dfl_design_trend(1, &T1, err, sizeof err); dfl_design_perron('C', 1, &lam, &C, err, sizeof err); dfl_design_perron('B', 1, &lam, &B, err, sizeof err);
    check("prule", n, 681, 0, "the Treasury bill series has 681 observations");
    check("prule", y[0], 1.47, 0, "its first observation"); check("prule", y[n - 1], 3.0, 0, "its last observation");
    int rc = dfl_variance_profile(n, y, &C, 19, DFL_PROFILE_NULL, br, om, err, sizeof err);
    check("prule", rc, 0, 0, "the profile of the level and slope break");
    check("prule", om[342], om[343], 0, "the observation after the break takes the next one's");
    int eq = 1; for (int i = 1; i < 20; i++) if (om[i] != om[0]) eq = 0;
    check("prule", eq, 1, 0, "the first 20 observations take one value");
    double sall = 0, sm = 0; for (int i = 0; i < n; i++) { sall += om[i] * om[i]; if (i >= 342 && i < 378) sm += om[i] * om[i]; }
    check("prule", 0.48 < sm / sall && sm / sall < 0.52, 1, 0, "the 36 months from October 1979 carry half the variance");
    double s2 = 0; for (int i = 0; i < n; i++) s2 += om[i] * om[i] / n;
    check("prule", s2, 1, 1e-13, "the path is scaled: the integral of omega^2 is one");
    check("prule", br[0], 1.0 / 681, 0, "the first break is 1/n"); check("prule", br[n - 2], 680.0 / 681, 0, "the last break is (n - 1)/n");
    dfl_design Bf; dfl_design_detrend_first(&B, &Bf, err, sizeof err);
    dfl_variance_profile(n, y, &B, 19, DFL_PROFILE_NULL, br, om, err, sizeof err);
    dfl_variance_profile(n, y, &Bf, 19, DFL_PROFILE_NULL, br, om2, err, sizeof err);
    double d = 0; for (int i = 0; i < n; i++) d = fmax(d, fabs(om[i] - om2[i]));
    check("prule", d, 0, 0, "the statistic that detrends first has the trend functions of its design");
    dfl_variance_profile(n, y, &T1, 19, DFL_PROFILE_NULL, br, om, err, sizeof err);
    check("prule", om[342], 2.572141545798, 1e-9, "trend(1): observation 343 (the value of the package's test)");
    /* the size of a shift does not matter (the impulse fits it), nor do a level, a scale or a trend added to the series */
    const double *y1 = SER[1]; int n1 = NSER[1]; double ya[64], yb[64], l4 = 0.4; dfl_design C4; dfl_design_perron('C', 1, &l4, &C4, err, sizeof err);
    for (int k = 0; k < 3; k += 2) {
        for (int i = 0; i < n1; i++) { ya[i] = y1[i] - (i >= 20 ? 17.0 : 0.0); yb[i] = 3 * y1[i] + 7 + 0.5 * (i + 1); }
        double oa[64], ob[64], oc[64], b[64];
        dfl_variance_profile(n1, y1, &C4, k, DFL_PROFILE_NULL, b, oc, err, sizeof err);
        dfl_variance_profile(n1, ya, &C4, k, DFL_PROFILE_NULL, b, oa, err, sizeof err);
        dfl_variance_profile(n1, yb, &C4, k, DFL_PROFILE_NULL, b, ob, err, sizeof err);
        double da = 0, db = 0; for (int i = 0; i < n1; i++) { da = fmax(da, fabs(oa[i] - oc[i]) / oc[i]); db = fmax(db, fabs(ob[i] - oc[i]) / oc[i]); }
        check("prule", da, 0, 1e-8, k ? "lags 2: the size of the level shift does not matter" : "lags 0: the size of the level shift does not matter");
        check("prule", db, 0, 1e-8, k ? "lags 2: a level, a scale and a trend added do not matter" : "lags 0: a level, a scale and a trend added do not matter");
        check("prule", oc[20], oc[21], 0, "the observation after the break takes the next one's (n = 50)");
        double ol[64]; dfl_variance_profile(n1, y1, &C4, k, DFL_PROFILE_LEVEL, b, ol, err, sizeof err);
        double dl = 0; for (int i = 0; i < n1; i++) dl = fmax(dl, fabs(ol[i] - oc[i]));
        if (k == 2) check("prule", dl > 1e-3, 1, 0, "residuals level differ from null");
    }
    /* the refusals */
    double yz[60]; for (int i = 0; i < 60; i++) yz[i] = 0; for (int k = 1; k <= 60; k++) yz[k - 1] = (k > 1 ? yz[k - 2] : 0) + sin(3.1 * k) + 0.4 * cos(0.7 * k * k);
    checkerr("perr", dfl_variance_profile(60, yz, &T1, 0, 2, br, om, err, sizeof err), err, "null", "residuals other than null and level");
    checkerr("perr", dfl_variance_profile(60, yz, &T1, -1, DFL_PROFILE_NULL, br, om, err, sizeof err), err, "negative", "negative lags");
    double ynan[61]; memcpy(ynan, yz, sizeof yz); ynan[60] = NAN;
    checkerr("perr", dfl_variance_profile(61, ynan, &T1, 0, DFL_PROFILE_NULL, br, om, err, sizeof err), err, "finite", "a series that is not finite");
    checkerr("perr", dfl_variance_profile(12, yz, &T1, 4, DFL_PROFILE_NULL, br, om, err, sizeof err), err, "too few", "too few observations");
    double ylin[40]; for (int i = 0; i < 40; i++) ylin[i] = i + 1;
    checkerr("perr", dfl_variance_profile(40, ylin, &T1, 0, DFL_PROFILE_NULL, br, om, err, sizeof err), err, "zero", "a series without noise");
    check("perr", dfl_variance_profile(60, yz, &T1, 1, DFL_PROFILE_NULL, br, om, err, sizeof err), 0, 0, "a series with noise is accepted");
    dfl_design_free(&T1); dfl_design_free(&C); dfl_design_free(&B); dfl_design_free(&Bf); dfl_design_free(&C4);
}

/* ---------------------------------------------------------------------------------------------------------------- */
int main(int argc, char **argv)
{
    dfl_set_shortcuts(0);                            /* (this program checks the method: dfl_test_short.c has the shortcuts) */
    double w0 = now(); clock_t t0 = clock();
    const char *ref = argc > 1 ? argv[1] : "test/step_ref.txt";
    FILE *f = fopen(ref, "r"); if (!f) { printf("no reference file\n"); return 1; }
    for (int i = 2; i < argc; i++) { if (!strcmp(argv[i], "-v")) VERB = 1; if (!strcmp(argv[i], "noroutes")) ROUTES = 0; }
    if (read_tb3ms(ref, 2)) return 1;
    size_t LL = 1 << 17; char *line = malloc(LL), err[1024], what[600], vs[256];
    while (fgets(line, (int) LL, f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        char tag[32], *p = line; word(&p, tag, sizeof tag);
        if (!strcmp(tag, "design")) { int id = inum(&p); if (read_design(p, id)) return 1; }
        else if (!strcmp(tag, "path")) {
            int id = inum(&p), B = inum(&p); PS[id].B = B; PS[id].b = malloc(B * sizeof(double)); PS[id].om = malloc(B * sizeof(double));
            for (int i = 0; i < B; i++) PS[id].om[i] = num(&p);
            for (int k = 1; k < B; k++) PS[id].b[k - 1] = (double) k / B;
        } else if (!strcmp(tag, "sdval") || !strcmp(tag, "sdlit")) {
            int lit = !strcmp(tag, "sdlit"); rvar rv; dfl_vol v; read_var(&p, &rv, &v);
            double sr = num(&p), si = num(&p), tr = num(&p), ti = num(&p), dr = num(&p), di = num(&p), tol = num(&p);
            var_str(vs, sizeof vs, &rv);
            snprintf(what, sizeof what, "%s: D(%g%+gi, %g%+gi)%s", vs, sr, si, tr, ti, lit ? " with b_1 = 0" : "");
            det_vmodel *SM = step_of(&rv, &v, err, sizeof err);
            cdouble d = SM ? det_step_dval(SM, CPX(sr, si), CPX(tr, ti), lit) : CPX(NAN, NAN);
            check(lit ? "sdlit" : "sdval", cfabs(csub(d, CPX(dr, di))), 0, tol, what);
            if (ROUTES && !lit && SM) {
                /* the two routes: the model with a functional per regime (relative to max(1, |D|), as the Julia test: 1e-9;
                 * on the real axis beyond the first zero of D_0 1e-8) */
                DET_NYSTROM_M = nys_of(rv.nc);
                det_vmodel *VM = vol_of(&rv, &v, err, sizeof err);
                cdouble dv = VM ? det_vol_dval(VM, CPX(sr, si), CPX(tr, ti)) : CPX(NAN, NAN);
                check("routes", cfabs(csub(d, dv)) / fmax(1.0, cfabs(dv)), 0, ti == 0 && tr > 0 ? 1e-8 : 1e-9, what);
                det_vol_release(VM);
                DET_NYSTROM_M = 16;
            }
            det_vol_release(SM); free(rv.cs);
        } else if (!strcmp(tag, "ststar")) {
            rvar rv; dfl_vol v; read_var(&p, &rv, &v);
            double ts = num(&p), tol = num(&p), tsc = NAN, tsv = NAN; int m = 0, mv = 0;
            var_str(vs, sizeof vs, &rv);
            det_vmodel *SM = step_of(&rv, &v, err, sizeof err);
            if (!SM || det_step_tstar(SM, &tsc, &m, err, sizeof err)) tsc = NAN;
            check("ststar", tsc, ts, tol, vs);
            check("ststar", m, 1, 0, "a simple zero");
            if (ROUTES) {
                DET_NYSTROM_M = nys_of(rv.nc);
                det_vmodel *VM = vol_of(&rv, &v, err, sizeof err);
                if (!VM || det_vol_tstar(VM, &tsv, &mv, err, sizeof err)) tsv = NAN;
                check("routes", fabs(tsc - tsv) / tsv, 0, 1e-10, vs);
                det_vol_release(VM);
                DET_NYSTROM_M = 16;
            }
            det_vol_release(SM); free(rv.cs);
        } else if (!strcmp(tag, "sval")) {
            char fn[8]; word(&p, fn, sizeof fn); int kind = !strcmp(fn, "cdf") ? 2 : 1;
            rvar rv; dfl_vol v; read_var(&p, &rv, &v);
            double c0 = num(&p), x[32], refv[32], got[32], gv[32]; int n = inum(&p); for (int i = 0; i < n; i++) x[i] = num(&p);
            int nr = inum(&p); for (int i = 0; i < nr; i++) refv[i] = num(&p); double tol = num(&p);
            dfl_det_opts o; var_opts(&rv, &v, c0, &o);
            var_str(vs, sizeof vs, &rv);
            double tw = now();
            int rc = dfl_det_dist_old(kind, rv.D, n, x, rv.cs[0], &o, got, err, sizeof err);
            double tw1 = now();
            if (VERB) printf("     %s %s: %.3f s\n", fn, vs, tw1 - tw);
            for (int i = 0; i < n; i++) { snprintf(what, sizeof what, "%s %s at x = %g%s%s", fn, vs, x[i], rc ? ": " : "", rc ? err : ""); check(kind == 2 ? "scdf" : "spdf", rc ? NAN : got[i], refv[i], tol, what); }
            if (ROUTES) {
                int s0 = DFL_STEP_MIN; DFL_STEP_MIN = INT_MAX; DET_NYSTROM_M = nys_of(rv.nc);
                int rv2 = dfl_det_dist_old(kind, rv.D, n, x, rv.cs[0], &o, gv, err, sizeof err);
                DFL_STEP_MIN = s0; DET_NYSTROM_M = 16;
                double mx = 0; for (int i = 0; i < n; i++) mx = fmax(mx, fabs(gv[i] - got[i]));
                snprintf(what, sizeof what, "%s %s: the two routes on 13 points%s%s", fn, vs, rv2 ? ": " : "", rv2 ? err : "");
                check("routes", rv2 || rc ? NAN : mx, 0, 1e-11, what);
            }
            if (kind == 2) { int inc = 1; for (int i = 1; i < n; i++) if (!(got[i] > got[i - 1])) inc = 0; check("scdf", inc && got[0] > 0 && got[n - 1] < 1, 1, 0, "the distribution function increases in (0, 1)"); }
            free(rv.cs);
        } else if (!strcmp(tag, "squant")) {
            rvar rv; dfl_vol v; read_var(&p, &rv, &v);
            double c0 = num(&p), pp = num(&p), x0 = num(&p), x = num(&p), tol = num(&p), q = NAN, qv = NAN;
            dfl_det_opts o; var_opts(&rv, &v, c0, &o);
            var_str(vs, sizeof vs, &rv);
            int rc = dfl_det_quantile_old(rv.D, 1, &pp, rv.cs[0], x0, 1e-10, &o, &q, err, sizeof err);
            snprintf(what, sizeof what, "%s: p = %g%s%s", vs, pp, rc ? ": " : "", rc ? err : "");
            check("squant", rc ? NAN : q, x, tol, what);
            if (ROUTES) {
                int s0 = DFL_STEP_MIN; DFL_STEP_MIN = INT_MAX; DET_NYSTROM_M = nys_of(rv.nc);
                int rv2 = dfl_det_quantile_old(rv.D, 1, &pp, rv.cs[0], x0, 1e-10, &o, &qv, err, sizeof err);
                DFL_STEP_MIN = s0; DET_NYSTROM_M = 16;
                check("routes", rv2 ? NAN : qv, q, 1e-8, what);
            }
            free(rv.cs);
        } else if (!strcmp(tag, "series")) {
            int id = inum(&p), n = inum(&p); SER[id] = malloc(n * sizeof(double)); NSER[id] = n;
            for (int i = 0; i < n; i++) SER[id][i] = num(&p);
        } else if (!strcmp(tag, "prof")) {
            int sid = inum(&p), did = inum(&p), first = inum(&p), k = inum(&p), res = inum(&p), n = inum(&p);
            double *om = malloc(n * sizeof(double)), *got = malloc(n * sizeof(double)), *br = malloc(n * sizeof(double));
            for (int i = 0; i < n; i++) om[i] = num(&p);
            double tol = num(&p), mx = 0, d = 0;
            for (int i = 0; i < n; i++) mx = fmax(mx, fabs(om[i]));
            int rc = NSER[sid] == n ? dfl_variance_profile(n, SER[sid], design_of(did, first), k, res, br, got, err, sizeof err) : 1;
            for (int i = 0; i < n; i++) d = fmax(d, fabs(got[i] - om[i]));
            snprintf(what, sizeof what, "series %d (%d observations), design %d%s, lags %d, residuals %s%s%s", sid, n, did, first ? " (detrended first)" : "", k, res ? "level" : "null", rc ? ": " : "", rc ? err : "");
            check("profile", rc ? NAN : d, 0, tol * mx, what);
            free(om); free(got); free(br);
        } else if (!strcmp(tag, "pval") || !strcmp(tag, "pquant")) {
            int q = !strcmp(tag, "pquant");
            int sid = inum(&p), did = inum(&p), first = inum(&p); double gls = num(&p); int k = inum(&p), res = inum(&p);
            double a = num(&p), x0 = q ? num(&p) : NAN, want = num(&p), tol = num(&p);
            int n = NSER[sid]; double *br = malloc(n * sizeof(double)), *om = malloc(n * sizeof(double)), got = NAN;
            const dfl_design *D = design_of(did, first);
            double tw = now();
            int rc = dfl_variance_profile(n, SER[sid], D, k, res, br, om, err, sizeof err);
            dfl_vol v = {n, br, om, NULL};
            dfl_det_opts o; dfl_det_defaults(&o); o.vol = &v; o.gls = gls;
            if (!rc) rc = q ? dfl_det_quantile_old(D, 1, &a, 0.0, x0, 1e-10, &o, &got, err, sizeof err) : dfl_det_dist_old(2, D, 1, &a, 0.0, &o, &got, err, sizeof err);
            double tw1 = now();
            snprintf(what, sizeof what, "Treasury bill series, design %d%s%s, lags %d, residuals %s: %s at %.12g%s%s (%.2f s)", did, first ? " (detrended first)" : "", isnan(gls) ? "" : ", GLS",
                     k, res ? "level" : "null", q ? "the quantile" : "the p-value", a, rc ? ": " : "", rc ? err : "", tw1 - tw);
            if (VERB) printf("     %s\n", what);
            check(q ? "pquant" : "pval", rc ? NAN : got, want, tol, what);
            free(br); free(om);
        } else printf("unknown tag %s\n", tag);
    }
    fclose(f);
    choice_checks();
    many_checks();
    negligible_checks();
    checked_checks();
    profile_checks();
    int nall = 0, nfail = 0;
    printf("%-12s %8s %8s %12s %12s\n", "group", "values", "failed", "largest dev", "dev/tol");
    for (int i = 0; i < NG; i++) { printf("%-12s %8d %8d %12.2e %12.2e\n", G[i].name, G[i].n, G[i].fail, G[i].worst, G[i].worst_rel_tol); nall += G[i].n; nfail += G[i].fail; }
    printf("%d comparisons, %d failed, %.1f s cpu, %.1f s wall (%d threads)\n", nall, nfail, (double) (clock() - t0) / CLOCKS_PER_SEC, now() - w0, dfl_nworkers());
    free(line);
    return nfail > 0;
}
