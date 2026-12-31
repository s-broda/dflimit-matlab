/* dfl_test_start.c: the starts of the three t-ratios with and without regimes, GLS detrending with the first observation
 * weighted (dfl_design_weight_first) and the point-optimal statistic under a stationary start, against the Julia engine
 * (reference values of c/test/start_ref.txt, written by c/test/start_ref.jl; the tags are in the header of that file): the
 * distribution functions, densities and quantiles over the designs, statistics, starts and regimes, the large starts with
 * the finer grids, the refusals (a call that Julia refuses must be refused, and the other way round) and the NaN; the
 * other functions of the pair; and the values of the papers' examples to their printed digits, the span rules, the regimes
 * against the engine without them, the inversion on paths against the formula, and the wording of the refusals.
 *   ./dfl_test_start [ref file (default test/start_ref.txt)] [-v] */
#include "dflimit.h"
#include "dfl_det_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct { char name[32]; int n, fail; double worst; } group_t;
static group_t G[64]; static int NG = 0, VERB = 0;
static group_t *grp(const char *name)
{
    for (int i = 0; i < NG; i++) if (!strcmp(G[i].name, name)) return &G[i];
    snprintf(G[NG].name, sizeof G[NG].name, "%s", name);
    return &G[NG++];
}
static void check(const char *gname, double got, double want, double tol, const char *what)
{
    group_t *g = grp(gname); g->n++;
    double d = fabs(got - want);
    if (isnan(want)) { d = isnan(got) ? 0 : INFINITY; tol = 0; }
    if (isinf(want) && got == want) d = 0;
    if (!(d <= tol)) { g->fail++; printf("FAIL %-8s %.150s: %.17g vs %.17g (diff %.2e, tol %.1e)\n", gname, what, got, want, d, tol); }
    else if (VERB) printf("ok   %-8s %.150s: %.17g (diff %.2e)\n", gname, what, got, d);
    if (d > g->worst) g->worst = d;
}
static void checkerr(const char *gname, int rc, const char *err, const char *frag, const char *what)
{
    int ok = rc != 0 && strstr(err, frag) != NULL;
    group_t *g = grp(gname); g->n++;
    if (!ok) { g->fail++; printf("FAIL %-8s %.150s: rc %d, \"%s\" without \"%s\"\n", gname, what, rc, rc ? err : "", frag); }
    else if (VERB) printf("ok   %-8s %.150s: %s\n", gname, what, err);
}
static dfl_design DS[64]; static int HAVE[64];
typedef struct { int B; double br[16], om[16]; } vrec;
static vrec VS[8];
static double num(char **p) { return strtod(*p, p); }
static int inum(char **p) { return (int) num(p); }
/* <law> = did vid start g0 gls c0 nc c.. */
typedef struct { const dfl_design *D; dfl_det_opts o; dfl_vol v; double c, cr[16]; } lrec;
static void read_law(char **p, lrec *l)
{
    l->D = &DS[inum(p)]; int vid = inum(p); dfl_det_defaults(&l->o);
    l->o.start = inum(p); l->o.gamma0 = num(p); l->o.gls = num(p); l->o.c0 = num(p);
    int nc = inum(p); for (int i = 0; i < nc; i++) l->cr[i] = num(p);
    l->c = l->cr[0];
    if (vid) { l->v.nreg = VS[vid].B; l->v.breaks = VS[vid].br; l->v.omega = VS[vid].om; l->v.c = nc > 1 ? l->cr : NULL; l->o.vol = &l->v; }
}
static int NERR = 0, NNAN = 0;
/* the values v[0..n-1] of a call with the return code rc against the rest of the line: a refusal there must be one here */
static void compare(const char *g, char *p, int rc, const char *err, int n, const double *v, double atol, double rtol, const char *line)
{
    while (*p == ' ') p++;
    if (!strncmp(p, "ERR", 3)) {
        group_t *q = grp("refusal"); q->n++; NERR++;
        if (!rc) { q->fail++; printf("FAIL refusal  a value (%.10g) where Julia refuses: %.200s\n", v[0], line); }
        else if (VERB) printf("ok   refusal  %s   |   %s", err, p);
        return;
    }
    if (rc) { group_t *q = grp(g); q->n++; q->fail++; printf("FAIL %-8s an error where Julia computes: %s   (%.200s)\n", g, err, line); return; }
    for (int i = 0; i < n; i++) { double w = num(&p); if (isnan(w)) NNAN++; check(g, v[i], w, atol + rtol * fabs(w), line); }
}
static void onef(dfl_design *D, double a, double b)      /* the function a + b r */
{
    memset(D, 0, sizeof *D); D->K = 1; D->np = 1; D->deg = 1;
    D->br = malloc(2 * sizeof(double)); D->br[0] = 0; D->br[1] = 1; D->C = malloc(2 * sizeof(double)); D->C[0] = a; D->C[1] = b;
}
static double cdf(const dfl_design *D, double x, double c, double gls, int start, double g0, const dfl_vol *v)
{
    dfl_det_opts o; dfl_det_defaults(&o); o.gls = gls; o.start = start; o.gamma0 = g0; o.vol = v;
    double F = NAN; char err[1024];
    if (dfl_det_dist(2, D, 1, &x, c, &o, &F, err, sizeof err)) printf("  %s\n", err);
    return F;
}
/* the values of the examples: GLS detrending with weight one, with the first observation weighted, the point-optimal
 * statistic, to the four digits at which they were checked against simulated regressions */
static void examples(void)
{
    char err[1024]; double lam = 0.4, l5 = 0.5, l6 = 0.6; const double tol = 6e-5;
    dfl_design mu, tau, B, A, C, L, wmu, wtau, wB, wA, wC, wL;
    dfl_design_trend(0, &mu, err, sizeof err); dfl_design_trend(1, &tau, err, sizeof err);
    dfl_design_perron('B', 1, &lam, &B, err, sizeof err); dfl_design_perron('A', 1, &l5, &A, err, sizeof err); dfl_design_perron('C', 1, &l6, &C, err, sizeof err);
    dfl_design_perron('A', 1, &l5, &L, err, sizeof err);                          /* (a level present only before 0.5, with a trend) */
    { free(L.C); L.K = 2; L.C = calloc((size_t) 2 * (L.deg + 1) * 2, sizeof(double)); L.C[0] = 1; L.C[(L.deg + 1) + 1] = 1; L.C[2 * (L.deg + 1) + (L.deg + 1) + 1] = 1; }
    dfl_design_weight_first(&mu, &wmu, err, sizeof err); dfl_design_weight_first(&tau, &wtau, err, sizeof err); dfl_design_weight_first(&B, &wB, err, sizeof err);
    dfl_design_weight_first(&A, &wA, err, sizeof err); dfl_design_weight_first(&C, &wC, err, sizeof err); dfl_design_weight_first(&L, &wL, err, sizeof err);
    const struct { const char *name; const dfl_design *D; double cb, cv, c, pw; } T[] = {
        {"GLS, intercept", &mu, -7, NAN, -5, 0.1859}, {"GLS, intercept", &mu, -7, NAN, -10, 0.4301}, {"GLS, intercept", &mu, -7, NAN, -15, 0.6371}, {"GLS, intercept", &mu, -7, NAN, -20, 0.7623},
        {"GLS, linear trend", &tau, -13.5, NAN, -20, 0.6884}, {"GLS, Perron C at 0.6", &C, -13.5, NAN, -20, 0.5112},
        {"weighted, intercept", &wmu, -10, -2.7367, -5, 0.1467}, {"weighted, intercept", &wmu, -10, -2.7367, -10, 0.3842}, {"weighted, intercept", &wmu, -10, -2.7367, -15, 0.6935}, {"weighted, intercept", &wmu, -10, -2.7367, -20, 0.9068},
        {"weighted, linear trend", &wtau, -10, -3.1725, -5, 0.0972}, {"weighted, linear trend", &wtau, -10, -3.1725, -10, 0.2378}, {"weighted, linear trend", &wtau, -10, -3.1725, -15, 0.4759}, {"weighted, linear trend", &wtau, -10, -3.1725, -20, 0.7334},
        {"weighted, intercept", &wmu, -15, -2.7796, 0, NAN}, {"weighted, linear trend", &wtau, -15, -3.2395, 0, NAN},
        {"weighted, Perron B at 0.4", &wB, -10, -3.5654, -10, 0.1610}, {"weighted, Perron A at 0.5", &wA, -10, -3.1725, -10, 0.2378},
        {"weighted, Perron C at 0.6", &wC, -10, -3.5894, -10, 0.1598}, {"weighted, a level before 0.5 and a trend", &wL, -10, -2.8405, -10, 0.3369}};
    for (int i = 0; i < (int) (sizeof T / sizeof *T); i++) {
        dfl_det_opts o; dfl_det_defaults(&o); o.gls = T[i].cb; double p = 0.05, q = NAN;
        if (dfl_det_quantile(T[i].D, 1, &p, 0.0, -2.0, 1e-9, &o, &q, err, sizeof err)) printf("  %s\n", err);
        if (!isnan(T[i].cv)) check("example", q, T[i].cv, tol, T[i].name);
        if (!isnan(T[i].pw)) check("example", cdf(T[i].D, q, T[i].c, T[i].cb, DFL_START_STAT, 0, NULL), T[i].pw, tol, T[i].name);
    }
    const double cs[4] = {-5, -10, -15, -20};
    const struct { const char *name; const dfl_design *D; double q[4], e[4]; } P[] = {
        {"point-optimal, intercept", &wmu, {1.3105, 4.6452, 9.8667, 16.9439}, {0.1963, 0.5147, 0.8296, 0.9699}},
        {"point-optimal, linear trend", &wtau, {0.7649, 2.8476, 6.1543, 10.6588}, {0.1007, 0.2498, 0.4969, 0.7547}},
        {"point-optimal, Perron B at 0.4", &wB, {0.5787, 2.1500, 4.6515, 8.0674}, {0.0779, 0.1626, 0.3214, 0.5397}},
        {"point-optimal, Perron A at 0.5", &wA, {0.7649, 2.8476, 6.1543, 10.6588}, {0.1007, 0.2498, 0.4969, 0.7547}},
        {"point-optimal, Perron C at 0.6", &wC, {0.5787, 2.1500, 4.6515, 8.0674}, {0.0779, 0.1626, 0.3214, 0.5397}}};
    for (int i = 0; i < 5; i++) {
        double E[4] = {NAN, NAN, NAN, NAN};
        if (dfl_det_pt_envelope_start(P[i].D, 4, cs, 0.05, DFL_START_STAT, 0, 0, 0, NAN, NAN, E, err, sizeof err)) printf("  %s\n", err);
        for (int j = 0; j < 4; j++) {
            double q = NAN; if (dfl_det_pt_quantile_x(P[i].D, 0.05, cs[j], 0, 0, NAN, NAN, &q, NULL, err, sizeof err)) printf("  %s\n", err);
            check("example", q, P[i].q[j], tol, P[i].name); check("example", E[j], P[i].e[j], tol, P[i].name);
        }
    }
    const double cw[3] = {-5, -15, -20}, pw[3] = {0.1949, 0.8263, 0.9648};
    for (int j = 0; j < 3; j++) {
        double b, p = NAN; if (dfl_det_pt_power_start(&wmu, -10, cw[j], 0.05, DFL_START_STAT, 0, 0, 0, NAN, NAN, &b, &p, err, sizeof err)) printf("  %s\n", err);
        check("example", p, pw[j], tol, "point-optimal against -10, intercept");
    }

    /* relations that hold exactly: a jump in the level drops out of the GLS limit; one regime cut in two is the engine without
     * regimes; with an intercept and c = 0 the fixed start drops out; the sign of the start; the inversion on paths */
    double bv = 0.35, ov[2] = {1, 1}; dfl_vol V1 = {2, &bv, ov, NULL};
    dfl_design r, r1, fr1, fB; onef(&r, 0, 1); onef(&r1, 1, 1); dfl_design_detrend_first(&r1, &fr1, err, sizeof err); dfl_design_detrend_first(&B, &fB, err, sizeof err);
    const struct { const dfl_design *D; double gls; int weighted; } U[] = {{&tau, -13.5, 0}, {&r, -13.5, 0}, {&r1, -13.5, 0}, {&C, -13.5, 0}, {&fr1, NAN, 0}, {&fB, NAN, 0}, {&tau, NAN, 0}, {&wB, -10, 1}, {&wtau, -10, 1}};
    for (int i = 0; i < (int) (sizeof U / sizeof *U); i++) for (int s = 0; s < 2; s++) for (double x = -4; x < 1; x += 1.5) {
        int st = s ? DFL_START_FIXED : DFL_START_STAT; if (s && U[i].weighted) continue;
        double F = cdf(U[i].D, x, -5, U[i].gls, st, 1.5, NULL), Fo = NAN; char w[80]; snprintf(w, sizeof w, "case %d, %s start, x = %g", i, s ? "fixed" : "stationary", x);
        check("regimes", cdf(U[i].D, x, -5, U[i].gls, st, 1.5, &V1), F, s ? 1e-9 : 1e-12, w);
        if (s) check("sign", cdf(U[i].D, x, -5, U[i].gls, st, -1.5, NULL), F, 1e-13, w);
        dfl_det_opts o; dfl_det_defaults(&o); o.gls = U[i].gls; o.start = st; o.gamma0 = 1.5;
        if (dfl_det_dist_old(2, U[i].D, 1, &x, -5, &o, &Fo, err, sizeof err)) printf("  %s\n", err);
        check("paths", Fo, F, s ? 1e-7 : 1e-8, w);
    }
    for (double x = -4; x < 1; x += 1.5) {
        check("span", cdf(&A, x, -10, -13.5, DFL_START_STAT, 0, NULL), cdf(&tau, x, -10, -13.5, DFL_START_STAT, 0, NULL), 1e-10, "Perron A is the linear trend");
        check("span", cdf(&tau, x, 0, -13.5, DFL_START_FIXED, 3, NULL), cdf(&tau, x, 0, -13.5, DFL_START_ZERO, 0, NULL), 1e-10, "a fixed start at the unit root");
    }

    /* the router's case strings: DU with a fixed start under regimes, and DG (GLS at -13.5) with a stationary one */
    {
        double b3 = 0.35, o3[2] = {3, 1}, xx = -2.5, a1 = NAN; dfl_vol V = {2, &b3, o3, NULL}; dfl_spec DU = {NULL, 2, DFL_START_FIXED, 0.5, NAN};
        if (dfl_engine_dist_ext(2, 1, &xx, &DU, -5.0, 0.0, DFL_ENGINE_AUTO, 0, 0, &V, 1.0, &a1, err, sizeof err)) printf("  %s\n", err);
        check("router", a1, cdf(&mu, xx, -5, NAN, DFL_START_FIXED, 0.5, &V), 0, "case DU, g0 = 0.5, under regimes");
        dfl_spec TG = {&tau, 0, DFL_START_STAT, 0.0, -13.5}; a1 = NAN;
        if (dfl_engine_dist_ext(2, 1, &xx, &TG, -5.0, 0.0, DFL_ENGINE_AUTO, 0, 0, NULL, 1.0, &a1, err, sizeof err)) printf("  %s\n", err);
        check("router", a1, cdf(&tau, xx, -5, -13.5, DFL_START_STAT, 0, NULL), 0, "a design, GLS, stationary start");
        dfl_spec WG = {&wtau, 0, DFL_START_ZERO, 0.0, -10}; a1 = NAN;
        if (dfl_engine_dist_ext(2, 1, &xx, &WG, -5.0, 0.0, DFL_ENGINE_AUTO, 0, 0, NULL, 1.0, &a1, err, sizeof err)) printf("  %s\n", err);
        check("router", a1, cdf(&wtau, xx, -5, -10, DFL_START_ZERO, 0, NULL), 0, "a design, GLS with the first observation weighted");
    }

    /* the wording of the refusals */
    dfl_det_opts o; double x = -2, F, q[1] = {4}, out[1]; dfl_vol V2 = {2, &bv, (double[2]) {3, 1}, NULL};
#define REF(setup, D, c, frag) do { dfl_det_defaults(&o); setup; checkerr("wording", dfl_det_dist(2, D, 1, &x, c, &o, &F, err, sizeof err), err, frag, #setup " " #D); } while (0)
    REF(o.gls = -13.5; o.start = 2, &L, -5, "but not for a level that is present only before a break");
    REF(o.gls = -13.5; o.start = 1; o.gamma0 = 1, &L, -5, "but not for a level that is present only before a break");
    REF(o.gls = -13.5; o.start = 2; o.vol = &V2, &L, -5, "but not for a level that is present only before a break");
    REF(o.gls = -13.5; o.start = 2, &tau, 0, "needs c < 0");
    REF(o.gls = -13.5; o.start = 2, &fB, -5, "detrends first already");
    REF((void) 0, &wtau, -5, "gls"); REF(o.vol = &V2, &wtau, -5, "gls");
    REF(o.gls = -10; o.start = 1; o.gamma0 = 1, &wtau, -5, "fixed start"); REF(o.gls = -10; o.start = 1; o.gamma0 = 1; o.vol = &V2, &wtau, -5, "fixed start");
    REF(o.gls = -13.5; o.start = 1; o.gamma0 = 11, &tau, -20, "must be at most 200"); REF(o.gls = -13.5; o.start = 1; o.gamma0 = 3; o.c0 = 1, &tau, -20, "and 50 with c0 != 0");
    REF(o.start = 1; o.gamma0 = 100; o.vol = &V2, &tau, -20, "must be at most 500");
    REF(o.start = 1; o.gamma0 = 1; o.vol = &V2; o.verified = 1, &tau, -5, "does not compute the distribution with a fixed start");
    dfl_design W; checkerr("wording", dfl_design_weight_first(&fB, &W, err, sizeof err), err, "detrends first already", "weight_first of detrend_first");
    checkerr("wording", dfl_design_detrend_first(&wtau, &W, err, sizeof err), err, "has no such regression", "detrend_first of weight_first");
    checkerr("wording", dfl_det_pt_start(2, &tau, 1, q, -10, -5, 2, 0, 0, 0, NAN, NAN, out, NULL, err, sizeof err), err, "implemented for the zero start only", "pt_cdf");
    checkerr("wording", dfl_det_pt_start(2, &wtau, 1, q, -10, -5, 1, 1, 0, 0, NAN, NAN, out, NULL, err, sizeof err), err, "not a fixed start", "pt_cdf");
    checkerr("wording", dfl_det_pt_start(2, &wtau, 1, q, -10, 0, 2, 0, 0, 0, NAN, NAN, out, NULL, err, sizeof err), err, "needs c < 0", "pt_cdf");
    checkerr("wording", dfl_det_pt_envelope(&wtau, 1, cs, 0.05, 0, NAN, out, err, sizeof err), err, "under the stationary start", "pt_envelope");
    checkerr("wording", dfl_det_pt_quantile(&wL, 0.05, -10, 0, NAN, out, err, sizeof err), err, "needs a constant in the span", "pt_quantile");
}
int main(int argc, char **argv)
{
    dfl_set_shortcuts(0);                            /* (this program checks the method: dfl_test_short.c has the shortcuts) */
    const char *path = "test/start_ref.txt";
    for (int i = 1; i < argc; i++) if (!strcmp(argv[i], "-v")) VERB = 1; else path = argv[i];
    FILE *f = fopen(path, "r"); if (!f) { printf("cannot open %s\n", path); return 1; }
    static char line[1 << 16]; char err[1024]; int nl = 0;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        nl++; line[strcspn(line, "\n")] = 0;
        char *p = strchr(line, ' '), tag[8]; snprintf(tag, sizeof tag, "%.*s", (int) (p - line), line);
        double x[16], v[16]; lrec l;
        if (!strcmp(tag, "D")) {
            int id = inum(&p); dfl_design *D = &DS[id]; memset(D, 0, sizeof *D); HAVE[id] = 1;
            D->K = inum(&p); D->np = inum(&p); D->deg = inum(&p); D->loc = inum(&p); int first = inum(&p);
            D->br = malloc((D->np + 1) * sizeof(double)); for (int i = 0; i <= D->np; i++) D->br[i] = num(&p);
            int m = D->np * (D->deg + 1) * D->K; D->C = malloc((m + 1) * sizeof(double)); for (int i = 0; i < m; i++) D->C[i] = num(&p);
            dfl_design B = *D;
            if (first && (first == 1 ? dfl_design_detrend_first : dfl_design_weight_first)(&B, D, err, sizeof err)) { printf("FAIL design %d: %s\n", id, err); return 1; }
        } else if (!strcmp(tag, "V")) {
            int id = inum(&p); VS[id].B = inum(&p); for (int i = 0; i < VS[id].B - 1; i++) VS[id].br[i] = num(&p); for (int i = 0; i < VS[id].B; i++) VS[id].om[i] = num(&p);
        } else if (tag[0] == 'P') {
            int did = inum(&p); const dfl_design *D = &DS[did]; int st = inum(&p); double g0 = num(&p); int n = 0, rc;
            if (tag[1] == 'F' || tag[1] == 'f') {
                double cb = num(&p), c = num(&p); n = inum(&p); for (int i = 0; i < n; i++) x[i] = num(&p);
                rc = dfl_det_pt_start(tag[1] == 'F' ? 2 : 1, D, n, x, cb, c, st, g0, 0, 0, NAN, NAN, v, NULL, err, sizeof err);
                if (!rc && tag[1] == 'F' && (did == 43 || did == 47) && cb == -10 && c < 0) {              /* (the fixed grid) */
                    double w[16]; if (!dfl_det_pt_start(2, D, n, x, cb, c, st, g0, DFL_METHOD_GRID, 0, NAN, NAN, w, NULL, err, sizeof err)) for (int i = 0; i < n; i++) check("PT grid", w[i], v[i], 1e-7, line);
                    else check("PT grid", NAN, v[0], 1e-7, err);
                }
            } else if (tag[1] == 'Q') { double cb = num(&p), pr = num(&p); n = 1; rc = dfl_det_pt_quantile_start(D, pr, cb, st, g0, 0, 0, NAN, NAN, v, NULL, err, sizeof err); }
            else if (tag[1] == 'W') { double cb = num(&p), c = num(&p), lv = num(&p); n = 2; rc = dfl_det_pt_power_start(D, cb, c, lv, st, g0, 0, 0, NAN, NAN, &v[0], &v[1], err, sizeof err); }
            else { double lv = num(&p); n = inum(&p); for (int i = 0; i < n; i++) x[i] = num(&p); rc = dfl_det_pt_envelope_start(D, n, x, lv, st, g0, 0, 0, NAN, NAN, v, err, sizeof err); }
            compare(tag, p, rc, err, n, v, 1e-9, tag[1] == 'Q' || tag[1] == 'W' ? 1e-9 : 0, line);
        } else {
            read_law(&p, &l); int rc = 0, n = 1; double at = 1e-10, rt = 0;
            char k = tag[0];
            if (strchr("FfCSZ", k)) { n = inum(&p); for (int i = 0; i < n; i++) x[i] = num(&p); }
            if (k == 'F' || k == 'f') { rc = dfl_det_dist(k == 'F' ? 2 : 1, l.D, n, x, l.c, &l.o, v, err, sizeof err); if (k == 'f') rt = 1e-10;
                /* a fixed start g multiplies the rounding of the exponent by g^2: the differences between compilers reach 1e-9 at g = 130 */
                if (l.o.start == DFL_START_FIXED) at *= fmax(1.0, l.o.gamma0 * l.o.gamma0 / 100.0); }
            else if (k == 'Q') { x[0] = num(&p); rc = dfl_det_quantile(l.D, 1, x, l.c, -2.0, 1e-9, &l.o, v, err, sizeof err); at = 1e-9; }
            else if (k == 'T') {
                det_prep *P = det_prep_cached(l.D, l.o.gls, err, sizeof err); det_model Mo; int mult; at = 0; rt = 1e-10;
                rc = !P || det_model_make(P, l.o.start, l.o.gamma0, &Mo, err, sizeof err);
                if (!rc) { rc = det_tstar(&Mo, l.c, &v[0], &mult, err, sizeof err); det_model_free(&Mo); }
                if (P) det_prep_release(P);
            }
            else if (k == 'C') { rc = dfl_det_coef(2, l.D, n, x, l.c, &l.o, v, err, sizeof err); at = 1e-8; }
            else if (k == 'L') { double a = num(&p); n = inum(&p); for (int i = 0; i < n; i++) x[i] = num(&p); rc = dfl_det_lin(2, l.D, n, x, a, l.c, &l.o, v, err, sizeof err); at = 1e-8; }
            else if (k == 'M') { int pm = inum(&p); n = pm; double ee[16]; rc = dfl_det_moments(l.D, l.c, pm, &l.o, v, ee, err, sizeof err); at = 1e-8; rt = 1e-8; }
            else if (k == 'S') { rc = dfl_det_msb_cdf_start(l.D, n, x, l.c, l.o.gls, l.o.start, l.o.gamma0, v, err, sizeof err); at = 1e-8; }
            else if (k == 's') { x[0] = num(&p); rc = dfl_det_msb_quantile_start(l.D, x[0], l.c, l.o.gls, l.o.start, l.o.gamma0, v, err, sizeof err); at = 1e-8; }
            else if (k == 'Z') { rc = dfl_det_mza_cdf(l.D, n, x, l.c, l.o.gls, &l.o, v, err, sizeof err); at = 1e-8; }
            else if (k == 'z') { x[0] = num(&p); rc = dfl_det_mza_quantile(l.D, x[0], l.c, l.o.gls, -10.0, 1e-9, &l.o, v, err, sizeof err); at = 1e-8; rt = 1e-8; }
            else { printf("FAIL unknown tag %s\n", tag); return 1; }
            compare(l.o.vol && k != 'T' ? (k == 'F' ? "F vol" : k == 'f' ? "f vol" : "Q vol") : tag, p, rc, err, n, v, at, rt, line);
        }
    }
    fclose(f);
    examples();
    int n = 0, fail = 0;
    for (int i = 0; i < NG; i++) { printf("%-8s %5d checks, %d failed, worst difference %.2e\n", G[i].name, G[i].n, G[i].fail, G[i].worst); n += G[i].n; fail += G[i].fail; }
    printf("%d lines, %d checks (%d NaN, %d refusals), %d failed\n", nl, n, NNAN, NERR, fail);
    return fail != 0;
}
