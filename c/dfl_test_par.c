/* dfl_test_par.c: the formula along parabolas (dfl_par.c, dfl_par_api.c) against the Julia branch (DFLimit.jl, src/DFPar.jl):
 * the reference values of c/test/par_ref.txt, written by c/test/par_ref.jl (the public functions dist_cdf, dist_pdf,
 * dist_quantile and ltratio_cdf, ltratio_pdf, ltratio_icdf at full precision, Psi itself, the refusals), and those of a
 * normal component by the shift of the argument in c/test/shift_ref.txt, written by c/test/shift_ref.jl (the same records
 * with H <id> <rho>: dist_cdf, dist_pdf, dist_quantile with rho, method auto), and the behaviour of the interface: the
 * refusal above c = 12, the removed engine and method, verified = 1 (NaN where the two evaluations differ by more than vtol),
 * the guard's count, the point x*, a vector of points over the threads against the scalar calls, the cache of laws (and of
 * shifted laws), the rule of a normal component, the parabola region on the formula, and the guard's checks at the nodes
 * with a fixed start (node_checks: with the one circle of before restored by par_test_set the guard trips).
 * Agreement required (laws whose values the guard hands to the old engines: 1e-8, quantiles 1e-6): F within 1e-10, the density within 1e-10 max(1, |f|), the quantiles within 1e-9, or |dq| f(q) <= 1e-10; Psi is reported
 * (an intermediate check) and required within 1e-8 max(1, |Psi|).
 *   ./dfl_test_par [ref file (default test/par_ref.txt)] [workers (default: the machine's)] [shift ref file (default:
 *   shift_ref.txt beside the ref file; "-" none)] */
#include "dfl_par_int.h"
#ifndef _WIN32
#include <unistd.h>                  /* (alarm: a hang, such as the closing-in about a peak at the turn once was, ends the test) */
#endif

static int NFAIL = 0;
static void fail(const char *fmt, ...) { va_list ap; va_start(ap, fmt); printf("FAIL: "); vprintf(fmt, ap); printf("\n"); va_end(ap); NFAIL++; }

/* ---- the cases of the reference ---- */
typedef struct {
    int id, kcase;                   /* kcase: a case string (the router) */
    int internal, mono;              /* internal: through the law itself (X line, beyond the users' limit); mono: F must increase on [-36, -33] */
    par_law *iq;                     /* (the internal case's law) */
    dfl_design D; int hasD;
    double c, c0, gamma0, gls; int start;
    int nreg; double br[256], om[256], cv[256]; int hasc;
    double rho; char meth[16];       /* a normal component (H, M lines of shift_ref.txt; rho 1 none) */
    dfl_vol vol;
    dfl_spec S;
    char name[64];
} rcase;
#define MAXC 480
static rcase CS[MAXC]; static int NC = 0;
static rcase *findc(int id) { for (int i = 0; i < NC; i++) if (CS[i].id == id) return &CS[i]; return NULL; }
static int parse_design(char *tok, dfl_design *D, char *err, size_t errlen)
{
    if (!strncmp(tok, "first:", 6)) {
        dfl_design B; if (parse_design(tok + 6, &B, err, errlen)) return 1;
        int rc = dfl_design_detrend_first(&B, D, err, errlen); dfl_design_free(&B); return rc;
    }
    if (!strncmp(tok, "trend:", 6)) return dfl_design_trend(atoi(tok + 6), D, err, errlen);
    if (!strncmp(tok, "poly:", 5)) {                 /* (one polynomial piece on [0, 1]: K, deg, the coefficients column by column) */
        char *p = tok + 5; int K = (int) strtol(p, &p, 10); p++; int deg = (int) strtol(p, &p, 10);
        memset(D, 0, sizeof *D); D->K = K; D->np = 1; D->deg = deg;
        D->br = malloc(2 * sizeof(double)); D->br[0] = 0; D->br[1] = 1;
        D->C = malloc((size_t) (deg + 1) * K * sizeof(double));
        for (int i = 0; i < (deg + 1) * K; i++) { p++; D->C[i] = strtod(p, &p); }
        return 0;
    }
    if (!strncmp(tok, "perron", 6)) {
        char m = tok[6]; char *p = tok + 8; int q = (int) strtol(p, &p, 10); double lam[16];
        for (int i = 0; i < q; i++) { p++; lam[i] = strtod(p, &p); }
        return dfl_design_perron(m, q, lam, D, err, errlen);
    }
    snprintf(err, errlen, "unknown design %s", tok); return 1;
}
typedef struct { char kind; int id; double x, v; } rval;
static rval *RV; static int NRV = 0, CAPRV = 0;
typedef struct { int id; double L; int sg; double vr, vi, dr, di; } rpsi;
static rpsi *RP; static int NRP = 0, CAPRP = 0;
typedef struct { char fn[16]; int id; double arg; char msg[1024]; } rref;
static rref RR[64]; static int NRR = 0;
typedef struct { int id, neng; } rneng;
static rneng RN[400]; static int NRN = 0;
typedef struct { int id, nz, r, ndirect, ne; double lam, Rt, taum; } rgrid;
static rgrid RG[64]; static int NRG = 0;
typedef struct { int id, sg; double lb; } rbrk;
static rbrk RB[256]; static int NRB = 0;

static int IDOFF = 0;                /* (added to the ids of a second reference file, shift_ref.txt) */
static int read_ref(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) { printf("cannot open %s\n", path); return 1; }
    static char line[1 << 16];
    char err[512];
    while (fgets(line, sizeof line, f)) {
        char *p = line, t = line[0];
        if (t == 'C') {
            rcase *C = &CS[NC++]; memset(C, 0, sizeof *C); C->rho = 1.0;
            char tok[512]; int off;
            sscanf(p + 2, "%d %511s %n", &C->id, tok, &off); p += 2 + off; C->id += IDOFF;
            if (parse_design(tok, &C->D, err, sizeof err)) { printf("design %s: %s\n", tok, err); return 1; }
            C->hasD = 1; snprintf(C->name, sizeof C->name, "%s", tok);
            C->c = strtod(p, &p); C->c0 = strtod(p, &p); C->start = (int) strtol(p, &p, 10); C->gamma0 = strtod(p, &p); C->gls = strtod(p, &p);
            C->nreg = (int) strtol(p, &p, 10);
            if (C->nreg > 0) {
                for (int i = 0; i < C->nreg - 1; i++) C->br[i] = strtod(p, &p);
                for (int i = 0; i < C->nreg; i++) C->om[i] = strtod(p, &p);
                C->hasc = (int) strtol(p, &p, 10);
                if (C->hasc) for (int i = 0; i < C->nreg; i++) C->cv[i] = strtod(p, &p);
                C->vol.nreg = C->nreg; C->vol.breaks = C->br; C->vol.omega = C->om; C->vol.c = C->hasc ? C->cv : NULL;
                if (C->hasc) C->c = C->cv[0];
            }
        } else if (t == 'K') {
            rcase *C = &CS[NC++]; memset(C, 0, sizeof *C); C->rho = 1.0;
            char cas[8]; double g0;
            sscanf(p + 2, "%d %7s %lf %lf %lf", &C->id, cas, &C->c, &C->c0, &g0); C->id += IDOFF;
            C->kcase = 1; snprintf(C->name, sizeof C->name, "case %s", cas);
            int model = cas[1] == 'K' ? 1 : cas[1] == 'U' ? 2 : cas[1] == 'T' ? 3 : 4;
            if (!strcmp(cas, "DG")) model = 4;
            C->S.D = NULL; C->S.model = model; C->S.start = cas[0] == 'S' ? DFL_START_STAT : DFL_START_ZERO; C->S.g0 = g0; C->S.gls = NAN;
        } else if (t == 'F' || t == 'f' || t == 'Q') {
            if (NRV == CAPRV) { CAPRV = CAPRV ? 2 * CAPRV : 4096; RV = realloc(RV, CAPRV * sizeof(rval)); }
            rval *v = &RV[NRV++]; v->kind = t;
            v->id = (int) strtol(p + 2, &p, 10) + IDOFF; v->x = strtod(p, &p); v->v = strtod(p, &p);
        } else if (t == 'P') {
            if (NRP == CAPRP) { CAPRP = CAPRP ? 2 * CAPRP : 1024; RP = realloc(RP, CAPRP * sizeof(rpsi)); }
            rpsi *v = &RP[NRP++];
            v->id = (int) strtol(p + 2, &p, 10) + IDOFF; v->L = strtod(p, &p); v->sg = (int) strtol(p, &p, 10);
            v->vr = strtod(p, &p); v->vi = strtod(p, &p); v->dr = strtod(p, &p); v->di = strtod(p, &p);
        } else if (t == 'R') {
            rref *r = &RR[NRR++]; int off;
            sscanf(p + 2, "%15s %d %lf %n", r->fn, &r->id, &r->arg, &off); r->id += IDOFF;
            snprintf(r->msg, sizeof r->msg, "%s", p + 2 + off); r->msg[strcspn(r->msg, "\n")] = 0;
        } else if (t == 'H' || (t == 'M' && line[1] == ' ')) {
            int id = (int) strtol(p + 2, &p, 10) + IDOFF; rcase *C = findc(id);
            if (C && t == 'H') C->rho = strtod(p, NULL);
            else if (C) { sscanf(p, "%15s", C->meth); }
        } else if (t == 'X' || (t == 'M' && !strncmp(line, "MONO", 4))) {
            int id = (int) strtol(p + (t == 'X' ? 2 : 5), NULL, 10) + IDOFF; rcase *C = NULL;
            for (int i = 0; i < NC; i++) if (CS[i].id == id) C = &CS[i];
            if (C) { if (t == 'X') C->internal = 1; else C->mono = 1; }
        } else if (t == 'N') {
            sscanf(p + 2, "%d %d", &RN[NRN].id, &RN[NRN].neng); RN[NRN].id += IDOFF; NRN++;
        } else if (t == 'B') {
            char lb[32]; sscanf(p + 2, "%d %d %31s", &RB[NRB].id, &RB[NRB].sg, lb); RB[NRB].id += IDOFF;
            RB[NRB].lb = !strcmp(lb, "Inf") ? INFINITY : strtod(lb, NULL); NRB++;
        } else if (t == 'G') {
            rgrid *g = &RG[NRG++];
            sscanf(p + 2, "%d %d %d %lf %lf %lf %d %d", &g->id, &g->nz, &g->r, &g->lam, &g->Rt, &g->taum, &g->ndirect, &g->ne); g->id += IDOFF;
        }
    }
    fclose(f);
    return 0;
}
static void opts_of(const rcase *C, dfl_det_opts *o)
{
    dfl_det_defaults(o);
    o->c0 = C->c0; o->start = C->start; o->gamma0 = C->gamma0; o->gls = C->gls; o->vol = C->nreg > 0 ? &C->vol : NULL; o->rho = C->rho;
}
/* the values of a case: kind 'F' 'f' 'Q' at n points */
static int eval(rcase *C, char kind, int n, const double *x, double *out, char *err, size_t errlen)
{
    if (C->internal) {                               /* (the law itself: par_law_build, par_values, par_quantile1) */
        if (!C->iq) { par_args_t a = {C->c0, C->start, C->gamma0, C->gls, C->nreg > 0 ? &C->vol : NULL}; if (par_law_build(&C->D, C->c, &a, &C->iq, err, errlen)) return 1; }
        if (kind == 'Q') { for (int i = 0; i < n; i++) if (par_quantile1(C->iq, x[i], -1.5, 1e-11, &out[i], err, errlen)) return 1; return 0; }
        return par_values(C->iq, kind == 'F' ? 2 : 1, n, x, out, err, errlen);
    }
    if (C->kcase) {
        if (kind == 'Q') return dfl_engine_icdf_ext(n, x, &C->S, C->c, C->c0, 0, 0, NAN, NULL, 1.0, out, err, errlen);
        return dfl_engine_dist_ext(kind == 'F' ? 2 : 1, n, x, &C->S, C->c, C->c0, 0, 0, 0, NULL, 1.0, out, err, errlen);
    }
    dfl_det_opts o; opts_of(C, &o);
    if (kind == 'Q') return dfl_det_quantile(&C->D, n, x, C->c, NAN, NAN, &o, out, err, errlen);
    return dfl_det_dist(kind == 'F' ? 2 : 1, &C->D, n, x, C->c, &o, out, err, errlen);
}

static int dcmpx(const void *a, const void *b) { double x = *(const double *) a, y = *(const double *) b; return x < y ? -1 : x > y; }
/* ---- the comparisons with Julia ---- */
static double MAXD[3]; static char MAXW[3][160]; static double MAXS[3]; static char MAXSW[3][160]; static int NSV = 0; static int NNOISE = 0; static double MAXNOISE = 0; static int NBEY = 0; static double MAXBEY = 0; static int NFAR = 0; static double MAXFAR = 0; static int NQF = 0;
static void reference(void)
{
    char err[2048];
    int nvals = 0, nbad = 0;
    double *x = malloc(NRV * sizeof(double)), *v = malloc(NRV * sizeof(double)), *out = malloc(NRV * sizeof(double));
    int *ix = malloc(NRV * sizeof(int));
    for (int ci = 0; ci < NC; ci++) {
        rcase *C = &CS[ci];
        for (int kk = 0; kk < 3; kk++) {
            char kind = "FfQ"[kk]; int n = 0;
            for (int i = 0; i < NRV; i++) if (RV[i].id == C->id && RV[i].kind == kind) { x[n] = RV[i].x; v[n] = RV[i].v; ix[n++] = i; }
            if (n == 0) continue;
            int guardlaw = 0; for (int i = 0; i < NRN; i++) if (RN[i].id == C->id && RN[i].neng > 0) guardlaw = 1;
            det_warn_clear();
            if (eval(C, kind, n, x, out, err, sizeof err)) { fail("case %d (%s, c = %g, c0 = %g): %c: %s", C->id, C->name, C->c, C->c0, kind, err); continue; }
            for (int i = 0; i < n; i++) {
                double d;
                if (isinf(v[i]) || isinf(out[i]) || isnan(v[i]) || isnan(out[i])) d = (v[i] == out[i] || (isnan(v[i]) && isnan(out[i]))) ? 0 : INFINITY;
                else d = fabs(out[i] - v[i]) / (kind == 'f' ? dmax(1.0, fabs(v[i])) : 1.0);
                /* (the quantiles: 1e-9 max(1, |q|), the method's own stopping rule being relative, |dx| < 1e-11 max(1, |x|): far above
                 * the unit root q reaches 1e5; the density: 1e-10 max(1, |f|), except inside the gap |x| < 0.1 of a fixed start with
                 * |c gamma0| >= 25, where both engines return noise of order 1e-8 for a true density of 1e-40 (listed below)) */
                if (kind == 'Q') d = fabs(out[i] - v[i]) / dmax(1.0, fabs(v[i]));
                double tol = kind == 'Q' ? 1e-9 : 1e-10;
                /* (a law on which the guard hands values to the old engines, N > 0 in the reference: those values are the old
                 * engines', which differ between platforms by more than 1e-10 where they are near their own accuracy, 1.5e-10 for
                 * an intercept with c = -150, g0 = 1 on Linux and on Intel; they are held to the tolerances of the old engines'
                 * tests, 1e-8 and 1e-6 for the quantiles) */
                if (guardlaw) tol = kind == 'Q' ? 1e-6 : 1e-8;
                int noise = kind == 'f' && !C->kcase && C->rho == 1 && C->start == 1 && fabs(C->c * C->gamma0) >= 25 && fabs(x[i]) < 0.1;
                if (noise) { NNOISE++; if (d > MAXNOISE) MAXNOISE = d; if (d > 1e-10) printf("  noise exception: case %d (%s, c = %g, gamma0 = %g): f at %g: C %.6e, Julia %.6e, difference %.3g\n", C->id, C->name, C->c, C->gamma0, x[i], out[i], v[i], d); tol = 1e-9; }
                /* (a law beyond the users' limit, X line: a fixed start at c = 5 and 6, where the logarithm of the transform on the grid
                 * in z is a difference of terms near 1e6 and the two engines' data differ by rounding, up to 3e-9 in it, which is why
                 * the limit DFL_PAR_CMAX_FIXED is where it is: F and f within 1e-9, the accuracy DFLimit.jl's own test asks of these
                 * laws; the laws within the limit keep the tolerances above) */
                int beyond = C->internal && kind != 'Q';
                if (beyond) { NBEY++; if (d > MAXBEY) MAXBEY = d; tol = 1e-9; }
                /* (a fixed start with |c gamma0| >= 750: the rounding of the transform is amplified by a factor of order 1e7 in
                 * these laws, and where the density is zero to that accuracy the values are noise of order 1e-9 that differs with
                 * the platform's library, by up to 1.5e-9 between this reference and the build on Windows; they are held to the
                 * tolerances of the old engines' tests, 1e-8 and 1e-6 for the quantiles, as the laws of the guard are) */
                int farstart = !C->kcase && C->start == 1 && fabs(C->c * C->gamma0) >= 750;
                if (farstart) { NFAR++; if (d > MAXFAR) MAXFAR = d; tol = kind == 'Q' ? 1e-6 : 1e-8; }
                /* (an error in a quantile is the error in F divided by the density, so in the far tails, where the density is tiny,
                 * rounding in F alone moves q by more than 1e-9: such a quantile passes if |dq| f(q) is within F's tolerance) */
                if (kind == 'Q' && !(d <= tol)) {
                    double fq = NAN, dF; if (eval(C, 'f', 1, &v[i], &fq, err, sizeof err)) fq = NAN;
                    dF = fabs(out[i] - v[i]) * fq;
                    if (dF <= 1e-10) { NQF++; printf("  quantile by the error in F: case %d (%s, c = %g) at p = %.17g: difference %.3g in q, %.3g in F\n", C->id, C->name, C->c, x[i], out[i] - v[i], dF); d = 0; }
                }
                nvals++;
                if (C->rho != 1) {                   /* (a normal component, shift_ref.txt: reported apart) */
                    NSV++;
                    if (d > MAXS[kk]) { MAXS[kk] = d; snprintf(MAXSW[kk], sizeof MAXSW[kk], "case %d (%s, c = %g, c0 = %g, rho = %g) at %g", C->id - 10000, C->name, C->c, C->c0, C->rho, x[i]); }
                } else if (!noise && !guardlaw && !beyond && !farstart && d > MAXD[kk]) { MAXD[kk] = d; snprintf(MAXW[kk], sizeof MAXW[kk], "case %d (%s, c = %g, c0 = %g) at %g", C->id, C->name, C->c, C->c0, x[i]); }
                if (!(d <= tol)) { nbad++; if (nbad <= 40) fail("case %d (%s, c = %g, c0 = %g, start %d, g0 %g): %c at %.17g: C %.17g, Julia %.17g, difference %.3g", C->id, C->name, C->c, C->c0, C->start, C->kcase ? C->S.g0 : C->gamma0, kind, x[i], out[i], v[i], d); }
            }
        }
    }
    printf("reference values: %d compared, %d beyond the tolerance; %d densities in the gap of fixed starts with |c gamma0| >= 25 (noise of 1e-8 in both engines), largest difference %.3g\n", nvals, nbad, NNOISE, MAXNOISE);
    printf("  %d quantiles beyond 1e-9 in q passed by the error in F, |dq| f(q) <= 1e-10\n", NQF);
    printf("  %d values of laws beyond the users' limit (X lines: F and f within 1e-9), largest difference %.3g\n", NBEY, MAXBEY);
    printf("  %d values of fixed starts with |c gamma0| >= 750 (F and f within 1e-8), largest difference %.3g\n", NFAR, MAXFAR);
    printf("  largest difference of F: %.3g (%s)\n  of f (relative to max(1, f)): %.3g (%s)\n  of the quantiles (relative to max(1, |q|)): %.3g (%s)\n", MAXD[0], MAXW[0], MAXD[1], MAXW[1], MAXD[2], MAXW[2]);
    if (NSV) printf("  a normal component (shift_ref.txt, %d values): largest difference of F %.3g (%s)\n    of f (relative to max(1, f)) %.3g (%s)\n    of the quantiles (relative to max(1, |q|)) %.3g (%s)\n",
                    NSV, MAXS[0], MAXSW[0], MAXS[1], MAXSW[1], MAXS[2], MAXSW[2]);
    free(x); free(v); free(out); free(ix);
}
static void refusals(void)
{
    char err[2048];
    for (int i = 0; i < NRR; i++) {
        rref *r = &RR[i]; rcase *C = findc(r->id); double out;
        int rc = eval(C, r->fn[0] == 'c' ? 'F' : r->fn[0] == 'p' ? 'f' : 'Q', 1, &r->arg, &out, err, sizeof err);
        int needs12 = strstr(r->msg, "the distribution is computed for c <= 12") != NULL;
        int needs3 = strstr(r->msg, "with a fixed start the distribution is computed for c <= 4") != NULL;
        if (!rc) fail("refusal %d (%s, c = %g): C computes %g; Julia: %s", r->id, C->name, C->c, out, r->msg);
        else if (needs12 && !strstr(err, "the distribution is computed for c <= 12")) fail("refusal %d: C refuses with another message: %s", r->id, err);
        else if (needs3 && !strstr(err, "with a fixed start the distribution is computed for c <= 4")) fail("refusal %d: C refuses with another message: %s", r->id, err);
        else printf("  refused (%s, c = %g): C: %s\n                          Julia: %.160s\n", C->name, C->c, err, r->msg);
    }
}
/* the break L_b of each side's table (the turning side; Inf on the monotone side): on the grid of the map, so equal */
static void break_check(void)
{
    char err[512]; int n = 0, nbad = 0;
    for (int ci = 0; ci < NC; ci++) {
        rcase *C = &CS[ci]; int any = 0;
        for (int i = 0; i < NRB; i++) if (RB[i].id == C->id) { any = 1; break; }
        if (!any) continue;
        par_args_t a = {C->c0, C->start, C->gamma0, C->gls, C->nreg > 0 ? &C->vol : NULL};
        par_law *Q;
        if (par_law_build(&C->D, C->c, &a, &Q, err, sizeof err)) { fail("break case %d: %s", C->id, err); continue; }
        for (int i = 0; i < NRB; i++) if (RB[i].id == C->id) {
            double lb = par_break(Q, RB[i].sg); n++;
            if (!(lb == RB[i].lb)) { nbad++; fail("break case %d (%s, c = %g, c0 = %g), sg = %d: C %.17g, Julia %.17g", C->id, C->name, C->c, C->c0, RB[i].sg, lb, RB[i].lb); }
        }
        par_law_free(Q);
    }
    printf("the break of the turning side's table: %d sides, %d as in Julia\n", n, n - nbad);
}
static void psi_check(void)
{
    char err[512]; double mx = 0, mxr = 0; const char *wh = ""; static char whb[200];
    int n = 0;
    for (int ci = 0; ci < NC; ci++) {
        rcase *C = &CS[ci]; int any = 0;
        for (int i = 0; i < NRP; i++) if (RP[i].id == C->id) { any = 1; break; }
        if (!any) continue;
        par_args_t a = {C->c0, C->start, C->gamma0, C->gls, C->nreg > 0 ? &C->vol : NULL};
        par_law *Q;
        if (par_law_build(&C->D, C->c, &a, &Q, err, sizeof err)) { fail("Psi case %d: %s", C->id, err); continue; }
        for (int g = 0; g < NRG; g++) if (RG[g].id == C->id) {
            int nz, r, nd; double lam, Rt, taum; par_law_info(Q, &nz, &r, &lam, &Rt, &taum, &nd);
            if (nz != RG[g].nz || r != RG[g].r || nd != RG[g].ndirect)
                printf("  note: case %d (%s): the grid has %d nodes (Julia %d), %d transforms (Julia %d), r = %d (%d); Rt %.6g (%.6g), taum %.6g (%.6g)\n",
                       C->id, C->name, nz, RG[g].nz, nd, RG[g].ndirect, r, RG[g].r, Rt, RG[g].Rt, taum, RG[g].taum);
        }
        double cmx = 0;
        for (int i = 0; i < NRP; i++) if (RP[i].id == C->id) {
            cdouble v, d; par_psid(Q, RP[i].L, RP[i].sg, &v, &d);
            double e1 = cabs(csub(v, CPX(RP[i].vr, RP[i].vi))), e2 = cabs(csub(d, CPX(RP[i].dr, RP[i].di)));
            double s1 = dmax(1.0, cabs(CPX(RP[i].vr, RP[i].vi))), s2 = dmax(1.0, cabs(CPX(RP[i].dr, RP[i].di)));
            double e = dmax(e1 / s1, e2 / s2); n++;
            cmx = dmax(cmx, e);
            if (dmax(e1, e2) > mx) mx = dmax(e1, e2);
            if (e > mxr) { mxr = e; snprintf(whb, sizeof whb, "case %d (%s, c = %g, c0 = %g) at L = %g, sg = %d", C->id, C->name, C->c, C->c0, RP[i].L, RP[i].sg); wh = whb; }
            if (!(e <= 1e-8)) fail("Psi case %d (%s) at L = %g, sg = %d: C %.15g%+.15gi / %.15g%+.15gi, Julia %.15g%+.15gi / %.15g%+.15gi", C->id, C->name, RP[i].L, RP[i].sg,
                                  creal(v), cimag(v), creal(d), cimag(d), RP[i].vr, RP[i].vi, RP[i].dr, RP[i].di);
        }
        printf("  Psi case %d (%s, c = %g, c0 = %g): largest relative difference %.3g\n", C->id, C->name, C->c, C->c0, cmx);
        par_law_free(Q);
    }
    printf("Psi: %d values (Psi and dPsi/dL, or S and A), largest difference %.3g, relative to max(1, |.|) %.3g (%s)\n", n, mx, mxr, wh);
}

/* ---- the behaviour of the interface ---- */
static int has(const char *s, const char *sub) { return s && strstr(s, sub) != NULL; }
static void interface_checks(void)   /* (not "interface": a macro of the Windows headers) */
{
    char err[2048]; dfl_design T0, T1, Tm, PCd;
    dfl_design_trend(0, &T0, err, sizeof err); dfl_design_trend(1, &T1, err, sizeof err); dfl_design_trend(-1, &Tm, err, sizeof err);
    double lam5 = 0.5; dfl_design_perron('C', 1, &lam5, &PCd, err, sizeof err);
    dfl_det_opts o; double out[256], o2[256];
    /* the removed engine and method */
    dfl_spec SU = {NULL, 2, 0, 0.0, NAN};
    double x2 = -2.0, p5 = 0.05;
    if (!dfl_engine_dist(2, 1, &x2, &SU, -5, 0, DFL_ENGINE_CLASSICAL, 0, 0, out, err, sizeof err) || !has(err, "engine was removed")) fail("engine classical not refused: %s", err);
    if (!dfl_engine_dist(2, 1, &x2, &SU, -5, 0, 0, 2, 0, out, err, sizeof err) || !has(err, "method was removed")) fail("method 2 not refused: %s", err);
    if (!dfl_engine_icdf(1, &p5, &SU, 0, 0, 0, 1, NAN, out, err, sizeof err) || !has(err, "method was removed")) fail("icdf method 1 not refused: %s", err);
    dfl_det_defaults(&o); o.method = DFL_DET_PATHS;
    if (!dfl_det_dist(2, &T0, 1, &x2, -5, &o, out, err, sizeof err) || !has(err, "method was removed")) fail("dist method paths not refused: %s", err);
    if (!dfl_det_quantile(&T0, 1, &p5, -5, NAN, NAN, &o, out, err, sizeof err) || !has(err, "method was removed")) fail("quantile method paths not refused: %s", err);
    dfl_det_defaults(&o); o.rule = DFL_RULE_PRESENT;
    if (!dfl_det_dist(2, &T0, 1, &x2, -5, &o, out, err, sizeof err) || !has(err, "rule")) fail("rule without verified not refused: %s", err);
    /* a fixed start (gamma0 != 0) above c = 4 is refused (PAR_CMAX_FIXED, 3 before December 2026); c = 3 and c = 4, and
     * gamma0 = 0 (the zero start), are computed */
    {
        const char *M3 = "with a fixed start the distribution is computed for c <= 4";
        double x0 = 0.0, x30 = 30.0; int nr = 0;
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 0.5;
        if (!dfl_det_dist(2, &T0, 1, &x2, 4.5, &o, out, err, sizeof err) || !has(err, M3)) fail("intercept c = 4.5 g0 = 0.5 not refused: %s", err); else nr++;
        o.gamma0 = -1.0;
        if (!dfl_det_dist(1, &T1, 1, &x0, 9.0, &o, out, err, sizeof err) || !has(err, M3)) fail("trend c = 9 g0 = -1 not refused: %s", err); else nr++;
        o.gamma0 = 2.0;
        if (!dfl_det_quantile(&Tm, 1, &p5, 5.0, NAN, NAN, &o, out, err, sizeof err) || !has(err, M3)) fail("quantile c = 5 g0 = 2 not refused: %s", err); else nr++;
        dfl_spec DK1 = {NULL, 1, 1, 1.0, NAN};
        if (!dfl_engine_dist(2, 1, &x0, &DK1, 6.0, 0, 0, 0, 0, out, err, sizeof err) || !has(err, M3) || !has(err, "ltratio_cdf")) fail("case DK c = 6 g0 = 1 not refused: %s", err); else nr++;
        dfl_spec PC3 = {&PCd, 0, 1, 0.3, NAN};
        if (!dfl_engine_dist(1, 1, &x0, &PC3, 7.0, 0, 0, 0, 0, out, err, sizeof err) || !has(err, M3)) fail("Perron C c = 7 g0 = 0.3 not refused: %s", err); else nr++;
        dfl_spec DT15 = {NULL, 3, 1, 1.5, NAN};
        if (!dfl_engine_icdf(1, &p5, &DT15, 4.01, 0, 0, 0, NAN, out, err, sizeof err) || !has(err, M3)) fail("quantile DT c = 4.01 g0 = 1.5 not refused: %s", err); else nr++;
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 2.0;
        if (dfl_det_dist(2, &T0, 1, &x30, 4.0, &o, out, err, sizeof err) || !isfinite(out[0])) fail("intercept c = 4 g0 = 2 (at the limit) not computed: %s", err);
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 1.0; o.verified = 1;
        if (!dfl_det_dist(2, &T0, 1, &x2, 5.0, &o, out, err, sizeof err) || !has(err, M3)) fail("verified, c = 5 g0 = 1 not refused by the limit: %s", err); else nr++;
        dfl_spec DU15 = {NULL, 2, 1, 1.5, NAN};
        double x5 = 0.5;
        if (dfl_engine_dist(2, 1, &x5, &DU15, 3.0, 0, 0, 0, 0, out, err, sizeof err) || !isfinite(out[0])) fail("case DU c = 3 g0 = 1.5 not computed: %s", err);
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 0.0;
        if (dfl_det_dist(2, &T0, 1, &x2, 9.0, &o, out, err, sizeof err) || !isfinite(out[0])) fail("intercept c = 9 gamma0 = 0 not computed: %s", err);
        else { dfl_det_defaults(&o); dfl_det_dist(2, &T0, 1, &x2, 9.0, &o, o2, err, sizeof err); if (out[0] != o2[0]) fail("gamma0 = 0 with start fixed is not the zero start: %.17g %.17g", out[0], o2[0]); }
        dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 1.0;
        if (dfl_det_dist_old(2, &T0, 1, &x2, 5.0, &o, out, err, sizeof err)) fail("the old function at c = 5 g0 = 1 refuses: %s", err);
        printf("  a fixed start above c = 4: %d of 7 calls refused; c = 3 g0 = 1.5, c = 4 g0 = 2 and gamma0 = 0 at c = 9 computed; the old function keeps its range\n", nr);
    }
    /* (with rho != 1 the old engines with their method) */
    double xr[3] = {-2.0, -1.0, 0.5}, r1[3], r2[3];
    if (dfl_engine_dist_ext(2, 3, xr, &SU, -5, 0, 0, DFL_METHOD_MIXTURE, 0, NULL, 0.5, r1, err, sizeof err)) fail("rho 0.5, method mixture: %s", err);
    else if (dfl_engine_dist_ext_old(2, 3, xr, &SU, -5, 0, 0, DFL_METHOD_MIXTURE, 0, NULL, 0.5, r2, err, sizeof err) || memcmp(r1, r2, sizeof r1)) fail("rho 0.5: not the old function's values");
    else printf("  rho = 0.5 (method mixture) takes the old engines: %.15g %.15g %.15g\n", r1[0], r1[1], r1[2]);
    /* verified = 1: agreeing (no warning, the formula's values), and no second evaluation */
    double xv[3] = {-3.0, -2.0, -1.0}, F1[3], F2[3], Fo[3];
    det_warn_clear();
    if (dfl_engine_dist(2, 3, xv, &SU, -5, 0, 0, 0, 1, F1, err, sizeof err)) fail("verified DU: %s", err);
    else {
        const char *w = dfl_det_warning();
        if (w) fail("verified DU warns: %s", w);
        dfl_engine_dist(2, 3, xv, &SU, -5, 0, 0, 0, 0, F2, err, sizeof err);
        if (memcmp(F1, F2, sizeof F1)) fail("verified DU: not the formula's values");
        dfl_engine_dist_old(2, 3, xv, &SU, -5, 0, DFL_ENGINE_CLASSICAL, 0, 1, Fo, err, sizeof err);
        double d = 0; for (int i = 0; i < 3; i++) d = dmax(d, fabs(F1[i] - Fo[i]));
        printf("  verified = 1, case DU at c = -5: no warning; the formula and the classical engine's checked values differ by %.3g\n", d);
        if (!(d < 1e-9)) fail("verified DU: differs from the classical engine by %g", d);
    }
    dfl_det_defaults(&o); o.verified = 1;
    det_warn_clear();
    if (dfl_det_dist(2, &PCd, 3, xv, -5, &o, F1, err, sizeof err)) fail("verified Perron C: %s", err);
    else if (dfl_det_warning()) fail("verified Perron C warns: %s", dfl_det_warning());
    dfl_det_defaults(&o); o.verified = 1; double q;
    if (dfl_det_quantile(&T1, 1, &p5, -5, NAN, NAN, &o, &q, err, sizeof err)) fail("verified quantile: %s", err);
    else { dfl_det_defaults(&o); double Fq; dfl_det_dist_old(2, &T1, 1, &q, -5, &o, &Fq, err, sizeof err); printf("  verified quantile, linear trend, c = -5: F_old(q) - 0.05 = %.3g\n", Fq - 0.05); if (!(fabs(Fq - 0.05) < 1e-9)) fail("verified quantile: F_old(q) - p = %g", Fq - 0.05); }
    /* verified = 1 where the two differ by more than vtol (vtol = 1e-30): NaN there and a warning that names the largest
     * difference and the count (until 19 December 2026 the formula's values with the warning); a NaN argument stays NaN and is
     * not counted; a quantile whose check fails is NaN */
    {
        /* (the two evaluations are so close that they may agree to the last bit somewhere: a value is then returned, rightly, and must
         * be the old engine's; with 21 arguments, and 9 quantiles, all of them agreeing is out of the question) */
        double xn[22], Fn[22], Fo[22]; int nn = 0, bad = 0; char want[120]; dfl_spec DU5 = {NULL, 2, 0, 0.0, NAN}, DT5 = {NULL, 3, 0, 0.0, NAN};
        for (int i = 0; i < 21; i++) xn[i] = -4.0 + 0.2 * i;
        xn[21] = NAN;
        dfl_det_defaults(&o); o.verified = 1; o.vtol = 1e-30;
        if (dfl_engine_dist_old(2, 21, xn, &DU5, -5, 0, DFL_ENGINE_CLASSICAL, 0, 1, Fo, err, sizeof err)) fail("the old engine, intercept: %s", err);
        det_warn_clear();
        if (dfl_det_dist(2, &T0, 22, xn, -5, &o, Fn, err, sizeof err)) fail("verified, vtol = 1e-30: %s", err);
        else {
            const char *w = dfl_det_warning();
            for (int i = 0; i < 21; i++) { if (isnan(Fn[i])) nn++; else if (Fn[i] != Fo[i]) { bad++; fail("verified, vtol = 1e-30: %.17g at x = %g, the old engine %.17g", Fn[i], xn[i], Fo[i]); } }
            snprintf(want, sizeof want, "NaN is returned at the %d argument%s where they differ by more", nn, nn == 1 ? "" : "s");
            if (nn == 0 || !isnan(Fn[21])) fail("verified, vtol = 1e-30: %d NaN of 21, %g at NaN", nn, Fn[21]);
            else if (!has(w, "verified = 1: the formula along parabolas and the classical engine (case DU, verified = 1) differ by") || !has(w, want))
                fail("verified, vtol = 1e-30: the warning %s", w ? w : "(none)");
            else if (!bad) printf("  verified = 1 with vtol = 1e-30 (intercept, c = -5): NaN at %d of 21 finite arguments, the old engine's value at the others, NaN at NaN, the warning: %s\n", nn, w);
        }
        double pn[9], qn[9]; nn = bad = 0; for (int i = 0; i < 9; i++) pn[i] = 0.05 + 0.1 * i;
        det_warn_clear();
        if (dfl_det_quantile(&T1, 9, pn, -5, NAN, NAN, &o, qn, err, sizeof err)) fail("verified quantile, vtol = 1e-30: %s", err);
        else {
            int warned = has(dfl_det_warning(), "NaN is returned");
            for (int i = 0; i < 9; i++) {
                double Fq; if (isnan(qn[i])) { nn++; continue; }
                if (dfl_engine_dist_old(2, 1, &qn[i], &DT5, -5, 0, DFL_ENGINE_CLASSICAL, 0, 1, &Fq, err, sizeof err) || Fq != pn[i]) { bad++; fail("verified quantile, vtol = 1e-30: %.17g at p = %g without agreement", qn[i], pn[i]); }
            }
            if (nn == 0 || !warned) fail("verified quantile, vtol = 1e-30: %d NaN of 9, %s", nn, warned ? "warned" : "no warning");
            else if (!bad) printf("  verified quantiles with vtol = 1e-30 (linear trend, c = -5): NaN with the warning at %d of 9, agreement to the last bit at the others\n", nn);
        }
    }
    dfl_spec DK25 = {NULL, 1, 0, 2.5, NAN};
    if (!dfl_engine_dist(2, 1, &x2, &DK25, 0, 0, 0, 0, 1, out, err, sizeof err) || !has(err, "no second evaluation")) fail("verified DK g0 = 2.5 not refused: %s", err);
    else printf("  verified, case DK with g0 = 2.5: %s\n", err);
    if (dfl_engine_dist(2, 1, &x2, &DK25, 0, 0, 0, 0, 0, out, err, sizeof err) || !isfinite(out[0])) fail("DK g0 = 2.5 one evaluation: %s", err);
    /* the point x*: no deterministic terms, c0 = 2 (x* = -2, the density infinite there); with g0 = 1, x* = -2 sqrt 2 */
    dfl_spec DK = {NULL, 1, 0, 0.0, NAN};
    double xs6[6] = {-2.0 * (1 - 1e-3), -2.0, -2.0 * (1 + 1e-3), -4.0, -1.0, -0.05}, f6[6], F6[6], Fc;
    dfl_det_defaults(&o); o.c0 = 2;
    dfl_det_dist(1, &Tm, 6, xs6, 0, &o, f6, err, sizeof err); dfl_det_dist(2, &Tm, 6, xs6, 0, &o, F6, err, sizeof err);
    if (!(f6[1] == INFINITY && isfinite(f6[0]) && isfinite(f6[2]) && isfinite(f6[3]))) fail("x*: the density %g %g %g", f6[0], f6[1], f6[2]);
    double dF = 0; for (int i = 0; i < 6; i++) { dfl_engine_dist_old(2, 1, &xs6[i], &DK, 0, 2, DFL_ENGINE_CLASSICAL, 0, 0, &Fc, err, sizeof err); dF = dmax(dF, fabs(F6[i] - Fc)); }
    printf("  x* (case DK, c0 = 2): the density Inf at -2, F within %.3g of the classical engine\n", dF);
    if (!(dF < 1e-10)) fail("x*: F differs from the classical engine by %g", dF);
    dfl_spec DK1 = {NULL, 1, 0, 1.0, NAN}; double xst = -2 * sqrt(2.0);
    if (dfl_engine_dist(1, 1, &xst, &DK1, 0, 2, 0, 0, 0, out, err, sizeof err) || out[0] != INFINITY) fail("x* with g0 = 1: %g %s", out[0], err);
    /* a vector of points over the threads: the scalar calls bit for bit */
    double xs[200]; for (int i = 0; i < 200; i++) xs[i] = -4.0 + 5.0 * i / 199;
    struct { dfl_design *D; double c; double c0; int start; } VC[3] = {{&T0, -5.0, 0, 0}, {&Tm, 0.0, 2.0, 0}, {&T1, -10.0, 0, 2}};
    int nw = dfl_nworkers();
    for (int k = 0; k < 3; k++) for (int kind = 1; kind <= 2; kind++) {
        dfl_det_empty_caches();
        dfl_det_defaults(&o); o.c0 = VC[k].c0; o.start = VC[k].start;
        double *A = malloc(200 * sizeof(double)), *B = malloc(200 * sizeof(double));
        dfl_det_dist(kind, VC[k].D, 200, xs, VC[k].c, &o, A, err, sizeof err);
        for (int i = 0; i < 200; i++) dfl_det_dist(kind, VC[k].D, 1, &xs[i], VC[k].c, &o, &B[i], err, sizeof err);
        if (memcmp(A, B, 200 * sizeof(double))) fail("vector against scalar calls (%d workers): case %d kind %d", nw, k, kind);
        /* (and on one worker) */
        dfl_det_empty_caches(); dfl_set_nworkers(1);
        dfl_det_dist(kind, VC[k].D, 200, xs, VC[k].c, &o, B, err, sizeof err);
        dfl_set_nworkers(nw);
        if (memcmp(A, B, 200 * sizeof(double))) { double d = 0; for (int i = 0; i < 200; i++) d = dmax(d, fabs(A[i] - B[i])); fail("%d workers against one: case %d kind %d differ by %g", nw, k, kind, d); }
        free(A); free(B);
    }
    printf("  a vector of 200 points on %d workers: the scalar calls and one worker bit for bit (3 laws, F and f)\n", nw);
    /* the cache of laws */
    dfl_det_empty_caches();
    if (par_cache_size() != 0) fail("cache not empty after dfl_det_empty_caches");
    dfl_spec DT = {NULL, 3, 0, 0.0, NAN}; double a, b;
    dfl_engine_dist(2, 1, &x2, &DT, -7, 0, 0, 0, 0, &a, err, sizeof err);
    if (par_cache_size() != 1) fail("cache: %d laws after one", par_cache_size());
    dfl_engine_dist(2, 1, &x2, &DT, -7, 0, 0, 0, 0, &b, err, sizeof err);
    if (a != b) fail("cache: the second value differs");
    for (int k = 1; k <= 12; k++) dfl_engine_dist(2, 1, &x2, &DT, -k, 0, 0, 0, 0, &b, err, sizeof err);
    if (par_cache_size() > 8) fail("cache: %d laws", par_cache_size());
    dfl_det_empty_caches();
    dfl_engine_dist(2, 1, &x2, &DT, -7, 0, 0, 0, 0, &b, err, sizeof err);
    if (par_cache_size() != 1 || a != b) fail("cache: after emptying %d laws, value %s", par_cache_size(), a == b ? "same" : "differs");
    printf("  the cache of laws: at most 8, emptied by dfl_det_empty_caches, the same values after\n");
    /* a case string with a vector c (vol) is the design's */
    double brk[2] = {0.3, 0.7}, om[3] = {1.0, 2.0, 0.5}, cv[3] = {-5.0, 0.0, -20.0}; dfl_vol V = {3, brk, om, cv};
    double xq[4] = {-4.0, -2.5, -1.0, 0.5};
    dfl_det_defaults(&o); o.vol = &V;
    dfl_det_dist(2, &T0, 4, xq, -5, &o, out, err, sizeof err);
    if (dfl_engine_dist_ext(2, 4, xq, &SU, -5, 0, 0, 0, 0, &V, 1.0, o2, err, sizeof err) || memcmp(out, o2, 4 * sizeof(double))) fail("vol: the case string's values differ from the design's: %s", err);
    double dv = 0; dfl_det_dist_old(2, &T0, 4, xq, -5, &o, o2, err, sizeof err); for (int i = 0; i < 4; i++) dv = dmax(dv, fabs(out[i] - o2[i]));
    printf("  a vector c (three regimes), intercept: the case string's values are the design's; the old general engine within %.3g\n", dv);
    if (!(dv < 1e-10)) fail("vol: differs from the old general engine by %g", dv);
    /* local power (the t-ratio through the formula) */
    double cs[3] = {0.0, -5.0, -10.0}, pw[3];
    dfl_det_defaults(&o);
    if (dfl_det_local_power(&T0, 3, cs, 0.05, 0, &o, pw, err, sizeof err)) fail("local power: %s", err);
    else printf("  local power of the 5%% test, intercept: %.12f %.12f %.12f\n", pw[0], pw[1], pw[2]);
    /* points next to zero (the series about q = 0) and the non-finite ones */
    double xz[9] = {0.0, -0.0, 1e-20, -1e-20, -1e-100, -1e-200, -5e-324, 5e-324, NAN}, Fz[9], fz[9];
    double xi[3] = {-INFINITY, INFINITY, NAN}, Fi[3], fi[3];
    dfl_det_defaults(&o);
    if (dfl_det_dist(2, &T0, 9, xz, 1.0, &o, Fz, err, sizeof err) || dfl_det_dist(1, &T0, 9, xz, 1.0, &o, fz, err, sizeof err)) fail("x next to zero: %s", err);
    else {
        double d = 0; for (int i = 1; i < 8; i++) d = dmax(d, dmax(fabs(Fz[i] - Fz[0]), fabs(fz[i] - fz[0])));
        printf("  x next to zero (intercept, c = 1): F(0) = %.15g, f(0) = %.15g, the values at +-1e-20 .. +-5e-324 within %.3g; NaN at NaN: %s\n", Fz[0], fz[0], d, isnan(Fz[8]) && isnan(fz[8]) ? "yes" : "NO");
        if (!(d < 1e-12) || !isnan(Fz[8])) fail("x next to zero: %g", d);
    }
    dfl_det_dist(2, &T0, 3, xi, -5, &o, Fi, err, sizeof err); dfl_det_dist(1, &T0, 3, xi, -5, &o, fi, err, sizeof err);
    if (!(Fi[0] == 0 && Fi[1] == 1 && isnan(Fi[2]) && fi[0] == 0 && fi[1] == 0 && isnan(fi[2]))) fail("non-finite x: %g %g %g / %g %g %g", Fi[0], Fi[1], Fi[2], fi[0], fi[1], fi[2]);
    /* the peak above the unit root at the turn, c0 = 2c exactly (its width in z is 0 there and the closing-in about it once
     * never ended): values from scratch within a minute (a quadratic trend at c = 3.5, c0 = 7; an intercept at c = 2, c0 = 4) */
    {
        dfl_design T2; dfl_design_trend(2, &T2, err, sizeof err);
        double xc[3] = {-3.0, -1.0, 0.5}, Fc2[3]; double tt = dfl_wtime(); int bad = 0;
        dfl_det_empty_caches(); dfl_det_defaults(&o); o.c0 = 7.0;
        bad |= dfl_det_dist(2, &T2, 3, xc, 3.5, &o, Fc2, err, sizeof err) || !(isfinite(Fc2[0]) && isfinite(Fc2[1]) && isfinite(Fc2[2]));
        dfl_det_defaults(&o); o.c0 = 4.0;
        bad |= dfl_det_dist(2, &T0, 3, xc, 2.0, &o, Fc2, err, sizeof err) || !(isfinite(Fc2[0]) && isfinite(Fc2[1]) && isfinite(Fc2[2]));
        tt = dfl_wtime() - tt;
        printf("  c0 = 2c (quadratic c = 3.5, c0 = 7; intercept c = 2, c0 = 4): six values from scratch in %.2f s\n", tt);
        if (bad || tt > 60) fail("c0 = 2c: %s, %.1f s", bad ? err : "values", tt);
        dfl_design_free(&T2);
    }
    /* a normal component by the shift of the argument (December 6, 2026): method auto takes it (bit for bit DFL_DET_SHIFT), a
     * vector over the workers against the scalar calls and one worker, the quantile, the cache of shifted laws, verified = 1
     * the rule of before, small rho against the normal average */
    {
        double c0, g[40], A[40], B[40], Cv[40]; for (int i = 0; i < 40; i++) g[i] = -5.0 + 7.0 * i / 39;
        dfl_cadf_c0(-10, 0.7, NAN, &c0, err, sizeof err);
        dfl_det_empty_caches();
        dfl_det_defaults(&o); o.rho = 0.7; o.c0 = c0;
        int bad = dfl_det_dist(2, &T1, 40, g, -10, &o, A, err, sizeof err);
        for (int i = 0; i < 40 && !bad; i++) bad |= dfl_det_dist(2, &T1, 1, &g[i], -10, &o, &B[i], err, sizeof err);
        if (bad) fail("shift: %s", err);
        else if (memcmp(A, B, sizeof A)) fail("shift: the vector of 40 points against the scalar calls");
        o.method = DFL_DET_SHIFT;
        if (dfl_det_dist(2, &T1, 40, g, -10, &o, Cv, err, sizeof err) || memcmp(A, Cv, sizeof A)) fail("shift: method auto is not the shift of the argument: %s", err);
        dfl_det_empty_caches(); dfl_set_nworkers(1); o.method = DFL_DET_AUTO;
        dfl_det_dist(2, &T1, 40, g, -10, &o, Cv, err, sizeof err);
        dfl_set_nworkers(nw);
        if (memcmp(A, Cv, sizeof A)) { double d = 0; for (int i = 0; i < 40; i++) d = dmax(d, fabs(A[i] - Cv[i])); fail("shift: %d workers against one differ by %g", nw, d); }
        printf("  a normal component (linear trend, c = -10, rho = 0.7, c0 = cadf_c0): method auto is the shift of the argument; 40 points on %d workers, the scalar calls and one worker bit for bit\n", nw);
        double qv, ql, Fq;
        dfl_det_defaults(&o); o.rho = 0.7; o.c0 = c0;
        bad = dfl_det_quantile(&T1, 1, &p5, -10, NAN, NAN, &o, &qv, err, sizeof err) || dfl_det_dist(2, &T1, 1, &qv, -10, &o, &Fq, err, sizeof err);
        o.method = DFL_DET_LINES;
        bad = bad || dfl_det_quantile(&T1, 1, &p5, -10, NAN, NAN, &o, &ql, err, sizeof err);
        if (bad) fail("shift quantile: %s", err);
        else {
            printf("  its 5%% quantile %.15g: F(q) - 0.05 = %.3g, the lines' quantile %.3g away\n", qv, Fq - 0.05, qv - ql);
            if (!(fabs(Fq - 0.05) < 1e-10 && fabs(qv - ql) < 1e-8)) fail("shift quantile: F(q) - p = %g, against the lines %g", Fq - 0.05, qv - ql);
        }
        /* (verified = 1: the rule of before, the lines here, whose values are returned where the normal average agrees) */
        double xv3[3] = {-3.0, -1.5, 0.5}, Fv[3], Fl[3];
        dfl_det_defaults(&o); o.rho = 0.7; o.verified = 1; det_warn_clear();
        bad = dfl_det_dist(2, &T0, 3, xv3, -5, &o, Fv, err, sizeof err);
        const char *w = dfl_det_warning();
        o.verified = 0; o.method = DFL_DET_LINES;
        bad = bad || dfl_det_dist(2, &T0, 3, xv3, -5, &o, Fl, err, sizeof err);
        if (bad) fail("shift, verified: %s", err);
        else if (w || memcmp(Fv, Fl, sizeof Fv)) fail("shift, verified = 1: not the lines' values (%s)", w ? w : "no warning");
        else printf("  verified = 1 with rho = 0.7 (intercept, c = -5): the lines' values, no warning\n");
        /* (rho = 0.01, nearly the normal law, against the normal average) */
        double xz5[5] = {-2.0, -0.7, 0.0, 0.6, 2.5}, Fa[5], Fm[5];
        dfl_det_defaults(&o); o.rho = 0.01;
        bad = dfl_det_dist(2, &T0, 5, xz5, 0, &o, Fa, err, sizeof err);
        o.method = DFL_DET_MIXTURE; bad = bad || dfl_det_dist(2, &T0, 5, xz5, 0, &o, Fm, err, sizeof err);
        double dm = 0; for (int i = 0; i < 5; i++) dm = dmax(dm, fabs(Fa[i] - Fm[i]));
        if (bad || !(dm < 1e-9)) fail("shift, rho = 0.01: %s %g", bad ? err : "against the normal average", dm);
        else printf("  rho = 0.01 (intercept, c = 0): the shift within %.3g of the normal average\n", dm);
        /* the cache of shifted laws: at most 8, emptied with the laws */
        dfl_det_defaults(&o);
        for (int k = 1; k <= 11; k++) { o.rho = 0.05 * k; dfl_det_dist(2, &T0, 1, &x2, -5, &o, out, err, sizeof err); }
        if (par_scache_size() != 8) fail("shift: %d shifted laws cached after 11", par_scache_size());
        dfl_det_empty_caches();
        if (par_scache_size() != 0 || par_cache_size() != 0) fail("shift: the caches not empty after dfl_det_empty_caches");
        printf("  the cache of shifted laws: at most 8, emptied by dfl_det_empty_caches\n");
    }
    /* the parabola region (region_prob, type 2) is the t-ratio's distribution function by the formula along parabolas (bit for
     * bit dfl_det_dist), within rounding of the old engines (dfl_det_dist_old, its route until December 2026) */
    {
        double pr[2] = {-3.0, 0.0}, a, b, d, dmx = 0; int bad = 0;
        dfl_det_defaults(&o);
        bad |= dfl_det_region(&T0, 2, pr, -5, &o, &a, err, sizeof err) || dfl_det_dist(2, &T0, 1, &pr[0], -5, &o, &b, err, sizeof err);
        if (!bad && a != b) fail("region: the parabola is not dfl_det_dist bit for bit (%.17g, %.17g)", a, b);
        bad |= dfl_det_dist_old(2, &T0, 1, &pr[0], -5, &o, &d, err, sizeof err); dmx = dmax(dmx, fabs(a - d));
        double pr2[2] = {-1.0, 3.0};
        dfl_det_defaults(&o); o.start = DFL_START_STAT;
        bad |= dfl_det_region(&T0, 2, pr2, -5, &o, &a, err, sizeof err);
        o.c0 = 3.0; bad |= dfl_det_dist(2, &T0, 1, &pr2[0], -5, &o, &b, err, sizeof err);
        if (!bad && a != b) fail("region: the parabola with c0 = 3, stationary start, is not dfl_det_dist bit for bit");
        bad |= dfl_det_dist_old(2, &T0, 1, &pr2[0], -5, &o, &d, err, sizeof err); dmx = dmax(dmx, fabs(a - d));
        dfl_spec ST1 = {&T1, 0, 0, 0.0, NAN}; double pr3[2] = {-2.5, -1.0};
        bad |= dfl_engine_region(2, pr3, &ST1, -8, DFL_ENGINE_AUTO, &a, err, sizeof err);
        dfl_det_defaults(&o); o.c0 = -1.0; bad |= dfl_det_dist(2, &T1, 1, &pr3[0], -8, &o, &b, err, sizeof err);
        if (!bad && a != b) fail("region: the router's parabola for a linear trend is not dfl_det_dist bit for bit");
        bad |= dfl_det_dist_old(2, &T1, 1, &pr3[0], -8, &o, &d, err, sizeof err); dmx = dmax(dmx, fabs(a - d));
        if (bad) fail("region: %s", err);
        else printf("  the parabola region: dfl_det_dist bit for bit (three laws), the old engines within %.3g\n", dmx);
        if (!(dmx < 1e-10)) fail("region: the old engines differ by %g", dmx);
    }
    dfl_design_free(&T0); dfl_design_free(&T1); dfl_design_free(&Tm); dfl_design_free(&PCd);
}

/* ---- the guard's checks at the nodes (expchk) and verified = 1 where the two evaluations differ (the Julia testset of that
 * name, test/parabola.jl): the table's indicator measures the smoothness of Psi and was zero in Raymond Kan's laws of
 * 19 December 2026 while F was off by order one; with a fixed start each node compares the exponent from its stored
 * coefficients with the linear system's (par_chk) and looks at the transform's modulus (par_lphi).  With the numerator from
 * the one circle again (par_test_set(0, ...)) the guard trips with a warning that names the reason, and NaN
 * is returned (until 31 December 2026 the old engine's value); with the node checks switched off as well (the engine before 19 December 2026), verified = 1 returns
 * NaN and a warning with both values instead of the formula's wrong value ---- */
static void node_checks(void)
{
    char err[2048]; dfl_design A3, C6, T0; dfl_det_opts o; par_law *Q;
    double l3[3] = {0.05, 0.5, 0.95}, l6[6] = {0.05, 0.1, 0.15, 0.2, 0.25, 0.3};
    dfl_design_perron('A', 3, l3, &A3, err, sizeof err); dfl_design_perron('C', 6, l6, &C6, err, sizeof err); dfl_design_trend(0, &T0, err, sizeof err);
    const double Fr = 0.013386465893; double x1 = -2.455, F, xv[2] = {-2.455, NAN}, Fv[2];
    const char *REASON = "does not reproduce the fixed start's exponent at its nodes";
    par_args_t a = {2.99, DFL_START_FIXED, 2.0, NAN, NULL}, a0 = {0, DFL_START_ZERO, 0, NAN, NULL};
    /* (the closed form of one regime: the blocks have their numerator from determinants, without circles, and no such check) */
    par_fast_set(PAR_FAST_ALL & ~PAR_FAST_BLOCKS); dfl_det_empty_caches();
    /* (a) the shipped rule: Perron A, breaks 0.05, 0.5, 0.95, c = c0 = 2.99, gamma0 = 2 */
    if (par_law_build(&A3, 2.99, &a, &Q, err, sizeof err)) fail("node checks: %s", err);
    else {
        double ck = par_chk(Q), lp = par_lphi(Q);
        printf("  the nodes' checks, Perron A at 0.05, 0.5, 0.95, c = c0 = 2.99, gamma0 = 2: chk %.3g, lphi %.3g\n", ck, lp);
        if (!(ck > 0 && ck < 1e-10 && lp <= 0)) fail("node checks (A3): chk %g, lphi %g", ck, lp);
        par_law_free(Q);
    }
    dfl_det_defaults(&o); o.c0 = 2.99; o.start = DFL_START_FIXED; o.gamma0 = 2.0; det_warn_clear();
    if (dfl_det_dist(2, &A3, 1, &x1, 2.99, &o, &F, err, sizeof err)) fail("node checks (A3): %s", err);
    else if (dfl_det_warning() || !(fabs(F - Fr) < 1e-9)) fail("node checks (A3): F(-2.455) = %.12f (%s)", F, dfl_det_warning() ? dfl_det_warning() : "no warning");
    else printf("  F(-2.455) = %.12f, no warning\n", F);
    /* a law without a fixed start: nothing is checked */
    if (par_law_build(&C6, -5.0, &a0, &Q, err, sizeof err)) fail("node checks (Perron C): %s", err);
    else { if (par_chk(Q) != 0 || par_lphi(Q) != 0) fail("node checks, no fixed start: chk %g, lphi %g", par_chk(Q), par_lphi(Q)); par_law_free(Q); }
    /* thresholds below zero: every law with a fixed start trips both checks, and the warning names both (case DU, g0 = 1) */
    par_test_set(1, -1.0, -1.0); dfl_det_empty_caches();
    {
        dfl_det_opts o1; dfl_det_defaults(&o1); o1.start = DFL_START_FIXED; o1.gamma0 = 1.0; double x2 = -2.0, v; det_warn_clear();
        if (dfl_det_dist(2, &T0, 1, &x2, -5.0, &o1, &v, err, sizeof err)) fail("node checks, thresholds -1: %s", err);
        else if (!has(dfl_det_warning(), "the formula along parabolas does not reproduce the fixed start's exponent at its nodes and has a transform of modulus above one here; NaN is returned"))
            fail("node checks, thresholds -1: the warning %s", dfl_det_warning() ? dfl_det_warning() : "(none)");
    }
    /* (b) the one circle of before: the guard trips, and no value is returned */
    par_test_set(0, NAN, NAN); dfl_det_empty_caches();
    if (par_law_build(&A3, 2.99, &a, &Q, err, sizeof err)) fail("node checks, one circle: %s", err);
    else {
        printf("  with the numerator from the one circle: chk %.3g, lphi %.3g\n", par_chk(Q), par_lphi(Q));
        if (!(par_chk(Q) > 1e-9)) fail("node checks, one circle: chk %g", par_chk(Q));   /* (5e-8 to 9e-8 on the machines tried) */
        par_law_free(Q);
    }
    det_warn_clear();
    if (dfl_det_dist(2, &A3, 1, &x1, 2.99, &o, &F, err, sizeof err)) fail("node checks, one circle: %s", err);
    else {
        const char *w = dfl_det_warning(); int ne = par_cache_neng(&A3, 2.99, &a);
        if (!has(w, REASON) || !isnan(F) || ne != 1) fail("node checks, one circle: F(-2.455) = %.12f, %d handed on, %s", F, ne, w ? w : "no warning");
        else printf("  the guard trips, the warning: %s\n", w);
    }
    /* the node checks switched off as well (the engine before 19 December 2026): the one circle with the table's check
     * alone.  What that returns depends on the rounding of the machine: at this argument a value off by 3e-9 to order one
     * without a warning on the Unix machines tried, and on Windows the table's check trips (NaN, with its
     * warning).  So this is printed and not tested (the call must not fail); verified = 1 where the two evaluations
     * differ is tested above with a tolerance that cannot be met */
    par_test_set(0, INFINITY, INFINITY); dfl_det_empty_caches(); det_warn_clear();
    if (dfl_det_dist(2, &A3, 1, &x1, 2.99, &o, &F, err, sizeof err)) fail("node checks off: %s", err);
    else printf("  checks off: F(-2.455) = %.12f (%.3g from the reference on this machine), %s\n", F, F - Fr,
                dfl_det_warning() ? "the table's check trips" : "no warning");
    o.verified = 1;
    /* the shipped rule again: verified = 1 agrees, the formula's value, NaN at NaN, no warning */
    par_test_set(1, NAN, NAN); par_fast_set(-1); dfl_det_empty_caches(); det_warn_clear();
    if (dfl_det_dist(2, &A3, 2, xv, 2.99, &o, Fv, err, sizeof err)) fail("node checks, verified: %s", err);
    else if (dfl_det_warning() || !(fabs(Fv[0] - Fr) < 1e-9) || !isnan(Fv[1])) fail("node checks, verified: %.12f %g (%s)", Fv[0], Fv[1], dfl_det_warning() ? dfl_det_warning() : "no warning");
    else printf("  the shipped rule, verified = 1: %.12f and NaN at NaN, no warning\n", Fv[0]);
    dfl_det_empty_caches();
    dfl_design_free(&A3); dfl_design_free(&C6); dfl_design_free(&T0);
}

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "test/par_ref.txt";
#ifndef _WIN32
    alarm(3600);                                     /* (a hang ends the test after an hour) */
#endif
    dfl_set_shortcuts(0);                            /* (this program checks the method: dfl_test_short.c has the shortcuts) */
    if (argc > 2) dfl_set_nworkers(atoi(argv[2]));
    printf("dfl_test_par: %d workers\n", dfl_nworkers());
    if (read_ref(path)) return 2;
    {   /* (the normal component's references: shift_ref.txt beside the file, its ids from 10001) */
        char sp[1024];
        if (argc > 3) snprintf(sp, sizeof sp, "%s", argv[3]);
        else {
            const char *sl = strrchr(path, '/'), *bs = strrchr(path, '\\'); if (bs && (!sl || bs > sl)) sl = bs;   /* (also test\par_ref.txt on Windows) */
            snprintf(sp, sizeof sp, "%.*sshift_ref.txt", sl ? (int) (sl - path + 1) : 0, path);
        }
        if (strcmp(sp, "-")) { IDOFF = 10000; int nc0 = NC; if (read_ref(sp)) return 2; IDOFF = 0; printf("%s: %d cases of a normal component\n", sp, NC - nc0); }
    }
    printf("%d cases, %d values, %d values of Psi, %d breaks, %d refusals\n", NC, NRV, NRP, NRB, NRR);
    double t0 = dfl_wtime();
    psi_check();
    printf("(Psi: %.1f s)\n", dfl_wtime() - t0); t0 = dfl_wtime();
    break_check();
    reference();
    printf("(reference values: %.1f s)\n", dfl_wtime() - t0);
    /* (the guard's count of values handed on: every reference law again, its F, f and quantiles in Julia's order) */
    int nn = 0, nmis = 0;
    for (int i = 0; i < NRN; i++) {
        rcase *C = findc(RN[i].id); char err[1024];
        if (!C || C->kcase) continue;
        dfl_det_empty_caches();
        if (C->iq) { par_law_free(C->iq); C->iq = NULL; }
        double x[1200], out[1200];
        for (int kk = 0; kk < 3; kk++) {
            int n = 0; char kind = "FfQ"[kk];
            for (int j = 0; j < NRV && n < 1200; j++) if (RV[j].id == C->id && RV[j].kind == kind) x[n++] = RV[j].x;
            if (n) eval(C, kind, n, x, out, err, sizeof err);
        }
        par_args_t a = {C->c0, C->start, C->gamma0, C->gls, C->nreg > 0 ? &C->vol : NULL};
        int ne = C->internal ? (C->iq ? par_law_neng(C->iq) : -1) : par_cache_neng(&C->D, C->c, &a); nn++;
        if (ne != RN[i].neng) { nmis++; fail("case %d (%s, c = %g): the guard handed on %d values, Julia %d", C->id, C->name, C->c, ne, RN[i].neng); }
    }
    printf("the guard: %d laws, the count of values handed on as in Julia in %d\n", nn, nn - nmis);
    /* (F increasing across [-36, -33] where a case asks for it: S's and A's rules in y once disagreed on the break there,
     * F off by 1.5e-5 and decreasing at 18 steps for no deterministic terms, c = 0, c0 = 15) */
    for (int ci = 0; ci < NC; ci++) {
        rcase *C = &CS[ci]; if (!C->mono) continue;
        char err[1024]; double *x = malloc(NRV * sizeof(double)), *F = malloc(NRV * sizeof(double)); int n = 0;
        for (int j = 0; j < NRV; j++) if (RV[j].id == C->id && RV[j].kind == 'F' && RV[j].x >= -36 && RV[j].x <= -33) x[n++] = RV[j].x;
        qsort(x, n, sizeof(double), dcmpx);
        if (eval(C, 'F', n, x, F, err, sizeof err)) fail("monotone case %d: %s", C->id, err);
        else {
            double mind = INFINITY; int ndec = 0;
            for (int j = 1; j < n; j++) { double d = F[j] - F[j - 1]; if (d < mind) mind = d; if (!(d > 0)) ndec++; }
            printf("  case %d (%s, c = %g, c0 = %g): F on %d points across [-36, -33] increasing (smallest step %.3g, %d not increasing)\n", C->id, C->name, C->c, C->c0, n, mind, ndec);
            if (ndec) fail("case %d: F not increasing at %d of %d steps across [-36, -33]", C->id, ndec, n - 1);
        }
        free(x); free(F);
    }
    refusals();
    interface_checks();
    node_checks();
    printf("%s: %d failures\n", NFAIL ? "FAILED" : "PASSED", NFAIL);
    return NFAIL ? 1 : 0;
}
