/* dfl_test_farstart.c: a fixed start near zero and far from it, and the transform under regimes by merged blocks throughout;
 * the checks of test/farstart.jl and test/regimeblocks.jl of DFLimit.jl.  The reference values (test/farstart_ref.txt) are
 * P(U <= b(V)) from the joint transform of U and V in 32 digits, with no code of the engines (dev/farstart/ref2d.jl of
 * DFLimit.jl): the distribution function to 1e-9, by the method alone and by the public functions, without a warning and with
 * nothing refused; the density against the difference quotient; the quantiles.  Then the rules a fixed start asks for, NaN with a
 * warning where the guard trips, and regimes: the blocks against the closed form of the transform (another code), and GLS
 * detrending with a fixed start against the joint transform.
 *   ./dfl_test_farstart test/farstart_ref.txt */
#include "dfl_par_int.h"
#include "dfl_det_tree.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int NC = 0, NF = 0; static double WORST = 0; static char ERR[2048];
static void sec(const char *s)
{
    static int n0 = 0, f0 = 0; static char last[200] = "";
    if (*last) printf("%-84s %5d checks, %d failed, largest %.2e\n", last, NC - n0, NF - f0, WORST);
    snprintf(last, sizeof last, "%s", s); n0 = NC; f0 = NF; WORST = 0; fflush(stdout);
}
static void chk(double d, double tol, const char *what) { NC++; if (!(d <= WORST)) WORST = d; if (!(d < tol)) { NF++; printf("FAIL %s: %.3g, tolerance %.1g\n", what, d, tol); } }
static void ok(int c, const char *what) { NC++; if (!c) { NF++; printf("FAIL %s (%s)\n", what, ERR); } }

static double b2[1] = {0.4}, o2[2] = {1, 2.5}, b3[2] = {0.3, 0.7}, o3[3] = {1, 2, 0.5}, b5[4] = {0.1, 0.35, 0.5, 0.8}, o5[5] = {1, 3, 0.7, 1.6, 0.4}, b1[1] = {0.1}, o1[2] = {3, 1};
static dfl_vol V2 = {2, b2, o2, NULL}, V3 = {3, b3, o3, NULL}, V5 = {5, b5, o5, NULL}, V31 = {2, b1, o1, NULL};
/* the designs by the names of the reference file: none, mu, trend, quad, A5 (Perron's model A, break 0.5), first... (detrends first);
 * L9 is the trend of order 9 in the Legendre basis */
static int design(const char *s, dfl_design *D)
{
    if (!strncmp(s, "first", 5)) {
        dfl_design T; int rc = design(s + 5, &T); if (rc) return rc;
        rc = dfl_design_detrend_first(&T, D, ERR, sizeof ERR); dfl_design_free(&T); return rc;
    }
    if (*s == 'L') return dfl_design_ltrend(atoi(s + 1), D, ERR, sizeof ERR);
    if (*s >= 'A' && *s <= 'C') { double l = atoi(s + 1) / 10.0; return dfl_design_perron(*s, 1, &l, D, ERR, sizeof ERR); }
    int p = !strcmp(s, "none") ? -1 : !strcmp(s, "mu") ? 0 : !strcmp(s, "trend") ? 1 : 2;
    return dfl_design_trend(p, D, ERR, sizeof ERR);
}
static double F1(par_law *Q, int kind, double x) { double v; return par_values(Q, kind, 1, &x, &v, ERR, sizeof ERR) ? NAN : v; }
static void law(const char *key, int n, const double *x, const double *F)
{
    char d[40]; double c, g, c0, cbar; int reg; dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); double G[16], q;
    if (sscanf(key, "%39s %lf %lf %lf %d %lf", d, &c, &g, &c0, &reg, &cbar) != 6 || design(d, &D)) { ok(0, key); return; }
    o.start = DFL_START_FIXED; o.gamma0 = g; o.c0 = c0; if (reg) o.vol = &V3; if (cbar != 0) o.gls = cbar;
    dfl_det_warning_clear();
    ok(!dfl_det_dist(2, &D, n, x, c, &o, G, ERR, sizeof ERR), key);
    for (int i = 0; i < n; i++) chk(fabs(G[i] - F[i]), 1e-9, key);
    ok(!dfl_det_quantile(&D, 1, &F[1], c, NAN, NAN, &o, &q, ERR, sizeof ERR), key);
    chk(fabs(q - x[1]) / fmax(1, fabs(x[1])), 1e-7, key);
    if (dfl_det_warning()) { printf("%s: %s\n", key, dfl_det_warning()); ok(0, "no warning"); } else ok(1, key);
    par_args_t a = {c0, DFL_START_FIXED, g, cbar != 0 ? cbar : NAN, reg ? &V3 : NULL}; par_law *Q;
    if (par_law_build(&D, c, &a, &Q, ERR, sizeof ERR)) { ok(0, key); dfl_design_free(&D); return; }
    int nz, r, nd; double lam, Rt, taum; par_law_info(Q, &nz, &r, &lam, &Rt, &taum, &nd);
    for (int i = 0; i < n; i++) chk(fabs(F1(Q, 2, x[i]) - F[i]), 1e-9, key);
    /* (at x* the density has a peak too narrow for the quotient) */
    double xs = c0 == 0 ? 0 : -2 * sqrt(lam * fabs(c0)) * (c0 > 0 ? 1 : -1), y = fabs(x[1] - xs) > 0.1 ? x[1] : x[0], h = 1e-3;
    double f = (8 * (F1(Q, 2, y + h) - F1(Q, 2, y - h)) - (F1(Q, 2, y + 2 * h) - F1(Q, 2, y - 2 * h))) / (12 * h);
    ok(fabs(F1(Q, 1, y) / f - 1) < 1e-6, key); ok(par_law_neng(Q) == 0, key);
    par_law_free(Q); dfl_design_free(&D);
}
static void rules(const char *d, double c, double g, int *nh, int *gsub, int *gmax)
{
    dfl_design D; par_law *Q; par_args_t a = {0, g != 0 ? DFL_START_FIXED : DFL_START_ZERO, g, NAN, NULL};
    if (design(d, &D) || par_law_build(&D, c, &a, &Q, ERR, sizeof ERR)) { ok(0, "a law"); return; }
    par_law_rules(Q, nh, gsub, gmax); par_law_free(Q); dfl_design_free(&D);
}
static void refused(const char *d, double c, double g, double c0, double x, const dfl_vol *v, const char *w1, const char *w2)
{
    dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); double F = 0, f = 0; o.start = DFL_START_FIXED; o.gamma0 = g; o.c0 = c0; o.vol = v;
    if (design(d, &D)) { ok(0, d); return; }
    dfl_det_empty_caches(); dfl_det_warning_clear();
    ok(!dfl_det_dist(2, &D, 1, &x, c, &o, &F, ERR, sizeof ERR) && isnan(F), "NaN");
    const char *w = dfl_det_warning(); ok(w && strstr(w, w1) && strstr(w, w2), "the warning");
    ok(!dfl_det_dist(1, &D, 1, &x, c, &o, &f, ERR, sizeof ERR) && isnan(f), "NaN (density)");
    ok(dfl_det_par_handed(&D, c, &o) >= 1, "the guard's count");
    dfl_design_free(&D);
}
int main(int argc, char **argv)
{
    dfl_set_shortcuts(0);                            /* (the method is tested) */
    FILE *f = fopen(argc > 1 ? argv[1] : "test/farstart_ref.txt", "r"); char line[1024], key[200] = "", k[200]; double x[16], F[16]; int n = 0, nl = 0;
    if (!f) { printf("no reference file\n"); return 1; }
    sec("a fixed start against the joint transform of U and V");
    while (fgets(line, sizeof line, f)) {
        if (*line == '#') continue;
        char d[40], s[5][40]; double xx, FF;
        if (sscanf(line, "%39s %39s %39s %39s %39s %39s %lf %lf", d, s[0], s[1], s[2], s[3], s[4], &xx, &FF) != 8) continue;
        snprintf(k, sizeof k, "%s %s %s %s %s %s", d, s[0], s[1], s[2], s[3], s[4]);
        if (strcmp(k, key)) { if (n) { law(key, n, x, F); nl++; } n = 0; strcpy(key, k); }
        if (n < 16) { x[n] = xx; F[n++] = FF; }
    }
    if (n) { law(key, n, x, F); nl++; }
    fclose(f); ok(nl >= 40, "the number of laws");
    sec("three laws in 400 bits");
    {
        /* (no deterministic terms, gamma0 = 6: the integral over J(1) of the inverted transform of V, no engine code; until December 2026 the
         * formula was off here by 2e-7 to 1e-5, and the old engine's values were returned) */
        static const double c[3] = {-60, -80, -100}, x3[3][3] = {{-34.3, -33.3, -32.3}, {-39.5, -38.5, -37.5}, {-44.05, -43.01, -42.0}},
            R[3][3] = {{0.02677342037011264, 0.51628331345873472, 0.98087593796395487}, {0.021446321643389113, 0.47929186733769198, 0.97573591457374051},
                       {0.020371433455648488, 0.50361616145937053, 0.97996650774943216}};
        dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); o.start = DFL_START_FIXED; o.gamma0 = 6; dfl_design_trend(-1, &D, ERR, sizeof ERR);
        for (int j = 0; j < 3; j++) {
            double G[3]; dfl_det_warning_clear(); ok(!dfl_det_dist(2, &D, 3, x3[j], c[j], &o, G, ERR, sizeof ERR) && !dfl_det_warning(), "gamma0 = 6");
            for (int i = 0; i < 3; i++) chk(fabs(G[i] - R[j][i]), 1e-10, "gamma0 = 6");
        }
        dfl_design_free(&D);
    }
    sec("the rules of a fixed start");
    {
        /* near zero the rule in y keeps its 64 half periods and the grid its panels; further out both grow with the start; without one nothing changes */
        int a[3] = {0}, b[3] = {0}, z[3] = {0};
        rules("none", -5, 1, &a[0], &a[1], &a[2]); rules("none", -10, 50, &b[0], &b[1], &b[2]); rules("mu", -400, 0, &z[0], &z[1], &z[2]);
        ok(a[0] == 64 && a[2] == a[1], "a start near zero"); ok(b[0] > a[0] && b[2] > b[1], "a start far out"); ok(z[0] == 64 && z[2] == 1, "a zero start");
    }
    sec("a fixed start where the guard trips: no value, and a warning");
    refused("none", 2.26, 34.9, 2.26, 26, NULL, "gamma0 = 34.9", "range of double precision");
    {   /* (at c = 0.5 and gamma0 = 40 the start's factor overflowed in the sums node after node, and no longer does; the value from a grid five times
         * as fine) */
        dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); double x = 26, v; o.start = DFL_START_FIXED; o.gamma0 = 40; design("none", &D); dfl_det_warning_clear();
        ok(!dfl_det_dist(2, &D, 1, &x, 0.5, &o, &v, ERR, sizeof ERR) && !dfl_det_warning(), "gamma0 = 40"); chk(fabs(v - 0.43734164136), 1e-10, "gamma0 = 40"); dfl_design_free(&D);
    }
    refused("A3", 3.55, 25.37, 3.1, 9, NULL, "gamma0 = 25.37", "NaN is returned");
    par_test_unres(-1); refused("mu", -5, 1, 0, -2, &V3, "with regimes", "NaN is returned"); par_test_unres(NAN); dfl_det_empty_caches();
    sec("regimes: the merged blocks against the closed form of the transform");
    {
        static const struct { const char *d; double c, c0; int st; double g, gls; const dfl_vol *v; } K[10] = {{"L9", -10, 0, 0, 0, 0, &V2}, {"L12", -5, -5, 0, 0, 0, &V3},
            {"L9", -10, 0, DFL_START_STAT, 0, 0, &V3}, {"L9", -8, 0, DFL_START_FIXED, 2, 0, &V5}, {"mu", -20, 0, DFL_START_FIXED, 8, 0, &V3}, {"trend", -10, -10, DFL_START_FIXED, 20, 0, &V2},
            {"mu", -10, 0, DFL_START_FIXED, 2, -7, &V2}, {"trend", -5, -5, DFL_START_FIXED, 1, -13.5, &V3}, {"C5", -20, 0, DFL_START_FIXED, 5, -20, &V3}, {"A3", 0, 0, DFL_START_FIXED, 3, -15, &V5}};
        for (int j = 0; j < 10; j++) {
            dfl_design D; char w[80]; snprintf(w, sizeof w, "%s c = %g gls = %g start %d", K[j].d, K[j].c, K[j].gls, K[j].st);
            det_vmodel *N = NULL; double cr[5]; for (int i = 0; i < 5; i++) cr[i] = K[j].c;
            if (design(K[j].d, &D)) { ok(0, w); continue; }
            ok(!det_tree_model(&D, K[j].v, cr, K[j].st, K[j].g, K[j].gls != 0 ? K[j].gls : NAN, &N, ERR, sizeof ERR) && N, "a tree"); if (N) det_vol_release(N);
            par_args_t a = {K[j].c0, K[j].st, K[j].g, K[j].gls != 0 ? K[j].gls : NAN, K[j].v}; par_law *Q, *C; static const double p[3] = {0.01, 0.4, 0.97};
            int r1 = par_law_build(&D, K[j].c, &a, &Q, ERR, sizeof ERR); par_fast_set(PAR_FAST_ALL & ~PAR_FAST_BLOCKS);
            int r2 = par_law_build(&D, K[j].c, &a, &C, ERR, sizeof ERR); par_fast_set(-1);
            ok(!r1 && !r2, w);
            if (!r1 && !r2) for (int i = 0; i < 3; i++) {
                double q; ok(!par_quantile1(Q, p[i], -1.5, 1e-3, &q, ERR, sizeof ERR), w);
                chk(fabs(F1(Q, 2, q) - F1(C, 2, q)), 1e-10, w); chk(fabs(F1(Q, 1, q) - F1(C, 1, q)), 1e-9, w);
                ok(par_law_neng(Q) == 0, w);
            }
            if (!r1) par_law_free(Q); if (!r2) par_law_free(C); dfl_design_free(&D);
        }
    }
    sec("GLS detrending, a fixed start and regimes against the joint transform");
    {
        static const struct { const char *d; double gls, c, g, c0; const dfl_vol *v; double x[5], F[5]; } K[12] = {
            {"mu", -7.0, -20.0, 2.0, -10.0, &V31, {18.653458327228368, 19.30976813636428, 20.07118741823212, 20.85298987846648, 21.55930024196235},
             {0.000981836614874604, 0.049926420253273575, 0.4999387305567471, 0.9499749487702986, 0.9989979246298692}},
            {"mu", -7.0, -10.0, 2.0, 0.0, &V2, {0.09217979535809925, 0.38569009370168894, 0.8096610524668749, 1.3254501139030392, 1.8516558443927238},
             {0.0010000464025526755, 0.050000000266641545, 0.49999999944888734, 0.9499999999070914, 0.9989999824002294}},
            {"mu", -7.0, -10.0, 3.0, -5.0, &V3, {13.83713686286167, 14.514084105700055, 15.305655669261688, 16.118096143964845, 16.847891138654102},
             {0.001000013964199267, 0.05000236612758129, 0.4999999407082231, 0.9499923220138257, 0.9989999529544173}},
            {"mu", -7.0, -20.0, 5.0, 0.0, &V3, {2.305178933927866, 2.3924864401629375, 2.494279154870602, 2.5987286260854776, 2.6927701474409362},
             {0.0010000668383878138, 0.0500128829150765, 0.49999999969300213, 0.9499816475976226, 0.998999886987525}},
            {"mu", -7.0, -10.0, 4.0, 0.0, &V5, {1.8161080774444107, 1.9144139496519779, 2.0311351734873453, 2.1532015660589603, 2.2650188903186317},
             {0.001000022531491364, 0.05000465358054274, 0.49999454350204986, 0.9499950387272644, 0.9989999634559382}},
            {"trend", -13.5, -10.0, 2.0, 0.0, &V2, {-0.7538439723912166, -0.582436410981046, -0.2834020990784781, 0.14358512797210832, 0.6107719348911776},
             {0.001000019144036542, 0.050001435658656834, 0.49999999998791744, 0.949999995176641, 0.9989999986357894}},
            {"trend", -13.5, -10.0, 3.0, -5.0, &V3, {4.367274937068363, 4.970246048474582, 5.6735055804407715, 6.396904756309858, 7.049164801626754},
             {0.0010000008790995868, 0.05000120356026642, 0.49999999448592386, 0.949999484413759, 0.9989999523193196}},
            {"trend", -13.5, -20.0, 5.0, 0.0, &V3, {0.49270552862348105, 0.580114107298492, 0.6840453713455726, 0.7924510670852728, 0.8911581141649038},
             {0.0010000018488550682, 0.05000209303783243, 0.49999999999822575, 0.9499999728042084, 0.9989991591479117}},
            {"trend", -13.5, -10.0, 4.0, 0.0, &V5, {0.17272765099255305, 0.2986997803995922, 0.4451296980310634, 0.5966018872615418, 0.734902714154566},
             {0.0010000003801404187, 0.050000008816895807, 0.49999999993583943, 0.9499974586894587, 0.9989999823919334}},
            {"C5", -20.0, -10.0, 2.0, 0.0, &V2, {-1.643254432179949, -1.341421317155473, -1.0778248150696486, -0.8284078008635247, -0.5002627418942401},
             {0.0010000021444247372, 0.050000000265554255, 0.5000000003775824, 0.9499999981683719, 0.9989999999700657}},
            {"C5", -20.0, -10.0, 3.0, -5.0, &V3, {1.1198793053463767, 1.7710177467309614, 2.4723723873090715, 3.153957110880641, 3.7477448065281393},
             {0.001000007840280737, 0.05000000364910687, 0.5000000000119535, 0.9499999984131279, 0.9989999995512201}},
            {"C5", -20.0, -20.0, 5.0, 0.0, &V3, {-0.336354542957783, -0.31287642688334344, -0.2824675821196579, -0.24699722742279534, -0.21118174669717296},
             {0.0010010826426922737, 0.0500008473556006, 0.4999983084432264, 0.9499851811491902, 0.9989961023392381}}
        };
        for (int j = 0; j < 12; j++) {
            dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); double G[5]; char w[80]; snprintf(w, sizeof w, "%s c = %g gamma0 = %g c0 = %g", K[j].d, K[j].c, K[j].g, K[j].c0);
            o.start = DFL_START_FIXED; o.gamma0 = K[j].g; o.c0 = K[j].c0; o.gls = K[j].gls; o.vol = K[j].v; design(K[j].d, &D); dfl_det_warning_clear();
            ok(!dfl_det_dist(2, &D, 5, K[j].x, K[j].c, &o, G, ERR, sizeof ERR) && !dfl_det_warning(), w);
            for (int i = 0; i < 5; i++) chk(fabs(G[i] - K[j].F[i]), 1e-9, w);
            dfl_design_free(&D);
        }
    }
    sec("");
    printf("%d laws, %d checks, %d failed\n", nl, NC, NF);
    return NF != 0;
}
