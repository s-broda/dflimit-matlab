/* first_timing.c: the time of a first value of a new law (the caches emptied before each), of the distribution function at
 * 1,000 arguments from empty caches, and of a further value on the cached law, through the public function dfl_det_dist: the
 * four designs of the Treasury bill illustration at the variance path estimated from the series (681 regimes), and the fixed
 * laws of dev/fastprofile/fixed.jl of DFLimit.jl.  It uses public functions only, so that it links with an older engine too.
 *   cc -std=c11 -O2 -I. test/first_timing.c <the engine's objects> -lm -lpthread -o first_timing
 *   ./first_timing <workers> save <file> | cmp <file> | time
 * save writes the distribution function and the density at the 1,000 arguments, cmp compares with such a file.  Run it in c/
 * (it reads test/tb3ms.txt).  Minima after a warm-up. */
#include "../dflimit.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static const char *DN[13] = {"no terms", "intercept", "linear trend", "cubic trend", "break A 0.5", "break B 0.4", "break C 0.3", "trend GLS", "break B 0.4 GLS", "break B 0.4 detrended first",
                             "bill: break C", "bill: slope break first", "bill: slope break GLS"};
static void design(int k, dfl_design *D, double *gls)
{
    char e[512]; double l[6] = {0.5, 0.4, 0.3, 342.0 / 681, 0, 0}; dfl_design T; *gls = NAN;
    switch (k) {
    case 0: dfl_design_trend(-1, D, e, 512); break;  case 1: dfl_design_trend(0, D, e, 512); break;
    case 2: dfl_design_trend(1, D, e, 512); break;   case 3: dfl_design_trend(3, D, e, 512); break;
    case 4: dfl_design_perron('A', 1, l, D, e, 512); break;     case 5: dfl_design_perron('B', 1, l + 1, D, e, 512); break;
    case 6: dfl_design_perron('C', 1, l + 2, D, e, 512); break; case 7: dfl_design_trend(1, D, e, 512); *gls = -13.5; break;
    case 8: dfl_design_perron('B', 1, l + 1, D, e, 512); *gls = -18; break;
    case 9: dfl_design_perron('B', 1, l + 1, &T, e, 512); dfl_design_detrend_first(&T, D, e, 512); dfl_design_free(&T); break;
    case 10: dfl_design_perron('C', 1, l + 3, D, e, 512); break;
    case 11: dfl_design_perron('B', 1, l + 3, &T, e, 512); dfl_design_detrend_first(&T, D, e, 512); dfl_design_free(&T); break;
    default: dfl_design_perron('B', 1, l + 3, D, e, 512); *gls = -17.786784140969001; break;
    }
}
typedef struct { int d; double c, c0; int start; double g0; int vol; double x; } lawcase;
static lawcase L[64]; static int nl;
static void add(int d, double c, double c0, int start, double g0, int vol, double x) { lawcase q = {d, c, c0, start, g0, vol, x}; L[nl++] = q; }
int main(int argc, char **argv)
{
    int nw = argc > 1 ? atoi(argv[1]) : 1, save = argc > 3 && !strcmp(argv[2], "save"), cmp = argc > 3 && !strcmp(argv[2], "cmp");
    dfl_set_nworkers(nw); char err[1024];
    add(2, 0, 0, 0, 0, 2, -2.4999327509290001); add(10, 0, 0, 0, 0, 2, -5.2632277414309998);
    add(11, 0, 0, 0, 0, 2, -4.821229928648); add(12, 0, 0, 0, 0, 2, -4.5268522142340002);
    for (int d = 0; d < 10; d++) { add(d, 0, 0, 0, 0, 0, -2.5); add(d, -10, 0, 0, 0, 0, -2.5); }
    int s[4] = {0, 2, 6, 7};
    for (int i = 0; i < 4; i++) {
        add(s[i], -10, 0, DFL_START_STAT, 0, 0, -2.5); if (s[i] != 7) add(s[i], -10, 0, DFL_START_FIXED, 1.5, 0, -2.5);
        add(s[i], -10, -10, 0, 0, 0, -2.5); add(s[i], 0, 0, 0, 0, 1, -2.5); add(s[i], -10, 0, 0, 0, 1, -2.5);
    }
    add(2, 0, 5, 0, 0, 0, -2.5); add(0, 2, 0, 0, 0, 0, -2.5); add(6, -100, 0, 0, 0, 0, -2.5);
    double y[2000], *v = malloc(8000 * sizeof *v), x[1000]; int n = 0; FILE *f = fopen("test/tb3ms.txt", "r"); char line[256];
    if (!f) { printf("test/tb3ms.txt is missing\n"); return 1; }
    while (fgets(line, sizeof line, f)) if (line[0] != '#') { char *e; double a = strtod(line, &e); if (e != line) y[n++] = a; }
    fclose(f);
    for (int i = 0; i < 1000; i++) x[i] = -8 + 11.0 * i / 999;
    double *br = malloc(8000 * sizeof *br), *om = malloc(8000 * sizeof *om);
    double vb[2] = {0.5, 0.56}, vo[3] = {1.0, 3.7, 0.7}, worst = 0, worstd = 0;
    FILE *g = save ? fopen(argv[3], "wb") : cmp ? fopen(argv[3], "rb") : NULL;
    printf("workers %d, n = %d\n", nw, n);
    for (int k = 0; k < nl; k++) {
        lawcase *q = &L[k]; dfl_design D; dfl_det_opts o; dfl_det_defaults(&o); design(q->d, &D, &o.gls);
        o.c0 = q->c0; o.start = q->start; o.gamma0 = q->g0; dfl_vol V = {3, vb, vo, NULL};
        if (q->vol == 2) { if (dfl_variance_profile(n, y, &D, 19, 0, br, om, err, 1024)) { printf("profile: %s\n", err); return 1; } V.nreg = n; V.breaks = br; V.omega = om; }
        if (q->vol) o.vol = &V;
        double t1 = 1e9, tk = 1e9, tv = 1e9, one = NAN; int big = q->vol == 2, rc = 0;
        double *F = v, *p = v + 1000;
        for (int r = 0; r < (big ? 12 : 25); r++) {
            dfl_det_empty_caches(); double t = dfl_wtime(); rc |= dfl_det_dist(2, &D, 1, &q->x, q->c, &o, &one, err, 1024); t = dfl_wtime() - t; if (t < t1) t1 = t;
            if (t > 0.1 && r >= 3) break;
        }
        for (int r = 0; r < 8; r++) { dfl_det_empty_caches(); double t = dfl_wtime(); rc |= dfl_det_dist(2, &D, 1000, x, q->c, &o, F, err, 1024); t = dfl_wtime() - t; if (t < tk) tk = t; if (t > 0.1 && r >= 2) break; }
        rc |= dfl_det_dist(1, &D, 1000, x, q->c, &o, p, err, 1024);
        for (int r = 0; r < 8; r++) { double t = dfl_wtime(), w; for (int i = 0; i < 200; i++) dfl_det_dist(2, &D, 1, &x[400 + i], q->c, &o, &w, err, 1024); t = (dfl_wtime() - t) / 200; if (t < tv) tv = t; }
        if (rc) { printf("ERROR %s\n", err); }
        printf("%-28s c %5.0f c0 %4.0f %-10s %-9s first %8.3f ms, 1000 %7.2f ms, further %6.2f us", DN[q->d], q->c, q->c0, q->start == DFL_START_STAT ? "stationary" : q->start == DFL_START_FIXED ? "fixed 1.5" : "zero",
               q->vol == 2 ? "681 reg." : q->vol ? "3 regimes" : "", 1e3 * t1, 1e3 * tk, 1e6 * tv);
        if (save) { fwrite(&one, 8, 1, g); fwrite(v, 8, 2000, g); }
        if (cmp) {
            double *w = v + 4000, a = 0, b = 0, o1; if (fread(&o1, 8, 1, g) != 1 || fread(w, 8, 2000, g) != 2000) { printf("short file\n"); return 1; }
            for (int i = 0; i < 1000; i++) { double e1 = fabs(F[i] - w[i]), e2 = fabs(p[i] - w[1000 + i]); if (!(e1 <= a)) a = e1; if (!(e2 <= b) && isfinite(w[1000 + i])) b = e2; }
            printf(" | F %.1e f %.1e", a, b); if (!(a <= worst)) worst = a; if (!(b <= worstd)) worstd = b;
        }
        printf(" | %.10f\n", one); fflush(stdout); dfl_design_free(&D);
    }
    if (cmp) printf("largest differences: F %.2e, f %.2e\n", worst, worstd);
    if (g) fclose(g);
    return 0;
}
