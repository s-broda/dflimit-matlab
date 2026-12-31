/* infinite_check.h: the quantiles where the density is infinite.  With c0 > 0 the density has a (logarithmic) singularity at
 * x* = -sqrt(2 c0), where Newton's step (F - p)/f is zero whatever F - p is: a search that takes a short step for convergence
 * without asking that the density is finite returns x* for every p.  Five designs, five c0 (at 1.125 x* is the
 * default start, -1.5), two c, one regime and three: p on a
 * grid, at F(x*) and next to it on both sides, from starts at x*, on both sides of it and the default, |F(q) - p| within
 * 1e-10 + 2 tol max(1, |q|) f(q); and dfl_det_quantile_each gives the same bits as one law at a time.  Include it after
 * dflimit.h; infinite_check returns the number of failures. */
static int infinite_check(int *count, FILE *out)
{
    enum { NG = 24, NP = 64 };
    static const double C0[5] = {0.5, 1, 1.125, 2, 5}, CC[2] = {0, -5}; double br[2] = {0.3, 0.6}, om[3] = {1, 2, 0.7}, l = 0.4;
    dfl_vol V = {3, br, om, NULL}; char e[512]; int n = 0, bad = 0;
    for (int d = 0; d < 5; d++) for (int i0 = 0; i0 < 5; i0++) for (int ic = 0; ic < 2; ic++) for (int v = 0; v < 2; v++) {
        dfl_design D; dfl_det_opts o; double p[NP], q[NP], F[NP], f[NP], c = CC[ic], xs = -sqrt(2 * C0[i0]), Fx; int m = 0;
        if (d < 3 ? dfl_design_trend(d - 1, &D, e, sizeof e) : dfl_design_perron(d == 3 ? 'A' : 'C', 1, &l, &D, e, sizeof e)) { fprintf(out, "infinite: %s\n", e); n++; bad++; continue; }
        dfl_det_defaults(&o); o.c0 = C0[i0]; if (v) o.vol = &V;
        for (int i = 0; i < NG; i++) p[m++] = 1e-4 + (1 - 2e-4) * i / (NG - 1);
        if (dfl_det_dist(2, &D, 1, &xs, c, &o, &Fx, e, sizeof e)) { fprintf(out, "infinite: %s\n", e); n++; bad++; dfl_design_free(&D); continue; }
        if (Fx > 1e-6 && Fx < 1 - 1e-6) {
            p[m++] = Fx; p[m++] = nextafter(Fx, 0); p[m++] = nextafter(Fx, 1);
            for (double h = 1e-14; h < 0.2 && m < NP - 1; h *= 10) { if (Fx - h > 0) p[m++] = Fx - h; if (Fx + h < 1) p[m++] = Fx + h; }
        }
        double x0[6] = {NAN, xs, xs - 1e-13, xs + 1e-13, xs - 0.5, xs + 0.5};
        for (int s = 0; s < 6; s++) {
            if (dfl_det_quantile(&D, m, p, c, x0[s], NAN, &o, q, e, sizeof e) || dfl_det_dist(2, &D, m, q, c, &o, F, e, sizeof e) || dfl_det_dist(1, &D, m, q, c, &o, f, e, sizeof e)) { fprintf(out, "infinite: %s\n", e); n++; bad++; continue; }
            for (int i = 0; i < m; i++) {
                double fq = isfinite(f[i]) ? f[i] : 100.0;                 /* (within 1e-12 |x*| of x*: F is known to 1e-9 there) */
                n++;
                if (!(fabs(F[i] - p[i]) <= 1e-10 + 2e-11 * fmax(1.0, fabs(q[i])) * fq)) { bad++; if (bad <= 20) fprintf(out, "infinite: design %d, c0 = %g, c = %g, %d regimes, start %d: p = %.17g, q = %.17g, F(q) - p = %.2e\n", d, C0[i0], c, v ? 3 : 1, s, p[i], q[i], F[i] - p[i]); }
            }
        }
        const dfl_design *Dn[NP]; double cn[NP], qe[NP]; dfl_det_opts on[NP];
        for (int i = 0; i < m; i++) { Dn[i] = &D; cn[i] = c; on[i] = o; on[i].shortcuts = o.shortcuts = 0; }
        n++;
        if (dfl_det_quantile_each(m, Dn, p, cn, on, qe, e, sizeof e) || dfl_det_quantile(&D, m, p, c, NAN, NAN, &o, q, e, sizeof e)) { fprintf(out, "infinite: %s\n", e); bad++; }
        else if (memcmp(q, qe, m * sizeof(double))) { bad++; fprintf(out, "infinite: design %d, c0 = %g, c = %g: dfl_det_quantile_each differs\n", d, C0[i0], c); }
        dfl_design_free(&D);
    }
    *count = n; return bad;
}
