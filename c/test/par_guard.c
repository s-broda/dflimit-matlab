/* par_guard.c: the guard of the formula along parabolas (par_hand of dfl_par_api.c) forced: built with dfl_par.c compiled with
 * -DPAR_UNRESMAX=-1.0 every table counts as unresolved, and every value must come from the old engines by the fixed rule (the
 * classical engine for a classical case, bit for bit; the general engine's inversion on paths otherwise and where the
 * classical engine refuses), with the warning that names the case; none of the reference laws trips the guard (in Julia
 * neither), so this is the check of that path.
 *   cc -std=c11 -O2 -DPAR_UNRESMAX=-1.0 -c dfl_par.c -o /tmp/gt_par.o; cc -std=c11 -O2 -I. -c test/par_guard.c -o /tmp/par_guard.o
 *   c++ -o /tmp/par_guard /tmp/par_guard.o /tmp/gt_par.o <the other objects of build.sh> -lm -lpthread && /tmp/par_guard */
#include "dfl_par_int.h"
int main(void) {
  char err[1024]; dfl_design T0, PC; dfl_design_trend(0, &T0, err, 1024); double l = 0.5; dfl_design_perron('C', 1, &l, &PC, err, 1024);
  double x[6] = {-3.0, -2.0, -0.05, 0.03, 0.5, 1.5}, v[6], w[6]; int fails = 0;
  dfl_spec SU = {NULL, 2, 0, 0.0, NAN};
  /* a classical case: the classical engine */
  det_warn_clear();
  if (dfl_engine_dist(2, 6, x, &SU, -5, 0, 0, 0, 0, v, err, 1024)) { printf("error %s\n", err); return 1; }
  printf("warning: %s\n", dfl_det_warning() ? dfl_det_warning() : "(none)");
  dfl_engine_dist_old(2, 6, x, &SU, -5, 0, DFL_ENGINE_CLASSICAL, 0, 0, w, err, 1024);
  for (int i = 0; i < 6; i++) if (v[i] != w[i]) { printf("differs from the classical engine at %g: %.17g %.17g\n", x[i], v[i], w[i]); fails++; }
  par_args_t a = {0, 0, 0, NAN, NULL}; printf("handed on (case DU): %d of 6\n", par_cache_neng(&T0, -5, &a));
  /* a design beyond the cases: the general engine's inversion on paths */
  dfl_det_opts o; dfl_det_defaults(&o); det_warn_clear();
  if (dfl_det_dist(1, &PC, 6, x, -10, &o, v, err, 1024)) { printf("error %s\n", err); return 1; }
  printf("warning: %s\n", dfl_det_warning() ? dfl_det_warning() : "(none)");
  dfl_det_dist_old(1, &PC, 6, x, -10, &o, w, err, 1024);
  for (int i = 0; i < 6; i++) if (v[i] != w[i]) { double w1; dfl_det_dist_old(1, &PC, 1, &x[i], -10, &o, &w1, err, 1024); if (v[i] != w1) { printf("differs from the general engine at %g: %.17g %.17g\n", x[i], v[i], w1); fails++; } }
  printf("handed on (Perron C): %d of 6\n", par_cache_neng(&PC, -10, &a));
  /* a fixed start the classical engine refuses (DK, g0 = 2.5 at c = 1): the general engine */
  dfl_spec DK = {NULL, 1, 0, 2.5, NAN}; det_warn_clear();
  if (dfl_engine_dist(2, 2, x, &DK, 1, 0, 0, 0, 0, v, err, 1024)) printf("error (DK g0 2.5 c 1): %s\n", err);
  else printf("DK g0 = 2.5, c = 1: %.15g %.15g; warning: %s\n", v[0], v[1], dfl_det_warning() ? dfl_det_warning() : "(none)");
  printf("%s\n", fails ? "FAILED" : "guard path OK");
  return fails != 0;
}
