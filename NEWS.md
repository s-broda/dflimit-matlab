# News

## 0.7.0 (unreleased)

These entries hold for the C engine, the MEX file and the MATLAB programs alike, which are ports of DFLimit.jl 0.7.0. The
new reference values are in `c/test/start_ref.txt` (`c/dfl_test_start.c`, `matlab/start_test.m`).

### Polynomial trends of order eight or more (1 January 2027)

- `dfdet_trend(p)` (`dfl_design_trend` in C, `ltratio('design','trend',p)` in the MEX file) with p of eight or more returned the law of a smaller
  set of trend functions, without a warning, in 0.5.0 and 0.6.0: with p = 8 the distribution function at c = 0, x = -4 was 0.577 and is
  0.705. Every function that takes a design was affected, least squares and GLS detrending alike, and so were other designs whose trend
  functions are nearly dependent as they are written: powers of r or of t in `dfdet_fdesign` and `dfdet_design_from_matrix` from order eight, a
  trend of high order with breaks, exp(3r) next to exp(3.0000001r). (`dfdet_ltrend(p)` was right.) The span of the trend functions is
  now found from the singular values of their coefficients. `dfdet_trend(p)` and `dfdet_ltrend(p)` agree to 1e-11 or better up to p = 12;
  orders five to seven, which were off by up to 1e-7, do too. From p = 14 `dfdet_trend(p)` gives a warning that its powers do not resolve
  the span in double precision and names `dfdet_ltrend`. Trend functions of very different size (1 and 1e6 r) lost the smaller one in
  the same way, and do not any more; a trend function that is zero, or a combination of the others, no longer raises an error.
- `dfl_test_spans` and `spans_test` are new, with the values of DFLimit.jl (`c/test/spans_ref.txt`).

### Fixed starts far from zero (31 December 2026)

- The t-ratio's distribution with a fixed start far from zero (`opts.g0` in MATLAB, `gamma0` in C, with a large |c g0| or a large g0)
  was inaccurate in 0.6.0 and before, by up to about 1e-2 at and below the unit root and about 0.2 above it (c = c_0 from 2, g0
  from 10). It is corrected in the C engine, the MEX file and the MATLAB programs where the formula's checks pass; where they fail
  the value is NaN, with a warning that names the check (`dfdet:parabola` in MATLAB, `dfl_det_warning` in C), as it was under regimes
  already. With a fixed start no value is taken from the old engines any more.
- The rules above the unit root are those of DFLimit.jl, which were checked on 1,925 random laws (c up to 10, g0 up to 60, seven
  designs) against finer grids: the largest error of a value that is returned is 2e-9. On a second map with GLS detrending and a fixed
  start of ordinary size above the unit root, where errors were up to 1e-5, up to 4e-7 is left.
- Where there is no value. Above the unit root, from a g0 on at which the integrals need exponentials beyond double precision, whatever
  c_0: at c = 4 from about 13 for no deterministic terms, an intercept and a trend, 14 to 23 for a trend with a break; at c = 3 from about
  15 to 17 for no terms and an intercept; at c = 2.5 from about 20 for no terms and 25 for an intercept, at c = 2 from 24 for no terms.
  Also above the unit root, by the older check, on part or all of the line, from g0 of about 80 on (no terms, c_0 = 5, c = 0.25: 60), and
  for x below zero with c_0 far above c in single laws from 9 (a trend, c = 1.6, c_0 = 10.56; an intercept from 12; 16 of 3,000 random laws with c from
  -3 to 2.4, c_0 from -9 to 13 and g0 from 3 to 40). At and below it: with no terms from |c g0| of about 800, and for c above -5 from g0
  of about 100, with c_0 = c close to the unit root from 30; with an intercept from |c g0| of about 800, for c_0 = c at c = -3 from
  g0 = 150; with a trend from |c g0| of about 1,500. Under regimes g0 counts in units of the first regime's standard deviation. With GLS
  detrending single laws are refused (an intercept, c = -40, g0 = 1, c_0 = -1, standard deviations 3 and 1 with the break at 0.1). On
  DFLimit.jl's 2,232 random laws with c_0 not zero and g0 up to 6, three quarters of them with GLS detrending or regimes, none is.
- A law that is refused is refused within about a second in C, and at once where the exponentials are the reason; the MATLAB programs
  take up to about twenty seconds where the table is the reason.
- 1,000 arguments of a law whose oscillating part is negligible take a fraction of the time: 12 ms in C in place of 75 for an intercept,
  c = c_0 = -10, g0 = 2.
- `dfl_test_startgrid` and `startgrid_test` are new, with the values of DFLimit.jl (`c/test/startgrid_ref.txt`).
- `dfl_test_farstart` and `farstart_test` are new, with reference values computed apart from the programs
  (`c/test/farstart_ref.txt`).

### The side on which the parabola turns, and laws above the unit root, faster (1 January 2027)

- Where the parabola turns back (c_0 > 0 with x < 0, c_0 < 0 with x > 0), and above the unit root, the C engine sums the transform's
  integral a panel of sixteen nodes at a time (`c/dfl_par_nodes.h`): a first value on these sides takes a third to a half of the time. No
  value changes by more than about 1e-14, and some with a large fixed start, whose sums overflowed (no deterministic terms,
  c = 0.5, g0 = 40), are no longer refused.
- Laws of one regime above the unit root take the transform from merged blocks as those at and below it do: a first value at c = 2 takes
  1 to 2 ms in C in place of 3 to 8. With a fixed start and c above about 3.5 values change by up to 3e-10: the closed form of before
  lost that much, the blocks agree with a computation in 32 digits to about 1e-12.
- So do the last laws that did not: trend functions of degree eight or more, more than twelve of them, and GLS detrending with a fixed
  start that enters the denominator. A first value with fourteen trend functions or a trend of order nine takes 3 to 6 ms in C in place
  of 23 to 49.
- The MATLAB programs take the blocks for all these laws too; their sums over the nodes were taken together before.
- The blocks are longer at and below the unit root, which shortens the computation of the grid. No value changes by more than about 1e-12.
- `dfl_test_nodes` and `nodes_test` are new, with the values of DFLimit.jl (`c/test/nodes_ref.txt`).

### At most 64 threads on Windows (1 January 2027)

- The C engine uses all processors by default (`ltratio('threads', n)`, `dfl_set_nworkers` or the environment variable `DFL_NTHREADS` sets
  another number), and on Windows now at most 64 threads. With more the engine did not wait for the others to finish, because the system
  call it waits with takes no more than 64.

### A faster formula along parabolas in the C engine, many laws in one call, and two shortcuts (31 December 2026)

- The transform behind the t-ratio's distribution function, density and quantiles is computed for many nodes at a time, and
  the regimes of a variance path are merged into blocks. A law with several hundred regimes gains most. The values agree
  with those of before to 2.5e-11 in the distribution function over 1,500 random laws, and a value does not depend on the
  calls before it. Every law goes through the blocks; the closed form of the transform remains as a check.
- `dfl_det_dist_each` and `dfl_det_quantile_each` compute many laws in one call, one thread a law;
  `ltratio_mex('each', what, designs, x, c, opts)` in the MEX file.
- Two shortcuts, on by default: fixed coefficients for the three laws without a parameter (no deterministic terms, an
  intercept, a linear trend, at c = c_0 = 0), and, in calls with 100 arguments or 40 quantiles or more, polynomials fitted to the
  formula's own values. The distribution function agrees with the formula within 2e-12, the density within 2e-11. To
  switch them off: `dfl_set_shortcuts(0)` or the field `shortcuts` of `dfl_det_opts` in C; `ltratio('shortcuts', 0)` or
  `opts.shortcuts = false` in the MEX file's functions.
- `dfl_test_tree` and `dfl_test_short` are new; the other test programs run with the shortcuts off. A quantile of
  `dfl_test_par` and `par_mex_check` also passes if its error times the density is at most 1e-10.

### The same in the MATLAB programs (31 December 2026)

- `dfdet_par` takes the transform at all nodes of its grid at once from merged blocks (`dfdet_tree`) and fills its table by
  arrays of arguments; the values agree with those of before to 5e-11 in the distribution function over 150 random laws.
  `ltratio_switch('fast', false)` returns to the computation of before, for comparison.
- `dfdet_cdf_each` and `dfdet_icdf_each`: the distribution function and the quantiles for many laws in one call. The
  argument, the design, c, `c0`, `g0`, `gls` and `vol` are each one value for all laws or a list with an element a law. With
  the MEX file they hand all laws to it together (`ltratio_mex('each', ...)`).
- The three laws without a parameter come from fixed polynomials (`dfdet_classic`), as in the C engine; the MATLAB programs
  have no counterpart of the polynomials fitted in calls with many arguments. `opts.shortcuts = false` switches the
  shortcuts off for one call and `ltratio_switch('shortcuts', false)` for the session, with and without the MEX file.
- `fast_test` is new and compares the two computations. In `par_test` a quantile also passes if its error times the density
  is at most 1e-10.

### GLS detrending with a stationary start (27 December 2026)

- `opts.gls = cbar` together with `opts.start = 'stationary'` (c < 0): the limit of the DF-GLS t-ratio when the initial
  observation is drawn from the stationary law, in the two cases of the lemma on GLS detrending of the lead
  paper. If the span of the trend functions contains a continuous function delta_0 that is one at the origin (an
  intercept is the main instance), the limit is that of the zero start at the path J - J(0) delta_0, and the numerator
  keeps rank one. For trend functions that vanish at the origin the path is J itself and the numerator, {J_g(1)^2 -
  J(0)^2 - 1}/2, has rank two with one root of each sign (`dfdet_gls`). The t-ratio's functions take it (`dfdet_cdf`,
  `dfdet_pdf`, `dfdet_icdf`, `dfdet_mom` and `ltratio_*` with a design), and so do the functions of the same pair: the
  coefficient statistic, the linear form, the law of the denominator, MZ_alpha and MSB (in C `dfl_det_msb_cdf_start`,
  `dfl_det_msb_quantile_start`).
- With an intercept critical values and p-values at the unit root do not change; the local power does. At the 5% point
  with an intercept and cbar = -7 the power at c = -10 is 0.430 with a stationary start and 0.758 with a zero start.
- Refused with `opts.gls` and a start that is not zero: a design with a level that is present only before a break (its
  trend functions do not vanish at the origin, but the continuous ones in their span do; not derived). The
  point-optimal functions name their restriction to the zero start when they are called with a start.

### The stationary start for every statistic, with and without regimes (27 December 2026)

- `opts.start = 'stationary'` for the statistic that detrends first (`dfdet_detrend_first`), with and without a variance
  path, and for GLS detrending with a variance path (`opts.vol`), where it is the stationary start of the first regime
  (the corollary on a normal start of the lead paper).

### The fixed start for every statistic, with and without regimes (27 December 2026)

- `opts.g0` for the statistic that detrends first and with GLS detrending (the lemma on the start in U_d and the
  proposition on a fixed start under GLS detrending in the lead paper's supplement). Under GLS detrending, with a
  continuous function of the span that is one at the origin, the start is in the denominator as well; for trend
  functions that vanish at the origin it is in the numerator alone. With an intercept critical values at the unit root
  do not depend on the start.
- GLS detrending with a fixed start and trend functions that do not vanish at the origin takes |c g0| (int
  delta_0^2)^{1/2} (|c g0| for an intercept; with regimes over omega_1) up to 200, and up to 50 with c0 not zero (an
  error beyond), and returns NaN with the warning `dfdet:parabola` where a guard of the formula trips.
- `opts.g0` under regimes (`opts.vol`) for each of the three statistics, by the formula along parabolas (refused
  before). There is no second evaluation: `opts.verified = true` and the `_old` functions raise an error. The largest
  |c| times |g0|/omega_1 may be at most 500, and where a guard trips the value is NaN, with the warning.
- No other value changes.

### GLS detrending with the first observation weighted (27 December 2026)

- `dfdet_weight_first(D)` in place of D (`dfl_design_weight_first` in C, `ltratio('design', 'weight', D)` with the MEX
  file), together with `opts.gls = cbar`, weights the first observation of the regression of GLS detrending by
  (1 - abar^2)^{1/2}, as under a stationary start (Elliott 1999), instead of one. It takes any design, also a level that
  is present only before a break, with a zero and with the stationary start, and with regimes; a fixed start is refused,
  and so are `dfdet_weight_first(dfdet_detrend_first(D))` and `dfdet_detrend_first(dfdet_weight_first(D))`. The GLS statistic with weight one is unchanged.
- The point-optimal functions take `dfdet_weight_first(D)` as well: the test of Elliott (1999), whose power at c = cbar,
  `pt_envelope(c, dfdet_weight_first(D), struct('start', 'stationary'))`, is the Gaussian power envelope under a
  stationary start, for every design with an intercept. Without an intercept it is refused (the law at the unit root
  would depend on the first observation), as is a fixed start. In C the functions with a start are
  `dfl_det_pt_start`, `dfl_det_pt_quantile_start`, `dfl_det_pt_power_start` and `dfl_det_pt_envelope_start`; the
  signatures of before are unchanged.

## 0.6.0 (2026-12-20)

### A fixed start with two breaks or more: wrong values without a warning (19 December 2026)

- With a fixed start (`g0` not zero) and a design with two breaks or more, `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf`, the
  functions `ltratio_*` with a design and the C functions behind them could return wrong values without a warning.
  With two or three breaks the errors sit in a window above the unit root, c from about 3 to 4, and reach order one:
  for model A with breaks at 0.05, 0.5 and 0.95, c = c0 = 2.99 and a start of 2, the 1% point came out as -2.337 (C
  engine) where it is -2.567, and the density was negative near it. With four breaks or more they also occur at and
  below the unit root, there in the upper part of the distribution and small (with six breaks up to 1e-6 in F and
  2.5e-4 in f in the examples found), so that they looked plausible.
- The cause: the coefficients of the numerator of the fixed start's exponent were interpolated on one circle inside
  the poles, where the leading ones are lost to rounding, and the formula along parabolas uses them at arguments in
  the hundreds. `nodedata` (in `c/dfl_par.c` and in `matlab/dfdet_par.m`) now samples several circles and takes each
  coefficient from the one on which its measured error is smallest. The guard did not see the error, since it measures
  the smoothness of the table. Found and repaired by Raymond Kan.
- Laws with a zero or a stationary start do not change. The other laws with a fixed start change by less than 1e-10.
- Eight such laws are in the reference values (`c/test/par_ref.txt`, cases 289 to 296;
  `matlab/validation/par_ref.txt`, laws L214 to L221, group 16 of `par_test`): the tests passed with the error before,
  and fail with it now.
- **The guard now checks the transform at the nodes.** With a fixed start, when a law is set up, the exponent of the
  start's term is evaluated at each node of the grid from the stored coefficients and directly, at up to fourteen
  points s = ±iu from below the smallest pole to far beyond the largest (`expchk` in `c/dfl_par.c` and
  `matlab/dfdet_par.m`). Where the two differ by more than 1e-9 (weighted by the modulus of the transform there), or
  where the transform from the stored coefficients has a modulus above exp(1e-8), the values are taken from the old
  engines by the fixed rule, as where a table is left unresolved, and the warning (`dfdet:parabola` in MATLAB and the
  MEX file) names the check that failed. The first check trips on the error of the one circle in all ten laws above that were wrong, the second in some of
  them only; in 720
  other laws with a fixed start (sixteen designs with up to six breaks, c from -30 to 4, gamma0 from 0.5 to 5) the
  largest difference was 2e-11 and none tripped. The thresholds are compile-time constants of the C engine
  (`PAR_CHKMAX`, `PAR_PHIMAX`). The checks cost 4 to 6 per cent of the set-up of a law with a fixed start in the C
  engine (one linear system of the start's order per point and node) and nothing for the other laws; values do not
  change.
- Where the old engines' inversion on paths has no value either at an argument the guard hands on, the result is NaN,
  with a second warning that says so.
- **`verified = true` returns NaN where the two evaluations differ.** Until now it warned where the formula along
  parabolas and the old checked evaluation differed by more than `vtol` and returned the formula's value, which in the
  laws above was the wrong one. Now the value is NaN wherever the two differ by more than `vtol` (the density relative
  to max(1, f)) or the second evaluation has no value; one warning (`dfdet:verified`) names the largest difference,
  both values, `vtol` and the number of arguments set to NaN. A quantile whose check fails is NaN. Where the two
  agree, nothing changes; a NaN argument stays NaN without a warning.

### The breaks at which a design jumps; the distribution function in [0, 1] (14 and 15 December 2026)

- **`dfdet_jumps(D)`** (MATLAB), `ltratio('jumps', D)` (MEX file) and `dfl_design_jumps` (C) return the breaks at which
  a design jumps, by the engine's own rule (some regressor's values on
  its two sides differ by more than 1e-6 of that regressor's range); kinks and computational breaks are left out, also
  those of a Legendre basis of high degree (`dfdet_ltrend(p)` with p >= 8) and of a regressor with large values, which the
  engine's earlier rule (1e-12 in absolute value) took for jumps. The law of the one-step statistic does not change by
  that (to 1e-11); the GLS law of `dfdet_ltrend(16)`, an error before, is computed.
  `dfdet_prep` now calls `dfdet_jumps` for the rule.
- **The distribution function is returned in [0, 1].** Far in the tails the rounding left values up to about 1e-10
  below 0 or above 1 (1 + 1.1e-10 with a fixed start at c = -300); `dfl_det_dist`, `dfl_engine_dist(_ext)`, `dfdet_cdf`
  and `ltratio_cdf` now set them to 0 or 1. `par_mex_check.m` compares F with the reference of DFLimit.jl set into
  [0, 1].

### Two repairs of the C engine (13 December 2026)

- **A memory leak in the general engine.** A path around the roots (`cpath` of `c/dfl_det_path.c`) kept the buffer that
  `path_alloc` had made for the logarithm of the determinant and took a second one from the root finder: about 22 KB
  were lost for every distinct law (design, c, start) computed on such a path, without bound over a loop of parameter
  values. It concerned the functions on the previous engines (the coefficient statistic, the linear form, the regions,
  ADFmax, the power envelope, the point-optimal and LM statistics, `verified`), in the MEX file as in the R and Python
  packages; the form along parabolas was not affected. The buffer is now freed. Found with the address sanitizer on
  the test suite of the R package, which reports no other leak.
- **A copy of no values.** With an empty argument the error estimates and the values were copied (zero bytes) to
  whatever address the caller holds for an empty array, which the C standard does not allow where that address is not
  valid (R's empty vectors). The five copies of error estimates and three of values are now skipped when there is
  nothing to copy. No value changes.

### One method for the t-ratio's distribution

- **The form along parabolas** of the lead paper's inversion formula, ported from DFLimit.jl (version 0.6.0,
  `src/DFPar.jl`) to the plain MATLAB programs (`matlab/dfdet_par.m`), the C engine (`c/dfl_par.c`, `c/dfl_par_api.c`)
  and the MEX front end (`c/mex/ltratio.m`): the characteristic function integrated along parabolas is tabulated once
  for a law, and every value is one integral of a fixed kernel. `ltratio_cdf`, `ltratio_pdf`, `ltratio_icdf`,
  `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf` and `dfdet_local_power`, the C functions `dfl_det_dist`, `dfl_det_quantile`,
  `dfl_engine_dist(_ext)`, `dfl_engine_icdf(_ext)` (same signatures) and `ltratio('cdf' | 'pdf' | 'icdf', ...)` compute
  by it, for every design, c0 on both sides, the three starts, GLS detrending, the statistic that detrends first and
  variance paths with one c or one for each regime. Agreement with DFLimit.jl: 1e-10, quantiles 1e-9 relative.
- **Speed.** 1,000 values from scratch: C 10 to 20 ms on one thread and 4 to 14 ms on four (Julia 12 to 21 and 6 to 15),
  MATLAB without the MEX file 62 to 131 ms against 17 to 57 s by the old route; a further value 6 to 10 microseconds in
  C, 0.2 to 1.3 ms in MATLAB. On the side on which the parabola turns back (c0 > 0 with x < 0, c0 < 0 with x > 0) a
  first value takes 5 to 9 ms in C and 41 to 73 ms in MATLAB, a further value 6 to 9 microseconds and 0.2 to 0.3 ms
  (see the next item).
- **The side on which the parabola turns** (December 3, 2026, as in DFLimit.jl). The oscillating part of the
  transform is separated by a ray from the turn of the parabola, on which the integrand decays, in place of the smooth
  window of the first port: in C a first value fell from 62 to 138 ms to 5 to 9 ms on one thread and a further value
  from 69 to 105 to 6 to 9 microseconds; in MATLAB from 240 to 547 ms to 41 to 73 ms and from 0.7 to 0.9 ms to 0.2 to
  0.3 ms. The laws with c0 > c > 0 are no longer handed to the old engines. The other side and every law with c0 = 0
  return the values of before bit for bit. The windowed split was off by 5e-9 at an intercept with c = 4, c0 = 6; it is
  removed from C and MATLAB.
- **Laws that were handed to the old engines and no longer are** (December 3, 2026, as in DFLimit.jl). Above the
  unit root with c0 just below c (c = 10 to 12, c0 = c - 1) the peak's root is taken out of the determinant's
  coefficients before they are interpolated: a first value in 8 to 12 ms in C and 0.09 to 0.15 s in MATLAB, where the
  hand-over took 0.3 to 0.5 s and 0.5 to 1.8 s a value. With a fixed start and |c g0| of 80 and more the Filon phase
  rate is unaliased and the series near zero keeps within the start's scale. On the side on which the parabola turns
  two rules are corrected: near x* far below the unit root (F off by 5e-9 at c = -80, c0 = 2 with no deterministic
  terms), and the tail of the oscillating part with a fixed start far below the unit root (F off by 2e-5 at g0 = 2,
  c = -60, c0 = 5). Other values move by at most 7e-11 (above the unit root with 0 <= c0 < c) or not at all. Timings
  of this item on battery power (`c/test/par_timing_open.txt`, `matlab/validation/open_timing.txt`).
- **Nothing handed to the old engines** (December 3, 2026, evening, as in DFLimit.jl). The laws whose tables were left
  unresolved are computed by the formula: fixed starts far below the unit root (g0 = 3 from |c g0| = 180, and to
  |c g0| above 1,000) and above it, GLS detrending above it; each was a rule of quadrature. A fixed start is computed
  up to c = 4 (3 before; `DFL_PAR_CMAX_FIXED`). Two corrections reach laws with a zero start. On the side on which the
  parabola turns with a large c0, the two parts of the tabulated function could disagree on where the table breaks,
  in windows of about 1% of the argument: no deterministic terms, c = 0, c0 = 15 was off by 1.5e-5 near its 1e-4
  point, and not monotone there, in the version of the afternoon of December 3. And with c0 = 2c exactly a loop did
  not end (any start; older than the new route). A table with a NaN now trips the guard. Every other law with a zero
  or a stationary start returns the values of before bit for bit. In C a first value of a fixed start that was handed on before takes 14 to 38 ms (the
  hand-over took 50 ms a value and more), and the turn's cap raises one from 10 to 33 ms. In MATLAB a first value of a fixed start that was
  handed on before takes 0.15 s where the hand-over took 0.3 s a value; far below the unit root (no deterministic
  terms, c = -300, g0 = 5, c0 = 7) it takes 2 s (0.8 before, with F wrong by 7e-4).
- **Breaking.** `opts.method` and `opts.engine` are removed from these functions (an error names them; with
  `opts.rho ~= 1` they are still taken, by the old engines; in C the arguments stay in the signatures and only the
  automatic code is accepted when rho = 1). The rule options `phi`, `hfac`, `rule` are taken with `verified` only, and
  the old path options (`n`, `ntail`, `alpha`, `filon`, `warn`) are refused. c > 12 is an error (new constant
  `DFL_PAR_CMAX`); with a fixed start (g0 not zero) c > 4 (`DFL_PAR_CMAX_FIXED`: the tables of some
  designs fail beyond, and the old engines are not reliable). The quantile searches start at `x0 = -1.5` and
  stop at `tol = 1e-11` (1e-10 before). `info` is `method = 'parabola'`, `nhanded`, `time` (for quantiles also `F`,
  `conv`). The final range check of the values is gone from the new functions.
- **The MATLAB programs on the C engine.** With the MEX folder ahead on the path, `ltratio_cdf`, `ltratio_pdf`,
  `ltratio_icdf`, `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf` and `dfdet_local_power` hand their calls to the C formula
  after their own checks (`info.engine` `'C'` or `'MATLAB'`); `ltratio_switch('mex', false)` keeps them in MATLAB, and
  `dfdet_cache('clear')` empties the C caches as well.
- **`verified`** is a second evaluation by the old checked engines, with the warning `dfdet:verified` beyond `vtol`
  (1e-9) and an error where those engines refuse the case.
- **What still comes from the old engines:** `opts.rho ~= 1` with `opts.method` `'lines'` or `'mixture'`,
  `opts.verified = true`, rho = -1 or c outside the formula's range (see "A normal component on the formula along
  parabolas" below); the moments, the coefficient statistic, ADFmax, the linear form, the regions except the parabola,
  the envelope, the point-optimal, LM, MZ_alpha, MSB and seasonal statistics; and the few
  laws whose table is not resolved (found only within 1e-7 of zero for a fixed start with c0 = 0 and
  |c g0| >= 750), with the warning `dfdet:parabola`. The old functions remain: the six
  `*_old.m` in `matlab/`, `dfl_det_dist_old`, `dfl_det_quantile_old`, `dfl_engine_dist_old`, `dfl_engine_icdf_old` and
  the `_ext_old` forms in C, `'cdf_old'`, `'pdf_old'`, `'icdf_old'` in `ltratio.m` and in the gateway's `'det'` and
  `'route'` operations.
- **New in the MEX front end and the C API:** `ltratio('clear')`, `ltratio('handed', cas, c, opts)`,
  `dfl_det_par_handed` (the count of values a cached law handed on), the gateway's optional `[vtol phi]`.
- **Tests:** `matlab/par_test.m` (741 checks), `c/dfl_test_par.c` (288 cases), `c/test/par_guard.c` (the hand-over,
  forced), `c/mex/par_mex_check.m` (shipped in the MEX zip with `par_ref.txt`); the suites of the old engines call the
  `_old` functions, with no tolerance changed. A held-out comparison with Julia is in `matlab/validation/held/`.
- **The manual** (`matlab/doc/ltratio_manual.pdf`) describes the new interface: a section on the form along parabolas
  (the formula, the computation, the range, the guard and the check, the MEX route), the functions of before as
  `*_old`, and the timings of the new method.
- **Not done:** GNU Octave untested; the MEX file built and run on Apple silicon only.

### A normal component on the formula along parabolas (December 6, 2026, as in DFLimit.jl)

- **The shift of the argument.** A normal component (`opts.rho ~= 1`, the law of rho tau_c0 + sqrt(1 - rho^2) Z: the
  covariate-augmented t-ratio, the predictive regression) is computed by default (`opts.method = 'auto'`, or `'shift'`
  by name; `DFL_DET_SHIFT`, the router's `DFL_METHOD_SHIFT`) by the formula along parabolas: the parabolic transform of
  rho tau_c0 + sqrt(1 - rho^2) Z is that of tau_c0 at (omega + i (1 - rho^2)/2)/rho^2, up to a real constant, so that the
  value at x is the t-ratio's formula at x/rho with the transform on the horizontal line Im omega = (1 - rho^2)/
  (2 rho^2); on that line the transform is the Poisson average of its values on the real axis, which the law of tau_c0
  tabulates already. Ported from DFLimit.jl (3703a3f) to the C engine (`c/dfl_par.c`, the section "a normal component:
  the shift of the argument"; `c/dfl_par_api.c`, the cache of eight shifted laws beside the cache of laws, behind the
  same lock; `c/dfl_det_ext.c`, the rule) and to the MATLAB programs (`matlab/dfdet_par.m`, `dfdet_par('shift', ...)`;
  `matlab/dfdet_cov.m`, the rule; the cache `'parslaw'`). `ltratio_cdf`, `ltratio_pdf`, `ltratio_icdf` with
  `opts.rho` take the C engine through the router where the MEX folder is ahead on the path, as before.
- **The rule.** `'auto'` takes the shift of the argument wherever the formula covers the law: c from -550 to 12, to 4
  with a fixed start, to -1e-4 with a stationary start; every rho, c0 and start. Outside that range, and with
  `opts.verified = true`, it takes the rule of before (the lines for 0.1 <= rho^2 <= 0.99 with a zero or stationary
  start at c <= 0, the mixture otherwise); `'lines'` and `'mixture'` remain by name, and `'shift'` by name outside the
  range is an error. Where the formula leaves the law's table unresolved the values come from the normal average on the
  old engines with a warning. rho = -1 (the reflection on the old engines) and rho = 0 (the normal law) as before.
- **Accuracy.** Against DFLimit.jl's own values on 30 laws (no deterministic terms to a quadratic trend and breaks, the
  three starts, c from -300 to 11.5, c0 zero and not, rho from -0.95 to 0.999 with |rho| = 0.05; F and f on 14 points
  with x = 0 and +-1e-4, four quantiles; `c/test/shift_ref.txt`): C within 4.5e-12 in F, 1.6e-11 relative in f and
  1.8e-10 relative in the quantiles, the MATLAB programs within 1.0e-11, 4.1e-11 and 1.6e-10 (the largest at a fixed
  start at the limit c = 4; elsewhere about 1e-14). In C the shift agrees with the inversion on two lines to 6e-14 in F
  and 5.4e-11 in f, and with the normal average on the old engines to 1e-9 above the unit root and with a fixed start.
- **Cost.** On one thread (twelve laws of DFLimit.jl's timing, mains power): a first value from empty caches 6 to 40 ms
  in C (Julia 7 to 48 ms) and 49 to 340 ms in the MATLAB programs, a further value 6 microseconds in C (Julia 9) and
  0.15 to 0.9 ms in MATLAB; the inversion on two lines took 58 to 480 ms a value (4 s at rho = 0.999), the normal
  average on the old engines above the unit root about 6 s a value in C (`c/test/par_timing.c`, mode `shift`).
- **The parabola region.** `dfl_det_region` with type 2 (the parabola x sqrt(v) + c0 v, the t-ratio's region), and so
  `dfl_engine_region` where the router takes the general engine, `dfdet_region` and `ltratio_region` with the general
  engine, compute by the formula along parabolas (`dfl_det_dist`, `dfdet_cdf`, with their options and range of c)
  instead of the old engines; the values agree with the old route to 4e-14.
- **Tests.** `c/dfl_test_par.c` reads `c/test/shift_ref.txt` (written by `c/test/shift_ref.jl`) beside
  `c/test/par_ref.txt` and checks the rule, the cache of shifted laws and the region; `c/dfl_test_ext.c` has the group
  `shift` (the shift against the lines and the normal average, the refusals); `matlab/par_test.m` group 15
  (`matlab/validation/shift_ref.txt`, written by `matlab/validation/shift_ref.jl`; the MATLAB programs and the C route),
  `matlab/ext_test.m` (the shift against the lines and the normal average, and against the MEX file).

### Regimes at a cost linear in their number

- **A second transform for volatility and persistence regimes**, ported from DFLimit.jl (branch order-n, `src/DFDet_step.jl`,
  the model `StepModel`) to the C engine (`c/dfl_det_step.c`; the model, `det_step_model`, in `c/dfl_det_path.c` beside
  the volatility model and in its cache), the MEX file and the plain MATLAB programs (`dfdet_step`). The model of 0.5.0
  carries the value of the path at every regime date as a functional, so that one evaluation of the transform costs the
  cube of the number of regimes and its estimate of t_* takes 128 quadrature nodes per regime; at 55 regimes the C engine
  needs a 7000-node eigenvalue problem for it, and the MEX file took at most 64 regimes. The new model has the design's
  own functionals only (three for a linear trend, six for a break in level and slope) and obtains their covariances from
  two sweeps over the regimes: the linear system of the lead paper's section on the joint moment generating function (its
  differential equation), solved backward from r = 1 and forward from r = 0 by the 2 x 2 transfer matrix of each regime,
  with the covariance kernel as the Green's function of the two solutions, and t_* by a scan of D_V from zero. One
  evaluation is linear in the number of regimes (0.65 ms in C and 2.1 ms in MATLAB at 681 regimes with a linear trend),
  and a first p-value with one regime per observation, 681 regimes, takes 0.17 to 0.27 s in C (0.9 to 1.7 s in the MATLAB
  programs), each further one 3 to 8 ms (33 to 80 ms).
- **Chosen automatically; nothing in the interface changes.** The regime calls (`dfl_det_dist`, `dfl_det_quantile`, the
  router's `dfl_engine_dist_ext`, `dfl_engine_icdf_ext`; `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf`, `ltratio_cdf`,
  `ltratio_pdf`, `ltratio_icdf` with `opts.vol`; `ltratio('cdf', ...)` of the MEX folder) take the new model from six
  regimes on (`DFL_STEP_MIN` in `c/dflimit.h`, `ltratio_mex('switch', 'step_min')`, `dfdet_step('min')`; the threshold of
  DFLimit.jl, `STEP_MIN`) and the model of 0.5.0 below, whose values are unchanged bit for bit. Least squares detrending,
  the statistic that detrends first, GLS detrending, a zero and a stationary start, and a c that changes with the regime
  all take either route; the fixed start under regimes is refused as before; the seasonal statistics keep the model of
  0.5.0. The two routes agree to 1e-13 in the distribution function and the density and to 1e-12 in the 5% points at 18
  and 55 regimes (C: 5.5e-14, 3.3e-14 and 5.6e-13), and the C engine agrees with the Julia engine to 7e-14. A regime of
  negligible variance does no harm by the new route (tested down to 1e-14 of its standard deviation); below six regimes,
  where the model of 0.5.0 computes, a ratio of standard deviations beyond about 1e7 gives wrong values without a warning,
  as before. The MEX gateway takes a volatility path of any number of regimes (it took at most 64).
- **`dfl_variance_profile`** (new, `c/dflimit.h`), **`variance_profile(y, D, lags, residuals)`** (new, MATLAB) and
  **`ltratio('profile', y, D, lags, residuals)`** (the MEX folder) estimate the variance path of a series with one regime
  per observation, the rule of `variance_profile` of DFLimit.jl, so that `dfdet_cdf(tau, D, 0, struct('vol',
  variance_profile(y, D, k)))` is the p-value of the t-ratio when the innovation variance changes in an unknown way: the
  limit at the estimated profile of the lead paper's proposition "An estimated variance path". The unit root is imposed,
  in two steps (`residuals = 'null'`, the default): the differences are regressed on the differenced trend functions,
  with the jumps of the trend functions left in, and those residuals on their own `lags` lags; the squared residual of an
  observation that follows a jump is that of the next observation, and the first `lags + 1` take the mean of the first
  that exist. `residuals = 'level'` takes the residuals of the regression with the lagged level instead, which estimate the
  same profile but make the test reject too often; it is there so that the comparison can be reproduced. A residual that is
  zero is refused. In MATLAB the profile is computed by the C engine where the MEX folder is ahead on the path. Reference
  values: the Treasury bill rate of the paper's illustration (`c/test/tb3ms.txt`, `matlab/validation/tb3ms.txt`):
  p-values 0.392, 0.217, 0.021 and 0.019 for the linear trend, the break in level and slope, the break in the slope with
  the statistic that detrends first and with GLS detrending.
- **Tests.** `c/dfl_test_step.c` against `c/test/step_ref.txt` (written by the new `c/test/step_ref.jl` from DFLimit.jl
  with `src/DFDet_step.jl`; the cases of its `test/extensions/order_n.jl` and `profile.jl`): the transform, t_*, the
  distribution functions, densities and 5% points at 18 and 55 regimes, the two routes against each other there (at 55
  regimes the model of 0.5.0 with the thinned Nystrom estimate of t_*, `DET_NYSTROM_M = 5`, as in the Julia test), the
  choice of the model, 240 and 661 regimes of equal variance against the engine without regimes, a path of 400 regimes
  against the same path written with 800, a regime of negligible variance, the checked computation and the router; the
  profile against the Julia values, its p-values and 5% points at the Treasury bill series, its rule and its refusals: 820
  comparisons. `matlab/ext_test.m` checks the MATLAB programs against `matlab/validation/step_ref.txt` (a copy), the two
  routes at 18 regimes, and with the MEX file the C engine on the same lines. `c/build.sh` and the workflow "C engine"
  build and run `dfl_test_step`; the new source file is in the build lists of the workflows and of `c/mex/README.md`.

## 0.5.0 (2026-11-27)

### The general engine and the automatic choice

**The general engine in C.** `c/dfl_det_*.c` is a port of the general engine of DFLimit.jl (`src/DFDet.jl` and
`src/DFDet_paper2.jl`, branch engine-merge): the limiting law of the Dickey-Fuller t-ratio for any piecewise smooth
deterministic design (polynomial trends of any order, breaks in level and slope at several dates, designs given by a
function or by the regressor matrix of a sample, the statistic that detrends first), with a zero, fixed or stationary
start, a local null value and GLS detrending, by the inversion formula on paths around the roots of the joint moment
generating function. The functions are those of the Julia engine: the distribution function, density and quantiles of
the t-ratio and of the coefficient statistic, moments, local power, the linear form U - aV and the law of V, ADFmax, the
power envelope, the regions below a line or a parabola, and the companions of the second paper (the point-optimal
statistic and its envelope for any design, the LM statistic, MZ_alpha, MSB). A design crosses the interface as plain
arrays (`dfl_design`), with constructors for the standard designs; the declarations are in `c/dflimit.h`. The engine is
self-contained like the classical one (no LAPACK: the small eigenvalue problems, solves and null spaces are written out),
multithreaded on the same pool, and keeps its prepared designs and outer paths in caches behind one lock. The stored
outer paths of cases DK, DU, DT at the unit root are compiled in (`c/dfl_det_tables.c`, written by `c/gen_det_tables.jl`).
On one thread a value takes 4 to 17 percent longer than in the Julia engine, on four threads 0.85 to 1.17 times its
time, on ten 0.78 to 1.0 times, and the outer paths are built 1.1 to 2 times faster (twelve designs and starts, warm
calls).

**One interface over the two engines.** `dfl_engine_*` (`c/dfl_det_route.c`, a port of `src/merged.jl`) takes a classical
case or a design and the engine (auto, classical, general); `dfl_autoengine` is the rule of the Julia package, with the
cells where the timings of the two C engines point elsewhere moved (`c/test/engine_table.c`, `c/test/engine_table_c.txt`):
the t-ratio at c0 = 0 beyond c = -20 and with c0 < 0 in cases DT (-30 <= c <= 0) and DU (-10 <= c <= 0) and most
quantiles at c0 = 0 go to the general engine, the moments with c0 != 0, the power envelope and the linear form of case DG
below c = 2 to the classical engine.

**In MATLAB.** The MEX file reaches the general engine through designs: `ltratio('design', ...)` makes one,
`ltratio('cdf', x, D, c, opts)` (and `'pdf'`, `'icdf'`, `'mom'`) takes the router, `ltratio('det', fn, D, ...)` the other
functions; `c/mex/det_check.m` checks a built MEX file.

**MATLAB.** The general engine of DFLimit.jl (`DFLimit.DFDet`: any deterministic terms, polynomial trends of any
order, breaks in level and slope at several known dates, smooth functions of t/n, by the inversion on paths around the
roots of the joint moment generating function) is ported to plain MATLAB: the constructors of the designs
(`dfdet_trend`, `dfdet_perron`, `dfdet_fdesign`, `dfdet_ltrend`, `dfdet_design_from_matrix`, `dfdet_detrend_first`,
`dfdet_determ`), the distribution function, density, quantiles and moments of the t-ratio (`dfdet_cdf`, `dfdet_pdf`,
`dfdet_icdf`, `dfdet_mom`, with a local null value, a zero, fixed or stationary start, GLS detrending and the
statistic that detrends first), the coefficient statistic, the linear form U - aV, the law of V, ADFmax, the envelope,
local power and regions (`dfdet_*`), and the companions `pt_*`, `lm_*`, `mza_*`, `msb_*`; the user-level routines of
the classical programs take `opts.engine` ('auto', the default, by the rule `ltratio_engine` set from the timings of
the two MATLAB engines; 'classical'; 'general') and a design in place of the case. `dfdet_test` checks the port
against 1113 values of the Julia engine (within 1.3e-11 in distribution functions and densities, 2.2e-11 in
quantiles); the values of the classical programs are unchanged where they compute.

**The MATLAB router.** The regions and the linear form with no deterministic terms and a fixed start take the general
engine (the classical programs have the zero start only, and the start was dropped: 0.285 for 0.975), ADFmax with a
fixed start too; `opts.start` or `opts.gls` with a case string, a zero start named with `g0 ~= 0`, `opts.g0` with the
cases of the linear form, the regions and the envelope, and `opts.c0` where there is no local null value are errors
(they were dropped without notice). With the folder of the MEX file ahead of `matlab/` on the path, the user-level
routines hand their calls with a design, or with a case string and `opts.engine`, without options of the MATLAB
engines to the C router (`ltratio_croute`): its rule and both engines in C; before, the classical engine was taken
throughout and the designs went to the general engine in MATLAB (a case string without `opts.engine` keeps the
classical programs, as `ltratio.m` does).
The MEX file's `route` operation has ADFmax, the linear form, the envelope and the regions, and gives the warning
`ltratio:brittle` where it takes the classical engine in a brittle regime.

**The engine chosen automatically for a case string in MATLAB with the MEX file.** With the folder of the MEX file
ahead on the path, a case string without `opts.engine` goes to the C router with `'auto'`, as a design does
(`ltratio_croute`, and `ltratio.m` of the MEX folder for `'cdf'`, `'pdf'`, `'icdf'`, `'mom'`, `'lincdf'` and
`'envelope'`); `opts.engine = 'classical'`, a method named, `verified` and the options of the MATLAB engines keep the
classical programs. Where the C rule takes the general engine for a case string the two engines agree to about 1e-9.
The plain MATLAB programs already chose by `ltratio_engine` with `'auto'` as the default.

**The line integral for the general designs of rank one or two.** `c/dfl_det_line.c` ports `src/DFDet_line.jl` of
DFLimit.jl: for polynomial trends of any order, an intercept with sines and cosines and the statistic that detrends first
for a continuous design with d(0) != 0 (zero or stationary start, least squares detrending) the classical line integral
with P(t) and the two roots from the general engine's transform. `dfl_det_opts.method` (`DFL_DET_AUTO`, the default by
`dfl_det_defaults`; `DFL_DET_LINE`; `DFL_DET_PATHS`) of `dfl_det_dist` and `dfl_det_quantile`; the rule takes the line
integral at c0 = 0 for c >= -20, 2.2 to 3.5 times faster than the paths per value and 1.8 to 2.7 times per quantile; the
router's method 1 and `DFL_METHOD_PATHS` (4) where the general engine computes; `ltratio_mex` and `ltratio` pass it
(`opts.method` `'line'`, `'paths'` with a design). Within 1.8e-12 of the Julia line integral (`c/dfl_test_det`: 5336
comparisons). The MATLAB programs do not have it (their line integral is the slower one there): `dfdet_cdf`, `dfdet_pdf`,
`dfdet_icdf` take `opts.method` `'auto'` or `'paths'` and refuse `'line'` with a pointer to the MEX file.

### Extensions of the limit

**Three extensions of the limit** (November 26, 2026), ported from DFLimit.jl to the C engine (`c/dfl_det_ext.c`; the
volatility transform in `dfl_det_mgf.c`, its paths in `dfl_det_path.c`), the MEX file and the plain MATLAB programs:
volatility and persistence regimes (`volpath`, the option `vol` of `dfl_det_dist`, `dfl_det_quantile`, `dfdet_cdf`,
`dfdet_pdf`, `dfdet_icdf`, `ltratio_cdf`, `ltratio_pdf`, `ltratio_icdf`, with c a vector of one value per regime); a
normal component (the option `rho`: the covariate-augmented t-ratio and the predictive regression, `cadf_c0`,
`predictive_c0`; the inversion on two lines and the normal average); and the first seasonal t-ratio of Hylleberg, Engle,
Granger and Yoo (`dfl_hegy_t3`, `hegy_t3_cdf`, `hegy_t3_pdf`, `hegy_t3_quantile`). The router has `dfl_engine_dist_ext`
and `dfl_engine_icdf_ext`. The outer contour of the general engine is now steepened while either group of roots leaves
its side of the imaginary axis (before: the positive group only), as in DFLimit.jl; the volatility transform needs it, and
for the engine's designs nothing changes (the existing tests give identical results). Calls without the new options are
unchanged. Tests: `c/dfl_test_ext.c` and `matlab/ext_test.m` against the reference values of the Julia engine
(`c/test/ext_ref.txt`, `matlab/validation/ext_ref.txt`) and the limiting cases. The second seasonal t-ratio and the F
statistic are not part of 0.5.0 (their lines left the reference files).

**The regimes with GLS detrending, with the statistic that detrends first and with a stationary start** (November 28,
2026), as in DFLimit.jl (`src/DFDet_vol.jl`): the option `vol` now goes with GLS detrending (`gls = cbar`), with the
statistic that detrends first (a design from `dfdet_detrend_first`) and with a stationary start, that of the first regime
(J(0) ~ N(0, omega_1^2/(-2 c_1)), which needs c < 0 on the first regime), in the C engine, the MEX file and the plain
MATLAB programs, where it was the zero start with least squares detrending in the one-step regression; the case strings
SU, ST and DG take `vol` with their start and detrending. GLS detrending and detrending first change the matrices of the
numerator and the denominator alone, on the design refined at the regime boundaries; the stationary start makes J(0)
one more functional, whose covariance with the others follows from their mean under the tilted process started at one,
as in the engine, and adds its term to the covariance kernel of the estimate of t_* (with GLS detrending that estimate
takes the quadratic form itself). In MATLAB the model, the tilt and the checks are in `dfdet_vol` (`'model'` takes
the start, the detrending and the variance of a normal start), the start vector in `dfdet_sigma`, the estimate of t_*
in `dfdet_tstar`. A fixed start (g0 ~= 0) with more than one regime is refused, with the message of DFLimit.jl: the
engine's paths of a fixed start are laid for a constant variance and persistence, and under regimes they fail or lose
accuracy for starts of moderate size (the Julia package computes its transform, `DFDet.vol_qf`, and not its
distribution; the ports have neither). The seasonal statistic keeps the zero start and least squares. The values of the
regimes that were computed before are unchanged. Tests: the reference files have the transform, its roots and t_*,
the distribution functions, densities and quantiles of ten variants, the case strings with `vol`, the warning on the
vertical line with GLS detrending at cbar = -2 and five new argument errors (two that asserted the lifted refusals are
gone); `matlab/ext_test.m` checks them, the three variants with a dummy regime boundary against the engine itself, and
the refusal of the fixed start.

**The outer contour under regimes starts at 70 degrees** (November 28, 2026), as in DFLimit.jl (`VOL_PHI`, `VOL_HFAC`,
`start_phi` and `vol_hfac` of `src/DFDet_vol.jl`), in the C engine, the MEX file and the plain MATLAB programs. Under
regimes a root of the transform can come close to the imaginary axis far out on the engine's 45-degree hyperbola (an
early regime of high variance with a break in the deterministic terms or a persistence that changes); its part of the
outer integrand is then not damped and turns faster than the outer step resolves. The default rule of one evaluation
lost the same amount at every x, more than 1e-5 in 17 of 1456 cases (3.8e-4 at most), and in the far upper tail the
distribution function refused the value with its range error. The hyperbola of the volatility model now starts at 70
degrees, from where it is steepened as before, with a thin outer step (the rules `thin` and `outer`) of twice its own
(`DET_VOL_PHI`, `DET_VOL_HFAC`, `det_vol_hfac` in `c/dfl_det_int.h`, used by `cpath` and `rule_path_x`; `dfdet_vol`
`'startphi'` and `'hfac'`, used by `dfdet_cpath` and `dfdet_ext`); an angle or a step factor given by the caller is
taken as given, and the seasonal statistic under regimes takes the new contour too. The largest error on those cases is
1.7e-8, on 195 nodes on average against 140; in C one value takes 1.3 to 1.6 times as long (195 nodes against 134 to
155 on the cases timed; 1.2 to 1.4 times in Julia), and the times of the README are measured again. The values under
regimes move by the error they had: up to 4e-10 in F, 1.2e-8 in f and 5e-10 in the quantiles on the cases of the
reference files, which are written anew. The engine's own designs keep their contour, bit for bit. Tests:
`c/dfl_test_ext.c` and `matlab/ext_test.m` check the four cases of DFLimit.jl in which the thin step on the 45-degree
hyperbola failed (the default distribution function against the checked computation from x = -4 to 5, nondecreasing,
at one at x = 5, the density not negative, no range error; `ext_test` against the MEX file too) and the angles of a
regime path (70 degrees) and of an engine path (45 degrees).

### Repairs

Four errors are repaired first, in the C engine (and with it the MEX file and the R and Python packages) and in the MATLAB
programs, as in DFLimit.jl 0.5.0 (the next four entries; outside the regions they name the values are unchanged), then
the later repairs.

**Large x above the unit root.** In the bulk of the distribution at c = 7 and beyond (x in the hundreds) the inner
integrals of the line integral need a Gauss-Legendre rule whose node count grows like x^2. Beyond 4096 nodes the C
engine used a rule that it does not hold and crashed: in case DT at c = 7, x = 751 a segmentation fault after 20
seconds, which ends MATLAB with the MEX file, and R or Python with their packages. The MATLAB programs built every rule
by Golub-Welsch, with its full matrix, and passed 2 GB at the same point. The MATLAB programs now compute rules above
1024 nodes by Newton's method, as the C engine does, and both refuse a rule above 4096 nodes before anything is
evaluated: the automatic method takes the conditional integral at such a point (0.990823749760806 at the point above,
in 0.2 seconds with the C engine).

**A negative local null value near zero.** With c0 < 0 close to zero and x > 0, in every case and with every start, a
root of X(v) = c0 v^2 + x v + 1/2 lies far out, near x/|c0|, and the paths of the line integral's inner integrals grow
like (x/c0)^2; the C engine stored every node, and a call took more than 2 GB within two seconds (case SK at c = c0 =
-1e-3, x = 0.05 and at c = c0 = -1e-2, x = 1; the same in the MATLAB programs). The C engine now sums the paths as it
builds them, and both refuse a path of more than two million nodes before it is evaluated. The automatic method takes
the conditional integral at such a point, with its checks, and warns where such a value is flagged (`dfl_warning`; the
warning `ltratio:bound` in MATLAB); with the line integral requested, and in case DG, which has the line integral only,
an error names the arguments (the return code 10 + the bound in C, the identifier `ltratio:bound` in MATLAB). Below the
bound the footprint of such a point fell from 1 GB to 5 MB (case SK, c = c0 = -0.1, x = 1.5).

**A piece of the path that climbed.** Where the exponent of the line integral's integrand rises into a segment at one
of its ends, the piece of steepest descent from that end could climb by many orders of magnitude and cancel against the
next piece. With a fixed start (the line integral of the C engine: case DK by default, cases DU, DT with the line
integral requested) and c0 of -0.01 or -0.001 at x > 0 and c >= 0, the values were wrong, from errors of 1e-7 and
2.4e-3 that look plausible to 6e74: in case DK at c = 0, c0 = -0.01, g0 = 1, x = 1.5 the engine returned 6.03e74 for
0.960992, at c = 2 0.08440 for 0.08676. The same fault gave -3.5e86 and 1.2e8 for 0.48 with c0 = 1 at c = -20 in cases
DU, DT with the line integral requested, and, with a zero start, 1.1e13 (the MATLAB programs 1.7e13) for 0.68267 in
case DK at c = 0, c0 = -1e-4, x = 0. Such a piece is now cut back where it climbs above the larger end of the segment.

Of 6945 values of the C engine across its functions (the six cases and DG, the three starts, c from -50 to 10, c0 of
both signs, the three methods with and without `verified`, quantiles, moments, the coefficient statistic, ADFmax, the
regions, the linear form and the power envelope) 6932 are unchanged bit for bit; the others are four of the wrong values
above, seven that move by at most 3e-13 where the descent piece is now cut back, and two in case DK at c = 5,
c0 = -0.1, x = 14.17, whose paths now exceed the bound and which the conditional integral gives within 3e-15 of
before. At the repaired points the C engine agrees with DFLimit.jl 0.5.0 within 1e-13. Of 1398 values of the MATLAB
programs across the same functions all are unchanged bit for bit, and `ltratio_test` passes, also on the MEX file. At
the flagged points near c0 = 0 the conditional integral of the MATLAB programs differs from that of the C engine by up
to 4e-9 (the density of case SK at c = c0 = -1e-3, x = 0.05, which is off by 1.2e-3 in both). The C test program
`dfl_test_bounds` checks the repaired points. The MEX file gives the warning of `dfl_warning` and passes the refusals
of the line integral to the MATLAB programs as `dfx:bound:rule` and `dfx:bound:path`, so that `ltratio_dist` routes
them as it does those of the MATLAB engine.

**The linear form for small |a|.** `ltratio_lincdf` (`dfl_lincdf`) inverted the characteristic function of U - aV by
the formula of Gil-Pelaez on a grid that ends at u = 4000. At a = 0 (the law of U, whose density is infinite at the edge
b = -1/2 of its support) the transform decays only like u^(-1/2), and the values were off by up to 7e-2 within 1e-3 of
the edge, 1e-2 within 1e-2 of it and 1e-4 in the bulk, in cases DK and DG alike, as low as -1.5e-2 below the support
(where the value is 0) and above 1 by up to 5e-5 (2380 of 12541 values of a map over a, b and c lay outside [0, 1]).
The error stays at that size for |a| up to about 3e-3, falls to 1e-3 in case DK (4e-5 in case DG) at |a| = 0.3 and to
3e-8 at |a| = 1, and is larger where U and V are concentrated (1.3e-3 at c = -50 for small |a|; at c = -200 and -500
even for |a| of 3 to 10) and where U - aV is wide (up to 1.2e-2 in case DK at c = 5). P(V <= b) (a = NaN) was off by
8e-8 at c = -50, 4e-2 at c = -200, 8e-2 at c = -500 and 1.2e-5 at c = 5. The C engine and the MATLAB programs agreed
with DFLimit.jl to 1e-14 in these errors. Where the transform has not fallen below 5e-9 on the last 101 points of the
grid, or c > 0, the value now comes from a conditional integral: in case DK that of the region {U <= aV + b}
(`dfl_region`, `tr_region`), in case DG the conditional integral given R = U + 1/2, whose law is a gamma law of shape 1/2
under every tilt in V (`lc_x` in `c/dfl_gilpelaez.c`, `tr_lincond`), with outer panels that are halved where 24 and 12
Gauss-Legendre points disagree: to about 1e-10, within [0, 1] and 0 below the support (against the closed form at a = 0
within 3e-15, against a converged inversion within 3e-13). P(V <= b) takes a longer grid for c <= -50 and a finer one
for c > 2 (`dfl_vgrid`). `power_envelope` near c = 0, where its weight a is small, takes the conditional integral with
a bisection in x = b + 1/2 (in case DG it fell below alpha there; now alpha + O(c^2), 0.0500000034 at c = -1e-3; at
c = -1 0.0531924225 for 0.0531924279). `ltratio_lincdf` requires c >= -550, case DG c up to about 3.5 at cbar = -13.5
(less for cbar nearer 0) and a = NaN c up to about 7, with an error beyond; b = -Inf, Inf give 0, 1 in the MATLAB
programs too. `ltratio_region` with v0 > 0 changes with P(V < v0) at c <= -50 and c > 2. In the C engine and the
MATLAB programs the values agree with DFLimit.jl within 6e-14 (`dfl_test_app`, which now includes such points, and the
MATLAB programs on the same points within 2e-14). Of 6849 values of the C engine across its functions 6764 are
unchanged bit for bit; the 85 others are values of the linear form and of the envelope, of which 84 are closer to a
reference (the closed form at a = 0, an inversion on 1.2e6 nodes up to u = 1e5 elsewhere) than before, within 3e-13
of it, and one, 1 - 2.2e-14 before, moves by 1.5e-14. The MATLAB programs other than these four are not touched, and
`ltratio_test` (now 268 checks) passes, also on the MEX file.

**Repairs of the general engine (November 2026), in C and in MATLAB, as in DFLimit.jl 6e3109e to f824375.** The LM
statistic's edge t_* of its transform is estimated from the quadratic form of its own denominator (the estimate of the
orthogonal projection was up to 2.3 times too large, and above the unit root the LM functions failed, Perron's model A at
c = 3 to 5); above the unit root the LM statistic takes the path of its denominator alone, a hyperbola, in place of the
vertical line of the t-ratio (P(V <= y) was off by 6e-3 at c = 5 with a linear trend), and it refuses c > 10, where the
contours disagree. The point-optimal statistic refuses where the grid of its inversion does not resolve the transform
(far above the unit root: with a linear trend and cbar = -13.5 from c = 3.7, where the distribution function had come out
between -0.1 and 3.4 at c = 5; the error names the grid size that serves) and at |q| beyond 0.15/h (1000 with the default
grid); 0, 1 and NaN at -Inf, Inf and NaN. The U-shapes of the zero and the stationary start stop with an error beyond 1e6
nodes, as those of the fixed start did (the design (1 + r, 1{r < 0.4}), whose positive root runs off on the vertical
line, took gigabytes within seconds; it is now refused at every c). The refusal comes before any U-shape is built: the
outer path carries the roots at its nodes, and the count is checked at every node where the transform is not negligible
before the outer sum (`ushape_guard`, as in DFLimit.jl), so that such a design fails within 0.1 s and a few MB in C, where
the guard in the U-shapes refused after 1.4 s and 1.2 GB, and in MATLAB within the 0.8 s its outer path takes, where it
refused after 11 s. The checked computation (`verified`) falls back to the
variant at the default angle after any error of the steeper variant, except an exhausted memory. Values at c <= 0
unchanged (bit for bit in the reference values of both tests).

**The general engine above the unit root** (C and MATLAB alike, the repairs of DFLimit.jl). The coefficient statistic
far above the unit root was silently wrong: the panels of the paths around the roots merged every point within 1e-12
max(B - A, 1) of an end with it (`graded_panels` in `c/dfl_det_inner.c` and `matlab/dfdet_contour.m`), and from c = 16
on the segment around the positive root, which lies within about 2c e^{-2c} of the branch point -t/c0 of the coefficient
statistic, got no panel at all: off by up to 0.2 without a warning (case DK at c = 20: 0.312770633 in C and 0.312770632
in MATLAB for the 30% point, `dfdet_coef_cdf` and the router with `engine` general; the default route takes the
classical engine there). The tolerance is now relative to the length of the interval. The (1,1) entry of the matrix of
the transform (`buildM` in `c/dfl_det_mgf.c`, `matlab/dfdet_mgf.m`, `dfdet_logmgf.m`, `dfdet_dval.m`) carried an
absolute rounding error of 1e-16, of the size of the entry far above the unit root wherever the transform is evaluated
at s != 0: the moments of the general engine were off by 6e-4 relative at c = 15 and 0.95 at c = 20, and the inversion
of Gil-Pelaez worse; it is now m011 plus the product term. The moments with c0 != 0 continued the logarithm of the
determinant alone around their circles, whose phase at the real point is -Im theta where -s - c0 r > c^2/2, and refused
on every circle at c = 0 with c0 < 0 (`dfl_det_moments`, `dfdet_mom`; through the router the moments of case DT at c =
0, c0 = -2): now the logarithm of e^{c + theta} det(...). The density of the coefficient statistic with a fixed start
above the unit root was off without a warning (by up to 0.12 at c from 1 to 5, case DU at c = 5, g0 = 0.5, at the 90%
point; 5.9e-5 in case DU at c = 2, g0 = 1): the objective that places the path G+ around the positive roots (`place` in
`c/dfl_det_inner.c` and `matlab/dfdet_contour.m`) did not see the branch point -Re(t)/c0 of the v-kernels, where the
kernel of the density has a double pole; it is now a focus of its grading cost (above the unit root with c0 > 0 only;
elsewhere unchanged). `dfl_det_coef_cdf_gp` refuses where its grid does not resolve the transform (d/h below 3.3, d the
distance of the nearest singularity of the transform from the real line, h the step of the grid at the origin; it was
off by 1.1e-2 at c = 12 and by 15 at c = 20 for the 30% point of case DK), with an error that names the N that serves.
And every function of the general engine refuses above c = 16 with deterministic terms (10 with them and a fixed start)
and above c = 20 without them (`DFL_DET_CMAX`, `DFL_DET_CMAX_FIXED`, `DFL_DET_CMAX0`, `dfl_det_cmax`; `dfdet_cmax` in
MATLAB), where one root of the transform is of the order 2c e^{-2c} and the others are lost in double precision (the
paths of case DU failed from c = 17, of case DT from c = 18), with an error that names the statistic, c and the bound;
the rules (`dfl_autoengine`, `ltratio_engine`) take the classical engine there.

**The upper tail above the unit root, and the final check of a distribution function** (C and MATLAB alike, the
changes of DFLimit.jl). Above the unit root the t-ratio with c0 != c has its upper tail at x of the order
(c - c0) e^c/(2c), and the automatic method returned values outside [0, 1] there without a warning (case DK at c = 10,
c0 = 2: 0.8415 for 0.7436 at x = 1e4 and -1.3674 for 0.9993 at x = 3e4; at c = 10, c0 = 9 1.0479 for 0.9936 at x = 3e3;
also with `verified` and the classical engine forced). Beyond x ~ 700 the line integral's inner rule needs more than
`DFL_RULEMAX` nodes, the point goes to the conditional integral with its checks (`route_double` in `c/dfl_api.c` and
`matlab/ltratio_dist.m`), and where that flagged the point its one evaluation was returned, which in case DK is off by up
to 14. In case DK the flag is a false alarm (the checked value within 1.3e-8 of an independent computation, the law of V
given J(1) by Girsanov's theorem, up to c = 14): case DK now takes the checked value whatever its flag (cases DU, DT
unchanged). Far above the unit root (c > 4) the three cases take the conditional integral at x > 300 too, and case DK with
c0 > c at x < -20 (`far_tail`, before the rule's representations): the line integral's cost grows like x^4 at large x (in
cases DU, DT at c = 16, c0 = 0 it exhausted more than 8 GB at the median in the Julia engine; here the size of its outer
rule overflowed an int), and in case DK with c0 > c it was off by up to 1.5e-3 in the lower tail (a negative value at
c = 7, c0 = 9, x = -627); the values of cases DU, DT there are within 1e-14 of the general engine up to c = 13 and within
5e-7 of the large-c law at c = 13 and 14. Above c = 14 these points are refused in the three cases with an error that
names the statistic, c, c0, x and the region computed (`DFL_FAR_CMAX`; `ltratio:args` in MATLAB; before anything is
computed, with `verified` too): the conditional integral of case DK is off by up to 7.7e-5 at c = 16 and 5.5e-3 at c = 18,
one path of case DT gives 1e44 and more at c = 16. With `verified` these points no longer fall back to the line
integral. The general engine cut its vertical line to the oscillation as if c0 were 0
(`line_refine` in `c/dfl_det_path.c` and `matlab/dfdet_contour.m`): it was off by 1.1e-3 at c = 10, c0 = 9, x = 1000 and
gave 1.0000000112 at x = 1e4; for c0 > 0 the line is now cut to the larger of the rates with and without c0
(`det_line_refined` takes the values c0; `dfdet_contour('refine', CP, xs, amax, c0s)`; with c0 < 0 the rate is below
that of c0 = 0 and the cut is unchanged). Every distribution function of both engines ends with
a check of its values: below -1e-8 or above 1 + 1e-8 an error that names the call (`dfl_cdf_range_check` in `dfl_dist`,
`dfl_det_dist` and `dfl_det_coef`; `ltratio_rangecheck` in `ltratio_cdf`, `coef_cdf`, `dfdet_cdf` and `dfdet_coef_cdf`,
the error `ltratio:range`). Tests: `c/dfl_test_bounds.c` (part 4) and section 13 of `matlab/ltratio_test.m`.

**Non-finite arguments (C and MATLAB, as in DFLimit.jl).** Every public function of the general engine and of the router
gives at +-Inf and NaN in each argument either the limit or an error that names the argument. `dfl_det_coef_cdf_gp` did not
return at y = +-Inf (the full sum on all threads; now 1 and 0 without the sum, NaN at NaN); the searches from a start
value of +-Inf (`dfl_det_quantile`, `dfl_det_coef_quantile`, `dfl_det_lin_quantile`, `dfl_det_adfmax_quantile`,
`dfl_det_mza_quantile`) did not return or returned +-Inf, and a tolerance of +Inf stopped them after one step (now
errors; NaN keeps the default); the point-optimal statistic at c = +-Inf or cbar = -Inf and with umax = +Inf, and
`dfl_det_coef_cdf_gp` with umax = +Inf, did not return (now errors); the linear form at a = +-Inf gave NaN, through the
router's classical code 0, also at cbar = +-Inf in case DG (now errors; a = NaN is the law of V as before); the region
below a line gave NaN at a = +-Inf and the law of V at a = NaN, through the classical code 0 at b = Inf and at a = +-Inf
(now an error for the slope, and 1, 0, NaN at b = Inf, -Inf, NaN); the envelopes failed at c = -Inf (now 1, the limit);
GLS detrending at cbar = -Inf and MSB at a non-finite c gave errors that named another quantity (now named). The
sizes of the general engine are bounded: the outer hyperbola refuses more than 1e5 nodes (a factor hfac of its step far
below one, or not positive; in C the count overflowed an int) and the moments a grid of more than 1e6 points (c beyond
2.5e4). `dfl_det_local_power` checks its own level and c0, and the router's message of the level is that of the general
engine, "the level must lie in (0, 1)".

**Defects of the C interface (the R and Python wrappers).** `dfl_warning()` and `dfl_det_warning()` are cleared at the
start of every `dfl_engine_*` function and of `dfl_design_from_matrix` (a warning of an earlier call was read again), and
the new public functions `dfl_warning_clear()` and `dfl_det_warning_clear()` clear each; the router's quantile search
kept its hold on the general engine's warnings when it refused p outside (0, 1), after which that thread's warnings were
never cleared again (every return releases it now). ADFmax with a fixed start through the router computed the zero start of the classical ADFmax:
it takes the general engine; ADFmax with GLS detrending or c0 != 0 (dropped without notice) and a case code with gls
other than NaN are refused. The quantile functions of the general engine (`dfl_det_lin_quantile`,
`dfl_det_adfmax_quantile`, `dfl_det_pt_quantile`) and the levels of the power functions refuse p outside (0, 1) instead
of growing the bracket (`dfl_det_lin_quantile` at p = 1.5 had exhausted the memory). The law of V is 0 at b <= 0, the
envelopes of the general engine are NaN at c = NaN, as the classical envelope, and MSB is NaN at NaN.

**No NaN, hang or silently wrong value at a finite point** (November 26, 2026, as DFLimit.jl). Four causes. (1) Where
0.001 |x| 4^m fell a few ulps short of 1/2, the geometric partitions of the C engine's fixed node layouts left a last
panel a few ulps long whose nodes lay on the support edge of the kernel, X^{-1/2} = Inf times a vanishing weight: F and
f were NaN at the one to four ulps above x = -500/4^k in every case at every c <= 0 (x = -7.8124999999999991 in case DK
at c = 0 among them); now no panel ends within 1e-9 of the end of its partition (`dfl_nosliver`, in the layouts, the
rays, the edge segments and the smooth parts; the same in `dfx_core.m`). (2) For 0 < |x| below about 1e-162 the
Gaussian factor of the ray of the distribution function, e^{-|t| r^2/q^2}, underflowed to 0/0: F was NaN in the C engine
and in `dfx_core.m` (cases DK, DU, DT, ...); now in (r/q)^2. (3) Far in the tails the C engine's fixed layouts lost
accuracy (case DK at c = 0: F = 1 + 1.3e-6 at x = 31.25 and 1 + 2.1e-3 at 125, refused by the range check, F = -2.5e-3
at x = -500; at c = -480 F = -2.9e-7 at x = -100; case DU at c = -10 F = 4.9e-7 at x = -250, returned): they now serve
-50 <= x <= 15 (`DFL_BATCH_QMIN`, `DFL_BATCH_QMAX`), the adaptive rules beyond (the MATLAB programs have no fixed layouts).
(4) The general engine's paths at a tiny x < 0, whose parabola has its root at -1/(2x): the asymptotic series of the
incomplete Gaussian integrals never ended beyond |z| ~ 1e102 in C (the call hung: Perron's model C at c = -5,
x = -1e-200; case DU at c = 1, x = -1e-100 by the paths), now with `<=` in its tests (also in the classical engine's copy,
`dfl_gen.c`, and in `tr_contour.m`), and the density was NaN where an end's exponential underflowed (0 times Inf; in C and
in `dfdet_contour.m`), now such an end contributes nothing but its flag. Elsewhere the values are unchanged (the existing
tests pass unchanged). Tests: section 5 of `c/dfl_test_bounds.c`, section 14 of `ltratio_test`, and the checks of the
paths at a tiny x in `dfdet_test`.

**The LM statistic only for a design whose span contains the constant** (November 26, 2026, as DFLimit.jl). `lm_cdf`,
`lm_quantile`, `lm_power` (`dfl_det_lm_cdf`, `dfl_det_lm_quantile`, `dfl_det_lm_power` in C) computed the limit
-1/(2 sqrt V) for any design with a linear trend in its span; that limit holds only when the span also contains the
constant (the LM regression estimates the level from the first observation). They now refuse such a design with an error
(r alone, r and e^r, a level dummy with r gave the limit of the linear trend): the span is decided on the values of the
piecewise polynomial design at Chebyshev points of each piece, by a least-squares fit of the constant (`det_span_has_constant`
in C, a subfunction of `dfdet_lmpath` in MATLAB; exactly for polynomial trends, breaks and dummies, to 1e-6 for the
interpolants of a function design and a design from a matrix). Tests: the group `lmspan` of `c/dfl_test_det.c` and the
checks "LM refused" and "LM accepts" of `dfdet_test`.

**`verified = true` with c0 > 0 far from the unit root** (November 26, 2026, as DFLimit.jl). The checked computation took
the conditional integral for a zero start with c0 != 0 down to c = -100 inclusive; with c0 > 0 far from the unit root
that integral with its checks was off by 2.4e-6 to 1e-5 in cases DU, DT (in DFLimit.jl), its agreement rule flagged
most such points but not all, and at c = -100, c0 = 3 the checked value was off by 2.05e-8 in case DU at the 99% point
in C (2.1e-8 in DU and 4.2e-8 in DT in DFLimit.jl), where the line integral agrees with the general engine to 3e-12.
Below c = -20 a zero start with c0 > 0 now takes the line integral with `verified = true` as well, without the
recomputation of the tails (`dfl_autodouble`, `DFL_DOUBLE_C0POS_CMAX`; `ltratio_method`; the default took the line
integral there already; method 2 or `'double'` still forces the conditional integral). `dfl_automethod_verified` is the
rule of the checked computation. Tests: the last section of `c/dfl_test_dbl.c`, section 12 of `ltratio_test`.

**The general engine with c0 > 0 on the vertical line** (C, the MEX file): where the outer contour of the paths is the
vertical line (above the unit root, beyond the hyperbolas) the paths do not resolve the two roots of the parabola of a
point x < 0, and one evaluation was off by up to 1e-3 in the lower tail, below zero (refused by the range check) or NaN,
with the line's warning (an intercept with a sine and a cosine at c = 5, c0 = 2: F(-26.7) = 1.3e-3 for 6.9e-14). Method
auto now takes the line integral at these points where it covers the design (`det_line_vline`; the points x >= 0 and the
quantiles keep the paths, where the line integral grows slow far out); the MATLAB programs, which have no line integral
for general designs, keep the warning.

**A warning far above the unit root.** For c > 5.5 the inversion on paths by one evaluation was off by more than 1e-5 in
the upper tail for designs beyond the classical cases and for a fixed start with deterministic terms (Perron's model C at
c = 7 by 1.5e-5 in F, at c = 8 by 6.3e-5; a linear trend with a fixed start at c = 7 by 8.7e-5), without a warning. The
general engine now warns there where the paths compute (C `dfl_det_warning`, `far_above_warn` of `c/dfl_det_api.c`;
MATLAB `dfdet:brittle`, `dfdet_farwarn`); `verified` checks the values.

**The general engine's line integral far above the unit root at large x** (C, the MEX file; November 27, 2026). With
engine general, case DU at c = 10 at the mean of the law (x = 7860) did not return (five minutes on one point): the outer
panels of the line integral follow the phase of the saddle factor of its inner integrals, which grows like x^2, and
their 67680 nodes went to the provider's memo of the general engine's transform in one call, with 65536 slots; the memo's
search then never ended. The memo now fills at most half its slots, and the classical integrator checks the bound of its
inner rules on the coarse points of its outer panels first where the model is a provider (`EARLY_MARGIN`, as
`early_bound` of DFLimit.jl), so that the paths compute such points without the transform at all the outer nodes: 2 s at
that point (the paths alone 2.1 s, the classical engine 0.1 s; one value). Test: `selftest_far_line` in
`c/dfl_test_det.c` (the value against the classical engine and the paths within a time limit; a memo given more points
than its slots). The MATLAB general engine (paths only) takes 27 s there and agrees with the classical programs to 1e-16.

**The methods `'lines'` and `'mixture'` without a normal component** (rho = 1) are refused by the general engine's
distribution function, density and quantiles (`dfl_det_dist`, `dfl_det_quantile`; `dfdet_cdf`, `dfdet_pdf`,
`dfdet_icdf`) with the message of DFLimit.jl for a method other than `'auto'`, `'line'` and `'paths'` ("method must be
'auto', 'line' (the line integral with the explicit kernel) or 'paths' (the inversion on paths around the roots)"),
as DFLimit.jl refuses them; before, the C engine named them the methods of a normal component. Tests: the group `errors`
of `c/dfl_test_ext.c` and of `ext_test`. The local build of the MEX file in `c/mex/README.md` lists `dfl_det_ext`.

**The quantile searches.** A Newton step below half an ulp that landed on the end of the bracket sent the search into
bisection (30 evaluations instead of 5); the bracket is closed now (`dfl_icdf`, the router, `newton_safe`, LTRATIO_NEWTON,
ADFMAX_ICDF, DFDET_NEWTON).

### Rules, timings and documentation

**The devices of Bao and Kan** (C, the MEX file and MATLAB alike, a port of the module DFKan of DFLimit.jl at c9fecd6):
the numerical devices of Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and Moments of the Least Squares
Estimator in First-Order Autoregressions: O(1) Algorithms", for the limits of these programs (`c/dfl_kan.c` with the
transform written once for numbers and jets in `c/dfl_kan_logcf.inc` and `c/dfl_kan_jet.inc`, `c/dfl_det_kan.c`;
`matlab/kan_core.m`, `matlab/dfdet_kan.m`, `matlab/kan_route.m`). The joint characteristic function of the limit pair of
the six classical cases in closed forms free of cancellation on both sides of the unit root, with the branch of the
square root fixed at each point, in Taylor-mode arithmetic (jets); a statistic that rejects on a half-plane by one
inversion along a ray, adaptive quadrature over decades (the algorithm of QuadGK.jl, so that the values are those of the
Julia package to rounding) with the tail beyond S = 400/|w| completed by repeated integration by parts from a jet of order
eight; the moments from one jet per node. By default, with the rules and constants of `merged.jl`:

- the coefficient statistic (`coef_cdf`, `coef_icdf`, the new `coef_pdf` and `coef_mom`; `dfl_engine_coef`,
  `dfl_engine_coef_icdf`, the new `dfl_engine_coef_pdf`, `dfl_engine_coef_mom`) in the cases DK, DU, DT (zero or fixed
  start) and SK, SU, ST up to c = 20;
- the linear form (`ltratio_lincdf`, `dfl_engine_lincdf`) in case DK for a != 0 and -100 <= c <= 4, and the six classical
  cases through their designs (fixed and stationary starts included) for -100 <= c <= 2 (`dfl_engine_lincdf_x` takes a
  design);
- the power envelope (`power_envelope`, `dfl_engine_envelope`) in case DK for c <= -1e-4, the critical value by regula
  falsi to 1e-12;
- the moments of the t-ratio (`ltratio_mom`, `dfl_engine_mom`) from jets in the six cases up to c = 20 (and p = 31), any
  c0 and fixed start;
- the general engine's point-optimal statistic (`pt_cdf`, `pt_pdf`, `pt_quantile`, `pt_power`, `pt_envelope`;
  `dfl_det_pt*`) up to c = 4 and `dfl_det_coef_cdf_gp` (zero or stationary start) up to c = 5, with the branch of the
  square root of the determinant from the pivots of the precision matrix at each point (`det_detlog_piv`,
  `dfdet_kan`); the quantile searches keep the transform values along the ray.

The options: `method` (`'auto'`; `'inversion'`, `'jets'` for the moments, which forces them; `'engine'`, the computation of
before, which reproduces those values; `'grid'` for the point-optimal functions and `coef_cdf_gp`; in C the codes
`DFL_METHOD_INVERSION`, `DFL_METHOD_ENGINE`, `DFL_METHOD_GRID` of `dfl_inv_opts` and the `*_x` functions), `tol` (1e-12;
1e-10 relative for the moments), `verified` (recomputes by the engines the values whose estimate exceeds the tolerance)
and the error estimates (a second output in MATLAB and the MEX file, `errest` in C); a warning (`ltratio:inversion` in
MATLAB, `dfl_det_warning` in C) names the values whose estimate exceeds the tolerance. Within 6e-15 of DFLimit.jl in C
and MATLAB (`c/dfl_test_kan`, `matlab/kan_test`, 2812 and 2526 checks against `c/test/kan_ref.txt`, written by
`c/test/kan_ref.jl`). Against `method = engine` the values move as in the Julia package (the coefficient statistic by up
to 5.5e-13 in the cases timed, the quantiles of before stopped at a width of 1e-9, the envelope's bisection to 1e-9 by up to
3.3e-10; with a fixed start above the unit root the engines' moments were off, by 0.39 relative at c = 2, c0 = -2, g0 = 1
in case DK). Warm time per value in C, single inversion against `method = engine`: the coefficient statistic 0.005 to
0.18, its quantiles 0.02, its density 0.03 (at the chi-square point y = -c0, where the transform decays like a power, 57
times slower, about 0.9 s a value, as in the Julia package, with a warning), the linear form 0.07 to 0.24, the envelope
0.13 to 0.16, the moments 0.013 to 0.23, the point-optimal statistic 0.08 to 0.15 (quantiles 0.3 to 0.4, envelope 0.2),
`coef_cdf_gp` 0.05 to 0.1. In the MATLAB programs (warm, minima of three calls, against `opts.method = 'engine'` or
`'grid'`): the coefficient statistic 0.02 to 0.10, its quantiles 0.013, its density 0.07, the linear form 0.5 to 1.05 (the
engines' closed forms are as fast in case DK at c = 0), the envelope 0.31, the moments 0.08 to 1.08 (case DK at c = 0, where
the classical circles are cheap), the point-optimal statistic 0.02 to 0.06 (quantiles 0.21, envelope 0.13; the grid with
its cache cleared).

**The branches at each point.** The classical engines' P(t), M_0(t) and the labels of the roots (`dfl_tparts`,
`dfx_core('tparts')`) and the argument of log P(t) in the provider of the general engine's line integral
(`c/dfl_det_line.c`) are fixed at each point, after Bao and Kan, in place of their continuation along the grids (removed:
`line_continue`). The engines' values move by at most 4.2e-13 (the contour integral of case DT with g0 = 2 at c = -20;
elsewhere below 1e-13) at the same cost (warm time new/old: median 0.95; in MATLAB the line and contour integrals within
7.7e-13 at 0.97 to 1.05 of the time). `c/test/prim_ref.txt` regenerated: its
continuation on a coarse grid of 13 points was on the wrong branch at its last point (t = 1 + 201.7i at c = -5, the sign of
P).

**The fixed node layouts of the C line integral.** `c/dfl_batch.c` ports the batched evaluation of the Julia engine
(`DFExact.jl`): for c <= 0, c0 = 0 and |x| above about 0.034 the inner integrals of the line integral are sums over nodes
that do not depend on t, on geometric panels (the chi-square kernel of case DK and case DG at tau = 1, the K_0 kernel's
density at any tau and its distribution function at tau = 1). The option `batched` of `dfl_single_opts`, which was set and
never read, now chooses them (true by default). The classical tests pass unchanged with and without them; against the
adaptive rules they agree to 3.7e-13 for c > -20 and 3.2e-12 for -480 <= c <= -20 (as in the Julia engine,
`c/dfl_test_batch`). Per value case DK is 8 to 20 times faster, the other cases 1.8 to 3.2 times. The C router takes the
classical line integral again at c0 = 0 below c = -20 (it is now the faster there) and, for the quantiles of case DK below
c = -20, the classical search.

**The rules of one evaluation** (C, the MEX file and MATLAB alike, a port of DFLimit.jl fde1632 to 9c71860, merged at
d95305c; the README, "The rules of one evaluation"). One evaluation, the default, takes thinner rules where they hold,
with the rules, regions and constants of the Julia package:

- the general engine's inversion on paths (`dfl_det_dist`, `dfl_det_quantile`; `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf`)
  the outer hyperbola with 1.5 times the step and the U-shapes with 16 nodes per panel and 32 on the tails of their rays
  (24 and 40 before; 32 and 48 for 48 and 64 with a fixed start), and by regions of the start, the deterministic terms, c
  and c0 the present rule or a finer one (`dfl_det_path_region`, `dfdet_rules`; near the unit root with c0 < 0 and a
  fixed start without deterministic terms the present step itself was off by up to 0.86 in the upper tail, the new step
  within 7e-12 of the classical engine). New: `dfl_det_opts.rule` (`DFL_RULE_*`), `n`, `ntail`, and `hfac` NaN (by the
  rule) unless given; `opts.rule` of `dfdet_cdf`, `dfdet_pdf`, `dfdet_icdf` and of `ltratio('det', ...)`. `verified`
  takes the rule of before. The guard on the U-shapes counts the nodes of the present rule;
- the classical contour integral (`dfl_ctr_rule`, `dfl_contour_rule`; `ltratio_rules('contour')`, `opts.rule`,
  `opts.n1`, `opts.hfac` of `tr_contour`): 32 nodes for 64 and the outer step 1.5 times as long where they hold; the
  conditional integral (`dfl_cond_rule`; `ltratio_rules('conditional')`): 48 or 64 nodes for 96 in its regions, `Nv`,
  `Nl` override it (in C now 0 by default, the rule; 96 with `verified` and in `dfl_adfmax`, `dfl_region`);
- the fixed start: its U-shapes count the growth of the v-kernels of the upper tail at every c (in case DK near the unit
  root one evaluation of the general engine was off by 3e-7 at x = 9.7, 7e-3 at x = 12 and 1e39 at x = 20 at c = 0, g0 =
  1, where the final check refused); the C router takes the classical engine for case DK with c0 < 0 near the unit root
  (`ltratio_cdf(45.11, 'DK', 0.5, struct('c0', -10, 'g0', 1))` was refused by the final check, now 0.99981515720), and
  both rules take the general engine for the fixed start of cases DU, DT far from the unit root (c0 > 0 below c = -20,
  below -10 where |c g0| > 20; any c0 below c = -20 where |c g0| > 60), where the contour integral's one evaluation was
  off by up to 2.2e-2 of the peak of the density; `dfl_brittle` and `ltratio_brittle` warn there of the classical one
  evaluation and say "may be off by more than 1e-5" with c0 > 0 below c = -15;
- the quantile searches start from the moments from jets of Bao and Kan (`dfl_mom_start`; `mom_start` in
  `ltratio_icdf.m`) and take F and f from one pass of the general engine's paths where the rule gives a Newton step's
  point to it (`dfl_det_dist_both`, `dfdet_dist(..., 'both')`), the quantiles bit for bit those of the two evaluations;
  `DFL_MOM_START`, `DFL_DIST2`, `ltratio_switch`, `ltratio('switch', ...)` and `ltratio_mex('switch', ...)` restore the
  computation of before.

Against DFLimit.jl d95305c (`c/test/det_ref.txt` and `matlab/validation/det_ref.txt` regenerated, with a section of the
rules): C within 3.7e-14 (paths), 2.3e-14 (contour), 7.1e-13 (conditional), 5.6e-11 (quantiles; the search tolerance is
1e-10); the MATLAB programs within 2e-14, 1.6e-14, 2.1e-12 and 1.9e-11. The earlier reference values of the general
engine move by at most 3.4e-11 under the thinner rules, the fixed-start value of case DT at c = -5 (`dfl_test_dbl`) by
1.3e-11. Warm time new/old in C (minima of seven calls, ten threads): the paths 0.47 to 0.71 (1.4 to 1.7 in the cells of
the finer steps), the contour integral 0.39 to 0.69, the conditional integral 0.55 to 0.84, the router's quantiles 0.26
to 0.31 with c0 != 0 (0.80 to 0.98 where the classical search computes). In the MATLAB programs: warm calls (minima of
five after a first, one MATLAB session each): the paths 0.48 to 0.78 (1.6 in the cells of the finer steps), the contour
integral 0.44 to 0.83, the conditional integral 0.87 to 0.98, the quantiles of `ltratio_icdf` 0.34 to 0.48 where the
general engine computes some of their points, 1.01 with the classical engine.

**The rules far from the unit root from c = -60 on (C and MATLAB, as in DFLimit.jl).** On -100 <= c < -60 the outer
contour of the general engine was the 45-degree hyperbola, on which the terms grow far from the unit root: the
distribution function was off by 1e-11 at c = -70 and by up to 1.4e-9 at c = -100 against the line integral (cases DU,
DT, SK, SU at c0 = 0, case DU at c0 = 2), the linear form of the envelope by up to 9e-10. The angle of `fixed_phi` (with
every start) and the caps 20/min(A, 40/|sigma|) of the segments of the U-shapes now apply from c = -60 on
(`DET_FAR_CMIN`), and the contour ends at the larger of 1e5 and 20 c^2 for every c: within 5e-13 there (case DK 3e-11, as
below c = -100), values elsewhere unchanged bit for bit, and on that range the C general engine at c0 = 0 takes 0.6 to 0.9
times the classical engine's time in cases DU, DT, SU (1.4 to 1.7 in case DK, as below c = -100; in DFLimit.jl the
general engine takes 0.2 to 0.95 times its former time there in cases DU, DT and 1.3 to 1.5 times in cases DK, SU).
The MATLAB rule (`ltratio_engine`) no longer keeps the
classical programs on that range; `dfl_test_det` and `dfdet_test` check it (the general engine within 1e-10 of the line
integral at c = -70, -85, -100).

**The choice of engine re-derived** (`dfl_autoengine`, `ltratio_engine`, November 26, 2026), after the thinner rules of
one evaluation, which halved the time of the general engine's paths: from interleaved timings of the two C engines in each
cell (a cell moved where the other engine was at least 1.5 times faster) and checks of the new choice's one evaluation
against the other engine's checked computation from the 0.01% to the 99.99% point (within 1e-7; measured in Julia, whose
general engine the C engine ports to 1e-12). The C router takes the general engine also with a zero start and c0 > 0 at
c = -100 (2 to 4.4 times faster) and in case DT up to c = 2 (3.6 to 6.8 times); with c0 < 0 in case DK for -5 < c <= 0
(6.7 to 8.7 times) and in case DT at every c <= 0 (1.7 to 3.5 times); at c0 = 0 in cases DU, DT just above the unit
root, 0 < c <= 0.5, by its paths (1.75 to 2.1 times), and in case DT with a zero start below c = -20 (1.6 to 1.9 times);
with a fixed start in case DK also where |g0| <= 1 with |c g0| <= 50 and c >= -100 (1.8 to 3.9 times; the rule now takes
the absolute value of g0, which the law depends on); the quantiles of case ST from c = -0.5 on (1.7 times); and the
parabola of `dfl_engine_region` at c0 = 0 for -20 <= c <= 0 (3.5 to 45 times). The general engine's method auto takes its
paths at c0 = 0 just above the unit root, 0 < c <= 0.5, for designs with deterministic terms (1.5 to 2.3 times faster than
the line integral). The Julia rule, whose costs differ, moves further in some cells (the paths up to c = 1.5 and 2, case
DK with c0 < 0 up to c = 2, |g0| <= 1.5, the quantiles of case SU); the C cells whose gains lay between 1.3 and 1.5 were
left alone. The MATLAB rule (`ltratio_engine`) follows the C rule in these cells (c0 > 0 in case DT up to c = 2, c0 < 0
in case DT at every c <= 0, the fixed start of case DK, the quantiles with a zero start up to c = 2 and of case ST from
c = -0.5 on, where nearer zero the general search is off) and keeps its own cells elsewhere; its regions stay with the
classical programs. Where the rule now takes the other engine, values move by less than 1e-7.

**The coefficient statistic's engine.** At x = 0, the points of `coef_cdf` and `coef_icdf`, the rules of C and MATLAB take
the classical line integral for c0 > 0 (2 to 17 times faster there) and, in C, the general engine for c0 < 0 in case DK at
c > -5 and the classical engine in case DU (`coef_cdf` of case DU at c = -5 had become three times slower in the R and
Python packages).

**MATLAB: the line integral with a stationary start in cases SU, ST for c0 <= -1 at c >= -20** (`ltratio_method`,
November 27, 2026). One evaluation took the conditional integral there, where the MATLAB line integral is 1.7 to 3.4
times faster in both tails (F and f at the 5% and the 95% point, c from -0.01 to -20, one thread; at c0 = -0.5 1.29 to
1.33, with c0 > 0 within a factor of 1.3 in one tail or the other, in case SK the conditional integral as fast or
faster). The router's tails below 1e-3 keep the conditional integral (the argument `cond` of `ltratio_method`,
`ltratio_dist`, `ltratio_icdf`). The C rule is unchanged (the line integral in cases SU, ST at every c0); measured the same
way, the C conditional integral is the faster one there, by 1.3 to 7.7 times (not changed for 0.5.0).

**Timings re-measured for 0.5.0** (November 26, 2026, after the thinner rules of one evaluation): the two tables of
`c/mex/README.md` (the first now written by `c/mex/timing_table.m`, which also runs `timing_fixed.m`), the cost of the
MATLAB programs in README, the manual and the help of `adfmax_cdf`, `ltratio_region`, `ltratio_lincdf` and
`power_envelope` (which still gave the times of before the devices of Bao and Kan: 0.5 s and 3 s a value of the
envelope, now 0.02 s by the default in case DK and 0.14 s in case DG), the line integral against the paths in C
(`c/test/line_timing.c`: 1.1 to 1.7 times faster per value for -20 <= c <= 0, no longer 2.2 to 3.5, and at c = 2
slower for the designs with deterministic terms) and in MATLAB, the counts and durations of `ltratio_test` (314
checks, about six minutes) and `dfdet_test` (1330 checks, about seven minutes). The rules are unchanged.

**The engine table of the C router labels the regions as the router takes them** (`c/test/engine_table.c`): it asked
`dfl_autoengine` with x = 0 for every region and labelled the parabola of case DK at c0 = 0, c = -7 classical, where the
router (x = 1 and the parabola's c0) takes the general engine; the committed table's row is relabelled without re-timing.

**The two papers.** The programs cite the lead paper, Bao, Broda and Kan, "Exact Limiting Distributions of Unit Root
t-Ratios" (SSRN 7745921), the paper of the general engine and of the
inversion formula on paths, and, for the classical programs and their representations, its companion, "Low-Rank
Representations of the Classical Dickey-Fuller Limits, with an Extension to Predictive Regressions" (SSRN 7725619,
the posting that carried the former title "... and Some Related Statistics"): README, `Contents.m`, the help of the
routines that named the paper, the manual (rebuilt), `CITATION.cff` (the companion under `references`) and
`.zenodo.json`.

**Tests.** `c/dfl_test_det` compares the general engine and the router with reference values of the Julia engine
(`c/test/det_ref.jl`, `c/test/det_ref.txt`): every constructor, one to three breaks, polynomial degrees 0 to 4, the three
starts, GLS detrending, a local null value, the tails and the edge of the support, every companion, and the three settings
of the router; it is built by `c/build.sh` and run by the workflow of the C engine.

**The templates of the devices of Bao and Kan are headers.** `c/dfl_kan_jet.inc` and `c/dfl_kan_logcf.inc`, which
`c/dfl_kan.c` includes several times with different types, are now `c/dfl_kan_jet.h` and `c/dfl_kan_logcf.h`: `R CMD
check` of the R package, whose `src/` copies them, gave a WARNING for the unlikely file names `.inc` in `src/`, which
CRAN does not accept. The sources are otherwise unchanged (the C tests pass as before); the R and Python packages
copy the new names. The README's list of the C tests names `dfl_test_batch`, which the workflow runs.

## 0.4.1

Documentation only; the programs and the values are those of 0.4.0. The README gives the paper's address on SSRN;
`CITATION.cff` names the paper as the suggested citation, and `.zenodo.json` describes the package for its archive on
Zenodo; the pointers to the reproduction of the paper name the paper's replication package; the workflows run again on a
push that changes `c/`.

## 0.4.0

The first release as a repository of its own. The MATLAB programs, their manual and validation material, the C
engine with its tests and build script, the MEX gateway and the workflows that test the C engine and build the MEX
file were developed in the paper's repository (DF-Limit, the directories `public/` and `c/`); the code here is that of
DF-Limit commit b484d4f, with the MATLAB programs in `matlab/` (formerly `public/`). The values are unchanged.

The changes are those of the move. The paths that named `public/` name `matlab/`; `dfx_test` reads its reference
values from `matlab/validation/`; the reference scripts `c/test/*_ref.jl` and `c/gen_tables.jl` load the Julia engine
from the package DFLimit.jl (the environment `c/test/Project.toml`); the reproduction of the paper (`ltratio_paper`,
`mackinnon94_p`) stays in the paper's repository; the logs of earlier validation runs stay in its history. The workflows
run when started by hand and on a tag `v*`, no longer on every push. `Contents.m` and the manual state the version.
The R package dflimit and the Python package dflimit-py now copy the C engine from this repository.
