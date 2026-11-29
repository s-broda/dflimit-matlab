# Reference values of the regimes by two sweeps (src/DFDet_step.jl of DFLimit.jl: the model StepModel, the transform whose
# cost is linear in the number of regimes, and variance_profile, the variance path estimated from a series) for the C test
# c/dfl_test_step.c and the MATLAB test ext_test: writes c/test/step_ref.txt (copied to matlab/validation/step_ref.txt).
# Run from the repository root with a DFLimit.jl that has src/DFDet_step.jl (branch order-n, commit 96d64e5, or later):
#   JLCAP_GB=4 ~/bin/jlcap --project=/path/to/DFLimit.jl c/test/step_ref.jl
# The cases are those of test/extensions/order_n.jl and test/extensions/profile.jl of the package; the Treasury bill
# series of the lead paper's illustration is c/test/tb3ms.txt (test/ref/tb3ms.txt of the package).  Each line starts with a
# tag; values are printed with 17 digits and every value line ends with its tolerance.
#   design id spec...                         a design (trend p | perron M q lam...), as in det_ref.txt
#   path id B om_1..om_B                      a path of B regimes of equal length (breaks k/B), the standard deviations
#                                             as given (unscaled)
#   and with <var> = did pid nc c_1..c_nc start gls first (start 0 zero | 2 stationary, gls = cbar or NaN, first 1 for
#   detrend_first of the design), at 18 and 55 regimes, which the regime calls compute by two sweeps:
#   sdval <var> s t D tol                     D(s,t) of step_model (step_dval; the tolerance relative to max(1, |D|))
#   sdlit <var> s t D tol                     the same with the terminal value b_1 = 0 (step_dval(...; lit = true))
#   ststar <var> tstar tol                    t_* of the model by two sweeps
#   sval func <var> c0 n x.. n v.. tol        func = cdf | pdf (dist_cdf, dist_pdf with vol, one call for the points)
#   squant <var> c0 p x0 x tol                dist_quantile with vol from x0
#   series id n y_1..y_n                      a series of the profile tests (id 2 is the Treasury bill series, read from
#                                             c/test/tb3ms.txt by the tests, not written here)
#   prof sid did first lags res n om.. tol    variance_profile(y, D; lags, residuals = res (0 :null, 1 :level)): the
#                                             scaled standard deviations V.om (the tolerance relative to max |om|)
#   pval sid did first gls lags res tau p tol      dist_cdf(D, [tau], 0.0; vol = variance_profile(y, D; lags, residuals), gls)
#   pquant sid did first gls lags res p x0 x tol   dist_quantile(D, p, 0.0; vol = ..., x0, gls)
using DFLimit, Printf, Logging
const DD = DFLimit.DFDet
isdefined(DD, :StepModel) || error("step_ref.jl needs a DFLimit.jl with src/DFDet_step.jl (branch order-n or later)")
const OUT = joinpath(@__DIR__, "step_ref.txt")
const TB3MS = joinpath(@__DIR__, "tb3ms.txt")
io = open(OUT, "w")
fmt(x::Real) = @sprintf("%.17g", x)
fmt(z::Complex) = @sprintf("%.17g %.17g", real(z), imag(z))
line(args...) = println(io, join([a isa AbstractString ? a : a isa Symbol ? String(a) : fmt(a) for a in args], " "))
println(io, "# Reference values of the regimes by two sweeps and of variance_profile of DFLimit.jl (c/test/step_ref.jl); see the header of that file for the tags")

const LTB = 342 / 681
designs = Dict(1 => (DD.trend(1), "trend 1"), 2 => (DD.perron(:C, 0.4871), "perron C 1 0.4871"),
               3 => (DD.perron(:C, 1 / 3), "perron C 1 $(fmt(1 / 3))"), 4 => (DD.perron(:B, 0.4871), "perron B 1 0.4871"),
               5 => (DD.perron(:C, LTB), "perron C 1 $(fmt(LTB))"), 6 => (DD.perron(:B, LTB), "perron B 1 $(fmt(LTB))"),
               7 => (DD.perron(:C, 0.4), "perron C 1 0.4"), 8 => (DD.perron(:A, 0.4), "perron A 1 0.4"),
               9 => (DD.perron(:B, 0.4), "perron B 1 0.4"), 10 => (DD.trend(0), "trend 0"), 11 => (DD.trend(-1), "trend -1"))
for id in 1:11; println(io, "design $id $(designs[id][2])"); end
dz(did, first) = first ? DD.detrend_first(designs[did][1]) : designs[did][1]

# ---------------------------------------------------------------------------------------------------------------------
# the regimes by two sweeps at 18 and 55 regimes (the cases of test/extensions/order_n.jl)
roughom(B) = [exp(1.3 * sin(1.7k) + 0.6 * cos(0.37 * k * k)) for k in 1:B]
roughpath(B) = volpath(collect(1:B-1) ./ B, roughom(B))
pids = Dict(18 => 1, 55 => 2)
for (B, pid) in pids; line("path", string(pid), string(B), roughom(B)...); end
# name, design id, first, c(B), start, gls, x0
cases = [("linear trend", 1, false, B -> 0.0, :zero, nothing, -3.8),
         ("level and slope break off the regime dates", 2, false, B -> 0.0, :zero, nothing, -5.0),
         ("level and slope break on a regime date", 3, false, B -> 0.0, :zero, nothing, -5.0),
         ("slope break, detrended first", 4, true, B -> 0.0, :zero, nothing, -4.3),
         ("slope break, GLS detrended", 4, false, B -> 0.0, :zero, -17.85, -4.0),
         ("linear trend, stationary start", 1, false, B -> -5.0, :stationary, nothing, -4.3),
         ("level and slope break, c by regime", 2, false, B -> [(-3.0, 0.0, -10.0)[mod1(i, 3)] for i in 1:B], :zero, nothing, -5.5),
         ("level and slope break, stationary start", 2, false, B -> -8.0, :stationary, nothing, -6.0),
         ("linear trend far from the unit root", 1, false, B -> -40.0, :zero, nothing, -6.0)]
for (B, which) in ((18, eachindex(cases)), (55, (1, 2, 5, 6)))
    V = roughpath(B); pid = pids[B]
    for i in which
        name, did, first, cf, st, gls, x0 = cases[i]
        c = cf(B); cr = c isa Real ? fill(c, B) : c; D = dz(did, first)
        var = (string(did), string(pid), string(B), cr..., st == :stationary ? "2" : "0", gls === nothing ? NaN : gls, first ? "1" : "0")
        M = DD.step_model(D, V, cr; start = st, gls)
        @assert DD.vol_args("f", D, c, st, 0.0, gls, V, :auto) isa DD.StepModel
        ts = DD.tstar(M, 0.0)[1]
        for (s, t) in ((0.3 + 0.0im, 1.0 + 5.0im), (-2.0 + 3.0im, 30.0 - 150.0im), (1.5 - 4.0im, -80.0 + 900.0im), (0.2 + 0.0im, -3.0 + 0.0im),
                       (0.2 + 0.0im, complex(0.4ts)), (0.2 + 0.0im, complex(0.8ts)))
            d = DD.step_dval(M, s, t); dl = DD.step_dval(M, s, t; lit = true)
            line("sdval", var..., s, t, d, 1e-10 * max(1, abs(d)))
            line("sdlit", var..., s, t, dl, 1e-10 * max(1, abs(dl)))
        end
        line("ststar", var..., ts, 1e-10 * ts)
        kw = gls === nothing ? (; start = st) : (; start = st, gls)
        xs = collect(range(x0 - 3, x0 + 3; length = 13))
        F = dist_cdf(D, xs, c; vol = V, kw...); f = dist_pdf(D, xs, c; vol = V, kw...)
        line("sval", "cdf", var..., 0.0, string(length(xs)), xs..., string(length(F)), F..., 1e-10)
        line("sval", "pdf", var..., 0.0, string(length(xs)), xs..., string(length(f)), f..., 1e-10)
        q = dist_quantile(D, 0.05, c; vol = V, x0, kw...)
        line("squant", var..., 0.0, 0.05, x0, q, 1e-8)
        println(stderr, "two sweeps: $B regimes, $name: t_* = $ts, q = $q")
    end
end

# ---------------------------------------------------------------------------------------------------------------------
# variance_profile (the cases of test/extensions/profile.jl)
ns = 50; T1 = 20
y1 = cumsum([sin(3.1k) + 0.4 * cos(0.7 * k * k) + 0.02k for k in 1:ns]); y1[T1+1:end] .+= 5.0      # a level shift after observation 20
line("series", "1", string(ns), y1...)
n3 = 30; s3 = [(-1.0)^t * (1 + t / 10) for t in 2:n3]; s3 .-= sum(s3) / length(s3)                   # (a known answer)
y3 = cumsum(vcat(2.0, 0.3 .+ s3))
line("series", "3", string(n3), y3...)
ytb = [parse(Float64, l) for l in eachline(TB3MS) if !startswith(l, "#") && !isempty(strip(l))]
@assert length(ytb) == 681
ser = Dict(1 => y1, 2 => ytb, 3 => y3)
function prof(sid, did, first, k, res)
    V = variance_profile(ser[sid], dz(did, first); lags = k, residuals = res == 0 ? :null : :level)
    line("prof", string(sid), string(did), first ? "1" : "0", string(k), string(res), string(length(V.om)), V.om..., 1e-9)
end
for k in (0, 2), (did, first) in ((1, false), (7, false), (8, false), (9, true), (10, false), (11, false))
    prof(1, did, first, k, 0)
end
for k in (0, 2), did in (1, 7); prof(1, did, false, k, 1); end
for did in (1, 10, 11); prof(3, did, false, 0, 0); end
for (did, first) in ((1, false), (5, false), (6, true), (6, false)); prof(2, did, first, 19, 0); end
for did in (1, 5); prof(2, did, false, 19, 1); end
# the p-values and 5% points of the illustration at the profile (zero start, c = 0)
cbar = -17.786784140969
tbcases = [(-2.499932750929, 1, false, nothing), (-5.263227741431, 5, false, nothing), (-4.821229928648, 6, true, nothing), (-4.526852214234, 6, false, cbar)]
for (tau, did, first, gls) in tbcases, res in (0, 1)
    D = dz(did, first); V = variance_profile(ytb, D; lags = 19, residuals = res == 0 ? :null : :level)
    kw = gls === nothing ? (;) : (; gls)
    p = dist_cdf(D, [tau], 0.0; vol = V, kw...)[1]
    line("pval", "2", string(did), first ? "1" : "0", gls === nothing ? NaN : gls, "19", string(res), tau, p, 1e-9)
    if res == 0
        q = dist_quantile(D, 0.05, 0.0; vol = V, x0 = -4.0, kw...)
        line("pquant", "2", string(did), first ? "1" : "0", gls === nothing ? NaN : gls, "19", string(res), 0.05, -4.0, q, 1e-8)
        println(stderr, "Treasury bill: design $did$(first ? " first" : "")$(gls === nothing ? "" : " GLS"): p = $p, 5% point $q")
    else
        println(stderr, "Treasury bill: design $did$(first ? " first" : "")$(gls === nothing ? "" : " GLS"), residuals = :level: p = $p")
    end
end
close(io)
println(stderr, "wrote $OUT")
