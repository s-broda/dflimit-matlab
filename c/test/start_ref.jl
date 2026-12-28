# Reference values of the starts and of GLS detrending with the first observation weighted, for the C test c/dfl_test_start.c
# and the MATLAB test matlab/start_test.m: writes c/test/start_ref.txt (copied to matlab/validation/start_ref.txt).  Run
# from the repository root with a DFLimit.jl of version 0.7.0 (branch paper-parity) or later:
#   JLCAP_GB=4 ~/bin/jlcap --project=/path/to/DFLimit.jl c/test/start_ref.jl
# The designs and the regimes are those of test/glsstart.jl, test/paper_parity.jl and test/weightfirst.jl of the package.
# Each line starts with a tag; values are printed with 17 digits, NaN where the call returns NaN, and ERR as the only value
# where the call is refused (then the message follows after a bar).
#   D id K np deg loc first br_0..br_np C          a design: the coefficients of piece 1, column by column, then of piece 2, ...;
#                                                  first 0 the one-step regression, 1 detrend_first, 2 weight_first
#   V id B breaks om_1..om_B                       a path of B regimes, the standard deviations as given
#   and with <law> = did vid start g0 gls c0 nc c_1..c_nc (vid 0 none; start 0 zero, 1 fixed, 2 stationary; gls NaN none):
#   F <law> n x.. F..                              dist_cdf
#   f <law> n x.. f..                              dist_pdf
#   Q <law> p q                                    dist_quantile
#   T <law> t                                      t_* (tstar of the model; no regimes)
#   C <law> n y.. F..                              coef_cdf
#   L <law> a n b.. F..                            lin_cdf
#   M <law> 4 m..                                  dist_moments
#   S <law> n x.. F..                              msb_cdf;    s <law> p q   msb_quantile
#   Z <law> n x.. F..                              mza_cdf;    z <law> p q   mza_quantile
#   PF, Pf did start g0 cbar c n q.. F..           pt_cdf, pt_pdf
#   PQ did start g0 cbar p q                       pt_quantile
#   PW did start g0 cbar c level b power           pt_power
#   PE did start g0 level n c.. power..            pt_envelope
using DFLimit, Printf, Logging, Random
const DD = DFLimit.DFDet
io = open(joinpath(@__DIR__, "start_ref.txt"), "w")
fmt(x::Integer) = string(x); fmt(x::Real) = @sprintf("%.17g", x)
line(args...) = println(io, join([a isa AbstractString ? a : fmt(a) for a in args], " "))
println(io, "# Reference values of the starts and of the weighted first observation of DFLimit.jl (c/test/start_ref.jl); see the header of that file for the tags")

onef(name, v) = DD.Determ([0.0, 1.0], [reshape(v, 2, 1)], name)
const R = onef("r", [0.0, 1.0]); const ONER = onef("1 + r", [1.0, 1.0])
const RBREAK = DD.Determ([0.0, 0.5, 1.0], [[0.0 0.0; 1.0 0.0], [0.0 -0.5; 1.0 1.0]], "(r, (r - 1/2)+)")
const BENT = DD.Determ([0.0, 0.4, 1.0], [reshape([1.0, 1.0], 2, 1), reshape([2.2, -2.0], 2, 1)], "1 + r, bent at 0.4")
const EARLY = DD.Determ([0.0, 0.5, 1.0], [[1.0 0.0; 0.0 1.0], [0.0 0.0; 0.0 1.0]], "a level before the break, a trend")
const LEVEL = DD.Determ([0.0, 0.4, 1.0], [fill(1.0, 1, 1), fill(0.0, 1, 1)], "1(r <= 0.4)")
const COSR = fdesign(r -> [cos(2r), r], Float64[])
base = [trend(-1), trend(0), trend(1), ONER, R, RBREAK, perron(:B, 0.4), perron(:C, 0.6), COSR, BENT, EARLY, LEVEL, perron(:A, 0.5), perron(:B, [0.3, 0.7])]
# (designs id = 1.., the same with detrend_first at 20 + id, with weight_first at 40 + id)
designs = Dict{Int,DD.Determ}()
for (i, D) in enumerate(base), k in 0:2
    id = i + 20k; E = k == 0 ? D : k == 1 ? detrend_first(D) : weight_first(D); designs[id] = E
    line("D", id, DD.nreg(E), length(E.br) - 1, size(E.C[1], 1) - 1, Int(E.loc), k, E.br..., vcat([vec(M) for M in E.C]...)...)
end
omB(B) = [exp(1.3 * sin(1.7k) + 0.6 * cos(0.37 * k * k)) for k in 1:B]
paths = [([0.35], [1.0, 1.0]), ([0.35], [3.0, 1.0]), ([0.2, 0.7], [1.0, 2.0, 0.5]), (collect(1:7) ./ 8, omB(8))]
vols = [volpath(p...) for p in paths]
for (i, p) in enumerate(paths); line("V", i, length(p[2]), p[1]..., p[2]...); end
ST = (:zero, :fixed, :stationary); si(st) = findfirst(==(st), ST) - 1

struct Law; id::Int; vid::Int; st::Symbol; g0::Float64; gls::Float64; c0::Float64; c::Vector{Float64}; end
cof(l) = length(l.c) == 1 ? l.c[1] : l.c
function kwof(l)
    k = Any[:start => l.st, :gamma0 => l.g0]
    isnan(l.gls) || push!(k, :gls => l.gls); l.c0 == 0 || push!(k, :c0 => l.c0); l.vid == 0 || push!(k, :vol => vols[l.vid])
    (; k...)
end
law(l) = Any[l.id, l.vid, si(l.st), l.g0, l.gls, l.c0, length(l.c), l.c...]
nerr = 0; nval = 0; nnan = 0
function out(pre, f)
    global nerr, nval, nnan
    try
        v = with_logger(f, NullLogger()); nval += length(v); nnan += count(isnan, v)
        line(pre..., (v isa Real ? (v,) : v)...)
    catch e
        nerr += 1; line(pre..., "ERR |", replace(first(e isa ArgumentError ? e.msg : "other: " * sprint(showerror, e), 160), '\n' => ' '))
    end
end
F(l, xs) = out(Any["F", law(l)..., length(xs), xs...], () -> dist_cdf(designs[l.id], xs, cof(l); kwof(l)...))
f(l, xs) = out(Any["f", law(l)..., length(xs), xs...], () -> dist_pdf(designs[l.id], xs, cof(l); kwof(l)...))
Q(l, p) = out(Any["Q", law(l)..., p], () -> dist_quantile(designs[l.id], p, cof(l); kwof(l)...))

# ---- the distribution function and the density over the designs, statistics, starts and regimes
xs = [-5.0, -3.2, -1.7, -0.4, 1.1]
cv = Dict(0 => [[-10.0], [-1.0]], 2 => [[-5.0, -10.0]], 3 => [[-10.0, 0.0, -30.0]], 4 => [[-8.0]])
stats = ((0, NaN), (0, -13.5), (0, -2.0), (20, NaN), (40, -10.0))
for i in eachindex(base), (k, gl) in stats, (st, g) in ((:zero, 0.0), (:stationary, 0.0), (:fixed, 0.5), (:fixed, 1.5), (:fixed, 5.0)), v in (0, 2, 3, 4), c in cv[v]
    k == 40 && st == :fixed && !(v == 0 && i == 3) && continue
    st == :zero && !(k == 40 || v == 2) && continue
    (g == 5.0 || c == [-1.0]) && gl == -2.0 && continue
    v == 4 && (i in (4, 6, 9, 10, 12, 14) || g > 1.0) && continue
    for c0 in (v == 0 && c == [-10.0] ? (0.0, 2.0, -3.0) : v == 2 ? (0.0, 2.0) : (0.0,))
        l = Law(i + k, v, st, g, gl, c0, c)
        F(l, xs); (c0 == 2.0 || v == 2) && gl != -2.0 && f(l, xs[2:4])
    end
end
# ---- large starts: the finer grids, the limits of the shifted case (200, 50 with c0 != 0) and of the regimes (500), the guards
for (i, k, gl) in ((3, 0, NaN), (2, 0, -7.0), (3, 0, -13.5), (4, 0, -13.5), (5, 0, -13.5), (8, 0, -13.5), (4, 20, NaN), (5, 20, NaN), (7, 20, NaN)), c in (-2.0, -20.0, -60.0),
    cg in (30.0, 49.0, 75.0, 110.0, 160.0, 199.0, 260.0), c0 in (0.0, -2.0)
    F(Law(i + k, 0, :fixed, cg / -c, gl, c0, [c]), [-8.0, -4.0, -1.0, 2.0, 7.0])
end
for (i, k, gl) in ((3, 0, NaN), (3, 0, -13.5), (5, 0, -13.5), (5, 20, NaN), (7, 20, NaN)), g in (3.0, 8.0, 20.0, 60.0), (v, c) in ((2, [-5.0, -10.0]), (3, [-10.0, 0.0, -30.0])), c0 in (0.0, 2.0)
    F(Law(i + k, v, :fixed, g, gl, c0, c), [-8.0, -4.0, -1.0, 2.0, 7.0])
end
# (c above zero, and the largest c with a fixed start)
for (i, k, gl) in ((3, 0, -13.5), (5, 0, -13.5), (7, 20, NaN)), c in (1.0, 3.0, 4.0, 4.5), g in (0.0, 1.0); F(Law(i + k, 0, :fixed, g, gl, 0.0, [c]), xs); end
for c in (0.0, 1.0); F(Law(3, 0, :stationary, 0.0, -13.5, 0.0, [c]), xs); F(Law(23, 2, :stationary, 0.0, NaN, 0.0, [c]), xs); end
F(Law(3, 2, :fixed, 1.0, -13.5, 0.0, [1.0, 0.0]), xs)
F(Law(23, 0, :zero, 0.0, -13.5, 0.0, [-5.0]), xs); F(Law(43, 0, :zero, 0.0, NaN, 0.0, [-5.0]), xs); F(Law(43, 2, :zero, 0.0, NaN, 0.0, [-5.0]), xs)
F(Law(43, 2, :fixed, 1.0, -10.0, 0.0, [-5.0]), xs)

# ---- quantiles, and t_* of the models
for (i, k, gl) in ((3, 0, -13.5), (5, 0, -13.5), (8, 0, -13.5), (9, 0, -13.5), (4, 20, NaN), (7, 20, NaN), (3, 0, NaN)), (st, g) in ((:stationary, 0.0), (:fixed, 1.5)), (v, c) in ((0, [-10.0]), (2, [-5.0, -10.0]))
    for p in (0.05, 0.9); Q(Law(i + k, v, st, g, gl, 0.0, c), p); end
end
for i in (2, 3, 5, 7, 8, 11), cb in (-10.0, -15.0); Q(Law(40 + i, 0, :zero, 0.0, cb, 0.0, [0.0]), 0.05); Q(Law(40 + i, 2, :stationary, 0.0, cb, 0.0, [-5.0, -10.0]), 0.05); end
for i in 1:10, (k, gl) in ((0, -13.5), (0, -2.0), (20, NaN), (40, -10.0)), c in (-5.0, -20.0)
    out(Any["T", law(Law(i + k, 0, :stationary, 0.0, gl, 0.0, [c]))...], () -> DD.tstar(DD.startmodel(designs[i+k], c, :stationary, 0.0, isnan(gl) ? nothing : gl), c)[1])
end
# ---- the other functions of the pair
for (i, k, gl) in ((3, 0, -13.5), (5, 0, -13.5), (7, 0, -13.5), (4, 20, NaN), (7, 20, NaN), (3, 40, -10.0), (7, 40, -10.0)), (st, g) in ((:stationary, 0.0), (:fixed, 1.0)), c in (-10.0,)
    k == 40 && st == :fixed && continue
    l = Law(i + k, 0, st, g, gl, 0.0, [c]); D = designs[i+k]; kw = kwof(l)
    ys = [-20.0, -10.0, -3.0]; out(Any["C", law(l)..., 3, ys...], () -> DD.coef_cdf(D, ys, c; kw...))
    bs = [-1.0, 0.5]; out(Any["L", law(l)..., -4.0, 2, bs...], () -> lin_cdf(D, bs, -4.0, c; kw...))
    out(Any["M", law(l)..., 4], () -> dist_moments(D, c; p = 4, kw...)[1])
    isnan(gl) && continue
    zs = [0.05, 0.1, 0.2]; out(Any["S", law(l)..., 3, zs...], () -> msb_cdf(D, zs, c; kw...)); out(Any["s", law(l)..., 0.05], () -> msb_quantile(D, 0.05, c; kw...))
    out(Any["Z", law(l)..., 3, ys...], () -> mza_cdf(D, ys, c; kw...)); out(Any["z", law(l)..., 0.05], () -> mza_quantile(D, 0.05, c; kw...))
end
# ---- the point-optimal statistic with the first observation weighted
pt(i, st, g) = (designs[i], (; start = st, gamma0 = g))
for i in (42, 43, 47, 48, 53, 54), cb in (-5.0, -10.0, -20.0)
    D = designs[i]
    out(Any["PQ", i, 0, 0.0, cb, 0.05], () -> pt_quantile(D, 0.05, cb))
    q = pt_quantile(D, 0.05, cb)
    for (st, c) in ((:zero, 0.0), (:zero, -10.0), (:stationary, -5.0), (:stationary, -20.0))
        out(Any["PF", i, si(st), 0.0, cb, c, 3, q, 2q, 4q], () -> pt_cdf(D, [q, 2q, 4q], cb, c; start = st))
        out(Any["Pf", i, si(st), 0.0, cb, c, 3, q, 2q, 4q], () -> pt_pdf(D, [q, 2q, 4q], cb, c; start = st))
    end
    for c in (-5.0, -15.0, -20.0); out(Any["PW", i, 2, 0.0, cb, c, 0.05], () -> pt_power(D, cb, c; start = :stationary)); end
end
for i in (42, 43, 47, 48, 53); cs = [-5.0, -10.0, -15.0, -20.0]; out(Any["PE", i, 2, 0.0, 0.05, 4, cs...], () -> pt_envelope(designs[i], cs; start = :stationary)); end
for (i, st, g) in ((41, :stationary, 0.0), (45, :zero, 0.0), (51, :stationary, 0.0), (3, :stationary, 0.0), (3, :fixed, 1.0), (43, :fixed, 1.0), (43, :zero, 0.0), (3, :fixed, 0.0), (23, :zero, 0.0), (45, :stationary, 0.0))
    D, k = pt(i, st, g)
    out(Any["PF", i, si(st), g, -10.0, -5.0, 1, 4.0], () -> pt_cdf(D, [4.0], -10.0, -5.0; k...))
    out(Any["PQ", i, si(st), g, -10.0, 0.05], () -> pt_quantile(D, 0.05, -10.0; k...))
    out(Any["PW", i, si(st), g, -10.0, -5.0, 0.05], () -> pt_power(D, -10.0, -5.0; k...))
    out(Any["PE", i, si(st), g, 0.05, 1, -5.0], () -> pt_envelope(D, [-5.0]; k...))
end
out(Any["PF", 43, 2, 0.0, -10.0, 0.0, 1, 4.0], () -> pt_cdf(designs[43], [4.0], -10.0, 0.0; start = :stationary))
close(io)
println("values $nval (NaN $nnan), refusals $nerr")
