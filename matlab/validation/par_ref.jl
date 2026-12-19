# The reference values of the formula along parabolas for the MATLAB programs (par_test.m): the Julia package DFLimit.jl
# (src/DFPar.jl, the side where the parabola turns by the ray split, 3 December 2026; and the public functions dist_cdf, dist_pdf, dist_quantile, ltratio_cdf,
# ltratio_pdf, ltratio_icdf that compute by it).  Writes par_ref.txt beside this file, one line per item:
#
#     law <id> <design> <c> <options>                      a law (a design with its c and options)
#     psi <id> <sg> | <L ...> | <re Psi> <im Psi> <re dPsi/dL> <im dPsi/dL> ...   (the turning side: S and A)
#     cdf <id> | <x ...> | <F ...>          pdf <id> | <x ...> | <f ...>          icdf <id> | <p ...> | <q ...>
#     handed <id> | <n>                     values the law handed to the old engines (its guard)
#     lcdf <case> <c> <options> | <x ...> | <F ...>      lpdf, licdf: the case strings of ltratio_*
#     err <func> <id or case> <c> | <argument> | <text the message must contain>
#     brk <id> <sg> | <L_b>                 the break of the table on the turning side sg (turnbreak)
#
# <design> a token: t-1 .. t3 the polynomial trends (trend(p)), pA0.62, pC0.37, pC0.25,0.6 Perron's models
# (perron(:A, 0.62), ...), d1r the one regressor d(r) = 1 + r, and with the suffix df the statistic that detrends first (detrend_first); <c> one number or
# numbers separated by commas (a vector c, with vol); <options> key=value pairs separated by commas, "-" for none, the
# values in full precision, vol=b1;b2/w1;w2;w3 (volpath(breaks, omega), the omega before their scaling).  The cases
# are those of dev/parabola_src/verify5.jl (2), dev/parabola/verify3.jl (both sections) and verify4.jl (the vector c,
# above the unit root up to 12), the six classical case strings at c = 0, -5, -20, -80, a few Psi tables, and the
# refusals; and (9) the turning side by the ray split (the cases of the testset "the turning side: the ray split against
# the windowed split" of test/parabola.jl, the two "above the unit root with c0 > c", eleven further laws,
# a law whose table the guard hands on), (10) S, A and the break of sixteen turning laws, (12) the fixes that hand
# nothing to the old engines (their tests' laws, held-out laws, the turning side of twelve laws on a grid, a dense grid
# across a window where S's and A's rules disagreed on the break), (11) the four fixes that
# followed (the monotone side above the unit root with c0 < c, a fixed start with a large |c g0|, near x* far below the
# unit root, A turning along its tail in y with a fixed start far below the unit root: the laws of their tests in
# test/parabola.jl and further laws of each kind).  Run from
# the repository root as
#
#     JLCAP_GB=3 jlcap --project=/path/to/DFLimit.jl matlab/validation/par_ref.jl
#
# (an environment with DFLimit.jl).
using DFLimit, Printf, Logging
const DD = DFLimit.DFDet
const DP = DD.DFPar
const OUT = joinpath(@__DIR__, "par_ref.txt")
fm(x::Real) = isnan(x) ? "NaN" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : @sprintf("%.17g", x)
fv(v) = join(map(fm, v), " ")
quiet(f) = with_logger(f, NullLogger())

function design(tok::String)
    df = endswith(tok, "df"); t = df ? tok[1:end-2] : tok
    D = if startswith(t, "t")
        trend(parse(Int, t[2:end]))
    elseif startswith(t, "p")
        l = parse.(Float64, split(t[3:end], ","))
        perron(Symbol(t[2:2]), length(l) == 1 ? l[1] : l)
    elseif t == "d1r"                                  # (d(r) = 1 + r, one regressor)
        DFLimit.DFDet.Determ([0.0, 1.0], [reshape([1.0, 1.0], 2, 1)], "1+r")
    else
        error("design token $tok")
    end
    df ? detrend_first(D) : D
end
# the keywords of a law and its option string
function optstr(kw)
    isempty(kw) && return "-"
    s = String[]
    for (k, v) in pairs(kw)
        if k == :vol
            push!(s, "vol=" * join(map(fm, v[1]), ";") * "/" * join(map(fm, v[2]), ";"))
        elseif k == :start
            push!(s, "start=" * String(v))
        else
            push!(s, "$(k == :gamma0 ? "g0" : k)=" * fm(v))
        end
    end
    join(s, ",")
end
jkw(kw) = (; (k == :vol ? (k => volpath(v[1], v[2])) : (k => v) for (k, v) in pairs(kw))...)
cstr(c) = c isa Real ? fm(c) : join(map(fm, c), ",")

io = open(OUT, "w")
const GITREV = strip(read(`git -C $(pkgdir(DFLimit)) rev-parse --short HEAD`, String))
println(io, "# reference values of the formula along parabolas, DFLimit.jl (", GITREV, "), written by matlab/validation/par_ref.jl")
NL = Ref(0)
function law(tok, c, kw)
    NL[] += 1; id = "L$(NL[])"
    println(io, "law $id $tok $(cstr(c)) $(optstr(kw))")
    id
end
function values(id, tok, c, kw, xs; ps = Float64[])
    D = design(tok); k = jkw(kw)
    DD.empty_caches!()
    F = quiet(() -> dist_cdf(D, xs, c; k...))
    f = quiet(() -> dist_pdf(D, xs, c; k...))
    println(io, "cdf $id | ", fv(xs), " | ", fv(F))
    println(io, "pdf $id | ", fv(xs), " | ", fv(f))
    if !isempty(ps)
        q = quiet(() -> [dist_quantile(D, p, c; k...) for p in ps])
        println(io, "icdf $id | ", fv(ps), " | ", fv(q))
    end
    Q = DD.LAWS[first(keys(DD.LAWS))]
    println(io, "handed $id | ", Q.neng)
    flush(io)
end

const XS5 = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, 0.0, 0.09, 0.41, 0.95, 1.7, 2.9]
const NEG = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, -0.013]
const POS = [0.004, 0.09, 0.41, 0.95, 1.7, 2.9, 4.6]
const PS3 = [1e-4, 0.01, 0.05, 0.5, 0.95, 0.999]
const XS4 = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, -0.013, 0.0, 0.004, 0.09, 0.41, 0.95, 1.7, 2.9]
V3 = ([0.2, 0.7], [1.0, 0.4, 2.5])

# (1) verify5.jl, section (2)
C5 = Any[("pC0.37", -30.0, (;)), ("t3", -15.0, (;)), ("t1", -25.0, (; gls = -13.5)), ("t0", -2.5, (; start = :stationary)),
         ("t0", -8.0, (; start = :fixed, gamma0 = 0.7)), ("t1", -11.0, (; c0 = 3.3)), ("t-1", -2.0, (; c0 = 8.0)), ("t0", -7.0, (; c0 = -7.0)),
         ("pB0.45df", [-12.0, -1.0], (; vol = ([0.45], [1.0, 2.0]))), ("t1", [-2.0, -15.0, -6.0], (; vol = V3)), ("t0", 9.0, (;))]
for (tok, c, kw) in C5
    values(law(tok, c, kw), tok, c, kw, XS5; ps = [0.01, 0.05, 0.5])
end
# (2) verify3.jl, A: the side on which the parabola turns
TURN = Any[("t0", 0.0, (; c0 = 1.2)), ("t1", -11.0, (; c0 = 3.3)), ("t-1", -2.0, (; c0 = 8.0)), ("t-1", 1.0, (; c0 = 3.0)),
           ("t-1", -80.0, (; c0 = 2.0)), ("t0", -35.0, (; c0 = 6.0)), ("t3", -7.0, (; c0 = 0.8)), ("pA0.62", -3.0, (; c0 = 2.7)),
           ("t1", -13.5, (; gls = -13.5, c0 = 1.6)), ("t0", -6.0, (; start = :stationary, c0 = 4.0)), ("t1", -9.0, (; vol = V3, c0 = 1.1)),
           ("t0", -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4)), ("t-1", -4.0, (; start = :fixed, gamma0 = 1.7, c0 = 0.9)),
           ("pC0.25,0.6", -7.0, (; c0 = -4.0)), ("t0", -7.0, (; c0 = -7.0)), ("t1", -2.0, (; c0 = -15.0))]
for (tok, c, kw) in TURN
    c0 = kw.c0
    if c0 > 0
        Q = DP.parab2(design(tok), c; jkw(kw)...); xst = -2 * sqrt(c0 * Q.lam)
        xs = sort(vcat(NEG, [xst, xst * (1 + 1e-2), xst * (1 - 1e-2), xst * (1 + 1e-5), xst * (1 - 1e-5)]))
    else
        xs = POS
    end
    values(law(tok, c, kw), tok, c, kw, xs; ps = PS3)
end
# (3) verify3.jl, B: fixed starts with |c g0| from 24 to 91
FIXED = Any[("t-1", -35.0, (; start = :fixed, gamma0 = 1.2)), ("t-1", -20.0, (; start = :fixed, gamma0 = 2.5)), ("t0", -45.0, (; start = :fixed, gamma0 = 0.8)),
            ("t0", -70.0, (; start = :fixed, gamma0 = 1.3)), ("t1", -30.0, (; start = :fixed, gamma0 = 1.5)), ("t1", -60.0, (; start = :fixed, gamma0 = 1.0)),
            ("t1", -25.0, (; start = :fixed, gamma0 = 2.5)), ("pC0.4", -40.0, (; start = :fixed, gamma0 = 1.0)), ("t0", -24.0, (; start = :fixed, gamma0 = 1.0))]
for (tok, c, kw) in FIXED
    values(law(tok, c, kw), tok, c, kw, vcat(NEG, 0.0, POS); ps = PS3)
end
# (4) verify4.jl, V: a vector c (variance regimes)
VEC = Any[("t1", [-2.0, -15.0, -6.0], (; vol = V3)), ("t0", [-0.5, -22.0], (; vol = ([0.35], [1.0, 0.3]))),
          ("t-1", [0.0, -9.0, -3.0], (; vol = ([0.25, 0.75], [2.0, 1.0, 3.0]))), ("pC0.3,0.7", [-4.0, -4.0, -18.0], (; vol = ([0.3, 0.7], [1.0, 1.7, 0.8]))),
          ("pB0.45df", [-12.0, -1.0], (; vol = ([0.45], [1.0, 2.0]))), ("t1", [-13.5, -2.0, -30.0, -7.0], (; vol = ([0.2, 0.4, 0.8], [1.0, 0.5, 1.5, 0.9]), gls = -13.5)),
          ("t0", [-6.0, -14.0], (; vol = ([0.6], [1.0, 2.2]), start = :stationary)), ("t1", [-7.0, -1.0, -11.0], (; vol = ([0.33, 0.66], [1.0, 2.0, 1.0]), c0 = -5.0)),
          ("t0", [-3.0, -9.0, 0.0], (; vol = ([0.4, 0.8], [1.0, 0.6, 1.4]), c0 = 2.2)),
          # (eight regimes: the model by two sweeps)
          ("t1", -8.0, (; vol = (collect(1:7) ./ 8, [1.0, 1.4, 0.7, 2.0, 1.1, 0.5, 1.3, 0.9])))]
for (tok, c, kw) in VEC
    values(law(tok, c, kw), tok, c, kw, XS4; ps = [0.05, 0.5])
end
# (5) verify4.jl, C: above the unit root up to c = 12 (13 and 15 are refused, below)
for (tok, cas) in (("t-1", "DK"), ("t0", "DU"), ("t1", "DT")), c in (6.0, 9.0, 11.0, 12.0), c0 in (0.0, c)
    kw = c0 == 0 ? (;) : (; c0)
    Q = DP.parab2(design(tok), c; kw...)
    xs = vcat([DP.pquantile(Q, p) for p in (0.001, 0.05, 0.3, 0.6, 0.9)], -3.0, 0.5)
    values(law(tok, c, kw), tok, c, kw, xs; ps = [0.05, 0.5])
end
# (6) the six classical case strings at c = 0, -5, -20, -80 (ltratio_cdf, ltratio_pdf, ltratio_icdf)
XC = [-4.5, -3.4, -2.86, -2.0, -1.2, -0.5, -0.05, 0.0, 0.03, 0.6, 1.5]
for cas in ("DK", "DU", "DT", "SK", "SU", "ST"), c in (0.0, -5.0, -20.0, -80.0)
    (cas[1] == 'S' && c == 0) && continue                 # (the stationary start needs c < 0)
    xs = c <= -20 ? XC .- (cas == "DK" ? 2.0 : 3.0) * sqrt(-c / 20) : XC
    DD.empty_caches!()
    F = quiet(() -> ltratio_cdf(xs, cas, c)); f = quiet(() -> ltratio_pdf(xs, cas, c)); q = quiet(() -> ltratio_icdf([0.01, 0.05, 0.1, 0.5, 0.9], cas, c))
    println(io, "lcdf $cas $(fm(c)) - | ", fv(xs), " | ", fv(F))
    println(io, "lpdf $cas $(fm(c)) - | ", fv(xs), " | ", fv(f))
    println(io, "licdf $cas $(fm(c)) - | ", fv([0.01, 0.05, 0.1, 0.5, 0.9]), " | ", fv(q))
end
# (the case DG and a fixed start through a case string)
for (cas, c, kw) in (("DG", -10.0, (;)), ("DU", -10.0, (; g0 = 1.0)), ("DK", 0.0, (; c0 = 2.0)))
    DD.empty_caches!()
    F = quiet(() -> ltratio_cdf(XC, cas, c; kw...)); f = quiet(() -> ltratio_pdf(XC, cas, c; kw...)); q = quiet(() -> ltratio_icdf([0.05, 0.5], cas, c; kw...))
    o = optstr(kw)
    println(io, "lcdf $cas $(fm(c)) $o | ", fv(XC), " | ", fv(F))
    println(io, "lpdf $cas $(fm(c)) $o | ", fv(XC), " | ", fv(f))
    println(io, "licdf $cas $(fm(c)) $o | ", fv([0.05, 0.5]), " | ", fv(q))
end
flush(io)
# (7) Psi itself on assorted omega, both sides, for laws that take every branch of the code (monotone, turning, fixed
# start with finer panels, stationary start, regimes, above the unit root, GLS, detrending first, a break)
LS = collect(range(-40.0, 50.0; length = 31)) .+ 0.123
PSI = Any[("t0", -5.0, (;)), ("t-1", 0.0, (; c0 = 2.0)), ("t1", -10.0, (; start = :fixed, gamma0 = 1.0)), ("t0", -10.0, (; start = :stationary)),
          ("t1", [-2.0, -15.0, -6.0], (; vol = V3)), ("t0", 2.0, (;)), ("t1", -11.0, (; c0 = 3.3)), ("t0", -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4)),
          ("t-1", -20.0, (; start = :fixed, gamma0 = 2.5)), ("t0", -7.0, (; c0 = -7.0)), ("pC0.37", -10.0, (;)), ("t1", -10.0, (; gls = -13.5)),
          ("pB0.45df", -12.0, (;)), ("t-1", 9.0, (; c0 = 9.0)), ("t0", -45.0, (; start = :fixed, gamma0 = 0.8))]
for (tok, c, kw) in PSI
    id = law(tok, c, kw)
    Q = DP.parab2(design(tok), c; jkw(kw)...); W = DP.PWork(Q.r)
    for sg in (1, -1)
        vals = Float64[]
        for L in LS
            a, b = DP.psid(Q, L, sg, W); append!(vals, [real(a), imag(a), real(b), imag(b)])
        end
        println(io, "psi $id $sg | ", fv(LS), " | ", fv(vals))
    end
    flush(io)
end
# (8) the refusals: c above 12, the removed keywords (in the MATLAB programs the options engine and method)
println(io, "err dfdet_cdf t0 13 | -2 | the distribution is computed for c <= 12")
println(io, "err dfdet_cdf t0 0,13 vol=0.5/1;2 | -2 | the distribution is computed for c <= 12")
println(io, "err ltratio_cdf DU 12.5 | -2 | the distribution is computed for c <= 12")
println(io, "err ltratio_icdf DU 30 | 0.05 | the distribution is computed for c <= 12")
println(io, "err dfdet_icdf t-1 20 | 0.5 | the distribution is computed for c <= 12")
println(io, "err dfdet_pdf t1 13 c0=13 | 0 | the distribution is computed for c <= 12")
println(io, "err ltratio_cdf DU -5 engine=classical | -2 | the option engine was removed")
println(io, "err ltratio_cdf DU -5 method=double | -2 | the option method was removed")
println(io, "err dfdet_cdf t0 -5 method=paths | -2 | the option method was removed")
println(io, "err dfdet_icdf t0 -5 engine=general | 0.05 | the option engine was removed")
println(io, "err ltratio_icdf DU 0 method=single | 0.05 | the option method was removed")
println(io, "err dfdet_cdf t0 -5 rule=present | -2 | rule")
println(io, "err dfdet_cdf t0 0,-5 - | -2 | needs a volatility path")
println(io, "err ltratio_cdf DK 0 g0=2.5,verified=1 | -2 | no second evaluation")
# (a fixed start, gamma0 != 0, above c = 4 is refused, PAR_CMAX_FIXED; each message checked against Julia's)
M3 = "with a fixed start the distribution is computed for c <= 4"
for (line, f) in (("err dfdet_cdf t0 11 start=fixed,g0=1 | -2", () -> dist_cdf(trend(0), [-2.0], 11.0; start = :fixed, gamma0 = 1.0)),
                  ("err dfdet_cdf t0 4.5 start=fixed,g0=0.5 | -2", () -> dist_cdf(trend(0), [-2.0], 4.5; start = :fixed, gamma0 = 0.5)),
                  ("err dfdet_pdf t1 9 start=fixed,g0=-1 | 0", () -> dist_pdf(trend(1), [0.0], 9.0; start = :fixed, gamma0 = -1.0)),
                  ("err dfdet_icdf t-1 5 start=fixed,g0=2 | 0.5", () -> dist_quantile(trend(-1), 0.5, 5.0; start = :fixed, gamma0 = 2.0)),
                  ("err ltratio_cdf DK 6 g0=1 | 0", () -> ltratio_cdf(0.0, "DK", 6; g0 = 1.0)),
                  ("err dfdet_pdf pC0.5 7 start=fixed,g0=0.29999999999999999 | 0", () -> ltratio_pdf(0.0, perron(:C, 0.5), 7; g0 = 0.3)),
                  ("err ltratio_icdf DT 4.01 g0=1.5 | 0.05", () -> ltratio_icdf(0.05, "DT", 4.01; g0 = 1.5)),
                  ("err dfdet_cdf t0 -2,5 start=fixed,g0=1,vol=0.5/1;2 | -2", () -> dist_cdf(trend(0), [-2.0], [-2.0, 5.0]; start = :fixed, gamma0 = 1.0, vol = volpath([0.5], [1.0, 2.0]))))
    m = try; f(); "NO ERROR"; catch e; sprint(showerror, e); end
    occursin(M3, m) || error("not refused by the fixed-start limit: $line: $m")
    println(io, line, " | ", M3)
end
# (computed: c = 3 and c = 4 with a fixed start, and gamma0 = 0 (the zero start) above it)
values(law("t0", 9.0, (; start = :fixed, gamma0 = 0.0)), "t0", 9.0, (; start = :fixed, gamma0 = 0.0), XC; ps = [0.05, 0.5])
values(law("t1", 3.0, (; start = :fixed, gamma0 = 1.0)), "t1", 3.0, (; start = :fixed, gamma0 = 1.0), XC; ps = [0.05, 0.5])
DD.empty_caches!()
F = quiet(() -> ltratio_cdf(XC, "DU", 3.0; g0 = 1.5)); f = quiet(() -> ltratio_pdf(XC, "DU", 3.0; g0 = 1.5)); q = quiet(() -> ltratio_icdf([0.05, 0.5], "DU", 3.0; g0 = 1.5))
println(io, "lcdf DU 3 g0=1.5 | ", fv(XC), " | ", fv(F))
println(io, "lpdf DU 3 g0=1.5 | ", fv(XC), " | ", fv(f))
println(io, "licdf DU 3 g0=1.5 | ", fv([0.05, 0.5]), " | ", fv(q))
flush(io)
# (9) the turning side by the ray split (group 12 of par_test): the fourteen cases of the testset "the turning side: the
# ray split against the windowed split" of test/parabola.jl with its arguments (x* (1 +- 1e-3) and x* (1 +- 3%) where
# c0 > 0), the two cases "above the unit root with c0 > c" (no longer handed on), the held-out cases of
# further laws (arguments from the 1e-3 point to -0.12, or 0.12 to the 1 - 1e-3 point, and x* as above), a fixed
# start with |c g0| = 80 whose table the guard hands on (the old engines' values); after each law the break of its table
function brk(id, tok, c, kw)
    Q = DD.LAWS[first(keys(DD.LAWS))]; sg = kw.c0 > 0 ? 1 : -1
    T = Q.tabs[sg > 0 ? 1 : 2]
    T === nothing && (T = DP.tabof(Q, sg))
    println(io, "brk $id $sg | ", fm(T.lb))
end
VT = ([0.2, 0.7], [1.0, 0.4, 2.5])
T14 = Any[("t-1", 0.0, (; c0 = 2.0)), ("t0", -7.0, (; c0 = 2.0)), ("t1", -11.0, (; c0 = 3.3)), ("t-1", -2.0, (; c0 = 8.0)),
          ("t0", -6.0, (; start = :stationary, c0 = 4.0)), ("t0", -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4)),
          ("t-1", 0.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0)), ("pA0.62", -3.0, (; c0 = 2.7)), ("t1", -9.0, (; vol = VT, c0 = 1.1)),
          ("t0", 2.0, (; c0 = 2.0)), ("t0", -7.0, (; c0 = -7.0)), ("t1", -2.0, (; c0 = -15.0)), ("t1", -13.5, (; gls = -13.5, c0 = 1.6)),
          ("t0", -30.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0))]
for (tok, c, kw) in T14
    Q = DP.parab2(design(tok), c; jkw(kw)...)
    if Q.c0 > 0
        xst = -2 * sqrt(Q.lam * Q.c0)
        xs = [-7.0, -5.0, -3.5, -2.6, -1.8, -1.1, -0.6, -0.15, xst * (1 - 1e-3), xst * (1 + 1e-3), xst * 0.97, xst * 1.03]; ps = [0.001, 0.01, 0.05, 0.2]
    else
        xs = [0.15, 0.6, 1.1, 1.8, 2.6, 3.5, 5.0, 7.0]; ps = [0.8, 0.95, 0.99, 0.999]
    end
    id = law(tok, c, kw); values(id, tok, c, kw, xs; ps); brk(id, tok, c, kw)
end
# above the unit root with c0 > c: no deterministic terms, c = 7, c0 = 8 (12 points from the 1e-4 point to -0.15, x* (1 +-
# 1%)) and c = 11, c0 = 12 at the 1e-6, 1e-4 and 0.05 points (the 1e-4 point is -1.1e4)
let Q = DP.parab2(trend(-1), 7.0; c0 = 8.0)
    xs = collect(range(DP.pquantile(Q, 1e-4), -0.15, length = 12)); xst = -2 * sqrt(Q.lam * 8.0); push!(xs, xst * 0.99, xst * 1.01)
    id = law("t-1", 7.0, (; c0 = 8.0)); values(id, "t-1", 7.0, (; c0 = 8.0), xs; ps = [1e-4, 0.05]); brk(id, "t-1", 7.0, (; c0 = 8.0))
end
let Q = DP.parab2(trend(-1), 11.0; c0 = 12.0)
    xs = [DP.pquantile(Q, p) for p in (1e-6, 1e-4, 0.05)]
    id = law("t-1", 11.0, (; c0 = 12.0)); values(id, "t-1", 11.0, (; c0 = 12.0), xs; ps = [1e-4, 0.05]); brk(id, "t-1", 11.0, (; c0 = 12.0))
end
HT = Any[("t-1", -3.0, (; c0 = 1.5)), ("t0", -12.0, (; c0 = 5.0)), ("t1", 0.0, (; c0 = 0.4)), ("t2", -5.0, (; c0 = 2.2)),
         ("t0", 1.5, (; c0 = -3.0)), ("t0", -4.0, (; start = :stationary, c0 = 1.2)), ("t-1", -10.0, (; start = :fixed, gamma0 = 1.5, c0 = 3.0)),
         ("pC0.4", -5.0, (; c0 = 1.7)), ("t1", -6.0, (; vol = ([0.5], [1.0, 3.0]), c0 = -2.5)), ("t0", 4.0, (; c0 = 6.0)),
         ("t-1", 9.0, (; c0 = 10.5))]
for (tok, c, kw) in HT
    Q = DP.parab2(design(tok), c; jkw(kw)...)
    if Q.c0 > 0
        xst = -2 * sqrt(Q.lam * Q.c0)
        xs = sort!(vcat(collect(range(DP.pquantile(Q, 1e-3), -0.12, length = 9)), xst .* [1 - 1e-3, 1 + 1e-3, 0.97, 1.03])); ps = [0.001, 0.05]
    else
        xs = collect(range(0.12, DP.pquantile(Q, 1 - 1e-3), length = 9)); ps = [0.95, 0.999]
    end
    id = law(tok, c, kw); values(id, tok, c, kw, xs; ps); brk(id, tok, c, kw)
end
# (the guard: a fixed start with |c g0| = 80 on the turning side leaves the table unresolved near q = 0, 1.9e-7 against 5e-9,
# and its values there are taken from the old engines, the classical one for case DU.  Only q = -0.15: the flag is the
# table's, so that once it is set the values elsewhere go to the old engines as well, and at the median, -9.2, the
# classical engine's density, 0.8001300, is 8.4e-5 below the formula's, 0.8002142 (the derivative of F, of either
# engine), and the old engines of Julia and MATLAB differ there by 4.4e-9: a check of the old engines, not of the port)
let kw = (; start = :fixed, gamma0 = 1.0, c0 = 2.0)
    id = law("t0", -80.0, kw); values(id, "t0", -80.0, kw, [-0.15]); brk(id, "t0", -80.0, kw)
end
flush(io)
# (10) S and A (psi lines: S at L < L_b by the ray split, Psi at and above with A = 0) and the break of sixteen laws on
# their turning side, at 45 values of L from -30 to 14 and at L_b +- 0.05, L_b - 1.3, L_b - 3.1
I16 = Any[("t0", -7.0, (; c0 = 2.0)), ("t-1", 0.0, (; c0 = 2.0)), ("t1", -11.0, (; c0 = 3.3)), ("t-1", -2.0, (; c0 = 8.0)),
          ("t0", -6.0, (; start = :stationary, c0 = 4.0)), ("t0", -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4)),
          ("t-1", 0.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0)), ("pA0.62", -3.0, (; c0 = 2.7)), ("t1", -9.0, (; vol = VT, c0 = 1.1)),
          ("t0", 2.0, (; c0 = 2.0)), ("t0", -7.0, (; c0 = -7.0)), ("t1", -2.0, (; c0 = -15.0)), ("t1", -13.5, (; gls = -13.5, c0 = 1.6)),
          ("t0", -30.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0)), ("t-1", 7.0, (; c0 = 8.0)), ("t0", 4.0, (; c0 = 6.0))]
for (tok, c, kw) in I16
    id = law(tok, c, kw)
    Q = DP.parab2(design(tok), c; jkw(kw)...); W = DP.PWork(Q.r)
    sg = Q.c0 > 0 ? 1 : -1; lb = DP.tabof(Q, sg).lb
    LT = vcat(collect(range(-30.0, 14.0; length = 45)) .+ 0.0123, [lb - 0.05, lb + 0.05, lb - 1.3, lb - 3.1])
    vals = Float64[]
    for L in LT
        a, b = DP.psid(Q, L, sg, W); append!(vals, [real(a), imag(a), real(b), imag(b)])
    end
    println(io, "psi $id $sg | ", fv(LT), " | ", fv(vals))
    println(io, "brk $id $sg | ", fm(lb))
    flush(io)
end
flush(io)
# (11) the four fixes that followed the turning side (group 13 of par_test).  PS9 the nine probabilities of the checks
const PS9 = [1e-3, 0.01, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999]
function qvalues(tok, c, kw, ps)
    Q = DP.parab2(design(tok), c; jkw(kw)...)
    xs = [DP.pquantile(Q, p) for p in PS9]
    values(law(tok, c, kw), tok, c, kw, xs; ps)
end
function xvalues(tok, c, kw, es; ps = Float64[])
    Q = DP.parab2(design(tok), c; jkw(kw)...); xst = -2 * sqrt(Q.lam * kw.c0)
    values(law(tok, c, kw), tok, c, kw, xst .* (1 .+ es); ps)
end
# (a) the monotone side above the unit root with c0 = c - 1 (the peak's root factored out of the interpolated
# coefficients): the laws of the test, and nine more
for (tok, c, c0) in (("t-1", 10.0, 9.0), ("t0", 12.0, 11.0), ("t1", 10.0, 9.0), ("t-1", 10.5, 9.6), ("t0", 11.3, 10.1), ("t1", 12.0, 11.2),
                     ("t1", 9.5, 8.5), ("t2", 11.0, 10.0), ("pC0.4", 10.0, 9.2), ("t0", 12.0, 11.9), ("t0", 11.0, 0.0), ("t1", 8.0, 7.9))
    qvalues(tok, c, c0 == 0 ? (;) : (; c0), [0.01, 0.05, 0.5])
end
# (b) a fixed start with |c g0| from 50 to 120 (the noncentral phase rate unwrapped; the extrapolation near z = 0 within
# the start's scale): the laws of the test, d(r) = 1 + r at c = 0, g0 = 1, and eight more
for (tok, c, kw) in (("t0", -80.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0)), ("t0", -80.0, (; start = :fixed, gamma0 = 1.0, c0 = -2.0)),
                     ("t1", -40.0, (; start = :fixed, gamma0 = 3.0)), ("t-1", -100.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0)),
                     ("t-1", -30.0, (; start = :fixed, gamma0 = 3.0)), ("t0", -45.0, (; start = :fixed, gamma0 = 2.0)),
                     ("t1", -28.0, (; start = :fixed, gamma0 = 3.5)), ("t1", -40.0, (; start = :fixed, gamma0 = 2.5, c0 = -3.0)),
                     ("t1", -40.0, (; start = :fixed, gamma0 = 2.5, c0 = 4.0)), ("t0", -25.0, (; start = :fixed, gamma0 = -4.0)),
                     ("t0", -25.0, (; start = :fixed, gamma0 = 2.0)), ("t2", -35.0, (; start = :fixed, gamma0 = 3.0, c0 = 1.5)))
    qvalues(tok, c, kw, [0.01, 0.5, 0.99])
end
let kw = (; start = :fixed, gamma0 = 1.0)
    values(law("d1r", 0.0, kw), "d1r", 0.0, kw, [-2.0, -1.0, 0.5, 2.0]; ps = [0.05, 0.5])
end
# (c) near x* far below the unit root (A integrated on the table's leaves): the laws of the test at x* (1 + e), and seven
# more at x* (1 +- 3e-2), (1 +- 1e-2), (1 +- 1e-4)
E5 = [-1e-2, -1e-5, 0.0, 1e-5, 1e-2]; E6 = [3e-2, 1e-2, 1e-4, -1e-4, -1e-2, -3e-2]
xvalues("t-1", -80.0, (; c0 = 2.0), E5); xvalues("t1", -100.0, (; c0 = 6.0), E5)
for (tok, c, kw) in (("t-1", -70.0, (; c0 = 3.0)), ("t0", -90.0, (; c0 = 1.0)), ("t1", -50.0, (; c0 = 4.0)), ("t2", -60.0, (; c0 = 2.5)),
                     ("t-1", -100.0, (; c0 = 5.5)), ("t0", -40.0, (; start = :stationary, c0 = 2.0)), ("t-1", -15.0, (; c0 = 1.3)))
    xvalues(tok, c, kw, E6)
end
# (d) a fixed start far below the unit root on the turning side (A turning along the DE tail: the rule with Euler's
# transformation there): no deterministic terms, g0 = 2, c = -60 with c0 = 5 and 2, c = -30 with c0 = 5
for (c, c0) in ((-60.0, 5.0), (-60.0, 2.0), (-30.0, 5.0))
    qvalues("t-1", c, (; start = :fixed, gamma0 = 2.0, c0), [1e-3, 0.5, 0.999])
end
flush(io)
# (12) the fixes that hand nothing to the old engines (group 14 of par_test): the laws of their tests in test/parabola.jl,
# further laws of each kind (fixed starts far below the unit root, at c = 2.5 to 4 and c0 just below c, GLS above the
# unit root, c0 = 2c exactly), the turning side of twelve laws on a grid of 201 points from the 1e-8 point to -0.12 (or
# 0.12 to the 1 - 1e-8 point), and no deterministic terms at c = 0, c0 = 15 on 401 points across x = -36 to -33, where
# S's and A's rules in y disagreed on the break before (F off by 1.5e-5 at x = -34.9)
fx(g0) = (; start = :fixed, gamma0 = g0)
for (tok, c, kw) in (("t0", -60.0, (; fx(3.0)..., c0 = 2.0)), ("t0", -100.0, (; fx(3.0)..., c0 = 5.0)), ("t1", -100.0, (; fx(3.0)..., c0 = 5.0)),
                     ("pB0.3", -7.0, (; fx(2.0)..., c0 = 2.0)), ("t1", 3.0, (; fx(5.0)..., c0 = 7.0)),
                     ("t1", 5.0, (; gls = -13.5)), ("t1", 5.0, (; gls = -13.5, c0 = -2.0)),
                     ("t1", 3.0, fx(5.0)), ("t-1", 3.0, (; fx(5.0)..., c0 = 2.0)), ("t3", 3.0, (; fx(5.0)..., c0 = 2.0)),
                     ("t0", 3.0, (; fx(5.0)..., c0 = 2.75)), ("t-1", 3.0, (; fx(5.0)..., c0 = 2.9)),
                     ("t2", 3.5, (; c0 = 7.0)), ("t0", 2.0, (; c0 = 4.0)), ("t0", 4.0, fx(2.0)),
                     # (held-out laws)
                     ("t0", -70.0, (; fx(3.0)..., c0 = 2.0)), ("t1", -90.0, (; fx(3.0)..., c0 = -4.0)), ("t-1", -50.0, (; fx(4.0)..., c0 = 3.0)),
                     ("t0", -60.0, (; fx(3.5)..., c0 = 5.0)), ("t-1", -200.0, (; fx(5.0)..., c0 = 7.0)), ("t1", 3.5, fx(1.0)),
                     ("t0", 4.0, (; fx(2.0)..., c0 = 1.0)), ("t-1", 3.8, (; fx(0.7)..., c0 = 3.0)), ("pA0.4", 3.6, fx(1.5)),
                     ("t2", 4.0, (; fx(4.0)..., c0 = 5.5)), ("t0", 3.0, (; fx(5.0)..., c0 = 2.7)), ("t1", 2.5, (; fx(4.0)..., c0 = 2.2)),
                     ("t1", 6.0, (; gls = -13.5, c0 = 2.0)), ("t1", 1.5, (; c0 = 3.0)), ("t-1", 0.0, (; c0 = 13.0)))
    qvalues(tok, c, kw, [0.01, 0.5, 0.99])
end
# (A dies out past its break: no deterministic terms, gamma0 = 5, c = -150 and -300, c0 = 7, at five quantiles and on 200
# points from the 1e-4 point less 2 to 0)
for c in (-150.0, -300.0)
    kw = (; fx(5.0)..., c0 = 7.0); Q = DP.parab2(trend(-1), c; kw...)
    xq = [DP.pquantile(Q, p) for p in (1e-4, 0.01, 0.5, 0.99, 1 - 1e-4)]
    values(law("t-1", c, kw), "t-1", c, kw, vcat(xq, collect(range(xq[1] - 2, 0.0, length = 200))); ps = [1e-4, 0.5, 1 - 1e-4])
end
# (the turning side of twelve laws on 201 points)
for (tok, c, c0) in (("t-1", 0.0, 15.0), ("t-1", -2.0, 8.0), ("t0", 0.0, 10.0), ("t1", -5.0, 12.0), ("t-1", -10.0, 15.0), ("pB0.5", 0.0, 9.0),
                     ("t0", -5.0, 3.0), ("t1", 0.0, 1.2), ("t1", -11.0, 3.3), ("pC0.4", -5.0, 1.7), ("t0", 4.0, 6.0), ("t0", -7.0, -2.0))
    Q = DP.parab2(design(tok), c; c0)
    xs = c0 > 0 ? collect(range(DP.pquantile(Q, 1e-8), -0.12, length = 201)) : collect(range(0.12, DP.pquantile(Q, 1 - 1e-8), length = 201))
    values(law(tok, c, (; c0)), tok, c, (; c0), xs)
end
# (no deterministic terms, c = 0, c0 = 15, on 401 points across x = -36 to -33: par_test also checks that F does not fall)
values(law("t-1", 0.0, (; c0 = 15.0)), "t-1", 0.0, (; c0 = 15.0), collect(range(-36.0, -33.0, length = 401)))
# (13) a fixed start with two breaks or more (group 16 of par_test; 19 December 2026, the laws are Raymond Kan's): the
# coefficients of the fixed start's numerator from several circles (nodedata).  Before that change the formula returned
# other values in these laws, most of them without a warning.  Per law the points of his examples and the nine quantiles;
# at those points the inversion on paths agrees to 1e-12
for (tok, c, kw, xs) in (("pA0.05,0.5,0.95", 2.99, (; fx(2.0)..., c0 = 2.99), [-2.6, -2.455, -2.0]),
                         ("pA0.05,0.5,0.95", 3.0, (; fx(2.0)..., c0 = 3.0), [-2.455]),
                         ("pA0.05,0.5,0.95", 2.99, (; fx(2.0)..., c0 = 1.0), [-1.41]),
                         ("pA0.25,0.5,0.75", 3.37, (; fx(1.0)..., c0 = 3.37), [-2.5]),
                         ("pA0.3,0.7", 3.95, (; fx(1.0)..., c0 = 3.95), [-2.9]),
                         ("pB0.05,0.1,0.15", -1.0, fx(2.0), [0.0]),
                         ("pA0.05,0.1,0.15,0.2,0.25,0.3", 0.0, fx(2.0), [-1.0]),
                         ("pC0.05,0.1,0.15,0.2,0.25,0.3", -5.0, fx(2.0), [-0.3]))
    Q = quiet(() -> DP.parab2(design(tok), c; kw...))
    values(law(tok, c, kw), tok, c, kw, vcat(xs, [quiet(() -> DP.pquantile(Q, p)) for p in PS9]))
end
close(io)
println("wrote ", OUT)
