# The reference values of the formula along parabolas for the MATLAB programs (par_test.m): the Julia package DFLimit.jl
# on the branch parabola-src (src/DFPar.jl and the public functions dist_cdf, dist_pdf, dist_quantile, ltratio_cdf,
# ltratio_pdf, ltratio_icdf that compute by it).  Writes par_ref.txt beside this file, one line per item:
#
#     law <id> <design> <c> <options>                      a law (a design with its c and options)
#     psi <id> <sg> | <L ...> | <re Psi> <im Psi> <re dPsi/dL> <im dPsi/dL> ...   (the turning side: S and A)
#     cdf <id> | <x ...> | <F ...>          pdf <id> | <x ...> | <f ...>          icdf <id> | <p ...> | <q ...>
#     handed <id> | <n>                     values the law handed to the old engines (its guard)
#     lcdf <case> <c> <options> | <x ...> | <F ...>      lpdf, licdf: the case strings of ltratio_*
#     err <func> <id or case> <c> | <argument> | <text the message must contain>
#
# <design> a token: t-1 .. t3 the polynomial trends (trend(p)), pA0.62, pC0.37, pC0.25,0.6 Perron's models
# (perron(:A, 0.62), ...), and with the suffix df the statistic that detrends first (detrend_first); <c> one number or
# numbers separated by commas (a vector c, with vol); <options> key=value pairs separated by commas, "-" for none, the
# values in full precision, vol=b1;b2/w1;w2;w3 (volpath(breaks, omega), the omega before their scaling).  The cases
# are those of dev/parabola_src/verify5.jl (2), dev/parabola/verify3.jl (both sections) and verify4.jl (the vector c,
# above the unit root up to 12), the six classical case strings at c = 0, -5, -20, -80, a few Psi tables, and the
# refusals.  Run from the repository root as
#
#     JLCAP_GB=3 jlcap --project=/path/to/DFLimit.jl-parabola matlab/validation/par_ref.jl
#
# (an environment with DFLimit.jl on the branch parabola-src, the worktree DFLimit.jl-parabola itself).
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
println(io, "# reference values of the formula along parabolas, DFLimit.jl branch parabola-src (", GITREV, "), written by matlab/validation/par_ref.jl")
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
# (a fixed start, gamma0 != 0, above c = 3 is refused, PAR_CMAX_FIXED; each message checked against Julia's)
M3 = "with a fixed start the distribution is computed for c <= 3"
for (line, f) in (("err dfdet_cdf t0 11 start=fixed,g0=1 | -2", () -> dist_cdf(trend(0), [-2.0], 11.0; start = :fixed, gamma0 = 1.0)),
                  ("err dfdet_cdf t0 3.5 start=fixed,g0=0.5 | -2", () -> dist_cdf(trend(0), [-2.0], 3.5; start = :fixed, gamma0 = 0.5)),
                  ("err dfdet_pdf t1 9 start=fixed,g0=-1 | 0", () -> dist_pdf(trend(1), [0.0], 9.0; start = :fixed, gamma0 = -1.0)),
                  ("err dfdet_icdf t-1 4 start=fixed,g0=2 | 0.5", () -> dist_quantile(trend(-1), 0.5, 4.0; start = :fixed, gamma0 = 2.0)),
                  ("err ltratio_cdf DK 5 g0=1 | 0", () -> ltratio_cdf(0.0, "DK", 5; g0 = 1.0)),
                  ("err dfdet_pdf pC0.5 6 start=fixed,g0=0.29999999999999999 | 0", () -> ltratio_pdf(0.0, perron(:C, 0.5), 6; g0 = 0.3)),
                  ("err ltratio_icdf DT 3.01 g0=1.5 | 0.05", () -> ltratio_icdf(0.05, "DT", 3.01; g0 = 1.5)),
                  ("err dfdet_cdf t0 -2,4 start=fixed,g0=1,vol=0.5/1;2 | -2", () -> dist_cdf(trend(0), [-2.0], [-2.0, 4.0]; start = :fixed, gamma0 = 1.0, vol = volpath([0.5], [1.0, 2.0]))))
    m = try; f(); "NO ERROR"; catch e; sprint(showerror, e); end
    occursin(M3, m) || error("not refused by the fixed-start limit: $line: $m")
    println(io, line, " | ", M3)
end
# (computed: c = 3 with a fixed start, and gamma0 = 0 (the zero start) above it)
values(law("t0", 9.0, (; start = :fixed, gamma0 = 0.0)), "t0", 9.0, (; start = :fixed, gamma0 = 0.0), XC; ps = [0.05, 0.5])
values(law("t1", 3.0, (; start = :fixed, gamma0 = 1.0)), "t1", 3.0, (; start = :fixed, gamma0 = 1.0), XC; ps = [0.05, 0.5])
DD.empty_caches!()
F = quiet(() -> ltratio_cdf(XC, "DU", 3.0; g0 = 1.5)); f = quiet(() -> ltratio_pdf(XC, "DU", 3.0; g0 = 1.5)); q = quiet(() -> ltratio_icdf([0.05, 0.5], "DU", 3.0; g0 = 1.5))
println(io, "lcdf DU 3 g0=1.5 | ", fv(XC), " | ", fv(F))
println(io, "lpdf DU 3 g0=1.5 | ", fv(XC), " | ", fv(f))
println(io, "licdf DU 3 g0=1.5 | ", fv([0.05, 0.5]), " | ", fv(q))
close(io)
println("wrote ", OUT)
