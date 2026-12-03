# NOTE (3 December 2026, evening): held_ref.txt regenerated from DFLimit.jl (src/DFPar.jl after the fixes that hand nothing
# to the old engines; a fixed start up to c = 4, so that the case string DT, c = 4, g0 = 1.5 is computed now) and
# held_output.txt is par_test on it with the native MATLAB code: 141 of 142 checks pass, the one beyond 1e-9 as before.
# NOTE (3 December 2026, later): held_ref.txt regenerated from DFLimit.jl (src/DFPar.jl after the four fixes that followed
# the turning side), run as
#     JLCAP_GB=3 jlcap --project=/path/to/DFLimit.jl matlab/validation/held/held_ref.jl
# and held_output.txt is par_test on it with the native MATLAB code (LTRATIO_SWITCH('mex', false), the MEX folder off the
# path): 134 of 135 checks pass, the one beyond 1e-9 as before (below).
# NOTE (3 December 2026): held_ref.txt regenerated from DFLimit.jl (the side where the parabola
# turns by the split closed by the ray from the turn; its psi lines of turning laws hold the new S and A), run as
#     JLCAP_GB=3 jlcap --project=/path/to/DFLimit.jl matlab/validation/held/held_ref.jl
# and held_output.txt is par_test on it with the native MATLAB code (LTRATIO_SWITCH('mex', false), the MEX folder off the
# path; the C engine of the MEX file is ported separately): 134 of 135 checks pass; the one beyond 1e-9 is the quantile at
# p = 1e-6 of an intercept, c = -0.01, stationary start (c0 = 0, the monotone side, where the port changed nothing: main's
# dfdet_par.m gives the same quantile bit for bit), 8.3e-9 relative, where the density is 5.4e-6 and F at Julia's quantile
# is off p by 2.5e-13 (the same check failed before, at 1.8e-9 by the C engine).
# NOTE (2 December 2026, later): since a fixed start above c = 3 is refused, the laws L15 (intercept, c = 9, g0 = 0.5) and L16
# (no deterministic terms, c = 11.5, g0 = 0.3) and the case string DT, c = 4, g0 = 1.5 of this script are refused; their lines
# were taken out of held_ref.txt.  held_output.txt is par_test on held_ref.txt with the MEX folder ahead on the path
# (136 of 137 checks pass; the one beyond 1e-9 is a quantile at p = 1e-6 where the density is 5e-6).
# guard_sweep_fixed_start.jl maps where a fixed start above the unit root leaves the table unresolved (the reason for the limit).
# HELD-OUT cases for the MATLAB port of the formula along parabolas (2 Dec 2026): cases that par_ref.jl does not have.
# The MATLAB side: par_test.m with this file's held_ref.txt in place of par_ref.txt (output: held_output.txt; the law L15,
# intercept, c = 9, fixed start g0 = 0.5, where both programs hand on to their old engines, left out there: guard_sweep.out).
# The reference values of the formula along parabolas for the MATLAB programs (par_test.m): the Julia package DFLimit.jl
# (src/DFPar.jl and the public functions dist_cdf, dist_pdf, dist_quantile, ltratio_cdf,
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
#     JLCAP_GB=3 jlcap --project=/path/to/DFLimit.jl matlab/validation/held/held_ref.jl
#
# (an environment with DFLimit.jl).
using DFLimit, Printf, Logging
const DD = DFLimit.DFDet
const DP = DD.DFPar
const OUT = joinpath(@__DIR__, "held_ref.txt")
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
println(io, "# reference values of the formula along parabolas, DFLimit.jl (", GITREV, "), held-out cases (held_ref.jl)")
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

# ---- held-out cases (none of these is in par_ref.jl) ----
function tryvalues(tok, c, kw, xs; ps = Float64[])
    try
        DD.empty_caches!()
        quiet(() -> dist_cdf(design(tok), [-1.0], c; jkw(kw)...))     # refused cases raise here, before a law line is written
    catch e
        println("SKIP ", tok, " c = ", c, " ", kw, ": ", sprint(showerror, e)[1:min(end, 120)]); return
    end
    values(law(tok, c, kw), tok, c, kw, xs; ps)
end
const XH = [-14.0, -7.3, -5.1, -3.7, -2.61, -1.9, -1.05, -0.52, -0.18, -1e-5, 1e-6, 0.05, 0.23, 0.66, 1.3, 2.2, 3.7, 6.0]
const PH = [1e-6, 0.025, 0.2, 0.8, 0.975, 1 - 1e-5]
H = Any[("t2", -18.0, (;)), ("pA0.3", -12.0, (; c0 = -3.0)), ("pC0.55", -22.0, (; gls = -20.0)), ("pB0.7", -6.0, (;)),
        ("t1df", -9.0, (; c0 = 1.5)), ("t-1", 5.0, (;)), ("t0", 7.5, (; c0 = 7.5)), ("t1", 10.5, (;)), ("t2", -140.0, (;)),
        ("t0", -300.0, (;)), ("t-1", -500.0, (;)), ("t1", -17.0, (; start = :stationary, c0 = 2.0)),
        ("t0", -13.0, (; start = :fixed, gamma0 = -1.1)), ("t2", -5.0, (; start = :fixed, gamma0 = 0.4, c0 = -2.0)),
        ("t0", 9.0, (; start = :fixed, gamma0 = 0.5)), ("t-1", 11.5, (; start = :fixed, gamma0 = 0.3)),
        ("t0", [-20.0, -1.0], (; vol = ([0.5], [3.0, 1.0]))),
        ("t1", [-4.0, -19.0, -1.0, -8.0, -30.0], (; vol = ([0.15, 0.3, 0.55, 0.85], [1.0, 2.5, 0.6, 1.2, 0.4]), gls = -13.5)),
        ("pA0.5", -10.0, (; vol = (collect(1:11) ./ 12, [1.0, 1.3, 0.8, 2.1, 0.5, 1.6, 0.9, 1.1, 2.4, 0.7, 1.9, 1.2]))),
        ("t-1", [-6.0, 2.0], (; vol = ([0.7], [1.0, 0.5]), c0 = 3.0)), ("t0", -0.01, (; start = :stationary)),
        ("t3", 0.0, (; c0 = 11.0)), ("pC0.2,0.8df", -15.0, (;)), ("t1", -50.0, (; c0 = -50.0)), ("t0", -4.0, (; c0 = 0.05))]
for (tok, c, kw) in H
    xs = XH
    if haskey(kw, :c0) && kw.c0 > 0
        try
            Q = DP.parab2(design(tok), c; jkw(kw)...); xst = -2 * sqrt(kw.c0 * Q.lam)
            xs = sort(vcat(XH, [xst, xst * (1 + 3e-3), xst * (1 - 3e-3), xst * (1 + 1e-7), xst * (1 - 1e-7)]))
        catch
        end
    end
    tryvalues(tok, c, kw, xs; ps = PH)
end
# case strings
XC2 = [-11.0, -6.2, -4.1, -3.3, -2.5, -1.6, -0.9, -0.2, 0.01, 0.3, 1.1, 2.4]
for (cas, c, kw) in (("DT", -140.0, (;)), ("SU", -33.0, (;)), ("ST", -0.3, (;)), ("SK", -0.001, (;)), ("DG", -3.0, (;)), ("DU", 3.0, (;)),
                     ("DT", -13.5, (; c0 = -13.5)), ("SU", -9.0, (; c0 = 1.0)), ("DK", -6.0, (; g0 = -0.8)), ("DT", 4.0, (; g0 = 1.5)), ("DG", -25.0, (; c0 = 2.0)))
    try
        DD.empty_caches!()
        F = quiet(() -> ltratio_cdf(XC2, cas, c; kw...)); f = quiet(() -> ltratio_pdf(XC2, cas, c; kw...)); q = quiet(() -> ltratio_icdf([0.001, 0.05, 0.5, 0.99], cas, c; kw...))
        o = optstr(kw)
        println(io, "lcdf $cas $(fm(c)) $o | ", fv(XC2), " | ", fv(F))
        println(io, "lpdf $cas $(fm(c)) $o | ", fv(XC2), " | ", fv(f))
        println(io, "licdf $cas $(fm(c)) $o | ", fv([0.001, 0.05, 0.5, 0.99]), " | ", fv(q))
    catch e
        println("SKIP case ", cas, " c = ", c, " ", kw, ": ", sprint(showerror, e)[1:min(end, 120)])
    end
end
# Psi on other omega
LS2 = collect(range(-33.0, 44.0; length = 23)) .+ 0.377
for (tok, c, kw) in Any[("t2", -18.0, (;)), ("pA0.3", -12.0, (; c0 = -3.0)), ("t1df", -9.0, (; c0 = 1.5)), ("t0", -13.0, (; start = :fixed, gamma0 = -1.1)),
                        ("t0", [-20.0, -1.0], (; vol = ([0.5], [3.0, 1.0]))), ("t1", 10.5, (;))]
    id = law(tok, c, kw)
    Q = DP.parab2(design(tok), c; jkw(kw)...); W = DP.PWork(Q.r)
    for sg in (1, -1)
        vals = Float64[]
        for L in LS2
            a, b = DP.psid(Q, L, sg, W); append!(vals, [real(a), imag(a), real(b), imag(b)])
        end
        println(io, "psi $id $sg | ", fv(LS2), " | ", fv(vals))
    end
end
close(io)
println("wrote ", OUT)
