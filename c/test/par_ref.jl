# Reference values of the formula along parabolas from the Julia package (DFLimit.jl, src/DFPar.jl: the
# turning side by the ray at the turn)
# for the C test dfl_test_par.c (c/test/par_ref.txt): the public functions dist_cdf, dist_pdf, dist_quantile (designs) and ltratio_cdf,
# ltratio_pdf, ltratio_icdf (case strings), at full precision, for the cases of dev/parabola_src/verify5.jl (2),
# dev/parabola/verify3.jl (both sections), dev/parabola/verify4.jl (vector c; above the unit root up to 12), the six classical
# case strings (and DG) at c = 0, -5, -20, -80, the cases of dev/parabola/thousand2.jl on every tenth point of their grid,
# the refusals, and Psi itself (DFPar.psid) at assorted omega.
#   julia --threads=4 --project=/path/to/DFLimit.jl c/test/par_ref.jl c/test/par_ref.txt
#
# The file: one record per line, fields separated by single spaces.
#   C <id> <design> <c> <c0> <start> <gamma0> <gls> <nreg> [breaks (nreg-1)] [omega (nreg)] <hasc> [c (nreg)]
#        a case: design a token (trend:p, perronA:q:l1:..:lq, first:<design>, poly:K:deg:c_00:..:c_degK one polynomial piece
#        on [0, 1], the coefficients of r^0..r^deg of each regressor), start 0 zero, 1 fixed, 2 stationary, gls NaN
#        for least squares; nreg 0 without a volatility path
#   K <id> <case string> <c> <c0> <g0>                     a case string (the router: ltratio_*)
#   F <id> <x> <value> / f <id> <x> <value> / Q <id> <p> <value>
#   P <id> <L> <sg> <Re Psi> <Im Psi> <Re dPsi> <Im dPsi>  (Psi and dPsi/dL; on the turning side S and A)
#   B <id> <sg> <L_b>                                       the break of the turning side's table (DFPar.turnbreak; Inf: none)
#   R <fn> <id> <arg> <message>                            a refusal (fn: cdf, pdf, quantile; arg x or p)
#   N <id> <neng>                                           values handed on by the guard over the case's calls (law cache)
#   X <id>                                                  the case is a law beyond the users' limit, evaluated through the
#                                                           law itself (DFPar.parab2, pcdf, ppdf, pquantile)
#   MONO <id>                                               the case's F must increase over its points in [-36, -33]
using DFLimit, Printf
const DD = DFLimit.DFDet
const DP = DFLimit.DFDet.DFPar
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
out = open(ARGS[1], "w")
fmt(x) = isnan(x) ? "NaN" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : repr(Float64(x))
dtok(D) = D isa Tuple ? (D[1] == :first ? "first:" * dtok(D[2]) : D[1] == :trend ? "trend:$(D[2])" :
                         D[1] == :poly ? "poly:$(D[2]):$(D[3]):" * join(fmt.(D[4]), ":") : "perron$(D[2]):$(length(D[3])):" * join(fmt.(D[3]), ":")) : error()
mkD(D) = D[1] == :first ? detrend_first(mkD(D[2])) : D[1] == :trend ? trend(D[2]) :
         D[1] == :poly ? Determ([0.0, 1.0], [reshape(Float64.(D[4]), D[3] + 1, D[2])], "poly") :
         (length(D[3]) == 1 ? perron(D[2], D[3][1]) : perron(D[2], D[3]))
POLY(K, deg, cf) = (:poly, K, deg, cf); T(p) = (:trend, p); PA(l...) = (:perron, :A, collect(l)); PB(l...) = (:perron, :B, collect(l)); PC(l...) = (:perron, :C, collect(l)); FI(d) = (:first, d)
const ID = Ref(0)
# a design case: returns the id after writing its C line; kw as dist_cdf's (c0, start, gamma0, gls, vol)
function defcase(Dt, c, kw; vb = nothing, vo = nothing)
    ID[] += 1; id = ID[]
    st = get(kw, :start, :zero); stc = st == :zero ? 0 : st == :fixed ? 1 : 2
    gl = get(kw, :gls, nothing)
    s = "C $id $(dtok(Dt)) $(c isa Real ? fmt(c) : "NaN") $(fmt(get(kw, :c0, 0.0))) $stc $(fmt(get(kw, :gamma0, 0.0))) $(gl === nothing ? "NaN" : fmt(gl))"
    if vb === nothing
        s *= " 0"
    else
        s *= " $(length(vo)) " * join(fmt.(vb), " ") * (isempty(vb) ? "" : " ") * join(fmt.(vo), " ")
        s *= c isa Real ? " 0" : " 1 " * join(fmt.(c), " ")
    end
    println(out, s); id
end
function vals(id, Dt, c, kw, xs; ps = Float64[])
    D = mkD(Dt)
    F = quiet(() -> dist_cdf(D, xs, c; kw...)); f = quiet(() -> dist_pdf(D, xs, c; kw...))
    for (x, v) in zip(xs, F); println(out, "F $id $(fmt(x)) $(fmt(v))"); end
    for (x, v) in zip(xs, f); println(out, "f $id $(fmt(x)) $(fmt(v))"); end
    for p in ps; q = quiet(() -> dist_quantile(D, p, c; kw...)); println(out, "Q $id $(fmt(p)) $(fmt(q))"); end
    flush(out)
end
function handed(id, Dt, c, kw)
    Q = quiet(() -> DD.par_law(mkD(Dt), c, Float64(get(kw, :c0, 0.0)), get(kw, :start, :zero), Float64(get(kw, :gamma0, 0.0)), get(kw, :gls, nothing), get(kw, :vol, nothing)))
    println(out, "N $id $(Q.neng)")
end
println(Threads.nthreads(), " thread(s); ", first(split(read(`pmset -g batt`, String), '\n')))
t0 = time()

# ---- (1) dev/parabola_src/verify5.jl, section (2) ----
V3b = [0.2, 0.7]; V3o = [1.0, 0.4, 2.5]
XS5 = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, 0.0, 0.09, 0.41, 0.95, 1.7, 2.9]
C5 = Any[
 (PC(0.37), -30.0, (;), nothing, nothing),
 (T(3), -15.0, (;), nothing, nothing),
 (T(1), -25.0, (; gls = -13.5), nothing, nothing),
 (T(0), -2.5, (; start = :stationary), nothing, nothing),
 (T(0), -8.0, (; start = :fixed, gamma0 = 0.7), nothing, nothing),
 (T(1), -11.0, (; c0 = 3.3), nothing, nothing),
 (T(-1), -2.0, (; c0 = 8.0), nothing, nothing),
 (T(0), -7.0, (; c0 = -7.0), nothing, nothing),
 (FI(PB(0.45)), [-12.0, -1.0], (;), [0.45], [1.0, 2.0]),
 (T(1), [-2.0, -15.0, -6.0], (;), V3b, V3o),
 (T(0), 9.0, (;), nothing, nothing),
]
for (Dt, c, kw, vb, vo) in C5
    kw2 = vb === nothing ? kw : (; kw..., vol = volpath(vb, vo))
    id = defcase(Dt, c, kw; vb, vo)
    vals(id, Dt, c, kw2, XS5; ps = [0.01, 0.05, 0.5]); handed(id, Dt, c, kw2)
end
println("verify5 done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (2) dev/parabola/verify3.jl ----
NEG = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, -0.013]
POS = [0.004, 0.09, 0.41, 0.95, 1.7, 2.9, 4.6]
PS = [1e-4, 0.01, 0.05, 0.5, 0.95, 0.999]
TURN = Any[
 (T(0), 0.0, (; c0 = 1.2), nothing, nothing),
 (T(1), -11.0, (; c0 = 3.3), nothing, nothing),
 (T(-1), -2.0, (; c0 = 8.0), nothing, nothing),
 (T(-1), 1.0, (; c0 = 3.0), nothing, nothing),
 (T(-1), -80.0, (; c0 = 2.0), nothing, nothing),
 (T(0), -35.0, (; c0 = 6.0), nothing, nothing),
 (T(3), -7.0, (; c0 = 0.8), nothing, nothing),
 (PA(0.62), -3.0, (; c0 = 2.7), nothing, nothing),
 (T(1), -13.5, (; gls = -13.5, c0 = 1.6), nothing, nothing),
 (T(0), -6.0, (; start = :stationary, c0 = 4.0), nothing, nothing),
 (T(1), -9.0, (; c0 = 1.1), V3b, V3o),
 (T(0), -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4), nothing, nothing),
 (T(-1), -4.0, (; start = :fixed, gamma0 = 1.7, c0 = 0.9), nothing, nothing),
 (PC(0.25, 0.6), -7.0, (; c0 = -4.0), nothing, nothing),
 (T(0), -7.0, (; c0 = -7.0), nothing, nothing),
 (T(1), -2.0, (; c0 = -15.0), nothing, nothing),
]
for (Dt, c, kw, vb, vo) in TURN
    kw2 = vb === nothing ? kw : (; kw..., vol = volpath(vb, vo))
    c0 = kw.c0
    if c0 > 0
        Q = quiet(() -> DP.parab2(mkD(Dt), c; kw2...)); xst = -2 * sqrt(c0 * Q.lam)
        xs = sort(vcat(NEG, [xst, xst * (1 + 1e-2), xst * (1 - 1e-2), xst * (1 + 1e-5), xst * (1 - 1e-5)]))
    else
        xs = POS
    end
    id = defcase(Dt, c, kw; vb, vo)
    vals(id, Dt, c, kw2, xs; ps = PS); handed(id, Dt, c, kw2)
end
println("verify3 turn done ", round(time() - t0; digits = 1)); flush(stdout)
FIXED = Any[
 (T(-1), -35.0, (; start = :fixed, gamma0 = 1.2)),
 (T(-1), -20.0, (; start = :fixed, gamma0 = 2.5)),
 (T(0), -45.0, (; start = :fixed, gamma0 = 0.8)),
 (T(0), -70.0, (; start = :fixed, gamma0 = 1.3)),
 (T(1), -30.0, (; start = :fixed, gamma0 = 1.5)),
 (T(1), -60.0, (; start = :fixed, gamma0 = 1.0)),
 (T(1), -25.0, (; start = :fixed, gamma0 = 2.5)),
 (PC(0.4), -40.0, (; start = :fixed, gamma0 = 1.0)),
 (T(0), -24.0, (; start = :fixed, gamma0 = 1.0)),
]
for (Dt, c, kw) in FIXED
    id = defcase(Dt, c, kw)
    vals(id, Dt, c, kw, vcat(NEG, 0.0, POS); ps = PS); handed(id, Dt, c, kw)
end
println("verify3 fixed done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (3) dev/parabola/verify4.jl: a vector c; above the unit root up to 12 ----
XS4 = [-9.0, -6.5, -4.4, -3.1, -2.2, -1.3, -0.77, -0.31, -0.07, -0.013, 0.0, 0.004, 0.09, 0.41, 0.95, 1.7, 2.9]
VEC = Any[
 (T(1), [-2.0, -15.0, -6.0], (;), [0.2, 0.7], [1.0, 0.4, 2.5]),
 (T(0), [-0.5, -22.0], (;), [0.35], [1.0, 0.3]),
 (T(-1), [0.0, -9.0, -3.0], (;), [0.25, 0.75], [2.0, 1.0, 3.0]),
 (PC(0.3, 0.7), [-4.0, -4.0, -18.0], (;), [0.3, 0.7], [1.0, 1.7, 0.8]),
 (FI(PB(0.45)), [-12.0, -1.0], (;), [0.45], [1.0, 2.0]),
 (T(1), [-13.5, -2.0, -30.0, -7.0], (; gls = -13.5), [0.2, 0.4, 0.8], [1.0, 0.5, 1.5, 0.9]),
 (T(0), [-6.0, -14.0], (; start = :stationary), [0.6], [1.0, 2.2]),
 (T(1), [-7.0, -1.0, -11.0], (; c0 = -5.0), [0.33, 0.66], [1.0, 2.0, 1.0]),
 (T(0), [-3.0, -9.0, 0.0], (; c0 = 2.2), [0.4, 0.8], [1.0, 0.6, 1.4]),
]
for (Dt, c, kw, vb, vo) in VEC
    kw2 = (; kw..., vol = volpath(vb, vo))
    id = defcase(Dt, c, kw; vb, vo)
    vals(id, Dt, c, kw2, XS4; ps = [0.05, 0.5]); handed(id, Dt, c, kw2)
end
println("verify4 vec done ", round(time() - t0; digits = 1)); flush(stdout)
for (cas, Dt) in (("DK", T(-1)), ("DU", T(0)), ("DT", T(1))), c in (6.0, 9.0, 11.0, 12.0), c0 in (0.0, c)
    D = mkD(Dt)
    qs = quiet(() -> [dist_quantile(D, p, c; c0) for p in (0.001, 0.05, 0.3, 0.6, 0.9)])
    id = defcase(Dt, c, (; c0))
    for (p, q) in zip((0.001, 0.05, 0.3, 0.6, 0.9), qs); println(out, "Q $id $(fmt(p)) $(fmt(q))"); end
    vals(id, Dt, c, (; c0), vcat(qs, -3.0, 0.5)); handed(id, Dt, c, (; c0))
end
println("verify4 above done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (4) the classical case strings (the router: ltratio_*) ----
XK = [-5.0, -3.4, -2.86, -2.0, -1.2, -0.5, -0.05, 0.0, 0.07, 0.6, 1.5, 3.0]
for cas in ("DK", "DU", "DT", "SK", "SU", "ST", "DG"), c in (0.0, -5.0, -20.0, -80.0)
    ID[] += 1; id = ID[]
    println(out, "K $id $cas $(fmt(c)) 0.0 0.0")
    if cas[1] == 'S' && c == 0
        m = try; ltratio_cdf(-2.0, cas, c); "NO ERROR"; catch e; sprint(showerror, e); end
        println(out, "R cdf $id -2.0 ", replace(m, '\n' => ' '))
        continue
    end
    F = quiet(() -> ltratio_cdf(XK, cas, c)); f = quiet(() -> ltratio_pdf(XK, cas, c))
    for (x, v) in zip(XK, F); println(out, "F $id $(fmt(x)) $(fmt(v))"); end
    for (x, v) in zip(XK, f); println(out, "f $id $(fmt(x)) $(fmt(v))"); end
    for p in (0.01, 0.05, 0.1, 0.5, 0.9); println(out, "Q $id $(fmt(p)) $(fmt(quiet(() -> ltratio_icdf(p, cas, c))))"); end
    flush(out)
end
# (case strings with c0 and a fixed start)
for (cas, c, c0, g0) in (("DU", -5.0, 2.0, 0.0), ("DK", 0.0, 2.0, 1.0), ("DT", -10.0, -3.0, 0.0), ("DU", -10.0, 0.0, 1.0), ("ST", -10.0, 1.5, 0.0))
    ID[] += 1; id = ID[]
    println(out, "K $id $cas $(fmt(c)) $(fmt(c0)) $(fmt(g0))")
    F = quiet(() -> ltratio_cdf(XK, cas, c; c0, g0)); f = quiet(() -> ltratio_pdf(XK, cas, c; c0, g0))
    for (x, v) in zip(XK, F); println(out, "F $id $(fmt(x)) $(fmt(v))"); end
    for (x, v) in zip(XK, f); println(out, "f $id $(fmt(x)) $(fmt(v))"); end
    for p in (0.05, 0.5); println(out, "Q $id $(fmt(p)) $(fmt(quiet(() -> ltratio_icdf(p, cas, c; c0, g0))))"); end
end
println("case strings done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (5) the cases of dev/parabola/thousand2.jl, every tenth point of the grid of 1,000 ----
VOL200b = collect(range(0.005, 0.995; length = 199)); VOL200o = [1.0 + 0.5 * sin(6 * k / 200) for k in 1:200]
TH = Any[
 (T(-1), 0.0, (;), nothing, nothing), (T(0), 0.0, (;), nothing, nothing), (T(1), 0.0, (;), nothing, nothing),
 (T(1), -10.0, (;), nothing, nothing), (T(1), -80.0, (;), nothing, nothing), (T(0), 2.0, (;), nothing, nothing),
 (T(0), -10.0, (; start = :stationary), nothing, nothing), (T(0), -10.0, (; start = :fixed, gamma0 = 1.0), nothing, nothing),
 (T(1), -10.0, (; gls = -13.5), nothing, nothing), (PC(0.5), 0.0, (;), nothing, nothing), (PC(0.5), -10.0, (;), nothing, nothing),
 (PC(0.3, 0.7), -20.0, (;), nothing, nothing), (T(1), -10.0, (;), [0.3], [1.0, 3.0]), (T(1), -10.0, (;), VOL200b, VOL200o),
 (T(0), -5.0, (; c0 = -5.0), nothing, nothing), (T(1), -10.0, (; c0 = -10.0), nothing, nothing),
]
for (Dt, c, kw, vb, vo) in TH
    kw2 = vb === nothing ? kw : (; kw..., vol = volpath(vb, vo))
    D = mkD(Dt)
    qq = quiet(() -> [dist_quantile(D, pk, c; kw2...) for pk in (1e-6, 5e-4, 1 - 5e-4, 1 - 1e-6)])
    grid = vcat(collect(range(qq[1], qq[2], length = 51))[1:50], collect(range(qq[2], qq[3], length = 900)), collect(range(qq[3], qq[4], length = 51))[2:51])
    id = defcase(Dt, c, kw; vb, vo)
    for (p, q) in zip((1e-6, 5e-4, 1 - 5e-4, 1 - 1e-6), qq); println(out, "Q $id $(fmt(p)) $(fmt(q))"); end
    vals(id, Dt, c, kw2, grid[5:10:1000]); handed(id, Dt, c, kw2)
end
println("thousand2 done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (6) the refusals ----
refuse(f) = try; f(); "NO ERROR"; catch e; replace(sprint(showerror, e), '\n' => ' '); end
id = defcase(T(0), 13.0, (;)); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(0), [-2.0], 13.0)))
id = defcase(T(0), 12.5, (;)); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(0), [-2.0], 12.5)))
id = defcase(T(1), 13.0, (; c0 = 13.0)); println(out, "R pdf $id 0.0 ", refuse(() -> dist_pdf(trend(1), [0.0], 13.0; c0 = 13.0)))
id = defcase(T(-1), 20.0, (;)); println(out, "R quantile $id 0.5 ", refuse(() -> dist_quantile(trend(-1), 0.5, 20.0)))
id = defcase(T(0), [0.0, 13.0], (;); vb = [0.5], vo = [1.0, 2.0]); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(0), [-2.0], [0.0, 13.0]; vol = volpath([0.5], [1.0, 2.0]))))
id = defcase(PC(0.5), 14.0, (;)); println(out, "R pdf $id 0.0 ", refuse(() -> ltratio_pdf(0.0, perron(:C, 0.5), 14)))
id = defcase(T(0), -600.0, (;)); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(0), [-2.0], -600.0)))
id = defcase(T(1), 11.0, (; start = :fixed, gamma0 = 1.0)); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(1), [-2.0], 11.0; start = :fixed, gamma0 = 1.0)))
id = defcase(T(0), -5e-5, (; start = :stationary)); println(out, "R cdf $id -2.0 ", refuse(() -> dist_cdf(trend(0), [-2.0], -5e-5; start = :stationary)))
for (cas, c) in (("DU", 12.5), ("DK", 16.0)); ID[] += 1; println(out, "K $(ID[]) $cas $(fmt(c)) 0.0 0.0"); println(out, "R cdf $(ID[]) 0.0 ", refuse(() -> ltratio_cdf(0.0, cas, c))); end
ID[] += 1; println(out, "K $(ID[]) DU 30.0 0.0 0.0"); println(out, "R quantile $(ID[]) 0.05 ", refuse(() -> ltratio_icdf(0.05, "DU", 30)))
ID[] += 1; println(out, "K $(ID[]) SU -5.0 0.0 1.0"); println(out, "R cdf $(ID[]) -2.0 ", refuse(() -> ltratio_cdf(-2.0, "SU", -5.0; g0 = 1.0)))
# (12 computes, as in verify5)
id = defcase(T(0), 12.0, (;)); vals(id, T(0), 12.0, (;), [-2.0, -1.0, 0.5])
ID[] += 1; println(out, "K $(ID[]) DK 12.0 12.0 0.0")
for x in (0.5, -1.0); println(out, "F $(ID[]) $(fmt(x)) $(fmt(quiet(() -> ltratio_cdf(x, "DK", 12; c0 = 12))))"); end
println("refusals done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (7) Psi itself (DFPar.psid) at assorted omega, both sides ----
PSIC = Any[
 (T(0), -5.0, (;), nothing, nothing), (T(-1), 0.0, (; c0 = 2.0), nothing, nothing), (T(1), -10.0, (; start = :stationary), nothing, nothing),
 (T(0), -10.0, (; start = :fixed, gamma0 = 1.0), nothing, nothing), (T(0), -30.0, (; start = :fixed, gamma0 = 1.0), nothing, nothing),
 (T(1), -9.0, (; c0 = 1.1), V3b, V3o), (T(1), -10.0, (;), VOL200b, VOL200o), (T(0), 2.0, (;), nothing, nothing),
 (T(1), -25.0, (; gls = -13.5, c0 = -3.0), nothing, nothing), (FI(PB(0.45)), -12.0, (; c0 = 0.7), nothing, nothing),
 (T(-1), 9.0, (; c0 = 9.0), nothing, nothing), (T(0), -80.0, (; c0 = 2.0), nothing, nothing),
]
Ls = [-44.0, -30.0, -17.5, -9.3, -4.1, -1.7, -0.3, 0.0, 0.45, 1.9, 3.3, 6.2, 9.9, 14.0, 21.5, 33.0, 47.0, 53.5]
for (Dt, c, kw, vb, vo) in PSIC
    kw2 = vb === nothing ? kw : (; kw..., vol = volpath(vb, vo))
    Q = quiet(() -> DP.parab2(mkD(Dt), c; kw2...)); W = DP.PWork(Q.r)
    id = defcase(Dt, c, kw; vb, vo)
    for L in Ls, sg in (1, -1)
        v, d = DP.psid(Q, L, sg, W)
        println(out, "P $id $(fmt(L)) $sg $(fmt(real(v))) $(fmt(imag(v))) $(fmt(real(d))) $(fmt(imag(d)))")
    end
    println(out, "G $id $(length(Q.z)) $(Q.r) $(fmt(Q.lam)) $(fmt(Q.Rt)) $(fmt(Q.taum)) $(Q.ndirect) $(length(Q.edges))")
end
println("Psi done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (8) laws on which the guard trips (values handed to the old engines; the count in the N lines), and neighbours ----
XG = [-4.0, -2.5, -1.5, -0.5, 0.05, 0.6, 1.5, 3.0]
GL = Any[(T(-1), -50.0, (; start = :fixed, gamma0 = 2.0)), (T(-1), -60.0, (; start = :fixed, gamma0 = 2.0)),
         (T(-1), -80.0, (; start = :fixed, gamma0 = 1.8)), (T(0), -100.0, (; start = :fixed, gamma0 = 1.5)),
         (T(0), -90.0, (; start = :fixed, gamma0 = 1.3)), (T(1), -60.0, (; start = :fixed, gamma0 = 2.5)),
         (T(1), -40.0, (; start = :fixed, gamma0 = 3.0)), (T(1), -100.0, (; start = :fixed, gamma0 = 2.0)),
         (T(0), -150.0, (; start = :fixed, gamma0 = 1.0)), (T(-1), 10.0, (; c0 = 9.5)), (T(-1), 11.0, (; c0 = 10.8)),
         (T(-1), 12.0, (; c0 = 11.9)), (T(-1), 7.0, (; c0 = 7.3)), (T(-1), 9.0, (; c0 = 9.4)), (T(-1), 12.0, (; c0 = 12.5))]
for (Dt, c, kw) in GL
    id = defcase(Dt, c, kw)
    vals(id, Dt, c, kw, XG); handed(id, Dt, c, kw)
end
for (c0, x) in ((9.0, 3e3), (10.5, -200.0))
    id = defcase(T(-1), 10.0, (; c0))
    vals(id, T(-1), 10.0, (; c0), [x, -2.0, 0.5, 2.0]); handed(id, T(-1), 10.0, (; c0))
end
println("guard laws done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (9) a fixed start (gamma0 != 0) above c = 4 is refused (PAR_CMAX_FIXED; 3 before December 2026); c = 3 and 4, and
# gamma0 = 0 (the zero start) at c = 9, are computed ----
const M3 = "with a fixed start the distribution is computed for c <= 4"
function refuse3(f)
    m = refuse(f); occursin(M3, m) || error("not refused by the fixed-start limit: $m"); m
end
id = defcase(T(0), 4.5, (; start = :fixed, gamma0 = 0.5)); println(out, "R cdf $id -2.0 ", refuse3(() -> dist_cdf(trend(0), [-2.0], 4.5; start = :fixed, gamma0 = 0.5)))
id = defcase(T(1), 9.0, (; start = :fixed, gamma0 = -1.0)); println(out, "R pdf $id 0.0 ", refuse3(() -> dist_pdf(trend(1), [0.0], 9.0; start = :fixed, gamma0 = -1.0)))
id = defcase(T(-1), 5.0, (; start = :fixed, gamma0 = 2.0)); println(out, "R quantile $id 0.5 ", refuse3(() -> dist_quantile(trend(-1), 0.5, 5.0; start = :fixed, gamma0 = 2.0)))
ID[] += 1; println(out, "K $(ID[]) DK 6.0 0.0 1.0"); println(out, "R cdf $(ID[]) 0.0 ", refuse3(() -> ltratio_cdf(0.0, "DK", 6; g0 = 1.0)))
id = defcase(PC(0.5), 7.0, (; start = :fixed, gamma0 = 0.3)); println(out, "R pdf $id 0.0 ", refuse3(() -> ltratio_pdf(0.0, perron(:C, 0.5), 7; g0 = 0.3)))
ID[] += 1; println(out, "K $(ID[]) DT 4.01 0.0 1.5"); println(out, "R quantile $(ID[]) 0.05 ", refuse3(() -> ltratio_icdf(0.05, "DT", 4.01; g0 = 1.5)))
id = defcase(T(0), [-2.0, 5.0], (; start = :fixed, gamma0 = 1.0); vb = [0.5], vo = [1.0, 2.0]); println(out, "R cdf $id -2.0 ", refuse3(() -> dist_cdf(trend(0), [-2.0], [-2.0, 5.0]; start = :fixed, gamma0 = 1.0, vol = volpath([0.5], [1.0, 2.0]))))
XF = [-4.0, -2.5, -1.2, -0.3, 0.05, 0.5, 1.5, 3.0]
ID[] += 1; println(out, "K $(ID[]) DU 3.0 0.0 1.5")
for x in XF; println(out, "F $(ID[]) $(fmt(x)) $(fmt(quiet(() -> ltratio_cdf(x, "DU", 3; g0 = 1.5))))"); end
for x in XF; println(out, "f $(ID[]) $(fmt(x)) $(fmt(quiet(() -> ltratio_pdf(x, "DU", 3; g0 = 1.5))))"); end
for p in (0.05, 0.5); println(out, "Q $(ID[]) $(fmt(p)) $(fmt(quiet(() -> ltratio_icdf(p, "DU", 3; g0 = 1.5))))"); end
id = defcase(T(0), 9.0, (; start = :fixed, gamma0 = 0.0)); vals(id, T(0), 9.0, (; start = :fixed, gamma0 = 0.0), XF; ps = [0.05, 0.5]); handed(id, T(0), 9.0, (; start = :fixed, gamma0 = 0.0))
id = defcase(T(1), 3.0, (; start = :fixed, gamma0 = 1.0)); vals(id, T(1), 3.0, (; start = :fixed, gamma0 = 1.0), XF; ps = [0.05, 0.5]); handed(id, T(1), 3.0, (; start = :fixed, gamma0 = 1.0))
id = defcase(T(0), 4.0, (; start = :fixed, gamma0 = 2.0)); vals(id, T(0), 4.0, (; start = :fixed, gamma0 = 2.0), [10.0, 30.0, 60.0]); handed(id, T(0), 4.0, (; start = :fixed, gamma0 = 2.0))
println("fixed-start limit done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (10) the turning side by the ray at the turn: the fourteen cases of the testset "the turning
# side: the ray split against the windowed split" of test/parabola.jl and eleven more designs, starts and c; on the turning
# side ten points from the 1e-4 point to -0.15 (c0 > 0, with x* (1 +- 1e-3) and x* (1 +- 3%)) or from 0.15 to the 1 - 1e-4
# point (c0 < 0), three in the gap and on the other side; quantiles; the break of each side's table (B lines); S and A
# (DFPar.psid) at L about the break for twelve of them; the guard's count ----
TURNR = Any[
 (T(-1), 0.0, (; c0 = 2.0), nothing, nothing), (T(0), -7.0, (; c0 = 2.0), nothing, nothing), (T(1), -11.0, (; c0 = 3.3), nothing, nothing),
 (T(-1), -2.0, (; c0 = 8.0), nothing, nothing), (T(0), -6.0, (; start = :stationary, c0 = 4.0), nothing, nothing),
 (T(0), -8.0, (; start = :fixed, gamma0 = 0.6, c0 = 2.4), nothing, nothing), (T(-1), 0.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0), nothing, nothing),
 (PA(0.62), -3.0, (; c0 = 2.7), nothing, nothing), (T(1), -9.0, (; c0 = 1.1), [0.2, 0.7], [1.0, 0.4, 2.5]),
 (T(0), 2.0, (; c0 = 2.0), nothing, nothing), (T(0), -7.0, (; c0 = -7.0), nothing, nothing), (T(1), -2.0, (; c0 = -15.0), nothing, nothing),
 (T(1), -13.5, (; gls = -13.5, c0 = 1.6), nothing, nothing), (T(0), -30.0, (; start = :fixed, gamma0 = 1.0, c0 = 2.0), nothing, nothing),
 (T(-1), -3.0, (; c0 = 1.5), nothing, nothing), (T(0), -12.0, (; c0 = 5.0), nothing, nothing), (T(1), 0.0, (; c0 = 0.4), nothing, nothing),
 (T(2), -5.0, (; c0 = 2.2), nothing, nothing), (T(0), 1.5, (; c0 = -3.0), nothing, nothing), (T(0), -4.0, (; start = :stationary, c0 = 1.2), nothing, nothing),
 (T(-1), -10.0, (; start = :fixed, gamma0 = 1.5, c0 = 3.0), nothing, nothing), (PC(0.4), -5.0, (; c0 = 1.7), nothing, nothing),
 (T(1), -6.0, (; c0 = -2.5), [0.5], [1.0, 3.0]), (T(0), 4.0, (; c0 = 6.0), nothing, nothing), (T(-1), 9.0, (; c0 = 10.5), nothing, nothing),
]
PSIT = Set([1, 2, 3, 5, 6, 9, 11, 12, 14, 17, 21, 24])     # (the laws with S and A on P lines)
for (k, (Dt, c, kw, vb, vo)) in enumerate(TURNR)
    kw2 = vb === nothing ? kw : (; kw..., vol = volpath(vb, vo))
    Q = quiet(() -> DP.parab2(mkD(Dt), c; kw2...)); c0 = kw.c0
    if c0 > 0
        xst = -2 * sqrt(c0 * Q.lam); a = quiet(() -> DP.pquantile(Q, 1e-4))
        xs = vcat(collect(range(a, -0.15, length = 10)), xst .* [1 - 1e-3, 1 + 1e-3, 0.97, 1.03], [-0.05, 0.05, 0.6]); ps = [0.01, 0.05, 0.5]
    else
        b = quiet(() -> DP.pquantile(Q, 1 - 1e-4))
        xs = vcat(collect(range(0.15, b, length = 10)), [-1.0, -0.05, 0.05]); ps = [0.5, 0.95, 0.99]
    end
    id = defcase(Dt, c, kw; vb, vo)
    vals(id, Dt, c, kw2, xs; ps); handed(id, Dt, c, kw2)
    for sg in (1, -1); println(out, "B $id $sg $(fmt(DP.tabof(Q, sg).lb))"); end
    if k in PSIT
        sg = c0 > 0 ? 1 : -1; lb = DP.tabof(Q, sg).lb; W = DP.PWork(Q.r)
        for L in sort(vcat([-9.0, -6.5, -4.0, -2.5, -1.2, 0.0, 1.3, 2.5, 4.0, 7.0], lb .+ [-0.3, -0.02, 0.02, 0.3]))
            for s in (sg, -sg)
                v, d = DP.psid(Q, L, s, W)
                println(out, "P $id $(fmt(L)) $s $(fmt(real(v))) $(fmt(imag(v))) $(fmt(real(d))) $(fmt(imag(d)))")
            end
        end
    end
    flush(out)
end
# (above the unit root with c0 > c: no longer handed on; c = 11, c0 = 12 at the far points, the 1e-4 point near -1.1e4)
Q = quiet(() -> DP.parab2(trend(-1), 7.0; c0 = 8.0)); xst = -2 * sqrt(Q.lam * 8.0)
xs = vcat(collect(range(quiet(() -> DP.pquantile(Q, 1e-4)), -0.15, length = 12)), xst * 0.99, xst * 1.01)
id = defcase(T(-1), 7.0, (; c0 = 8.0)); vals(id, T(-1), 7.0, (; c0 = 8.0), xs; ps = [0.05, 0.5]); handed(id, T(-1), 7.0, (; c0 = 8.0))
for sg in (1, -1); println(out, "B $id $sg $(fmt(DP.tabof(Q, sg).lb))"); end
Q = quiet(() -> DP.parab2(trend(-1), 11.0; c0 = 12.0))
xs = [quiet(() -> DP.pquantile(Q, p)) for p in (1e-6, 1e-4, 0.05)]
id = defcase(T(-1), 11.0, (; c0 = 12.0)); vals(id, T(-1), 11.0, (; c0 = 12.0), xs; ps = [1e-4, 0.05]); handed(id, T(-1), 11.0, (; c0 = 12.0))
for sg in (1, -1); println(out, "B $id $sg $(fmt(DP.tabof(Q, sg).lb))"); end
println("turning side done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (11) four fixes after the turning side (DFLimit.jl, src/DFPar.jl): the monotone side above the unit root with c0 < c
# (the peak's root factored out of the interpolated coefficients), a fixed start with large |c g0| (the noncentral phase rate
# unwrapped, the extrapolation near z = 0 within the start's scale), near x* (A integrated in L on the table's leaves), and A
# turning along the tail of its rule in y (the rule with Euler's transformation there).  The laws of the new testsets of
# test/parabola.jl, eighteen held-out laws at their nine quantiles, the counterexample of the last fix, seven laws near x*;
# per law F and f, quantiles, the guard's count, the breaks ----
PS9 = [1e-3, 0.01, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999]
qpts(D, c, kw, ps) = (Q = quiet(() -> DP.parab2(mkD(D), c; kw...)); [quiet(() -> DP.pquantile(Q, p)) for p in ps])
function xspts(D, c, kw, es)
    Q = quiet(() -> DP.parab2(mkD(D), c; kw...)); xst = -2 * sqrt(Q.lam * kw.c0); [xst * (1 + e) for e in es]
end
function law11(Dt, c, kw, xs; ps = Float64[], brk = true)
    id = defcase(Dt, c, kw); vals(id, Dt, c, kw, xs; ps); handed(id, Dt, c, kw)
    if brk
        Q = quiet(() -> DP.parab2(mkD(Dt), c; kw...))
        for sg in (1, -1); println(out, "B $id $sg $(fmt(DP.tabof(Q, sg).lb))"); end
    end
    flush(out)
end
# (a) the new testsets: the monotone side above the unit root with c0 = c - 1; a fixed start with |c g0| >= 80, and d(r) = 1 + r
# with a fixed start at c = 0; near x* far below the unit root; a fixed start far below the unit root on the turning side
for (Dt, c) in ((T(-1), 10.0), (T(0), 12.0), (T(1), 10.0))
    kw = (; c0 = c - 1); law11(Dt, c, kw, qpts(Dt, c, kw, [1e-3, 0.01, 0.05, 0.5, 0.95, 0.99]); ps = [0.05, 0.5])
end
for (Dt, c, g0, c0) in ((T(0), -80.0, 1.0, 2.0), (T(0), -80.0, 1.0, -2.0), (T(1), -40.0, 3.0, 0.0), (T(-1), -100.0, 1.0, 2.0))
    kw = (; c0, start = :fixed, gamma0 = g0); law11(Dt, c, kw, qpts(Dt, c, kw, PS9); ps = [0.05, 0.5])
end
law11(POLY(1, 1, [1.0, 1.0]), 0.0, (; start = :fixed, gamma0 = 1.0), [-2.0, -1.0, 0.5, 2.0])
for (Dt, c, c0) in ((T(-1), -80.0, 2.0), (T(1), -100.0, 6.0))
    kw = (; c0); law11(Dt, c, kw, xspts(Dt, c, kw, [-1e-2, -1e-5, 0.0, 1e-5, 1e-2]))
end
law11(T(-1), -60.0, (; c0 = 5.0, start = :fixed, gamma0 = 2.0), qpts(T(-1), -60.0, (; c0 = 5.0, start = :fixed, gamma0 = 2.0), [1e-3, 0.5, 0.999]))
println("(11a) done ", round(time() - t0; digits = 1)); flush(stdout)
# (b) eighteen held-out laws (both fixes of the first two kinds) at their nine quantiles
HM = Any[
 (T(-1), 10.5, (; c0 = 9.6)), (T(0), 11.3, (; c0 = 10.1)), (T(1), 12.0, (; c0 = 11.2)), (T(1), 9.5, (; c0 = 8.5)),
 (T(2), 11.0, (; c0 = 10.0)), (PC(0.4), 10.0, (; c0 = 9.2)), (T(0), 12.0, (; c0 = 11.9)), (T(0), 11.0, (; c0 = 0.0)),
 (T(1), 8.0, (; c0 = 7.9)),
 (T(-1), -30.0, (; start = :fixed, gamma0 = 3.0)), (T(0), -45.0, (; start = :fixed, gamma0 = 2.0)),
 (T(1), -28.0, (; start = :fixed, gamma0 = 3.5)), (T(1), -40.0, (; start = :fixed, gamma0 = 2.5, c0 = -3.0)),
 (T(1), -40.0, (; start = :fixed, gamma0 = 2.5, c0 = 4.0)), (T(-1), -60.0, (; start = :fixed, gamma0 = 2.0, c0 = 5.0)),
 (T(0), -25.0, (; start = :fixed, gamma0 = -4.0)), (T(0), -25.0, (; start = :fixed, gamma0 = 2.0)),
 (T(2), -35.0, (; start = :fixed, gamma0 = 3.0, c0 = 1.5)),
]
for (Dt, c, kw) in HM; law11(Dt, c, kw, qpts(Dt, c, kw, PS9)); end
println("(11b) done ", round(time() - t0; digits = 1)); flush(stdout)
# (c) the counterexample of the last fix, and the same with c0 = 2, at their nine quantiles
for c0 in (5.0, 2.0)
    kw = (; start = :fixed, gamma0 = 2.0, c0); law11(T(-1), -60.0, kw, qpts(T(-1), -60.0, kw, PS9); ps = [0.05, 0.5])
end
# (d) seven laws near x*: x* (1 +- 3e-2), (1 +- 1e-2), (1 +- 1e-4)
XS7 = Any[(T(-1), -70.0, (; c0 = 3.0)), (T(0), -90.0, (; c0 = 1.0)), (T(1), -50.0, (; c0 = 4.0)), (T(2), -60.0, (; c0 = 2.5)),
          (T(-1), -100.0, (; c0 = 5.5)), (T(0), -40.0, (; start = :stationary, c0 = 2.0)), (T(-1), -15.0, (; c0 = 1.3))]
for (Dt, c, kw) in XS7; law11(Dt, c, kw, xspts(Dt, c, kw, [3e-2, 1e-2, 1e-4, -1e-4, -1e-2, -3e-2])); end
# (e) two laws whose tables stay unresolved (a fixed start with gamma0 = 3, |c g0| >= 180, c0 != 0): the guard's count and the
# values it hands on (to the general engine's inversion on paths)
for (Dt, c, c0) in ((T(1), -100.0, 5.0), (T(0), -60.0, 2.0))
    kw = (; c0, start = :fixed, gamma0 = 3.0); law11(Dt, c, kw, qpts(Dt, c, kw, [0.01, 0.2, 0.5, 0.8, 0.99]))
end
println("(11) done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (12) twelve fixes so that nothing is handed to the old engines (DFLimit.jl, src/DFPar.jl): the ray's Laguerre rule
# where its integrand falls fast; a fixed start's break and NaN through the guard; GLS above the unit root; a fixed start's
# peak above the unit root; the ray with a fixed start; S's and A's rules in y agreeing on the break (a zero-start law on a
# dense grid across its window, -36 to -33, MONO line: F must increase there); A's part where it dies out; a fixed start
# above the unit root summed to the grid's first edge (beyond the users' limit, so through the law itself: X line); the
# turn's step with a fixed start; c0 = 2c exactly (must return); the limit of a fixed start raised to 4.  The laws of the new
# testsets of test/parabola.jl, seventeen held-out laws at nine quantiles, twelve laws across their whole turning side ----
function law12x(Dt, c, kw, xs; ps = Float64[])          # (a law through parab2 itself: c beyond the users' limit)
    id = defcase(Dt, c, kw); println(out, "X $id")
    Q = quiet(() -> DP.parab2(mkD(Dt), c; kw...))
    F = quiet(() -> DP.pcdf(Q, xs)); f = quiet(() -> DP.ppdf(Q, xs))
    for (x, v) in zip(xs, F); println(out, "F $id $(fmt(x)) $(fmt(v))"); end
    for (x, v) in zip(xs, f); println(out, "f $id $(fmt(x)) $(fmt(v))"); end
    for p in ps; println(out, "Q $id $(fmt(p)) $(fmt(quiet(() -> DP.pquantile(Q, p))))"); end
    println(out, "N $id $(Q.neng)"); flush(out)
end
fx(g0) = (; start = :fixed, gamma0 = g0)
# (a) the new testsets
for (Dt, c, c0) in ((T(0), -60.0, 2.0), (T(0), -100.0, 5.0), (T(1), -100.0, 5.0))       # (the ray's Laguerre rule)
    kw = (; fx(3.0)..., c0); law11(Dt, c, kw, qpts(Dt, c, kw, PS9); ps = [0.01, 0.5])
end
for (Dt, c, g0, c0) in ((PB(0.3), -7.0, 2.0, 2.0), (T(1), 3.0, 5.0, 7.0))             # (a fixed start's break)
    kw = (; fx(g0)..., c0); law11(Dt, c, kw, qpts(Dt, c, kw, PS9); ps = [0.5])
end
for c0 in (0.0, -2.0)                                                                  # (GLS above the unit root)
    kw = (; c0, gls = -13.5); law11(T(1), 5.0, kw, qpts(T(1), 5.0, kw, PS9); ps = [0.5])
end
for (Dt, c0) in ((T(1), 0.0), (T(-1), 2.0))                                            # (a fixed start's peak)
    kw = (; fx(5.0)..., c0); law11(Dt, 3.0, kw, qpts(Dt, 3.0, kw, PS9); ps = [0.5])
end
law11(T(3), 3.0, (; fx(5.0)..., c0 = 2.0), qpts(T(3), 3.0, (; fx(5.0)..., c0 = 2.0), PS9))   # (the ray with a fixed start)
for c in (-150.0, -300.0)                                                              # (A dies out past its break)
    kw = (; fx(5.0)..., c0 = 7.0); q = qpts(T(-1), c, kw, [1e-4, 0.01, 0.5, 0.99, 1 - 1e-4])
    law11(T(-1), c, kw, vcat(q, collect(range(q[1] - 2, 0.0, length = 41))); ps = [0.5])
end
for (c, g0) in ((5.0, 5.0), (6.0, 1.0))                                                # (a fixed start above the unit root, beyond the limit)
    kw = (; c0 = 0.0, fx(g0)...); Q = quiet(() -> DP.parab2(trend(0), c; kw...))
    law12x(T(0), c, kw, [quiet(() -> DP.pquantile(Q, p)) for p in (0.01, 0.5, 0.99)])
end
for (Dt, c0) in ((T(0), 2.75), (T(-1), 2.9))                                           # (the turn with a fixed start)
    kw = (; fx(5.0)..., c0); law11(Dt, 3.0, kw, qpts(Dt, 3.0, kw, PS9); ps = [0.5])
end
for (Dt, c, c0) in ((T(2), 3.5, 7.0), (T(0), 2.0, 4.0))                                 # (c0 = 2c: must return)
    kw = (; c0); law11(Dt, c, kw, qpts(Dt, c, kw, PS9); ps = [0.5])
end
println("(12a) done ", round(time() - t0; digits = 1)); flush(stdout)
# (b) S's and A's rules in y agreeing on the break: no deterministic terms, c = 0, c0 = 15 (F was off by 1.5e-5 near x = -34.9
# and not monotone); 401 points across -36 to -33 (MONO: F increasing there) and the turning side from its 1e-8 point to -0.12
id = defcase(T(-1), 0.0, (; c0 = 15.0)); println(out, "MONO $id")
Q = quiet(() -> DP.parab2(trend(-1), 0.0; c0 = 15.0))
xs = vcat(collect(range(-36.0, -33.0, length = 401)), collect(range(quiet(() -> DP.pquantile(Q, 1e-8)), -0.12, length = 101)))
vals(id, T(-1), 0.0, (; c0 = 15.0), xs; ps = [1e-4, 0.5]); handed(id, T(-1), 0.0, (; c0 = 15.0))
# (c) seventeen held-out laws at nine quantiles (the fixed starts with c > 3 within the raised limit)
HA = Any[
 (T(0), -70.0, (; fx(3.0)..., c0 = 2.0)), (T(1), -90.0, (; fx(3.0)..., c0 = -4.0)), (T(-1), -50.0, (; fx(4.0)..., c0 = 3.0)),
 (T(0), -60.0, (; fx(3.5)..., c0 = 5.0)), (T(-1), -200.0, (; fx(5.0)..., c0 = 7.0)), (T(1), 3.5, fx(1.0)),
 (T(0), 4.0, (; fx(2.0)..., c0 = 1.0)), (T(-1), 3.8, (; fx(0.7)..., c0 = 3.0)), (PA(0.4), 3.6, fx(1.5)),
 (T(2), 4.0, (; fx(4.0)..., c0 = 5.5)), (T(0), 3.0, (; fx(5.0)..., c0 = 2.7)), (T(1), 2.5, (; fx(4.0)..., c0 = 2.2)),
 (T(1), 5.0, (; gls = -13.5)), (T(1), 6.0, (; gls = -13.5, c0 = 2.0)), (T(0), 2.0, (; c0 = 4.0)), (T(1), 1.5, (; c0 = 3.0)),
 (T(-1), 0.0, (; c0 = 13.0)),
]
for (Dt, c, kw) in HA; law11(Dt, c, kw, qpts(Dt, c, kw, PS9)); end
println("(12c) done ", round(time() - t0; digits = 1)); flush(stdout)
# (d) twelve laws across their whole turning side (101 points from the 1e-8 point to -0.12, or from 0.12 to the 1 - 1e-8 point)
W12 = Any[(T(-1), 0.0, (; c0 = 15.0)), (T(-1), -2.0, (; c0 = 8.0)), (T(0), 0.0, (; c0 = 10.0)), (T(1), -5.0, (; c0 = 12.0)),
          (T(-1), -10.0, (; c0 = 15.0)), (PB(0.5), 0.0, (; c0 = 9.0)), (T(0), -5.0, (; c0 = 3.0)), (T(1), 0.0, (; c0 = 1.2)),
          (T(1), -11.0, (; c0 = 3.3)), (PC(0.4), -5.0, (; c0 = 1.7)), (T(0), 4.0, (; c0 = 6.0)), (T(0), -7.0, (; c0 = -2.0))]
for (Dt, c, kw) in W12
    Q = quiet(() -> DP.parab2(mkD(Dt), c; kw...))
    xs = kw.c0 > 0 ? collect(range(quiet(() -> DP.pquantile(Q, 1e-8)), -0.12, length = 101)) : collect(range(0.12, quiet(() -> DP.pquantile(Q, 1 - 1e-8)), length = 101))
    law11(Dt, c, kw, xs)
end
println("(12) done ", round(time() - t0; digits = 1)); flush(stdout)

# ---- (13) a fixed start with two breaks or more (19 December 2026; the laws are Raymond Kan's): the coefficients of the
# fixed start's numerator from several circles (nodedata).  Before that change the formula returned other values in these
# laws, most of them without a warning, in the three programs.  Per law the points of his examples and the nine quantiles;
# at those points the inversion on paths agrees to 1e-12 ----
FB = Any[
 (PA(0.05, 0.5, 0.95), 2.99, (; fx(2.0)..., c0 = 2.99), [-2.6, -2.455, -2.0]),      # (F = 2.98, f = -550 in the C engine)
 (PA(0.05, 0.5, 0.95), 3.0, (; fx(2.0)..., c0 = 3.0), [-2.455]),                    # (the guard tripped)
 (PA(0.05, 0.5, 0.95), 2.99, (; fx(2.0)..., c0 = 1.0), [-1.41]),
 (PA(0.25, 0.5, 0.75), 3.37, (; fx(1.0)..., c0 = 3.37), [-2.5]),                    # (off by 1.5e-4 in F: looked plausible)
 (PA(0.3, 0.7), 3.95, (; fx(1.0)..., c0 = 3.95), [-2.9]),                           # (two breaks)
 (PB(0.05, 0.1, 0.15), -1.0, fx(2.0), [0.0]),                                       # (below the unit root)
 (PA(0.05, 0.1, 0.15, 0.2, 0.25, 0.3), 0.0, fx(2.0), [-1.0]),                       # (six breaks, at the unit root)
 (PC(0.05, 0.1, 0.15, 0.2, 0.25, 0.3), -5.0, fx(2.0), [-0.3]),
]
for (Dt, c, kw, xs) in FB; law11(Dt, c, (; c0 = 0.0, kw...), vcat(xs, qpts(Dt, c, kw, PS9)); brk = false); end
println("(13) done ", round(time() - t0; digits = 1)); flush(stdout)
close(out)
