# The reference values of a normal component by the shift of the argument for the MATLAB programs (par_test.m, group 15):
# the Julia package DFLimit.jl (3703a3f: the section "a normal component: the shift of the argument" of src/DFPar.jl and
# shift_both of src/DFDet.jl), its public functions dist_cdf, dist_pdf, dist_quantile with rho != 1 (method = :auto, which
# takes the shift of the argument on every law below), on the laws of c/test/shift_ref.jl (no deterministic terms to a
# quadratic trend and breaks; zero, stationary and fixed starts; c from -300 to 11.5; c0 zero and not; rho from -0.95 to
# 0.999, small |rho| included), in the format of par_ref.jl:
#
#     law <id> <design> <c> <options>        (options rho=..,c0=..,start=..,g0=..)
#     cdf <id> | <x ...> | <F ...>          pdf <id> | <x ...> | <f ...>          icdf <id> | <p ...> | <q ...>
#
# Each law from empty caches. Run from the repository root as
#
#     JLCAP_THREADS=1 jlcap --project=/path/to/DFLimit.jl matlab/validation/shift_ref.jl
using DFLimit, Printf
const DD = DFLimit.DFDet
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
out = open(joinpath(@__DIR__, "shift_ref.txt"), "w")
fmt(x) = isnan(x) ? "NaN" : isinf(x) ? (x > 0 ? "Inf" : "-Inf") : @sprintf("%.17g", x)
fmtv(v) = join(fmt.(v), " ")
dtok(D) = D[1] == :trend ? "t$(D[2])" : "p$(D[2])" * join(fmt.(D[3]), ",")
mkD(D) = D[1] == :trend ? trend(D[2]) : (length(D[3]) == 1 ? perron(D[2], D[3][1]) : perron(D[2], D[3]))
T(p) = (:trend, p); PA(l...) = (:perron, :A, collect(l)); PB(l...) = (:perron, :B, collect(l)); PC(l...) = (:perron, :C, collect(l))
println(out, "# reference values of a normal component by the shift of the argument, DFLimit.jl (",
        readchomp(`git -C $(pkgdir(DFLimit)) rev-parse --short HEAD`), "), written by matlab/validation/shift_ref.jl")
XS = [-5.0, -3.5, -2.2, -1.3, -0.6, -0.1, -1e-4, 0.0, 1e-4, 0.05, 0.4, 1.1, 2.0, 3.2]
PS = [0.01, 0.05, 0.5, 0.95]
cadf(c, rho) = cadf_c0(c, rho); pred(c, rho, b = 0.0) = predictive_c0(c, rho, b)
LAWS = Any[
 (T(-1), 0.0, 0.3, 0.0, :zero, 0.0),
 (T(0), -10.0, 0.7, cadf(-10.0, 0.7), :zero, 0.0),
 (T(1), -5.0, -0.5, pred(-5.0, -0.5, 2.0), :zero, 0.0),
 (T(0), -10.0, 0.99, pred(-10.0, 0.99), :zero, 0.0),
 (PA(0.4), -5.0, 0.6, -3.0, :zero, 0.0),
 (T(1), -5.0, 0.6, cadf(-5.0, 0.6), :stationary, 0.0),
 (T(-1), -10.0, 0.1, 990.0, :zero, 0.0),
 (T(0), 2.0, 0.6, 1.0, :zero, 0.0),
 (T(1), 8.0, 0.3, -3.0, :zero, 0.0),
 (T(0), -10.0, 0.5, -12.0, :fixed, 1.0),
 (T(1), 3.0, 0.8, -2.0, :fixed, 0.5),
 (T(0), 0.0, 0.999, 0.0, :zero, 0.0),
 (T(0), 0.0, 0.05, 0.0, :zero, 0.0),
 (T(0), -5.0, -0.9, cadf(-5.0, -0.9), :zero, 0.0),
 (T(2), -20.0, 0.8, cadf(-20.0, 0.8), :zero, 0.0),
 (T(2), 3.5, 0.4, 0.0, :zero, 0.0),
 (T(-1), -300.0, 0.7, cadf(-300.0, 0.7), :zero, 0.0),
 (T(0), -300.0, 0.97, 0.0, :zero, 0.0),
 (T(1), 11.5, 0.6, 0.0, :zero, 0.0),
 (PB(0.5), -15.0, -0.6, 4.0, :zero, 0.0),
 (T(-1), -20.0, 0.3, -20.0, :zero, 0.0),
 (T(0), -5.0, 0.5, 15.0, :zero, 0.0),
 (T(1), -80.0, 0.97, 5.0, :stationary, 0.0),
 (T(-1), -40.0, 0.9, 0.0, :fixed, 2.0),
 (T(0), 0.0, -0.95, pred(0.0, -0.95), :zero, 0.0),
 (PC(0.3), -8.0, 0.85, 2.0, :zero, 0.0),
 (T(1), -150.0, 0.4, -30.0, :fixed, 1.0),
 (T(0), 4.0, 0.7, 3.0, :fixed, 1.0),
 (T(-1), -2.0, -0.05, 1.5, :zero, 0.0),
 (PA(0.3, 0.7), -25.0, 0.95, -6.0, :zero, 0.0),
]
t0 = time()
for (k, (Dt, c, rho, c0, st, g0)) in enumerate(LAWS)
    id = "S$k"
    o = "rho=$(fmt(rho)),c0=$(fmt(c0))" * (st == :zero ? "" : ",start=$st") * (st == :fixed ? ",g0=$(fmt(g0))" : "")
    println(out, "law $id $(dtok(Dt)) $(fmt(c)) $o")
    D = mkD(Dt); kw = (; rho, c0, start = st, gamma0 = g0)
    DD.empty_caches!()
    F = quiet(() -> dist_cdf(D, XS, c; kw...)); f = quiet(() -> dist_pdf(D, XS, c; kw...))
    q = [quiet(() -> dist_quantile(D, p, c; kw...)) for p in PS]
    println(out, "cdf $id | $(fmtv(XS)) | $(fmtv(F))")
    println(out, "pdf $id | $(fmtv(XS)) | $(fmtv(f))")
    println(out, "icdf $id | $(fmtv(PS)) | $(fmtv(q))")
    flush(out)
    @printf("law %2d (%s, c = %g, rho = %g, c0 = %.4g, %s): %.1f s\n", k, dtok(Dt), c, rho, c0, st, time() - t0); flush(stdout)
end
close(out)
