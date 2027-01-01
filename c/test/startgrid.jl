# Reference values of a fixed start far from zero above the unit root, and of laws with a fixed start that were refused until January 2027, for
# c/dfl_test_startgrid.c and matlab/startgrid_test.m: writes c/test/startgrid_ref.txt (copied to matlab/validation/startgrid_ref.txt).  The laws and
# the stored values are those of test/startgrid.jl of DFLimit.jl (the joint transform in 32 digits for the first three, a grid of about five times as
# many panels for the far starts); the other values are the package's.  Run from the repository root with a DFLimit.jl that has test/startgrid.jl:
#   JLCAP_GB=4 ~/bin/jlcap --project=/path/to/DFLimit.jl c/test/startgrid.jl [output]
# A line: tag design c c0 gamma0 cbar regimes tol n x_1..x_n F_1..F_n
#   tag      V a law of the public functions; I one above c = 4, by the formula alone; L a law whose table needs leaves of 65 points; M as V, and F does not
#            fall on a grid of [-8, 8]; R a law that is refused (n = 0)
#   design   t<k> a polynomial trend, A:b, B:b, C:b a break at b;   cbar 0: no GLS detrending
#   regimes  1: a break at 0.35, the standard deviations 3 and 1, and c and 2c
using DFLimit, Printf; const DD = DFLimit.DFDet; const PP = DD.DFPar; DFLimit.shortcuts!(false)
des(s) = s[1] == 't' ? trend(parse(Int, s[2:end])) : perron(Symbol(s[1:1]), parse(Float64, s[3:end]))
io = open(isempty(ARGS) ? joinpath(@__DIR__, "startgrid_ref.txt") : ARGS[1], "w")
println(io, "# a fixed start: laws refused until January 2027, far starts above the unit root, laws beyond the range of double precision (c/test/startgrid.jl; see its header for the lines)")
fmt(x) = @sprintf("%.17g", x)
line(tag, d, c, c0, g, cb, reg, tol, x, F) = println(io, join(vcat([tag, d, fmt(c), fmt(c0), fmt(g), fmt(cb), string(reg), @sprintf("%g", tol), string(length(x))], fmt.(x), fmt.(F)), " "))
kws(c0, g, cb) = (; start = :fixed, gamma0 = g, c0, gls = cb == 0 ? nothing : cb)
val(d, c, c0, g, cb, x) = dist_cdf(des(d), x, c; kws(c0, g, cb)...)
function own(d, c, c0, g, cb, x; k...); Q = PP.parab2(des(d), c; kws(c0, g, cb)..., k...); [PP.pcdf(Q, q) for q in x]; end
x = [-5.0, -3.2, -1.7, -0.4]; r = [0.0, 0.0006665929647102941, 0.9316660743744677, 0.9999999999927394]
line("V", "t0", -29.66244628527665, 2.0372266703629545, 1.682918620034506, -13.5, 0, 1e-10, x, [0.0, 0.0009976228502907648, 0.9999999998074308, 1.0])
line("V", "t0", -5.0, 2.0, 1.5, -13.5, 1, 1e-10, x, r); line("V", "t0", -5.0, 2.0, 1.5, -2.0, 1, 1e-10, x, r)
for (d, c, c0, g, cb) in (("t1", -1.9864179038634233, 10.676129088336547, 0.5346988504079713, -7.0), ("t2", -3.754145249048634, 9.657487625349523, 0.9595717337224415, -13.5))
    y = [-9.0, -7.0, -6.0, -5.0, -4.0]; line("L", d, c, c0, g, cb, 0, 1e-9, y, val(d, c, c0, g, cb, y))
end
y = [-1.5, -0.2, 0.7]
line("V", "t0", 2.26, 2.26, 34.9, 0, 0, 1e-10, y, [0.06780045053246891, 0.42375642636591926, 0.7604543855060539])
line("V", "A:0.3", 2.74, 2.74, 37.47, 0, 0, 1e-10, y, [0.06899016160321408, 0.42725760161677195, 0.7632004116507969])
line("V", "t-1", 1.0, 0.0, 50.0, 0, 0, 1e-10, [85.0, 89.3, 91.0], [0.007873660127572568, 0.4866168910661106, 0.8183816516594504])
y = [-1.5, 0.5, 1.0, 2.0, 5.0]
line("M", "t-1", 2.0, 2.0, 20.0, 0, 0, 1e-10, y, [0.06820851459740718, 0.6951244691682904, 0.8438376490979056, 0.9777957485834814, 0.9999997275901402])
line("M", "t0", 2.5, 2.5, 20.0, 0, 0, 1e-10, y, [0.06816799844428151, 0.6952239032403471, 0.8439408172425616, 0.9778340211160175, 0.9999997298467866])
line("M", "t1", 3.0, 3.0, 25.0, 0, 0, 1e-10, y, [0.0686079244751357, 0.6962735902142086, 0.8446372481871867, 0.977978283060237, 0.9999997329029453])
y = [-8.0, -1.5, -0.2, 0.7]
line("V", "t-1", 1.5, 1.5, 30.0, 0, 0, 1e-10, y, val("t-1", 1.5, 1.5, 30.0, 0, y))                   # (a ray of values near 1e-310: 34 s until January 2027)
line("V", "A:0.3", 2.5, 2.5, 12.5, 0, 0, 1e-9, [-0.2], val("A:0.3", 2.5, 2.5, 12.5, 0, [-0.2]))        # (the break of the turning side far too high: it goes down by steps)
y = [0.25, 0.7, 1.0, 1.5, 2.0, 2.4, 3.0, 4.0, 6.0]                                                     # (between zero and a mass far out)
for (d, c, c0, g, cb) in (("t0", 2.0, 2.0, 20.0, -10.0), ("t0", 3.98, 3.98, 7.74, -10.0), ("B:0.6", 3.22, 0.0, 13.28, -10.0), ("t0", 1.64, -2.0, 13.65, -10.0), ("t0", 2.0, 0.0, 10.0, 0))
    line("V", d, c, c0, g, cb, 0, 1e-11, y, zeros(9))
end
# (GLS detrending with a start of ordinary size; the values from panels of ratio 1.1)
for (d, c, c0, g, q) in (("C:0.5", 3.87, 7.6, 0.36, -3.11), ("C:0.5", 3.93, 3.93, 0.45, -0.5), ("t1", 3.56, 3.56, 0.47, 1.0))
    z = [q, -2.0, 0.3, 2.0]; line("V", d, c, c0, g, -10.0, 0, 1e-6, z, own(d, c, c0, g, -10.0, z; ratio_up = 1.1, phmax = 1.0))
end
line("I", "t2", 7.76, 7.76, 2.92, 0, 0, 1e-10, [-1.5, -0.2, 0.7], [0.06698736112324222, 0.42129682360343335, 0.7584879854861439])
line("I", "t-1", 8.51, 8.51, 7.33, 0, 0, 1e-10, [1.0, 2.1, -0.5], [0.8413705947753328, 0.98214027691429, 0.3085751604036058])
for (d, c, c0, g) in (("t-1", 2.26, 2.26, 34.9), ("t-1", 3.9, 3.9, 15.0), ("t0", 3.5, 0.0, 20.0), ("A:0.3", 3.55, 3.1, 25.37)); line("R", d, c, c0, g, 0, 0, 0, Float64[], Float64[]); end
close(io)
