# the guard for a fixed start above the unit root on a finer grid: which (design, c, gamma0) leave a table unresolved?
using DFLimit, Printf, Logging
const DD = DFLimit.DFDet; const DP = DD.DFPar
quiet(f) = with_logger(f, NullLogger())
xs = [-14.0, -5.1, -2.61, -1.05, -0.18, 0.05, 0.66, 2.2, 6.0, 40.0]
for (nm, D) in (("none", trend(-1)), ("const", trend(0)), ("trend", trend(1)), ("breakC", perron(:C, 0.4)))
    println("\n$nm: largest unresolved measure of the two sides (handed of 10) by c (rows) and gamma0 (columns)")
    g0s = (0.3, 0.5, 1.0, 1.5, 2.0, 3.0, -1.5)
    println("    c  " * join([@sprintf("%16.1f", g) for g in g0s]))
    for c in (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0)
        s = @sprintf("%5.1f  ", c)
        for g0 in g0s
            try
                DD.empty_caches!()
                quiet(() -> dist_cdf(D, xs, c; start = :fixed, gamma0 = g0))
                Q = DD.LAWS[first(keys(DD.LAWS))]
                u = maximum(T === nothing ? 0.0 : T.unres for T in Q.tabs)
                s *= @sprintf("%10.1e (%2d) ", u, Q.neng)
            catch e
                s *= "      refused    "
            end
        end
        println(s)
    end
end
