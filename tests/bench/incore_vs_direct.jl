# In-core vs direct SCF: total wall time (4 threads, RHF/def2-SVP, Apple M3)
# against number of basis functions, with the in-core cost extrapolated
# beyond the memory limit. Data from Table tab:scf of lqcc_overview_2026.tex.
#
# Usage:  julia incore_vs_direct.jl   ->  incore_vs_direct.pdf / .png
# Needs:  Plots.jl (GR backend)

using Plots
gr()

# ---- measured data (4 threads, seconds) ------------------------------------
nb_incore = [96.0, 152.0, 234.0]                  # isopropanol, anisole, camphor
t_incore  = [0.14, 0.76, 4.24]

nb_direct = [96.0, 152.0, 234.0, 622.0, 1542.0]   # + cholesterol, valinomycin
t_direct  = [0.78, 4.01, 19.4, 205.0, 1928.0]

nb_df     = [96.0, 152.0, 234.0, 622.0]
t_df      = [0.10, 0.41, 1.67, 39.1]

show_df = true

# ---- power-law fit to the in-core points: t = A * nb^p ---------------------
function powerfit(x, y)
    lx = log.(x)
    ly = log.(y)
    mx = sum(lx) / length(lx)
    my = sum(ly) / length(ly)
    p = sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
    A = exp(my - p * mx)
    return A, p
end

A, p = powerfit(nb_incore, t_incore)
t_incore_fit(n) = A * n^p

# direct: piecewise power law through the measured points (log-log interpolation)
function t_direct_interp(n)
    for k in 1:length(nb_direct)-1
        if n >= nb_direct[k] && n <= nb_direct[k+1]
            s = log(t_direct[k+1] / t_direct[k]) / log(nb_direct[k+1] / nb_direct[k])
            return t_direct[k] * (n / nb_direct[k])^s
        end
    end
    return NaN
end

# crossover by bisection on log(t_incore) - log(t_direct)
function crossover(lo, hi)
    f(n) = log(t_incore_fit(n)) - log(t_direct_interp(n))
    for it in 1:60
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0.0
            hi = mid
        else
            lo = mid
        end
    end
    return 0.5 * (lo + hi)
end

n_x = crossover(300.0, 1500.0)
t_x = t_incore_fit(n_x)
println("in-core exponent p = ", round(p, digits = 2))
println("estimated crossover: nb = ", round(n_x), ", t = ", round(t_x, digits = 1), " s")

# in-core store needs nb^4 bytes (n_b^4/8 integrals of 8 bytes)
nb_mem(GiB) = (GiB * 2.0^30)^(1 / 4)

# ---- plot ------------------------------------------------------------------
c_incore = RGB(0.12, 0.40, 0.75)
c_direct = RGB(0.80, 0.20, 0.15)
c_df     = RGB(0.20, 0.60, 0.30)

plt = plot(xscale = :log10, yscale = :log10,
           xlims = (80, 2000), ylims = (0.05, 1e4),
           xticks = ([100, 200, 500, 1000, 2000], ["100", "200", "500", "1000", "2000"]),
           yticks = ([0.1, 1, 10, 100, 1000, 10000], ["0.1", "1", "10", "100", "1000", "10000"]),
           xlabel = "Number of basis functions",
           ylabel = "Wall time (s)",
           fontfamily = "Helvetica", legend = :topleft, legendfontsize = 7,
           grid = true, gridalpha = 0.15, framestyle = :box,
           size = (560, 420), dpi = 300)

# memory limits of the in-core store
vline!(plt, [nb_mem(16)],  color = :gray40, ls = :dot,     lw = 1.2, label = "in-core store 16 GB")
vline!(plt, [nb_mem(256)], color = :gray40, ls = :dashdot, lw = 1.2, label = "in-core store 256 GB")

# in-core: fit over measured range (solid), extrapolation (dashed)
n1 = exp.(range(log(nb_incore[1]), log(nb_incore[end]), length = 50))
n2 = exp.(range(log(nb_incore[end]), log(1600.0), length = 100))
plot!(plt, n1, t_incore_fit.(n1), color = c_incore, lw = 2, label = "")
plot!(plt, n2, t_incore_fit.(n2), color = c_incore, lw = 2, ls = :dash, label = "in-core (extrapolated)")
scatter!(plt, nb_incore, t_incore, color = c_incore, marker = :circle, ms = 6, msw = 0, label = "in-core")

# direct: measured points joined
plot!(plt, nb_direct, t_direct, color = c_direct, lw = 2, label = "")
scatter!(plt, nb_direct, t_direct, color = c_direct, marker = :rect, ms = 5.5, msw = 0, label = "direct")

if show_df
    plot!(plt, nb_df, t_df, color = c_df, lw = 1.5, label = "")
    scatter!(plt, nb_df, t_df, color = c_df, marker = :diamond, ms = 6, msw = 0, label = "density fitting")
end

# crossover
scatter!(plt, [n_x], [t_x], color = :white, marker = :circle, ms = 9,
         msc = :black, msw = 1.5, label = "estimated crossover")

savefig(plt, "incore_vs_direct.pdf")
savefig(plt, "incore_vs_direct.png")
