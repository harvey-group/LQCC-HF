# plot_pairs.jl -- decay with distance of the screening quantities of direct RHF,
# from the shell-pair dump written by LQCC with DUMPPAIRS Y (<output>.pairs).
#
# Usage:   julia plot_pairs.jl <file.pairs> [output stem] [--points]
#
#   Panel (a): Schwarz factor Q_{mu nu} and max|D| in the shell block against R,
#              with the shell-pair cut-off tau/Q_max as a horizontal line.
#   Panel (b): max|D| for the full D and for the incremental densities Delta D
#              (dD2, dD4, dD6: the snapshots of Table 5) against R.
#   Lines: medians in 0.5 Angstrom bins; bands: 5-95 %. A series is not drawn in
#   bins with fewer than MINPAIRS pairs. --points adds the raw values, very faint.
#   Writes <stem>.pdf and <stem>.png (full page width, about 17 cm), and prints
#   the numbers for the text.
#
# Q = 0 (every primitive pair removed by PRIMTHRESH) is kept in the quantiles as
# a value below everything else; a median or band edge that is 0 is not drawn.

using Plots, Statistics, Printf   # labels raw"$...$" are rendered as LaTeX by GR

const BINWIDTH = 0.5          # Angstrom
const MINPAIRS = 30           # fewer pairs in a bin: series not drawn there
const FITRANGE = (3.0, 18.0)  # Angstrom, fit of the median max|D| (decades per Angstrom)

# ---------------------------------------------------------------- reading
function read_pairs(fname)
    qmax = NaN
    tau = NaN
    tierinfo = String[]
    R = Float64[]; Q = Float64[]; D = Float64[]
    dD = [Float64[], Float64[], Float64[]]
    for line in eachline(fname)
        if startswith(line, "#")
            if occursin("Q_max =", line)
                m = match(r"Q_max =\s*([0-9.Ee+-]+)\s+tau \(INTTHRESH\) =\s*([0-9.Ee+-]+)", line)
                qmax = parse(Float64, m.captures[1])
                tau = parse(Float64, m.captures[2])
            end
            if startswith(line, "# dD")
                push!(tierinfo, strip(line[2:end]))
            end
        else
            f = split(line)
            push!(R, parse(Float64, f[7]))
            push!(Q, parse(Float64, f[8]))
            push!(D, parse(Float64, f[9]))
            for k in 1:3
                push!(dD[k], parse(Float64, f[9+k]))
            end
        end
    end
    return (; qmax, tau, tierinfo, R, Q, D, dD)
end

# ---------------------------------------------------------------- binning
# For every bin: centre, number of pairs, and the 5, 50 and 95 % quantiles of
# the values (NaN where the bin holds fewer than MINPAIRS valid values).
# Values < 0 mean "not available" (a Delta D level that was never reached).
function binned_quantiles(R, v)
    nbin = ceil(Int, maximum(R) / BINWIDTH)
    centre = [(i - 0.5) * BINWIDTH for i in 1:nbin]
    q05 = fill(NaN, nbin); q50 = fill(NaN, nbin); q95 = fill(NaN, nbin)
    count = zeros(Int, nbin)
    for i in 1:nbin
        lo = (i - 1) * BINWIDTH
        hi = i * BINWIDTH
        vals = Float64[]
        for k in eachindex(R)
            if (R[k] >= lo) && (R[k] < hi) && (v[k] >= 0)
                push!(vals, v[k])
            end
        end
        count[i] = length(vals)
        if count[i] >= MINPAIRS
            q05[i], q50[i], q95[i] = quantile(vals, [0.05, 0.50, 0.95])
        end
    end
    return (; centre, count, q05, q50, q95)
end

# Values that are 0 cannot be drawn on a log axis.
function for_log(x)
    y = copy(x)
    for i in eachindex(y)
        if !(y[i] > 0)
            y[i] = NaN
        end
    end
    return y
end

# Median line with a 5-95 % band; band edges below yfloor (or 0) are clipped to it.
function add_series!(plt, b, colour, label, yfloor)
    med = for_log(b.q50)
    lo = copy(b.q05)
    hi = copy(b.q95)
    # The band is drawn wherever the bin has enough pairs and its 95 % point is
    # > 0, also where the median itself is 0 (for Q: most pairs lost every
    # primitive pair), so the tail of the distribution stays visible.
    for i in eachindex(lo)
        if isnan(b.q95[i]) || !(b.q95[i] > yfloor)
            lo[i] = NaN
            hi[i] = NaN
        else
            if !(lo[i] > yfloor)
                lo[i] = yfloor
            end
        end
    end
    # the band as a filled region between lo and hi, drawn under the median
    plot!(plt, b.centre, hi; fillrange = lo, fillalpha = 0.25, fillcolor = colour,
          linealpha = 0, label = "")
    plot!(plt, b.centre, med; color = colour, linewidth = 1.8, label = label)
    return plt
end

function add_points!(plt, R, v, colour)
    x = Float64[]; y = Float64[]
    for k in eachindex(R)
        if v[k] > 0
            push!(x, R[k]); push!(y, v[k])
        end
    end
    scatter!(plt, x, y; markersize = 0.8, markerstrokewidth = 0, markeralpha = 0.04,
             color = colour, label = "")
    return plt
end

# ---------------------------------------------------------------- numbers
# Least-squares slope of log10(median) against R over FITRANGE (decades per Angstrom).
function decay_rate(b)
    x = Float64[]; y = Float64[]
    for i in eachindex(b.centre)
        if (b.centre[i] >= FITRANGE[1]) && (b.centre[i] <= FITRANGE[2]) && (b.q50[i] > 0)
            push!(x, b.centre[i]); push!(y, log10(b.q50[i]))
        end
    end
    if length(x) < 3
        return (NaN, 0)
    end
    xm = mean(x); ym = mean(y)
    slope = sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
    return (slope, length(x))
end

# First bin centre beyond which the median is below the threshold in every
# drawn bin (NaN if never).
function crossing(b, threshold)
    last_above = 0
    for i in eachindex(b.centre)
        if !isnan(b.q50[i]) && (b.q50[i] >= threshold)
            last_above = i
        end
    end
    if last_above == length(b.centre)
        return NaN
    end
    return b.centre[last_above] + 0.5 * BINWIDTH
end

# Mean over bins of log10(median dD / median D), where both are drawn and > 0.
function mean_log_ratio(bd, bD)
    r = Float64[]
    for i in eachindex(bD.centre)
        if (bd.q50[i] > 0) && (bD.q50[i] > 0)
            push!(r, log10(bd.q50[i] / bD.q50[i]))
        end
    end
    if isempty(r)
        return (NaN, NaN, NaN)
    end
    return (mean(r), minimum(r), maximum(r))
end

# ---------------------------------------------------------------- main
function main(args)
    if isempty(args)
        println("usage: julia plot_pairs.jl <file.pairs> [output stem] [--points]")
        exit(1)
    end
    fname = args[1]
    points = "--points" in args
    rest = [a for a in args[2:end] if a != "--points"]
    stem = isempty(rest) ? replace(fname, r"\.pairs$" => "") * "_decay" : rest[1]

    d = read_pairs(fname)
    cut = d.tau / d.qmax
    bQ = binned_quantiles(d.R, d.Q)
    bD = binned_quantiles(d.R, d.D)
    bdD = [binned_quantiles(d.R, d.dD[k]) for k in 1:3]

    gr()
    ydecades = 10.0 .^ (0:-5:-40)    # y ticks every 5 decades, both panels
    default(fontfamily = "Helvetica", guidefontsize = 9, tickfontsize = 8, yticks = ydecades,
            legendfontsize = 7, framestyle = :box, grid = false)
    xmax = BINWIDTH * ceil(maximum(d.R) / BINWIDTH)

    # (a) Q and D
    colQ = RGB(0.80, 0.33, 0.10)     # orange-red
    colD = RGB(0.12, 0.30, 0.60)     # blue
    # lower limit of (a): three decades below the lowest drawn median or the cut-off
    ylo_a = cut
    for b in (bQ, bD)
        for v in b.q50
            if (v > 0) && (v < ylo_a)
                ylo_a = v
            end
        end
    end
    ylo_a = ylo_a / 1e3
    pa = plot(; yscale = :log10, xlims = (0, xmax), ylims = (ylo_a, 10), xlabel = raw"$R$ / Å",
              ylabel = raw"$Q_{\mu\nu}\ \mathrm{or}\ \max|D|$", title = "(a)", titlefontsize = 9, titlelocation = :left,
              legend = :topright)
    if points
        add_points!(pa, d.R, d.Q, colQ)
        add_points!(pa, d.R, d.D, colD)
    end
    add_series!(pa, bQ, colQ, raw"$Q_{\mu\nu}$", ylo_a)
    add_series!(pa, bD, colD, raw"$\max|D|$", ylo_a)
    hline!(pa, [cut]; color = :gray40, linestyle = :dash, linewidth = 1,
           label = raw"$\tau / Q_\mathrm{max}$")

    # (b) D and the three Delta D levels: sequential colours, dark to light
    seq = cgrad(:viridis)
    cols = [seq[0.0], seq[0.35], seq[0.65], seq[0.90]]
    pb = plot(; yscale = :log10, xlims = (0, xmax), xlabel = raw"$R$ / Å",
              ylabel = "largest element in shell block", title = "(b)",
              titlefontsize = 9, titlelocation = :left, legend = :bottomleft)
    if points
        add_points!(pb, d.R, d.D, cols[1])
        for k in 1:3
            add_points!(pb, d.R, d.dD[k], cols[k+1])
        end
    end
    ylo_b = 1.0
    for b in vcat([bD], bdD)
        for v in b.q50
            if (v > 0) && (v < ylo_b)
                ylo_b = v
            end
        end
    end
    ylo_b = ylo_b / 1e3
    plot!(pb; ylims = (ylo_b, 10))
    add_series!(pb, bD, cols[1], raw"$D$", ylo_b)
    tierlabel = [raw"$\Delta D,\ \max|\Delta D| < 10^{-2}$", raw"$\Delta D,\ \max|\Delta D| < 10^{-4}$",
                 raw"$\Delta D,\ \max|\Delta D| < 10^{-6}$"]
    for k in 1:3
        add_series!(pb, bdD[k], cols[k+1], tierlabel[k], ylo_b)
    end
    tiername = ["dD2 (max < 1e-2)", "dD4 (max < 1e-4)", "dD6 (max < 1e-6)"]

    p = plot(pa, pb; layout = (1, 2), size = (670, 290), left_margin = 3Plots.mm,
             bottom_margin = 4Plots.mm)
    savefig(p, stem * ".pdf")
    plot!(p; dpi = 300)
    savefig(p, stem * ".png")

    # numbers for the text
    println("File: ", fname, "   pairs: ", length(d.R), "   max R = ",
            @sprintf("%.2f", maximum(d.R)), " Å")
    println("Q_max = ", d.qmax, "   tau = ", d.tau, "   tau/Q_max = ", @sprintf("%.3e", cut))
    for t in d.tierinfo
        println("  ", t)
    end
    s, n = decay_rate(bD)
    @printf("Median max|D|: decay %.3f decades per Å (fit over %.0f-%.0f Å, %d bins)\n",
            s, FITRANGE[1], FITRANGE[2], n)
    sq, nq = decay_rate(bQ)
    @printf("Median Q:      decay %.3f decades per Å over the same range (%d bins; not linear, for reference)\n", sq, nq)
    @printf("Median Q below the shell-pair cut-off beyond R = %.2f Å\n", crossing(bQ, cut))
    for k in 1:3
        m, lo, hi = mean_log_ratio(bdD[k], bD)
        @printf("%-16s median below median max|D| by %.2f decades on average (range %.2f to %.2f)\n",
                tiername[k] * ":", -m, -hi, -lo)
    end
    println("Wrote ", stem, ".pdf and ", stem, ".png")
end

main(ARGS)
