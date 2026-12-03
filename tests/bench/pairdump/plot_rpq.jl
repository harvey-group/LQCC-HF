# plot_rpq.jl -- distance dependence of the shell quartets of direct RHF, from the
# R_PQ histograms written by LQCC with DUMPRPQ Y (<output>.rpq, see rpq_hist.f90).
#
# Usage:   julia plot_rpq.jl <file.rpq> [output stem] [--local]
#
#   R_PQ = distance between the midpoints of the two shell pairs of a quartet.
#   Panel (a): for the computed quartets, medians (lines) and 5-95 % bands of
#              Q_mn Q_ls (Schwarz bound), Q_mn Q_ls max|D| (the bound tested
#              against tau) and max|(mn|ls)| (the largest integral in the block),
#              with tau as a dashed line. Bins with fewer than MINQ quartets
#              are not drawn.
#   Panel (b): the Coulomb and exchange parts of E2 = 1/2 tr(D G), as
#              |sum over R_PQ >= R| (the tail: what would be lost if every
#              quartet beyond R were dropped; solid) and |sum in the bin| (thin).
#   --local uses only the quartets in which both shell pairs are no longer than
#   RLOCAL (class 2); the default is all quartets (class 1).
#   Writes <stem>.pdf and <stem>.png and prints the numbers for the text.

using Plots, Statistics, Printf   # labels raw"$...$" are rendered as LaTeX by GR

const MINQ = 30     # fewer computed quartets in a bin: panel (a) not drawn there

# ---------------------------------------------------------------- reading
function read_rpq(fname)
    par = Dict{String,Float64}()
    header = String[]
    ebins = Vector{Vector{Float64}}()
    hrows = Vector{NTuple{5,Int}}()
    for line in eachline(fname)
        if startswith(line, "#")
            push!(header, line)
            for m in eachmatch(r"(\w+(?: \(INTTHRESH\))?) = \s*([-0-9.Ee+]+)", line)
                par[m.captures[1]] = parse(Float64, m.captures[2])
            end
        elseif startswith(line, "E")
            push!(ebins, [parse(Float64, x) for x in split(line[2:end])])
        elseif startswith(line, "H")
            f = [parse(Int, x) for x in split(line[2:end])]
            push!(hrows, (f[1], f[2], f[3], f[4], f[5]))
        end
    end
    nlog = Int(par["NLOG"]); nrbin = Int(par["NRBIN"])
    h = zeros(Int, nlog, nrbin, 3, 2)
    for (iq, ic, ir, il, c) in hrows
        h[il, ir, iq, ic] = c
    end
    return (; par, header, ebins, h)
end

# ---------------------------------------------------------------- quantiles
# Value at the centre of log bin il; bin 1 holds 0 and everything below 10^LOGLO.
function logvalue(il, par)
    if il == 1
        return 0.0
    end
    return 10.0^(par["LOGLO"] + (il - 0.5) / par["NDEC"])
end

# 5, 50, 95 % points of a histogram column (NaN if fewer than MINQ counts).
function hist_quantiles(col, par)
    n = sum(col)
    if n < MINQ
        return (NaN, NaN, NaN)
    end
    res = Float64[]
    for q in (0.05, 0.50, 0.95)
        target = q * n
        cum = 0
        il_q = length(col)
        for il in eachindex(col)
            cum += col[il]
            if cum >= target
                il_q = il
                break
            end
        end
        push!(res, logvalue(il_q, par))
    end
    return (res[1], res[2], res[3])
end

function series(h, iq, ic, par)
    nrbin = size(h, 2)
    q05 = fill(NaN, nrbin); q50 = fill(NaN, nrbin); q95 = fill(NaN, nrbin)
    for ir in 1:nrbin
        q05[ir], q50[ir], q95[ir] = hist_quantiles(view(h, :, ir, iq, ic), par)
    end
    return (; q05, q50, q95)
end

function for_log(x)
    y = copy(x)
    for i in eachindex(y)
        if !(y[i] > 0)
            y[i] = NaN
        end
    end
    return y
end

# Median line with a 5-95 % band, band edges below yfloor clipped to it.
function add_series!(plt, centre, s, colour, label, yfloor)
    lo = copy(s.q05); hi = copy(s.q95)
    for i in eachindex(lo)
        if isnan(hi[i]) || !(hi[i] > yfloor)
            lo[i] = NaN; hi[i] = NaN
        else
            if !(lo[i] > yfloor)
                lo[i] = yfloor
            end
        end
    end
    plot!(plt, centre, hi; fillrange = lo, fillalpha = 0.20, fillcolor = colour,
          linealpha = 0, label = "")
    plot!(plt, centre, for_log(s.q50); color = colour, linewidth = 1.8, label = label)
    return plt
end

# ---------------------------------------------------------------- main
function main(args)
    if isempty(args)
        println("usage: julia plot_rpq.jl <file.rpq> [output stem] [--local]")
        exit(1)
    end
    fname = args[1]
    ic = ("--local" in args) ? 2 : 1
    rest = [a for a in args[2:end] if a != "--local"]
    stem = isempty(rest) ? replace(fname, r"\.rpq$" => "") * (ic == 2 ? "_rpq_local" : "_rpq") : rest[1]

    d = read_rpq(fname)
    par = d.par
    tau = par["tau (INTTHRESH)"]
    rbin = par["RBIN"]
    nrbin = Int(par["NRBIN"])
    centre = [(ir - 0.5) * rbin for ir in 1:nrbin]
    # E columns: ibin R_lo R_hi, then per class E_J E_K |E_J| |E_K| n_skipped
    off = 3 + 5 * (ic - 1)
    EJ = [row[off + 1] for row in d.ebins]
    EK = [row[off + 2] for row in d.ebins]
    nskip = [row[off + 5] for row in d.ebins]
    tailJ = reverse(cumsum(reverse(EJ)))
    tailK = reverse(cumsum(reverse(EK)))
    ncomp = [sum(view(d.h, :, ir, 1, ic)) for ir in 1:nrbin]

    # last bin with any computed quartet: x range of both panels
    lastbin = 1
    for ir in 1:nrbin
        if ncomp[ir] > 0
            lastbin = ir
        end
    end
    xmax = lastbin * rbin

    gr()
    ydecades = 10.0 .^ (5:-5:-40)
    default(fontfamily = "Helvetica", guidefontsize = 9, tickfontsize = 8, yticks = ydecades,
            legendfontsize = 7, framestyle = :box, grid = false)

    # (a) bounds and integrals of the computed quartets
    sQ  = series(d.h, 1, ic, par)
    sQD = series(d.h, 2, ic, par)
    sI  = series(d.h, 3, ic, par)
    ylo_a = tau
    for s in (sQ, sQD, sI)
        for v in s.q50
            if (v > 0) && (v < ylo_a)
                ylo_a = v
            end
        end
    end
    ylo_a = ylo_a / 1e3
    colQ  = RGB(0.80, 0.33, 0.10)
    colQD = RGB(0.55, 0.20, 0.55)
    colI  = RGB(0.12, 0.30, 0.60)
    pa = plot(; yscale = :log10, xlims = (0, xmax), ylims = (ylo_a, 1e2), xlabel = raw"$R_{PQ}$ / Å",
              ylabel = "value per computed quartet / hartree", title = "(a)", titlefontsize = 9,
              titlelocation = :left, legend = :bottomleft)
    add_series!(pa, centre, sQ,  colQ,  raw"$Q_{\mu\nu} Q_{\lambda\sigma}$", ylo_a)
    add_series!(pa, centre, sQD, colQD, raw"$Q_{\mu\nu} Q_{\lambda\sigma} \max|D|$", ylo_a)
    add_series!(pa, centre, sI,  colI,  raw"$\max|(\mu\nu|\lambda\sigma)|$", ylo_a)
    hline!(pa, [tau]; color = :gray40, linestyle = :dash, linewidth = 1, label = raw"$\tau$")

    # (b) Coulomb and exchange energy by R_PQ
    colJ = RGB(0.12, 0.30, 0.60)
    colK = RGB(0.80, 0.33, 0.10)
    yb = for_log(abs.(vcat(tailJ[1:lastbin], tailK[1:lastbin], EJ[1:lastbin], EK[1:lastbin])))
    ylo_b = 1.0
    for v in yb
        if !isnan(v) && (v < ylo_b)
            ylo_b = v
        end
    end
    ylo_b = max(ylo_b / 1e2, 1e-16)   # two decades below the smallest drawn value
    yhi_b = 1.0
    for v in yb
        if !isnan(v) && (v > yhi_b)
            yhi_b = v
        end
    end
    yhi_b = 10.0^ceil(log10(yhi_b) + 0.3)   # room above the largest drawn value
    pb = plot(; yscale = :log10, xlims = (0, xmax), ylims = (ylo_b, yhi_b), xlabel = raw"$R_{PQ}$ / Å",
              ylabel = "energy / hartree", title = "(b)", titlefontsize = 9,
              titlelocation = :left, legend = :bottomleft)
    plot!(pb, centre[1:lastbin], for_log(abs.(tailJ[1:lastbin])); color = colJ, linewidth = 1.8,
          label = raw"$|E_J|$ beyond $R_{PQ}$")
    plot!(pb, centre[1:lastbin], for_log(abs.(tailK[1:lastbin])); color = colK, linewidth = 1.8,
          label = raw"$|E_K|$ beyond $R_{PQ}$")
    plot!(pb, centre[1:lastbin], for_log(abs.(EJ[1:lastbin])); color = colJ, linewidth = 0.8,
          linestyle = :dot, label = raw"$|E_J|$ in bin")
    plot!(pb, centre[1:lastbin], for_log(abs.(EK[1:lastbin])); color = colK, linewidth = 0.8,
          linestyle = :dot, label = raw"$|E_K|$ in bin")

    p = plot(pa, pb; layout = (1, 2), size = (670, 290), left_margin = 3Plots.mm,
             bottom_margin = 4Plots.mm)
    savefig(p, stem * ".pdf")
    plot!(p; dpi = 300)
    savefig(p, stem * ".png")

    # numbers for the text
    println("File: ", fname, "   class: ", ic == 1 ? "all quartets" : "local quartets")
    for l in d.header
        if occursin("E2", l) || occursin("sum over bins", l)
            println(l)
        end
    end
    @printf("Computed quartets: %d   skipped by the density test: %d\n", sum(ncomp), sum(nskip))
    @printf("E_J total %.10f   E_K total %.10f\n", sum(EJ), sum(EK))
    println("   R_PQ   computed   skipped   median Q*Q   median bound   median max|int|   E_J beyond R   E_K beyond R")
    for ir in 1:2:lastbin
        @printf("%7.2f %10d %9d %12.3e %14.3e %17.3e %14.4e %14.4e\n", (ir - 1) * rbin, ncomp[ir],
                Int(nskip[ir]), sQ.q50[ir], sQD.q50[ir], sI.q50[ir], tailJ[ir], tailK[ir])
    end
    println("Wrote ", stem, ".pdf and ", stem, ".png")
end

main(ARGS)
