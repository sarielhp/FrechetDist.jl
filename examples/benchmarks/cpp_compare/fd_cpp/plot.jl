# The figures of the decider comparison, from the CSV files of summarize.rb:
#
#   ruby examples/benchmarks/cpp_compare/fd_cpp/summarize.rb output/cpp_compare/fd_cpp/csv
#   julia --project=examples examples/benchmarks/cpp_compare/fd_cpp/plot.jl \
#       output/cpp_compare/fd_cpp/csv docs/src/assets [svg|pdf]
#
# decider_speedup.svg: the speedup over BKN per dataset and machine, the C++ port and the
# Julia package side by side (log scale; the band is within 10%, about even); Berlin and
# UniD left out (see TOO_SHORT); the legend in the left panel, where no point is below 1.
# decider_delta.svg: the speedup of the port by δ on Porto and Mopsi.
ENV["GKSwstype"] = "100"
using Plots

const MACHINES = [
    ("ryzen7_5700g", "Ryzen 7 5700G", "#257de0", :circle),
    ("snapdragon_x1e78100", "Snapdragon X Elite", "#f47230", :diamond),
    ("core_ultra7_265", "Core Ultra 7 265", "#00b894", :utriangle),
]
const GROUP =
    Dict("sample" => "BKN", "porto" => "taxi", "mopsi" => "routes", "conradi" => "Conradi")

# Sets whose whole pass takes under 0.2 ms (tens of ns per query): below what the timing
# resolves, so left out of the figure (they are in the tables).
const TOO_SHORT = ("berlin", "unid")

# The sets of Conradi et al. capitalized, those of BKN in lower case (so geolife is BKN's
# and Geolife theirs), Porto and Mopsi capitalized, as in the tables of the paper.
const SET_NAMES = Dict(
    "athens" => "Athens",
    "berlin" => "Berlin",
    "chicago" => "Chicago",
    "drifter" => "Drifter",
    "geolife" => "Geolife",
    "pigeons" => "Pigeons",
    "unid" => "UniD",
    "ov" => "OV",
    "porto" => "Porto",
    "mopsi" => "Mopsi",
)
set_name(set, group) = group == "sample" ? set : get(SET_NAMES, set, set)

function read_csv(path)
    lines = readlines(path)
    head = split(lines[1], ',')
    return [Dict(zip(head, split(l, ','))) for l in lines[2:end]]
end

function speedup_panel(rows, code, title, labels)
    n = length(labels)
    p = plot(;
        title,
        xscale = :log10,
        xlims = (0.33, 3.2),
        ylims = (0.4, n + 0.6),
        xticks = ([0.5, 0.75, 1, 1.5, 2, 3], ["0.5", "0.75", "1", "1.5", "2", "3"]),
        yticks = (1:n, labels),
        yflip = true,
        legend = :bottomright,
        grid = :x,
        gridalpha = 0.15,
        framestyle = :box,
        titlefontsize = 10,
        tickfontsize = 8,
        xlabel = "speedup over BKN (its time / time)",
    )
    vspan!(p, [0.9, 1.1]; color = :gray, alpha = 0.12, label = "")
    vline!(p, [1.0]; color = :gray40, lw = 1, label = "")
    for (k, (m, name, color, shape)) in enumerate(MACHINES)
        sel = filter(r -> r["machine"] == m && r["code"] == code, rows)
        ys = [findfirst(==(lbl(r)), labels) + (k - 2) * 0.18 for r in sel]
        xs = [parse(Float64, r["speedup"]) for r in sel]
        scatter!(
            p,
            xs,
            ys;
            color,
            markershape = shape,
            markersize = 5,
            markerstrokewidth = 0,
            label = name,
        )
    end
    return p
end

lbl(r) = "$(set_name(r["set"], r["group"])) ($(GROUP[r["group"]]))"

function speedup_figure(rows, out)
    rows = filter(r -> !(r["set"] in TOO_SHORT), rows)
    labels = unique(lbl(r) for r in rows if r["code"] == "port")
    a = speedup_panel(rows, "port", "C++ port of the decider", labels)
    b = speedup_panel(rows, "julia", "FrechetDist (Julia)", labels)
    plot!(a; legend = :bottomleft)
    plot!(b; yticks = (1:length(labels), fill("", length(labels))), legend = false)
    savefig(
        plot(
            a,
            b;
            layout = (1, 2),
            size = (900, 420),
            left_margin = 4Plots.mm,
            bottom_margin = 4Plots.mm,
        ),
        out,
    )
end

function delta_figure(rows, out)
    p = plot(;
        xlabel = "δ (the query distance is d*(1 ± δ))",
        ylabel = "BKN time / port time",
        xticks = ([10, 14, 18, 22], ["2⁻¹⁰", "2⁻¹⁴", "2⁻¹⁸", "2⁻²²"]),
        ylims = (1.0, 2.0),
        legend = :bottomright,
        grid = :y,
        gridalpha = 0.15,
        framestyle = :box,
        size = (600, 360),
        tickfontsize = 8,
        left_margin = 3Plots.mm,
        bottom_margin = 3Plots.mm,
    )
    for (m, name, color, shape) in MACHINES, set in ("porto", "mopsi")
        sel = filter(r -> r["machine"] == m && r["set"] == set, rows)
        isempty(sel) && continue
        xs = [parse(Int, r["e"]) for r in sel]
        ys = [parse(Float64, r["speedup"]) for r in sel]
        plot!(
            p,
            xs,
            ys;
            color,
            lw = 2,
            ls = set == "porto" ? :solid : :dash,
            markershape = shape,
            markersize = 5,
            markerstrokewidth = 0,
            label = "$name, $(SET_NAMES[set])",
        )
    end
    savefig(p, out)
end

# `ext`: the format of the figures (svg for the manual, pdf for the paper).
function main(csv, out, ext = "svg")
    mkpath(out)
    speedup_figure(
        read_csv(joinpath(csv, "speedups.csv")),
        joinpath(out, "decider_speedup.$ext"),
    )
    delta_figure(read_csv(joinpath(csv, "delta.csv")), joinpath(out, "decider_delta.$ext"))
end

main(ARGS...)
