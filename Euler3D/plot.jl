# The repository's existing Plots environment is used only for rendering.
ENV["GKSwstype"] = "100"
using Plots
include("analyze.jl")

const OUTPUT = get(ENV, "EULER3D_OUTPUT", joinpath(@__DIR__, "results"))
const UPPER = "#156394"
const LOWER = "#a34616"
const COLORS = ("#575d68", "#136b9f", "#a34616", "#28744d")

read_result(name) = read_columns(joinpath(OUTPUT, name * ".csv"))

gr()
default(; gridalpha=0.16, linewidth=2, fontfamily="sans-serif", dpi=150,
        framestyle=:box, background_color=:white, foreground_color="#26313e")

function plot_sod()
    exact = read_result("sod_exact")
    panels = map((100, 200)) do n
        panel = plot(values_for(exact, "x"), values_for(exact, "rho"); label="Exact Riemann solution",
                     color="#202b35", xlabel="Distance along tube", ylabel="Density",
                     title="$n axial cells", legend=:bottomleft, xlims=(0, 1), ylims=(0.08, 1.06))
        for (d, marker, color, offset) in zip(("x", "y", "z"), (:circle, :diamond, :utriangle),
                                               COLORS[2:4], (1, 3, 5))
            numerical = read_result("sod_$(d)_$n")
            indices = offset:6:n
            scatter!(panel, values_for(numerical, "x")[indices], values_for(numerical, "rho")[indices];
                     label="$d-axis", markershape=marker, markersize=3, markerstrokewidth=0, color)
        end
        return panel
    end
    fig = plot(panels...; layout=(1, 2), size=(1020, 420), plot_title="Sod shock tube at t = 0.2")
    savefig(fig, joinpath(OUTPUT, "sod_density.png"))
end

function cp_panel(title, primary, secondary=nothing; swap_secondary=false)
    panel = plot(; title, xlabel="x/c", ylabel="Cp", xlims=(0, 1), ylims=(-1.05, 3.3),
                 yticks=-1:3, yflip=true, legend=:bottomright, left_margin=4Plots.mm)
    for (side, color) in zip(("upper", "lower"), (UPPER, LOWER))
        plot!(panel, values_for(primary, "x_over_c"), values_for(primary, "cp_$side"); label=side, color)
        if secondary !== nothing
            other = swap_secondary ? (side == "upper" ? "lower" : "upper") : side
            scatter!(panel, values_for(secondary, "x_over_c"), values_for(secondary, "cp_$other");
                     label=false, markercolor=color, markersize=2.5, markerstrokewidth=0, markeralpha=0.65)
        end
    end
    return panel
end

function plot_cp()
    p0 = cp_panel("0°, coarse", read_result("wing_coarse_p0_cp"))
    p4 = cp_panel("+4° lines and −4° swapped markers, coarse",
                  read_result("wing_coarse_p4_cp"), read_result("wing_coarse_m4_cp"); swap_secondary=true)
    refinement = cp_panel("+4°, coarse lines and fine markers",
                          read_result("wing_coarse_p4_cp"), read_result("wing_fine_p4_cp"))
    fig = plot(p0, p4, refinement; layout=(1, 3), size=(1320, 420),
               plot_title="NACA 0012 surface pressure at Mach 0.3")
    savefig(fig, joinpath(OUTPUT, "wing_cp.png"))
end

function plot_histories()
    cl = plot(; xlabel="Convective time tU∞/c", ylabel="Lift coefficient CL",
              legend=:right, title="Lift history")
    residual = plot(; xlabel="Convective time tU∞/c", ylabel="Scaled residual (L∞)",
                    yscale=:log10, yticks=10.0 .^ (-6:2:2), legend=false, title="Residual history")
    for (name, label, color, style) in zip(("coarse_p0", "coarse_p4", "coarse_m4", "fine_p4"),
            ("0° coarse", "+4° coarse", "−4° coarse", "+4° fine"), COLORS,
            (:solid, :solid, :solid, :dash))
        history = read_result("wing_$(name)_history")
        t = values_for(history, "t_convective")
        plot!(cl, t, values_for(history, "cl"); label, color, linestyle=style)
        plot!(residual, t, values_for(history, "residual_linf"); color, linestyle=style)
    end
    hline!(residual, [5e-5]; color="#575d68", linestyle=:dot, linewidth=1)
    fig = plot(cl, residual; layout=(1, 2), size=(1080, 430))
    savefig(fig, joinpath(OUTPUT, "wing_history.png"))
end

plot_sod()
plot_cp()
plot_histories()
