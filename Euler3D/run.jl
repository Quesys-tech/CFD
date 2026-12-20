include("src/Euler3D.jl")

function main(args)
    isempty(args) && error("usage: run.jl uniform|metrics|sod|wing|viscous|geometry|all")
    output = get(ENV, "EULER3D_OUTPUT", joinpath(@__DIR__, "results"))
    mkpath(output)
    command = first(args)
    if command == "uniform"
        Euler3D.run_uniform(output)
    elseif command == "metrics"
        Euler3D.run_metrics(output)
    elseif command == "sod"
        Euler3D.run_sod(output)
    elseif command == "wing"
        length(args) in (3, 4) || error("usage: run.jl wing coarse|fine angle [tmax]")
        tmax = length(args) == 4 ? parse(Float64, args[4]) : Euler3D.WING_MAX_TIME
        isfinite(tmax) && tmax > 0 || error("tmax must be positive and finite")
        angle = parse(Float64, args[3])
        isfinite(angle) || error("angle must be finite")
        Euler3D.run_wing(output, args[2], angle; tmax)
    elseif command == "viscous"
        length(args) <= 5 || error("usage: run.jl viscous [coarse|fine [angle [Re [tmax]]]]")
        level = get(args, 2, "coarse")
        angle = parse(Float64, get(args, 3, "28"))
        reynolds = parse(Float64, get(args, 4, "1000"))
        tmax = parse(Float64, get(args, 5, "18"))
        isfinite(angle) || error("angle must be finite")
        isfinite(reynolds) && reynolds > 0 || error("Re must be positive and finite")
        isfinite(tmax) && tmax > 0 || error("tmax must be positive and finite")
        Euler3D.run_wing(output, level, angle; tmax, reynolds)
    elseif command == "geometry"
        length(args) <= 2 || error("usage: run.jl geometry [coarse|fine]")
        level = get(args, 2, "fine")
        mesh, vertices = Euler3D.wing_grid(level)
        ni, _, nk = mesh.dims
        println(Euler3D.write_airfoil(mkpath(joinpath(output, "vtk", "airfoil_" * level)), ni, nk, vertices))
    elseif command == "all"
        Euler3D.run_uniform(output)
        Euler3D.run_metrics(output)
        Euler3D.run_sod(output)
        coarse = Euler3D.wing_grid("coarse")
        for angle in (0, 4, -4)
            Euler3D.run_wing(output, "coarse", angle; geometry=coarse)
        end
        Euler3D.run_wing(output, "fine", 4)
    else
        error("unknown command '$command'")
    end
end

main(ARGS)
