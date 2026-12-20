function read_columns(path)
    lines = readlines(path)
    names = split(first(lines), ',')
    rows = [split(line, ',') for line in Iterators.drop(lines, 1)]
    return Dict(name => [row[i] for row in rows] for (i, name) in enumerate(names))
end

values_for(table, name) = parse.(Float64, table[name])
value_for(table, name) = only(values_for(table, name))

function compare_wings(output)
    read_case(name, field) = read_columns(joinpath(output, "wing_$(name)_$field.csv"))
    zero, plus, minus = [read_case(name, "cp") for name in ("coarse_p0", "coarse_p4", "coarse_m4")]
    @assert zero["x_over_c"] == plus["x_over_c"] == minus["x_over_c"]
    upper(table) = values_for(table, "cp_upper")
    lower(table) = values_for(table, "cp_lower")
    cl = Dict(name => value_for(read_case(name, "summary"), "cl")
              for name in ("coarse_p0", "coarse_p4", "coarse_m4", "fine_p4"))
    reference_cl = 2π*deg2rad(4)
    lift_change = cl["fine_p4"] - cl["coarse_p4"]
    rows = (
        ("zero_angle_cp_linf_upper_minus_lower", maximum(abs.(upper(zero) .- lower(zero)))),
        ("opposite_angle_cp_linf_plus_upper_minus_lower", maximum(abs.(upper(plus) .- lower(minus)))),
        ("opposite_angle_cp_linf_plus_lower_minus_upper", maximum(abs.(lower(plus) .- upper(minus)))),
        ("zero_angle_abs_cl", abs(cl["coarse_p0"])),
        ("opposite_angle_abs_cl_sum", abs(cl["coarse_p4"] + cl["coarse_m4"])),
        ("cl_fine_minus_coarse", lift_change),
        ("cl_fine_minus_coarse_relative_to_coarse", lift_change/cl["coarse_p4"]),
        ("cl_thin_airfoil_reference_at_4deg", reference_cl),
        ("cl_fine_minus_reference_relative_to_reference", (cl["fine_p4"]-reference_cl)/reference_cl),
    )
    open(joinpath(output, "wing_comparison.csv"), "w") do io
        println(io, "metric,value")
        for (name, value) in rows
            println(io, "$name,$value")
            println("$name = $value")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    output = get(ENV, "EULER3D_OUTPUT", joinpath(@__DIR__, "results"))
    compare_wings(output)
end
