const CFL = 0.8
const WING_MACH = 0.3
const WING_SPAN_CELLS = 3
const HISTORY_INTERVAL = 0.25      # convective times c/U∞
const WING_VTK_INTERVAL = 0.5      # convective times c/U∞
const HISTORY_WINDOW = 4.0
const RESIDUAL_TOL = 5e-5
const LIFT_RANGE_TOL = 1e-4
const WING_MAX_TIME = 40.0

function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, header)
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function fixed_time(snapshot, solver, target)
    time, step = 0.0, 0
    snapshot(solver, step, time)
    frame = 1
    frame_interval = target/20
    while time < target
        dt_scale, _ = evaluate!(solver, step)
        dt = min(CFL * dt_scale, target - time)
        step += 1
        solver = advance!(solver, dt, step)
        time += dt
        if time >= frame*frame_interval || time >= target
            snapshot(solver, step, time)
            frame += 1
        end
    end
    return solver, step
end

function run_uniform(output)
    dims = (12, 9, 7)
    lengths = (1.0, 0.9, 0.7)
    mesh = cartesian_mesh(dims, lengths)
    velocity = (0.31, -0.17, 0.23)
    case = Case("uniform", mesh, 1.2, velocity, 0.81)
    initial = fill(case.ambient, prod(dims))
    before = integrated_state(mesh, initial)
    steps = 100
    solver, time = cartesian_vtk(output, case.name, dims, lengths) do snapshot
        solver = Solver(case, initial)
        time = 0.0
        snapshot(solver, 0, time)
        for step in 1:steps
            dt_scale, _ = evaluate!(solver, step-1)
            dt = CFL * dt_scale
            solver = advance!(solver, dt, step)
            time += dt
            step % 10 == 0 && snapshot(solver, step, time)
        end
        return solver, time
    end
    max_error = ntuple(d -> maximum(abs(q[d]-case.ambient[d]) for q in solver.old), 5)
    difference = integrated_state(mesh, solver.old) .- before
    row = (dims..., CFL, steps, time, max_error..., difference...)
    write_csv(joinpath(output, "uniform.csv"),
              "nx,ny,nz,cfl,steps,time,max_drho,max_dmx,max_dmy,max_dmz,max_dE,d_mass,d_mx,d_my,d_mz,d_energy", [row])
    println("uniform ", row)
    @assert maximum(max_error) <= 1e-13 && maximum(abs.(difference)) <= 1e-13
end

function run_sod(output)
    rows = []
    exact = sod_exact()
    points = sort!(unique!([range(0.0, 1.0; length=1001);
                            [0.5+SOD_TIME*s+offset for s in exact.speeds for offset in (-1e-10, 1e-10)]]))
    write_csv(joinpath(output, "sod_exact.csv"), "x,rho",
              [(x, sod_density(exact, x, SOD_TIME)) for x in points])
    errors = zeros(2)
    for (level, n) in enumerate((100, 200))
        reference = Float64[]
        for axis in 1:3
            dims = ntuple(d -> d == axis ? n : 3, 3)
            lengths = ntuple(d -> d == axis ? 1.0 : 3/n, 3)
            mesh = cartesian_mesh(dims, lengths; periodic=ntuple(d -> d != axis, 3))
            name = "sod_$(("x", "y", "z")[axis])_$n"
            zeros3 = (0.0, 0.0, 0.0)
            ql = conservative(SOD_LEFT[1], zeros3, SOD_LEFT[2])
            qr = conservative(SOD_RIGHT[1], zeros3, SOD_RIGHT[2])
            case = Case(name, mesh, SOD_LEFT[1], zeros3, SOD_LEFT[2])
            initial = [cell[axis] <= n÷2 ? ql : qr for cell in vec(collect(CartesianIndices(dims)))]
            solver, steps = cartesian_vtk(output, name, dims, lengths) do snapshot
                fixed_time(snapshot, Solver(case, initial), SOD_TIME)
            end
            density = zeros(n)
            l1, transverse_spread = 0.0, 0.0
            exact_avg = [sod_cell_average(exact, (i-1)/n, i/n, SOD_TIME) for i in 1:n]
            for (index, cell) in enumerate(CartesianIndices(dims))
                i = cell[axis]
                ρ = solver.old[index][1]
                if all(d -> d == axis || cell[d] == 1, 1:3)
                    density[i] = ρ
                end
                l1 += abs(ρ-exact_avg[i])
                transverse_spread = max(transverse_spread, abs(ρ-density[i]))
            end
            l1 /= prod(dims)
            axis == 1 && (reference = density; errors[level] = l1)
            direction_delta = maximum(abs.(density .- reference))
            row = (name, dims..., CFL, steps, SOD_TIME, l1, direction_delta, transverse_spread)
            push!(rows, row)
            println(row)
            write_csv(joinpath(output, name * ".csv"), "x,rho,rho_exact_cell_average",
                      [((i-0.5)/n, density[i], exact_avg[i]) for i in 1:n])
        end
    end
    write_csv(joinpath(output, "sod_summary.csv"),
              "case,nx,ny,nz,cfl,steps,time,density_l1,density_linf_vs_x,transverse_spread", rows)
    @assert errors[2] < errors[1] && maximum(row[9] for row in rows) <= 1e-12
    @assert maximum(row[10] for row in rows) <= 1e-12
end

function wing_grid(level)
    level == "coarse" && return wing_mesh(72, 26, WING_SPAN_CELLS, 0.027)
    level == "fine" && return wing_mesh(144, 52, WING_SPAN_CELLS, 0.0135)
    error("unknown wing grid '$level', expected coarse or fine")
end

function wake_grid(level)
    level == "coarse" && return wing_mesh(96, 44, WING_SPAN_CELLS, 0.021)
    level == "fine" && return wing_mesh(144, 60, WING_SPAN_CELLS, 0.014)
    error("unknown wake grid '$level', expected coarse or fine")
end

function run_metrics(output)
    rows = map(("coarse", "fine")) do level
        mesh, _ = wing_grid(level)
        defect, relative = metric_closure(mesh)
        @assert relative <= 16eps(Float64)
        row = (level, mesh.dims..., minimum(cell.volume for cell in mesh.cells), defect, relative)
        println("metrics ", row)
        return row
    end
    write_csv(joinpath(output, "mesh_metrics.csv"),
              "grid,ni,nj,nk,min_volume,max_area_defect,max_relative_area_defect", rows)
end

function wing_loads(solver, vertices, dynamic_pressure, lift_direction)
    mesh = solver.case.mesh
    ni, _, nk = mesh.dims
    indices = LinearIndices(mesh.dims)
    p∞ = solver.case.far.pressure
    cp = zeros(ni)
    cp_adjacent = zeros(ni)
    force = (0.0, 0.0, 0.0)
    max_z_cp_delta = 0.0
    for i in 1:ni
        first_cp = 0.0
        for k in 1:nk
            index = indices[i, 1, k]
            face = mesh.cells[index].faces[WALL_FACE]
            w = solver.prim[index]
            model = solver.transport
            if model === nothing
                p, _ = wall_pressure(solver.old[index], w, face.normal)
                stress = ZERO_VEC
            else
                p = w.pressure
                stress = wall_traction(model, w, face.normal, index)
            end
            pressure_delta = p - p∞
            local_cp = pressure_delta / dynamic_pressure
            k == 1 && (first_cp = local_cp)
            max_z_cp_delta = max(max_z_cp_delta, abs(first_cp-local_cp))
            cp[i] += local_cp/nk
            cp_adjacent[i] += (solver.prim[index].pressure-p∞)/(dynamic_pressure*nk)
            force = force .+ face.area .* (pressure_delta .* face.normal .- stress)
        end
    end
    cl = dot3(force, lift_direction)/(dynamic_pressure*CHORD*SPAN)
    x = [(vertices[i, 1][1] + vertices[i+1, 1][1])/2 for i in 1:ni]
    return cl, x, cp, cp_adjacent, max_z_cp_delta
end

function wing_name(level, angle)
    suffix = chopsuffix(string(abs(angle)), ".0")
    return "wing_$(level)_$(angle < 0 ? "m" : "p")$suffix"
end

function run_wing(output, level, angle; tmax=WING_MAX_TIME, reynolds=nothing,
                  geometry=reynolds === nothing ? wing_grid(level) : wake_grid(level))
    mesh, vertices = geometry
    α = deg2rad(angle)
    ρ∞, a∞ = 1.0, 1.0
    p∞ = ρ∞*a∞^2/GAMMA
    speed = WING_MACH*a∞
    velocity = speed .* (cos(α), sin(α), 0.0)
    dynamic_pressure = 0.5ρ∞*speed^2
    lift_direction = (-sin(α), cos(α), 0.0)
    name = wing_name(level, angle)
    if reynolds !== nothing
        name = replace(name, "wing_" => "viscous_"; count=1) * "_re" * chopsuffix(string(reynolds), ".0")
    end
    case = Case(name, mesh, ρ∞, velocity, p∞)
    # Every angle starts with the same zero-angle field. Only the far-field vector
    # drives the flow to the requested angle, including after startup.
    initial = reynolds === nothing ? conservative(ρ∞, (speed, 0.0, 0.0), p∞) : case.ambient
    model = reynolds === nothing ? nothing : ViscousTransport(mesh, vertices, ρ∞*speed*CHORD/reynolds)
    initial_solver = Solver(case, fill(initial, length(mesh.cells)); transport=model)
    base = model === nothing ? nothing : similar(initial_solver.old)
    vtk_interval = model === nothing ? WING_VTK_INTERVAL : 0.25
    target = tmax*CHORD/speed
    history = NTuple{5,Float64}[]
    solver, time, step, residual, window_residual, cl_range, converged =
        wing_vtk(output, name, mesh.dims, vertices) do snapshot
            open(joinpath(output, name * "_history.csv"), "w") do io
                println(io, "step,time,t_convective,residual_linf,cl")
                solver = initial_solver
                time, step, report_time, vtk_time = 0.0, 0, 0.0, 0.0
                cl_range, window_residual = Inf, Inf
                converged = false
                while true
                    convective_time = time*speed/CHORD
                    sample = convective_time >= report_time || time >= target
                    dt_scale, residual = evaluate!(solver, step; measure_residual=sample)
                    if sample
                        cl, _, _, _, _ = wing_loads(solver, vertices, dynamic_pressure, lift_direction)
                        row = (Float64(step), time, convective_time, residual, cl)
                        push!(history, row)
                        println(io, join((step, Base.tail(row)...), ','))
                        flush(io)
                        start = findlast(r -> r[3] <= convective_time-HISTORY_WINDOW, history)
                        if start !== nothing
                            recent = @view history[start:end]
                            cl_min, cl_max = extrema(r -> r[5], recent)
                            cl_range = cl_max-cl_min
                            window_residual = maximum(r -> r[4], recent)
                            converged = model === nothing && window_residual <= RESIDUAL_TOL &&
                                        cl_range <= LIFT_RANGE_TOL
                        end
                        if step == 0 || round(Int, report_time/HISTORY_INTERVAL) % 20 == 0 || converged || time >= target
                            println("$name  step=$step  t*=$(round(convective_time; digits=3))  R=$residual  CL=$cl")
                            flush(stdout)
                        end
                        report_time += HISTORY_INTERVAL
                    end
                    finished = converged || time >= target
                    if convective_time >= vtk_time || finished
                        snapshot(solver, step, time)
                        vtk_time += vtk_interval
                    end
                    finished && return solver, time, step, residual, window_residual, cl_range, converged
                    dt = min(CFL * dt_scale, target-time)
                    step += 1
                    if base === nothing
                        solver = advance!(solver, dt, step)
                    else
                        copyto!(base, solver.old)
                        solver = advance!(solver, dt, step)
                        evaluate!(solver, step)
                        solver = advance!(solver, dt, step, base)
                    end
                    time += dt
                end
            end
        end
    cl, x, cp, cp_adjacent, z_delta = wing_loads(solver, vertices, dynamic_pressure, lift_direction)
    half = mesh.dims[1] ÷ 2
    write_csv(joinpath(output, name * "_cp.csv"),
              "x_over_c,cp_upper,cp_lower,cp_adjacent_upper,cp_adjacent_lower",
              [(x[i]/CHORD, cp[i], cp[end+1-i], cp_adjacent[i], cp_adjacent[end+1-i])
               for i in half:-1:1])
    row = (name, angle, mesh.dims..., CFL, WING_MACH, step, time, time*speed/CHORD, residual,
           cl, window_residual, cl_range, z_delta, converged)
    write_csv(joinpath(output, name * "_summary.csv"),
              "case,angle_deg,ni,nj,nk,cfl,mach,steps,time,t_convective,residual_linf,cl,window_max_residual,window_cl_range,span_cp_linf,converged", [row])
    println(row)
end
