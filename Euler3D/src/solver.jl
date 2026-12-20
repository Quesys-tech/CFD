const GAMMA = 1.4
const GM1 = GAMMA - 1

struct Primitive
    velocity::Vec3
    pressure::Float64
    sound::Float64
end

@inline function conservative(ρ, velocity, p)
    u, v, w = velocity
    energy = p/GM1 + 0.5ρ*dot3(velocity, velocity)
    return (ρ, ρ*u, ρ*v, ρ*w, energy)
end

struct Case
    name::String
    mesh::Mesh
    ambient::State
    far::Primitive
end

function invalid_state(case, step, index, location, ρ, p, q)
    cell = Tuple(CartesianIndices(case.mesh.dims)[index])
    error("$(case.name): step $step, cell $cell ($location), density=$ρ, pressure=$p, state=$q")
end

@inline function primitive_state(q, case, step, index, location)
    ρ, mx, my, mz, energy = q
    if !(isfinite(ρ) && ρ > 0)
        invalid_state(case, step, index, location, ρ, NaN, q)
    end
    invρ = 1 / ρ
    velocity = (mx*invρ, my*invρ, mz*invρ)
    p = GM1 * (energy - 0.5dot3((mx, my, mz), velocity))
    sound2 = GAMMA * p * invρ
    if !(isfinite(p) && p > 0 && isfinite(sound2) && sound2 > 0)
        invalid_state(case, step, index, location, ρ, p, q)
    end
    return Primitive(velocity, p, sqrt(sound2))
end

function Case(name, mesh, ρ, velocity, p)
    return Case(name, mesh, conservative(ρ, velocity, p), Primitive(velocity, p, sqrt(GAMMA*p/ρ)))
end

@inline function physical_flux(q, p, un, normal)
    return (q[1]*un, q[2]*un + p*normal[1], q[3]*un + p*normal[2],
            q[4]*un + p*normal[3], (q[5]+p)*un)
end

@inline function rusanov(ql, wl, qr, wr, normal)
    unl = dot3(wl.velocity, normal)
    unr = dot3(wr.velocity, normal)
    speed = max(abs(unl) + wl.sound, abs(unr) + wr.sound)
    fl = physical_flux(ql, wl.pressure, unl, normal)
    fr = physical_flux(qr, wr.pressure, unr, normal)
    flux = ntuple(d -> 0.5*(fl[d] + fr[d] - speed*(qr[d] - ql[d])), 5)
    return flux, speed
end

@inline function wall_pressure(q, w, normal)
    un = dot3(w.velocity, normal)
    speed = abs(un) + w.sound
    # Rusanov with the ghost's normal velocity reversed; mass and energy fluxes vanish.
    pwall = w.pressure + q[1]*un*(un + speed)
    return pwall, speed
end

@inline function characteristic_state(q, w, normal, case, step, index)
    far = case.far
    uin = dot3(w.velocity, normal)
    ufar = dot3(far.velocity, normal)
    uin >= w.sound && return q, w
    uin <= -w.sound && return case.ambient, far
    outgoing = uin + 2w.sound/GM1
    incoming = ufar - 2far.sound/GM1
    un = (outgoing + incoming) / 2
    sound = (outgoing - incoming) * GM1 / 4
    if !(isfinite(sound) && sound > 0)
        invalid_state(case, step, index, "far-field sound speed", NaN, NaN, q)
    end
    source, ρsource, usource = un < 0 ? (far, case.ambient[1], ufar) : (w, q[1], uin)
    ratio = sound / source.sound
    ρ = ρsource * ratio^5  # isentropic, 2/(γ-1) = 5
    p = ρ * sound^2 / GAMMA
    velocity = source.velocity .+ (un - usource) .* normal
    qb = conservative(ρ, velocity, p)
    if !(isfinite(ρ) && ρ > 0 && isfinite(p) && p > 0 && all(isfinite, qb))
        invalid_state(case, step, index, "far-field ghost", ρ, p, qb)
    end
    return qb, Primitive(velocity, p, sound)
end

@inline function face_flux(face, q, w, old, prim, case, step, index)
    neighbor, normal = face.neighbor, face.normal
    if neighbor > 0
        @inbounds return rusanov(q, w, old[neighbor], prim[neighbor], normal)
    elseif neighbor == WALL
        p, speed = wall_pressure(q, w, normal)
        if !(isfinite(p) && p > 0)
            invalid_state(case, step, index, "slip-wall interface", q[1], p, q)
        end
        return (0.0, p*normal[1], p*normal[2], p*normal[3], 0.0), speed
    elseif neighbor == FARFIELD
        qb, wb = characteristic_state(q, w, normal, case, step, index)
        return rusanov(q, w, qb, wb, normal)
    else
        un = dot3(w.velocity, normal)
        return physical_flux(q, w.pressure, un, normal), abs(un) + w.sound
    end
end

@inline function numerical_flux(::Nothing, side, face, q, w, old, prim, case, step, index)
    return face_flux(face, q, w, old, prim, case, step, index)
end

@inline function cell_rhs(index, old, prim, case, step, transport=nothing)
    @inbounds q, w, cell = old[index], prim[index], case.mesh.cells[index]
    net = ZERO_STATE
    spectral_sum = 0.0
    for side in 1:6
        face = cell.faces[side]
        flux, speed = numerical_flux(transport, side, face, q, w, old, prim, case, step, index)
        net = net .+ face.area .* flux
        spectral_sum += face.area*speed
    end
    return net .* (-1/cell.volume), cell.volume / spectral_sum
end

struct Solver{T}
    case::Case
    old::Vector{State}
    next::Vector{State}
    prim::Vector{Primitive}
    chunks::Vector{UnitRange{Int}}
    local_dt::Vector{Float64}
    local_residual::Vector{Float64}
    transport::T
end

function Solver(case, initial::Vector{State}; transport=nothing)
    prim = [primitive_state(q, case, 0, i, "initial") for (i, q) in enumerate(initial)]
    n = length(initial)
    nt = min(Threads.nthreads(), max(1, n ÷ 512))
    chunks = [(n*(k-1) ÷ nt + 1):(n*k ÷ nt) for k in 1:nt]
    return Solver(case, initial, similar(initial), prim, chunks, zeros(nt), zeros(nt), transport)
end

@inline function rhs_chunk!(solver, chunk, step, measure_residual)
    min_dt = Inf
    residual = 0.0
    ρ, a = solver.case.ambient[1], solver.case.far.sound
    scale = (1/ρ, 1/(ρ*a), 1/(ρ*a), 1/(ρ*a), 1/(ρ*a^2))
    @inbounds for i in solver.chunks[chunk]
        rhs, cell_dt = cell_rhs(i, solver.old, solver.prim, solver.case, step, solver.transport)
        solver.next[i] = rhs
        min_dt = min(min_dt, cell_dt)
        if measure_residual
            residual = max(residual, maximum(abs.(rhs .* scale)))
        end
    end
    solver.local_dt[chunk] = min_dt
    solver.local_residual[chunk] = residual
    return nothing
end

prepare_chunk!(::Nothing, solver, chunk) = nothing

function evaluate!(solver, step; measure_residual=false)
    if solver.transport !== nothing
        if length(solver.chunks) == 1
            prepare_chunk!(solver.transport, solver, 1)
        else
            Threads.@threads :static for chunk in eachindex(solver.chunks)
                prepare_chunk!(solver.transport, solver, chunk)
            end
        end
    end
    if length(solver.chunks) == 1
        rhs_chunk!(solver, 1, step, measure_residual)
    else
        Threads.@threads :static for chunk in eachindex(solver.chunks)
            rhs_chunk!(solver, chunk, step, measure_residual)
        end
    end
    return minimum(solver.local_dt), maximum(solver.local_residual)
end

@inline stage_average(new, ::Nothing, i) = new
@inline stage_average(new, base, i) = (new .+ base[i]) .* 0.5

@inline function advance_chunk!(solver, chunk, dt, step, base)
    @inbounds for i in solver.chunks[chunk]
        old, rhs = solver.old[i], solver.next[i]
        new = stage_average(ntuple(d -> old[d] + dt*rhs[d], 5), base, i)
        solver.prim[i] = primitive_state(new, solver.case, step, i, "updated")
        solver.next[i] = new
    end
    return nothing
end

function advance!(solver, dt, step, base=nothing)
    if length(solver.chunks) == 1
        advance_chunk!(solver, 1, dt, step, base)
    else
        Threads.@threads :static for chunk in eachindex(solver.chunks)
            advance_chunk!(solver, chunk, dt, step, base)
        end
    end
    return Solver(solver.case, solver.next, solver.old, solver.prim, solver.chunks,
                  solver.local_dt, solver.local_residual, solver.transport)
end

function integrated_state(mesh, values)
    return ntuple(5) do d
        sum(mesh.cells[i].volume * q[d] for (i, q) in enumerate(values))
    end
end
