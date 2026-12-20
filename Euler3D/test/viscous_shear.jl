include("../src/Euler3D.jl")
const E = Euler3D

# A small-amplitude transverse shear mode in a periodic cube decays exponentially.
function check_shear()
    dims = (3, 64, 3)
    spacing = (0.1, 1/dims[2], 0.1)
    mesh = E.cartesian_mesh(dims, spacing .* dims)
    case = E.Case("shear_decay", mesh, 1.0, (0.0, 0.0, 0.0), 1/E.GAMMA)
    μ = 0.02
    faces = ntuple(6) do side
        axis = (side+1) ÷ 2
        h = spacing[axis]
        direction = isodd(side) ? -1 : 1
        delta = (h*direction) .* E.AXES[axis]
        E.TransportFace(delta, delta .* 0.5, 1/h^2, 1/h)
    end
    n = length(mesh.cells)
    model = E.ViscousTransport(μ, μ*E.GAMMA/(E.GM1*E.PRANDTL), fill(faces,n),
                               fill(E.least_squares_weights(faces),n), fill(E.ZERO_GRADIENT,n))
    shape = vec([sinpi(2*(cell[2]-0.5)/dims[2]) for cell in CartesianIndices(dims)])
    initial = [E.conservative(1.0, (0.01*s, 0.0, 0.0), case.far.pressure) for s in shape]
    conserved = E.integrated_state(mesh, initial)
    solver = E.Solver(case, initial; transport=model)
    base = similar(initial)
    time, step, target = 0.0, 0, 0.25
    while time < target
        bound, _ = E.evaluate!(solver, step)
        dt = min(E.CFL*bound, target-time)
        step += 1
        copyto!(base, solver.old)
        solver = E.advance!(solver, dt, step)
        E.evaluate!(solver, step)
        solver = E.advance!(solver, dt, step, base)
        time += dt
    end
    amplitude = sum(solver.prim[i].velocity[1]*shape[i] for i in eachindex(shape))/sum(abs2,shape)
    exact = 0.01exp(-μ*(2π)^2*target)
    relative_error = abs(amplitude/exact-1)
    conservation_error = maximum(abs.(E.integrated_state(mesh,solver.old) .- conserved))
    println((dims, step, amplitude, exact, relative_error, conservation_error))
    @assert relative_error < 5e-4
    @assert conservation_error < 1e-13
    @assert E.vorticity((E.ZERO_VEC, (0.0,1.0,0.0), E.ZERO_VEC, E.ZERO_VEC, E.ZERO_VEC)) == (0.0,0.0,-1.0)
end

check_shear()
