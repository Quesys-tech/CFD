const PRANDTL = 0.72
const Gradient = NTuple{5,Vec3}
const ZERO_VEC = (0.0, 0.0, 0.0)
const ZERO_GRADIENT = (ZERO_VEC, ZERO_VEC, ZERO_VEC, ZERO_VEC, ZERO_VEC)

struct TransportFace
    delta::Vec3
    offset::Vec3
    inverse_distance2::Float64
    inverse_normal_distance::Float64
end

struct ViscousTransport
    μ::Float64
    κ::Float64
    faces::Vector{NTuple{6,TransportFace}}
    weights::Vector{NTuple{6,Vec3}}
    gradients::Vector{Gradient}
end

function transport_geometry(mesh, vertices)
    ni, nj, nk = mesh.dims
    dz = SPAN/nk
    centers = vec([(sum(vertices[a,b][1] for a in i:i+1, b in j:j+1)/4,
                    sum(vertices[a,b][2] for a in i:i+1, b in j:j+1)/4,
                    (k-0.5)*dz) for i in 1:ni, j in 1:nj, k in 1:nk])
    n = length(mesh.cells)
    geometry = Vector{NTuple{6,TransportFace}}(undef, n)
    weights = Vector{NTuple{6,Vec3}}(undef, n)
    for (index, location) in enumerate(CartesianIndices(mesh.dims))
        i, j, _ = Tuple(location)
        a, b = vertices[i, j], vertices[i+1, j]
        c, d = vertices[i+1, j+1], vertices[i, j+1]
        edges = ((a,d), (b,c), (a,b), (d,c))
        center = centers[index]
        geometry[index] = ntuple(6) do side
            face = mesh.cells[index].faces[side]
            if side > 4
                delta = dz .* face.normal
                return TransportFace(delta, 0.5 .* delta, 1/dz^2, 1/dz)
            end
            l, r = edges[side]
            offset = ((l[1]+r[1])/2-center[1], (l[2]+r[2])/2-center[2], 0.0)
            delta = face.neighbor > 0 ? centers[face.neighbor] .- center :
                    (2dot3(offset, face.normal)) .* face.normal
            normal_distance = dot3(delta, face.normal)
            normal_distance > 0 || error("Invalid gradient distance at cell $location face $side")
            return TransportFace(delta, offset, 1/dot3(delta, delta), 1/normal_distance)
        end
        weights[index] = least_squares_weights(geometry[index])
    end
    return geometry, weights
end

function least_squares_weights(faces)
    matrix = [sum(f.delta[a]*f.delta[b]*f.inverse_distance2 for f in faces) for a in 1:3, b in 1:3]
    inverse = inv(matrix)
    return ntuple(6) do side
        f = faces[side]
        row = inverse * collect(f.delta .* f.inverse_distance2)
        return (row[1], row[2], row[3])
    end
end

function ViscousTransport(mesh, vertices, μ)
    geometry, weights = transport_geometry(mesh, vertices)
    return ViscousTransport(μ, μ*GAMMA/(GM1*PRANDTL), geometry, weights,
                            fill(ZERO_GRADIENT, length(mesh.cells)))
end

@inline function transport_variables(q, w)
    u, v, z = w.velocity
    return (q[1], u, v, z, w.pressure/q[1]) # T with gas constant R=1
end

@inline function cell_gradient(model, solver, index)
    @inbounds begin
        variables = transport_variables(solver.old[index], solver.prim[index])
        faces = solver.case.mesh.cells[index].faces
        weights = model.weights[index]
        gradient = ZERO_GRADIENT
        for side in 1:6
            neighbor = faces[side].neighbor
            jump = if neighbor > 0
                other = transport_variables(solver.old[neighbor], solver.prim[neighbor])
                other .- variables
            elseif neighbor == WALL
                (0.0, -2variables[2], -2variables[3], -2variables[4], 0.0)
            else
                continue # zero viscous flux through the far boundary
            end
            weight = weights[side]
            gradient = (gradient[1] .+ jump[1] .* weight, gradient[2] .+ jump[2] .* weight,
                        gradient[3] .+ jump[3] .* weight, gradient[4] .+ jump[4] .* weight,
                        gradient[5] .+ jump[5] .* weight)
        end
        return gradient
    end
end

function prepare_chunk!(model::ViscousTransport, solver, chunk)
    @inbounds for index in solver.chunks[chunk]
        model.gradients[index] = cell_gradient(model, solver, index)
    end
    return nothing
end

@inline function reconstructed(q, w, variables, gradient, offset)
    ρ, u, v, z, temperature = ntuple(d -> variables[d] + dot3(gradient[d], offset), 5)
    if !(isfinite(ρ) && isfinite(temperature) && ρ > 0 && temperature > 0)
        return q, w   # revert face reconstruction; never alter a cell average
    end
    velocity = (u, v, z)
    p = ρ*temperature
    return conservative(ρ, velocity, p), Primitive(velocity, p, sqrt(GAMMA*temperature))
end

@inline function traction(μ, gradient, n)
    du, dv, dw = gradient
    divergence = du[1] + dv[2] + dw[3]
    return ntuple(3) do d
        g = gradient[d]
        transpose_term = n[1]*du[d] + n[2]*dv[d] + n[3]*dw[d]
        μ * (dot3(g,n) + transpose_term - (2/3)*divergence*n[d])
    end
end

@inline function wall_traction(model, w, n, index)
    scale = -2model.faces[index][WALL_FACE].inverse_normal_distance
    g = ntuple(d -> (scale*w.velocity[d]) .* n, 3)
    return traction(model.μ, g, n)
end

@inline function numerical_flux(model::ViscousTransport, side, face, q, w, old, prim, case, step, index)
    neighbor, n = face.neighbor, face.normal
    @inbounds geom = model.faces[index][side]
    if neighbor > 0
        @inbounds qr, wr, gl, gr = old[neighbor], prim[neighbor], model.gradients[index], model.gradients[neighbor]
        left, right = transport_variables(q,w), transport_variables(qr,wr)
        qlf, wlf = reconstructed(q,w,left,gl,geom.offset)
        qrf, wrf = reconstructed(qr,wr,right,gr,geom.offset .- geom.delta)
        flux, speed = rusanov(qlf,wlf,qrf,wrf,n)
        corrected(d) = begin
            average = (gl[d] .+ gr[d]) .* 0.5
            difference = right[d]-left[d] - dot3(average, geom.delta)
            average .+ (difference*geom.inverse_distance2) .* geom.delta
        end
        stress = traction(model.μ, (corrected(2), corrected(3), corrected(4)), n)
        velocity = (w.velocity .+ wr.velocity) .* 0.5
        work = dot3(velocity, stress) + model.κ * dot3(corrected(5), n)
        diffusion = 2model.μ*max(4/3, GAMMA/PRANDTL)*geom.inverse_normal_distance / min(q[1], qr[1])
        return flux .- (0.0, stress..., work), speed + diffusion
    elseif neighbor == WALL
        # Stationary no-slip, adiabatic wall: zero mass and energy flux.
        stress = wall_traction(model, w, n, index)
        momentum = w.pressure .* n .- stress
        diffusion = 4model.μ*max(4/3, GAMMA/PRANDTL)*geom.inverse_normal_distance/q[1]
        return (0.0, momentum..., 0.0), abs(dot3(w.velocity,n)) + w.sound + diffusion
    else
        return face_flux(face, q, w, old, prim, case, step, index)
    end
end

@inline function vorticity(gradient)
    u, v, w = gradient[2], gradient[3], gradient[4]
    return (w[2]-v[3], u[3]-w[1], v[1]-u[2])
end
