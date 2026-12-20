function vtk_series(run, output, name, coordinates, cell_order)
    folder = mkpath(joinpath(output, "vtk", name))
    collection = paraview_collection(joinpath(folder, "flow.pvd"))
    function snapshot(solver, step, time)
        path = joinpath(folder, "step_$(lpad(step, 6, '0'))")
        write_vtk_frame(collection, path, coordinates, cell_order, solver, time)
    end
    try
        return run(snapshot)
    finally
        close(collection)
    end
end

function cartesian_vtk(run, output, name, dims, lengths)
    coordinates = ntuple(d -> range(0.0, lengths[d]; length=dims[d]+1), 3)
    return vtk_series(run, output, name, coordinates, LinearIndices(dims))
end

function wing_vtk(run, output, name, dims, vertices)
    ni, nj, nk = dims
    points = Array{Float64}(undef, 3, ni+1, nj+1, nk+1)
    # Reverse the radial index so VTK hexahedra have right-handed connectivity.
    z = range(0.0, SPAN; length=nk+1)
    for k in 1:nk+1, j in 1:nj+1, i in 1:ni+1
        x, y = vertices[i, nj+2-j]
        points[1, i, j, k] = x
        points[2, i, j, k] = y
        points[3, i, j, k] = z[k]
    end
    cell_order = reverse(LinearIndices(dims); dims=2)
    write_airfoil(mkpath(joinpath(output, "vtk", name)), ni, nk, vertices)
    return vtk_series(run, output, name, (points,), cell_order)
end

function write_airfoil(folder, ni, nk, vertices)
    nodes = LinearIndices((ni, nk+1))
    points = Matrix{Float64}(undef, 3, length(nodes))
    for k in 1:nk+1, i in 1:ni
        x, y = vertices[i, 1]
        j = nodes[i,k]
        points[1,j], points[2,j], points[3,j] = x, y, (k-1)*SPAN/nk
    end
    quads = [MeshCell(VTKCellTypes.VTK_QUAD, (nodes[i,k], nodes[mod1(i+1,ni),k],
                     nodes[mod1(i+1,ni),k+1], nodes[i,k+1])) for i in 1:ni for k in 1:nk]
    return vtk_grid(joinpath(folder, "airfoil"), points, quads; append=true, compress=1) do vtk
        vtk["AirfoilWall", VTKCellData()] = ones(UInt8, length(quads))
    end
end

function write_vorticity!(vtk, cell_order, model::ViscousTransport)
    omega = Matrix{Float64}(undef, 3, length(cell_order))
    qcriterion = Vector{Float64}(undef, length(cell_order))
    for (i, index) in enumerate(cell_order)
        g = model.gradients[index]
        omega[:,i] .= vorticity(g)
        qcriterion[i] = -0.5sum(g[a+1][b]*g[b+1][a] for a in 1:3, b in 1:3)
    end
    vtk["Vorticity", VTKCellData()] = omega
    vtk["QCriterion", VTKCellData()] = qcriterion
end
write_vorticity!(vtk, cell_order, ::Nothing) = nothing

function write_vtk_frame(collection, path, coordinates, cell_order, solver, time)
    n = length(cell_order)
    density = Vector{Float64}(undef, n)
    pressure = similar(density)
    energy = similar(density)
    mach = similar(density)
    momentum = Matrix{Float64}(undef, 3, n)
    velocity = similar(momentum)
    for (j, index) in enumerate(cell_order)
        q, w = solver.old[index], solver.prim[index]
        density[j] = q[1]
        energy[j] = q[5]
        pressure[j] = w.pressure
        mach[j] = sqrt(dot3(w.velocity, w.velocity)) / w.sound
        for d in 1:3
            momentum[d, j] = q[d+1]
            velocity[d, j] = w.velocity[d]
        end
    end
    vtk = vtk_grid(path, coordinates...; append=true, compress=1, ascii=false)
    vtk["Density", VTKCellData()] = density
    vtk["Momentum", VTKCellData()] = momentum
    vtk["TotalEnergyDensity", VTKCellData()] = energy
    vtk["Pressure", VTKCellData()] = pressure
    vtk["Velocity", VTKCellData()] = velocity
    vtk["Mach", VTKCellData()] = mach
    write_vorticity!(vtk, cell_order, solver.transport)
    close(vtk)  # Register the frame only after its data has been saved.
    collection[time] = vtk
    return nothing
end
