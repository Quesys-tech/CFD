const Vec3 = NTuple{3,Float64}
const State = NTuple{5,Float64}
const ZERO_STATE = (0.0, 0.0, 0.0, 0.0, 0.0)
const AXES = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
const WALL = -1
const FARFIELD = -2
const EXTRAPOLATE = 0
const WALL_FACE = 3

@inline dot3(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]

struct Face
    neighbor::Int
    normal::Vec3              # unit normal pointing out of the fluid cell
    area::Float64
end

struct Cell
    volume::Float64
    faces::NTuple{6,Face}     # i-, i+, j-, j+, k-, k+
end

struct Mesh
    dims::NTuple{3,Int}
    cells::Vector{Cell}
end

function checked_mesh(label, dims, cells)
    for (index, cell) in enumerate(cells)
        isfinite(cell.volume) && cell.volume > 0 && continue
        position = Tuple(CartesianIndices(dims)[index])
        error("$label: invalid volume $(cell.volume) at cell $position")
    end
    return Mesh(dims, cells)
end

function cartesian_mesh(dims, lengths; periodic=(true, true, true))
    spacing = lengths ./ dims
    volume = prod(spacing)
    indices = LinearIndices(dims)
    cells = Vector{Cell}(undef, prod(dims))
    for location in CartesianIndices(dims)
        faces = ntuple(6) do side
            axis = (side + 1) ÷ 2
            direction = isodd(side) ? -1 : 1
            adjacent = location[axis] + direction
            neighbor = EXTRAPOLATE
            if periodic[axis] || 1 <= adjacent <= dims[axis]
                address = ntuple(d -> d == axis ? mod1(adjacent, dims[d]) : location[d], 3)
                neighbor = indices[address...]
            end
            return Face(neighbor, direction .* AXES[axis], volume / spacing[axis])
        end
        cells[indices[location]] = Cell(volume, faces)
    end
    return checked_mesh("Cartesian", dims, cells)
end

const CHORD = 1.0
const SPAN = 0.75
const FAR_RADIUS = 12.0

function naca0012(x)
    return 0.6 * (0.2969sqrt(x) + x*(-0.1260 + x*(-0.3516 + x*(0.2843 - 0.1036x))))
end

function wing_vertices(ni, nj, first_layer)
    # Generate the upper half once and reflect it for identical chord stations.
    @assert iseven(ni)
    half = ni ÷ 2
    vertices = Matrix{NTuple{2,Float64}}(undef, ni+1, nj+1)
    # Solve for the constant growth ratio that reaches the outer circle.
    lo, hi = 1.0, 2.0
    for _ in 1:56
        growth = (lo + hi) / 2
        if sum(growth^j for j in 0:nj-1) * first_layer < FAR_RADIUS
            lo = growth
        else
            hi = growth
        end
    end
    layers = [0.0; cumsum([first_layer * lo^j / FAR_RADIUS for j in 0:nj-1])]
    layers[end] = 1.0
    for j in 1:nj+1, i in 0:half
        fraction = i / half
        θ = π * fraction
        xwall = (1 - fraction)^2
        ywall = i in (0, half) ? 0.0 : naca0012(xwall)
        xfar = 0.5 + FAR_RADIUS*cos(θ)
        yfar = i in (0, half) ? 0.0 : FAR_RADIUS*sin(θ)
        s = layers[j]
        x = (1-s)*xwall + s*xfar
        y = (1-s)*ywall + s*yfar
        vertices[i+1, j] = (x, y)
        vertices[ni-i+1, j] = (x, -y)
    end
    return vertices
end

@inline function edge_face(a, b, dz, sign, neighbor)
    dx, dy = b .- a
    edge_length = hypot(dx, dy)
    normal = (-sign*dy/edge_length, sign*dx/edge_length, 0.0)
    return Face(neighbor, normal, edge_length*dz)
end

@inline cross2(a, b) = a[1]*b[2] - a[2]*b[1]

function wing_mesh(ni, nj, nk, first_layer)
    vertices = wing_vertices(ni, nj, first_layer)
    dims = (ni, nj, nk)
    cells = Vector{Cell}(undef, prod(dims))
    indices = LinearIndices(dims)
    dz = SPAN / nk
    for k in 1:nk, j in 1:nj, i in 1:ni
        a, b = vertices[i, j], vertices[i+1, j]
        c, d = vertices[i+1, j+1], vertices[i, j+1]
        area_xy = (cross2(b .- a, c .- a) + cross2(c .- a, d .- a)) / -2
        faces = (
            edge_face(a, d, dz, -1, indices[mod1(i-1, ni), j, k]),
            edge_face(b, c, dz,  1, indices[mod1(i+1, ni), j, k]),
            edge_face(a, b, dz,  1, j == 1 ? WALL : indices[i, j-1, k]),
            edge_face(d, c, dz, -1, j == nj ? FARFIELD : indices[i, j+1, k]),
            Face(indices[i, j, mod1(k-1, nk)], (0.0, 0.0, -1.0), area_xy),
            Face(indices[i, j, mod1(k+1, nk)], (0.0, 0.0,  1.0), area_xy),
        )
        cells[indices[i, j, k]] = Cell(area_xy * dz, faces)
    end
    return checked_mesh("NACA0012 $(dims)", dims, cells), vertices
end

function metric_closure(mesh)
    absolute, relative = 0.0, 0.0
    for cell in mesh.cells
        area_vector = ntuple(d -> sum(f.area*f.normal[d] for f in cell.faces), 3)
        defect = sqrt(dot3(area_vector, area_vector))
        absolute = max(absolute, defect)
        relative = max(relative, defect / sum(f.area for f in cell.faces))
    end
    return absolute, relative
end
