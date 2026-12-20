module Euler3D

using WriteVTK
using LinearAlgebra: inv

include("mesh.jl")
include("solver.jl")
include("viscous.jl")
include("vtk_output.jl")
include("sod.jl")
include("cases.jl")

end
