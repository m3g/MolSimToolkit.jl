export radius_of_gyration

"""
    radius_of_gyration(coordinates::PlainCoordinates)

Radius of gyration of each frame of a set of frames held in memory, in the units of the
coordinates. All particles have the same weight. If the coordinates have a unit cell, each
frame is first reconstructed with [`reconstruct_structure!`](@ref), so that the particles
should form a single structure, in sequence. The coordinates given are not modified.

The result is always a vector with one value per frame, also if there is only one frame.

## Example

```jldoctest
julia> using MolSimToolkit, StaticArrays

julia> frames = [[SVector(-r, 0.0, 0.0), SVector(r, 0.0, 0.0)] for r in 1.0:3.0];

julia> radius_of_gyration(PlainCoordinates(frames))
3-element Vector{Float64}:
 1.0
 2.0
 3.0

julia> radius_of_gyration(PlainCoordinates(frames[2])) # a single set of positions
1-element Vector{Float64}:
 2.0
```

"""
radius_of_gyration(coordinates::PlainCoordinates) =
    [_radius_of_gyration(_unwrapped(x, coordinates.unitcell)) for x in coordinates.coordinates]

# The positions of a structure reconstructed across the periodic boundaries, without
# modifying the ones given
_unwrapped(x::AbstractVector, ::Nothing) = x
function _unwrapped(x::AbstractVector, unitcell::UnitCell)
    y = [SVector{3,Float64}(xi) for xi in x]
    return reconstruct_structure!(y, 1:length(y), unitcell)
end

# Of one set of positions. Not a method of `radius_of_gyration`, since neither the
# function of a bare vector of points nor its type would belong to this package.
function _radius_of_gyration(x::AbstractVector)
    c = sum(x) / length(x)
    return sqrt(sum(p -> sum(abs2, p - c), x) / length(x))
end

@testitem "radius_of_gyration" begin
    using MolSimToolkit
    using StaticArrays: SVector

    # a cube of side 2, centered at the origin and displaced, and one twice as large
    cube = vec([SVector(x, y, z) for x in (-1.0, 1.0), y in (-1.0, 1.0), z in (-1.0, 1.0)])
    frames = PlainCoordinates([cube, cube .+ Ref(SVector(5.0, 0.0, -3.0)), 2 .* cube])
    @test radius_of_gyration(frames) ≈ [sqrt(3), sqrt(3), 2 * sqrt(3)]
    @test radius_of_gyration(PlainCoordinates(cube)) ≈ [sqrt(3)]

    # a chain broken by the periodic boundaries is made whole if it has a unit cell
    chain = [SVector(1.5 * i, 0.0, 0.0) for i in 1:6]
    broken = [SVector(mod(x[1], 6.0), x[2], x[3]) for x in chain]
    given = copy(broken)
    whole = radius_of_gyration(PlainCoordinates(chain))
    @test !(radius_of_gyration(PlainCoordinates(broken)) ≈ whole)
    @test radius_of_gyration(PlainCoordinates(broken; unitcell=[6.0, 6.0, 6.0])) ≈ whole
    @test broken == given
end
