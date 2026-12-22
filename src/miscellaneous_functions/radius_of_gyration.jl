export radius_of_gyration

"""
    radius_of_gyration(coordinates::PlainCoordinates)

Radius of gyration of each frame of a set of frames held in memory, in the units of the
coordinates. All particles have the same weight, and periodic boundary conditions are not
considered.

## Example

```jldoctest
julia> using MolSimToolkit, StaticArrays

julia> frames = [[SVector(-r, 0.0, 0.0), SVector(r, 0.0, 0.0)] for r in 1.0:3.0];

julia> radius_of_gyration(PlainCoordinates(frames))
3-element Vector{Float64}:
 1.0
 2.0
 3.0
```

"""
radius_of_gyration(coordinates::PlainCoordinates) =
    [_radius_of_gyration(x) for x in coordinates.coordinates]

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
end
