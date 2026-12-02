module BlockAverages

import LinearAlgebra: dot
import Statistics: mean, std
import StatsBase: autocor
import EasyFit: fitexp, upper, lower
export BlockAverageData, BlockDistribution
export block_average, block_distribution

"""
    BlockAverageData{T,DT}

Structure that contains the result of the block-average analysis of the sequence. 
`T` is the type of the data points, and `DT` the type of the time-step (both can have units).

`x` is the original data set. 

`xmean` is the property value computed for all data (usually the mean, but not necessarily)

`blocksize` is an array of block sizes, in which the data was split. 
By default it goes from `1` to `length(x)`, with a number of points corresponding to the
number of integer divisions of `length(x)`.

`xmean_maxerr`: The property is computed for each block, and the maximum error (difference
between the property in the block and the average property) is stored in this array, for
each blocks size. 

`xmean_stderr`: The standard error of the estimates of the property, meaning the standard
deviation of the estimates divided by the square root of the number of blocks. 

`autocor`: Is the autocorrelation function of the data, as a function of the lag. 

`lags`: Is the set of "time" lags for which the autocorrelation will be computed. Defined by
the `lags` parameter of the `block_average` function, as a range. 

`tau`: The characteristic decay time of the autocorrelation function, as obtained by fitting
of a single exponential, of the form `exp(-t/tau)` to the data, in units of the time-step `dt`. 

`tau_int`: The integrated autocorrelation time, `1 + 2*sum(autocor)`, where the sum runs over the
lags before the autocorrelation drops below the 95% significance threshold `1.96/sqrt(length(x))`,
in units of the time-step `dt`.

`n_effective`: The effective number of independent samples, `length(x)/tau_int`.

`xmean_stderr_neff`: The standard error of the mean computed with the effective number
of samples, `std(x)/sqrt(n_effective)`.

`dt`: The time-step between data points.

"""
struct BlockAverageData{T,DT}
    x::Vector{T}
    xmean::T
    blocksize::Vector{Int}
    xmean_maxerr::Vector{T}
    xmean_stderr::Vector{T}
    lags::AbstractVector{Int}
    autocor::Vector{Float64}
    tau::DT
    tau_int::DT
    n_effective::Float64
    xmean_stderr_neff::T
    dt::DT
end

function _print_block_sizes(blocksize)
    if length(blocksize) < 5
        "[$(join(blocksize, ", "))]"
    else
        "[$(blocksize[1]), $(blocksize[2]), ..., $(blocksize[end-1]), $(blocksize[end])]"
    end
end

function Base.show(io::IO, ::MIME"text/plain", b::BlockAverageData)
    merr = findmax(b.xmean_stderr)
    print(io, chomp(
        """
        -------------------------------------------------------------------
        BlockAverageData
        -------------------------------------------------------------------
        Estimated value (mean by default) = $(b.xmean)
        Length of data series: $(length(b.x))

        Block sizes: $(_print_block_sizes(b.blocksize))

        Maximum standard error (error, block size): $((merr[1], b.blocksize[merr[2]]))

        Deviations in last 3 blocks:
                 percentual: $((100/b.xmean)*(b.xmean_maxerr[max(1,lastindex(b.xmean_maxerr)-2):end] .- b.xmean))  
                   absolute: [$(join(b.xmean_maxerr[max(1,lastindex(b.xmean_maxerr)-2):end] .- b.xmean, ", "))]  

        Characteristic time of autocorrelation decay: 
                as fraction of series length: $(b.tau / length(b.x))
                                    absolute: $(b.tau)

        Integrated tau: $(b.tau_int); n_effective = $(b.n_effective)
        With n_effective: SEM: $(b.xmean_stderr_neff)
        -------------------------------------------------------------------
        """
    ))
end

#
# Checks if the length of the data is a multiple of block_size, and if not adjust
# the length and print a warning
#
function adjust_xinput(x_input, block_size, var="max_block_size")
    if length(x_input) < block_size
        throw(ArgumentError("number of data points must be greater than $var"))
    end
    if length(x_input) % block_size != 0
        x = @view(x_input[firstindex(x_input):lastindex(x_input)-length(x_input)%block_size])
        @warn """\n
            Number of data points is not a multiple of $var.

            This may cause poor block sampling, because the analysis
            is performed only for sets of blocks that encompass to complete
            data set. 

            >> Only the first $(length(x)) data points will be considered.

        """ _file = nothing _line = nothing
    else
        x = x_input ./ oneunit(eltype(x_input))
    end
    return x
end

"""
    block_average(
        x::AbstractVector{T};
        by = mean,
        min_block_size::Integer = 1,
        max_block_size::Integer = length(x),
        lags::Union{Nothing,AbstractVector{<:Integer}} = nothing,
        dt::Number=1.0,
    ) where {T<:Number}

This function performs some convergence analysis for a property computed from a series of data, typically a time-series. 
The data is given in vector `x`, and `by` defines the property to be estimated, typically, and by default, the mean value.

Two analyses are performed: a block averaging, in which the data is split in to blocks, and the mean value (or `by` value)
in each block is computed independently. The output will contain the worst estimate obtained for all blocks, and the
standard error of the estimates, as a function of the block size. 

Finally, the autocorrelation function of the data is computed, and a single exponential is fitted, to obtain the
characteristic time of the decay of the correlation. 

The output will be a structure of type `BlockAverageData{T}`. See the corresponding help entry for more information.

All results can be plot with a convenience function `BlockAverage.plot`

The `lags` keyword can be tuned to define the range of intervals and length of the autocorrelation calculation, with
important implications to the exponential fit and correlation curve shape. See the `StatsBase.autocor` help for 
further information.

`dt` provides the time-step between data points. Both data points and the time-step can have units from `Unitful.jl`.

## Example

```julia-repl
julia> using MolSimToolkit

julia> x = BlockAverages.test_data(10^6); # example data generator

julia> b = block_average(x, lags=0:100:10^5)
-------------------------------------------------------------------
BlockAverageData
-------------------------------------------------------------------
Estimated value (mean by default) = -0.13673023261452855
Length of data series: 1000000

Block sizes: [1, 2, ..., 500000, 1000000]

Maximum standard error (error, block size): (0.23264202379194165, 500000)

Deviations in last 3 blocks:
         percentual: [-349.5348293165444, -170.1467329817311, -0.0]  
           absolute: [0.47791978519330647, 0.23264202379194168, 0.0]  

Autocorrelation is first zero with lag: 16400
Characteristic time of autocorrelation decay: 
        as fraction of series length: 0.0037856443348888848
                            absolute: 3785.6443348888847
-------------------------------------------------------------------

julia> using Plots

julia> plot(b) # creates a plot with the results

```
"""
#
# Fits a single exponential, `exp(-t/tau)`, to the autocorrelation function `_autocor`,
# returning the characteristic decay time `tau`, in units of the lag.
#
# `fitexp` starts its non-linear fit from a random initial guess, and occasionally diverges
# from it, returning a large negative `tau` (about one call in 250, for a short series,
# always close to -7.7e8 for the test series of this package). A characteristic decay time
# cannot be negative, so the fit is simply repeated when that happens: the failure depends
# only on the initial guess, so a new attempt succeeds with the same probability as any
# other. The number of attempts is bounded, and the last value is returned if all of them
# fail, so that an input for which the fit cannot succeed does not loop indefinitely.
#
function _fit_tau(lags, _autocor; max_attempts::Int=10)
    local tau
    for _ in 1:max_attempts
        tau = fitexp(lags, _autocor, c=0.0, u=upper(a=1.1), l=lower(a=0.9)).b
        tau > 0 && break
    end
    return tau
end

function block_average(
    x_input::AbstractVector{TINPUT};
    by=mean,
    min_block_size::Integer=1,
    max_block_size::Integer=length(x_input),
    lags::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    dt::Number=1.0,
) where {TINPUT<:Number}

    x = adjust_xinput(x_input, max_block_size)
    T = eltype(x)
    dt = 1.0 * dt
    DT = typeof(dt)

    n = length(x)
    xmean = by(x)
    xmean_maxerr = T[]
    xmean_stderr = T[]
    blocksize = Int[]

    for block_size in min_block_size:max_block_size
        nblocks = n ÷ block_size
        remaining = n % block_size
        if remaining != 0
            continue
        end

        # Add new point to vectors
        push!(blocksize, block_size)
        push!(xmean_maxerr, zero(T))
        push!(xmean_stderr, zero(T))

        # Compute the property in each block, and keep the maximum error
        diff_max = typemin(T)
        for i in 1:nblocks
            xblock = @view x[brange(i, block_size)]
            this_block_mean = by(xblock)
            diff = abs(this_block_mean - xmean)
            if diff > diff_max
                diff_max = diff
                xmean_maxerr[end] = this_block_mean
            end
            # Compute the standard deviation of the property estimate (σ²/√N)
            xmean_stderr[end] += (this_block_mean - xmean)^2
        end
        if nblocks > 1
            xmean_stderr[end] = sqrt(xmean_stderr[end] / (nblocks - 1))
            # We want the standard error, so
            xmean_stderr[end] /= sqrt(nblocks)
        end
    end

    n_input = length(x_input)

    # Compute auto-correlation function of the data
    if isnothing(lags)
        lags = 0:n-1
    end
    _autocor = autocor(x, lags)

    t95 = 1.96 / sqrt(n_input)
    i95 = findfirst(i -> _autocor[i] <= t95, eachindex(lags))
    isnothing(i95) && (i95 = length(lags))
    tau = _fit_tau(lags[1:i95], _autocor[1:i95])
    tau_int = 1 + 2 * sum(_autocor[i] for i in 2:i95-1; init=0.0)
    n_eff = n / tau_int
    xmean_stderr_neff = std(x) / sqrt(n_eff)
    return BlockAverageData{TINPUT,DT}(
        x_input,
        xmean * oneunit(TINPUT),
        blocksize,
        xmean_maxerr * oneunit(TINPUT),
        xmean_stderr * oneunit(TINPUT),
        lags,
        _autocor,
        tau * dt,
        tau_int * dt,
        n_eff,
        xmean_stderr_neff * oneunit(TINPUT),
        dt,
    )

end

"""
    BlockDistribution{N,T}

Structure that contains the distribution of the estimates of a property computed for 
each block of the data, as returned by `block_distribution`. `N` is the number of blocks, 
and `T` is the type of the data points.

`mean`: The mean of the complete data set.

`std_of_the_mean`: The standard deviation of the estimates of the property in the blocks.

`block_mean`: Vector with the estimate of the property computed for each block.

`std_err_of_the_mean`: The standard error of the mean, `std_of_the_mean/sqrt(N)`.

"""
struct BlockDistribution{N,T}
    mean::T
    std_of_the_mean::T
    block_mean::Vector{T}
    std_err_of_the_mean::T
end
function Base.show(io::IO, ::MIME"text/plain", m::BlockDistribution)
    print(
        io,
        """
        -------------------------------------------------------------------
        BlockDistribution
        -------------------------------------------------------------------
        Number of blocks: $(length(m.block_mean))
        Estimated mean: = $(m.mean)
        Standard error of the mean: $(m.std_err_of_the_mean)
        Standard deviation of the mean: $(m.std_of_the_mean)
        > block_mean contains the mean computed for each block.
        -------------------------------------------------------------------
        """
    )
end

"""
    block_distribution(x_input::AbstractVector; block_size::Integer) = 
        block_distribution(mean, x_input, block_size::Integer)
    block_distribution(by::Function, x_input::AbstractVector, block_size::Integer)

Given the data and the block size, computes the distribution of estimates of the 
properties for each block. Returns a `BlockDistribution{NBLOCKS}` object. The
block size must be an integer.

# Example

```julia-repl
julia> using MolSimToolkit

julia> x = BlockAverages.test_data(10^7);

julia> d = block_distribution(x; block_size = 25*10^3)
-------------------------------------------------------------------
BlockDistribution{400}
-------------------------------------------------------------------
Number of blocks: 400
Estimated value: = 0.025151622077551537
Standard error of the mean: 0.05596145099711976
Standard deviation of the mean: 1.119229019942395
> block_mean contains the mean computed for each block.
-------------------------------------------------------------------
```

The distribution is stored in the `d.block_mean` vector, and can be plotted with:
```julia-repl
julia> using Plots

julia> histogram(d)
```

"""
function block_distribution(by::Function, x_input::AbstractVector{T}, block_size::Integer) where {T}
    if block_size < 1
        throw(ArgumentError((
            "block_size not properly defined. Use, for example: block_distribution(x; block_size=10^5)"
        )))
    end
    x = adjust_xinput(x_input, block_size, "block_size")
    n = length(x)
    nblocks = n ÷ block_size
    block_mean = fill(0.0, nblocks)
    # Compute the property in each block
    for i in 1:nblocks
        xblock = @view x[brange(i, block_size)]
        block_mean[i] = by(xblock)
    end
    return BlockDistribution{nblocks, T}(
        oneunit(T) * mean(x), 
        oneunit(T) * std(block_mean), 
        oneunit(T) * block_mean, 
        oneunit(T) * std(block_mean) / sqrt(nblocks)
        )
end
block_distribution(x_input::AbstractVector; block_size::Integer=0) = block_distribution(mean, x_input, block_size)

# Range of indices for block i of size block_size
function brange(i, block_size)
    ifirst = (i - 1) * block_size + 1
    ilast = ifirst + block_size - 1
    return ifirst:ilast
end

# Generate correlated data to test
function test_data(n; variance=0.1, temperature=1.0)
    x = Vector{Float64}(undef, n)
    x[1] = 0.0
    u = 0.0
    i = 1
    while i < n
        x_trial = x[i] + variance * randn()
        u_trial = x_trial^2
        if u_trial < u || exp((u - u_trial) / temperature) > 0.5
            i += 1
            x[i] = x_trial
            u = u_trial
        end
    end
    x
end

end # module BlockAverage

@testitem "block_averages" begin
    using MolSimToolkit
    using ShowMethodTesting
    using Unitful
    x = sin.(range(0,10; length=100))
    @test parse_show(block_average(x); repl=Dict("MolSimToolkit." => "", "BlockAverages." => "")) ≈
          """
          -------------------------------------------------------------------
          BlockAverageData
          -------------------------------------------------------------------
          Estimated value (mean by default) = 0.17919314549243645
          Length of data series: 100
          
          Block sizes: [1, 2, ..., 50, 100]
          
          Maximum standard error (error, block size): (0.2639324800874966, 20)
          
          Deviations in last 3 blocks:
                   percentual: [-336.4364749304436, 20.95533359280619, 0.0]  
                     absolute: [-0.6028711020117342, 0.03755052141338261, 0.0]  
          
          Characteristic time of autocorrelation decay: 
                  as fraction of series length: 0.1261996015343501
                                      absolute: 12.619960153435008
          
          Integrated tau: 18.807525484818207; n_effective = 5.317020576721903
          With n_effective: SEM: 0.2897251593116128
          -------------------------------------------------------------------
          """ float_match = (a, b) -> isapprox(a, b; rtol=0.1)

    @test parse_show(block_distribution(x; block_size=2); repl=Dict("MolSimToolkit." => "", "BlockAverages." => "")) ≈
          """
          -------------------------------------------------------------------
          BlockDistribution
          -------------------------------------------------------------------
          Number of blocks: 50
          Estimated mean: = 0.17919314549243645
          Standard error of the mean: 0.09481562322937186
          Standard deviation of the mean: 0.6704477014791758
          > block_mean contains the mean computed for each block.
          -------------------------------------------------------------------
          """

    @test_logs (:warn, r"Number of data") block_distribution(sin.(range(0.0, 10.0; length=10)); block_size=3)
    @test_throws "block_size not" block_distribution(sin.(range(0.0, 10.0; length=10)); block_size=-1)

    # Test output with units and the definition of dt
    xu = x .* 1u"cm"
    b1 = block_average(xu; dt=1u"s")
    @test parse_show(b1; repl=Dict("MolSimToolkit." => "", "BlockAverages." => "")) ≈
          """
          -------------------------------------------------------------------
          BlockAverageData
          -------------------------------------------------------------------
          Estimated value (mean by default) = 0.17919314549243645 cm
          Length of data series: 100
          
          Block sizes: [1, 2, ..., 50, 100]
          
          Maximum standard error (error, block size): (0.2639324800874966 cm, 20)
          
          Deviations in last 3 blocks:
                   percentual: [-336.4364749304436, 20.95533359280619, 0.0]  
                     absolute: [-0.6028711020117342 cm, 0.03755052141338261 cm, 0.0 cm]  
          
          Characteristic time of autocorrelation decay: 
                  as fraction of series length: 0.12619872668670215 s
                                      absolute: 12.619872668670215 s
          
          Integrated tau: 18.807525484818207 s; n_effective = 5.317020576721903
          With n_effective: SEM: 0.2897251593116128 cm
          -------------------------------------------------------------------
          """ float_match = (a, b) -> isapprox(a, b; rtol=0.1)

    @test parse_show(block_distribution(xu; block_size=2); repl=Dict("MolSimToolkit." => "", "BlockAverages." => "")) ≈
          """
          -------------------------------------------------------------------
          BlockDistribution
          -------------------------------------------------------------------
          Number of blocks: 50
          Estimated mean: = 0.17919314549243645 cm
          Standard error of the mean: 0.09481562322937186 cm
          Standard deviation of the mean: 0.6704477014791758 cm
          > block_mean contains the mean computed for each block.
          -------------------------------------------------------------------
          """

    # Test output with fractional unit of dt
    xu = x .* 1u"cm"
    b2 = block_average(xu; dt=0.25u"s")
    @test b1.autocor ≈ b2.autocor
    @test b1.n_effective ≈ b2.n_effective
    @test b1.xmean ≈ b2.xmean
    @test b1.tau_int ≈ 4 * b2.tau_int rtol=0.05
    @test typeof(first(b2.autocor)) == Float64
    @test unit(b2.xmean) == u"cm"
    @test unit(b2.tau) == u"s"

    b3 = block_average(xu; dt=2u"s")
    @test b1.autocor ≈ b2.autocor
    @test b1.n_effective ≈ b2.n_effective
    @test b1.xmean ≈ b2.xmean
    @test b3.tau_int ≈ 8 * b2.tau_int rtol=0.05

    # `tau` is obtained from a non-linear fit started from a random initial guess, so
    # it is not reproducible to the last digit between calls, and the rtol below
    # accommodates that. Divergent fits, which used to return a large negative `tau`
    # for about one call in 250 and made these comparisons fail intermittently, are
    # now repeated by `_fit_tau`. What is left is bimodal: `tau` is 12.62 for this
    # series, with a secondary mode at 12.10 reached by about 0.4% of the fits, so the
    # largest relative difference between two of them is 0.0435, measured over 4000
    # pairs. That is bounded, rather than a tail that grows with the number of
    # samples, but it leaves little room below the rtol of 0.05.
    @test b1.tau ≈ 4 * b2.tau rtol=0.05
    @test b3.tau ≈ 8 * b2.tau rtol=0.05

    # `_fit_tau` must never return a non-positive decay time. The underlying fit
    # diverges on its own about 0.4% of the time, so these 100 calls would catch a
    # regression that removed the retry about a third of the time on a single job, and
    # with near certainty across the platforms of the CI matrix. The comparisons of the
    # printed `tau` above are the other detector, and they run on every job too. More
    # calls here would raise the odds, but each one costs a fit of its own.
    @test all(block_average(x).tau > 0 for _ in 1:100)

end
