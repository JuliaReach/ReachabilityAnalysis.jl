# ======================================
# Kronecker powers
# ======================================

# TODO refactor to CarlemanLinearization.jl
lift_vector(X0::IA.Interval, N::Number) = lift_vector(Interval(X0), N)

"""
    kron_pow(x::IA.Interval, pow::Int)

Given an interval x and an integer pow, compute `x^pow`.

### Input

- `x`   -- interval
- `pow` -- integer

### Output

An interval enclosure of `x^pow`.

### Examples

```julia
julia> [kron_pow(2 .. 3, i) for i in 1:3]
3-element Array{IntervalArithmetic.Interval{Float64},1}:
  [2, 3]
  [4, 9]
 [8, 27]
```
"""
function kron_pow(x::IA.Interval, pow::Int)
    if pow == 1
        return x
    end

    return x^pow
end

"""
    kron_pow(x::Interval, pow::Int)

Given an interval x and an integer pow, compute `x^pow`.

### Input

- `x`   -- interval
- `pow` -- integer

### Output

An interval enclosure of `x^pow` as a LazySets `Interval`.
"""
function kron_pow(x::Interval, pow::Int)
    if pow == 1
        return x
    end

    return Interval(kron_pow(x.dat, pow))
end

"""
    kron_pow(H::AbstractHyperrectangle, pow::Int)

Given hyperrectangular set `H` and an integer `pow`, compute the Kronecker power
`H^{⊗ pow}`.

### Input

- `H`   -- hyperrectangular set
- `pow` -- integer power

### Output

A hyperrectangle.

### Algorithm

We compute `H^{⊗ pow}` where `H` is a hyperrectangular set by working with `H`
as a product of intervals.

See also `kron_pow` which requires `DynamicPolynomials.jl`.
"""
function kron_pow(H::AbstractHyperrectangle, pow::Int, algorithm=nothing)
    if pow == 1
        return H
    end

    if isnothing(algorithm)
        if !isnothing(Base.get_extension(parentmodule(@__MODULE__),
                                         :ReachabilityAnalysisDynamicPolynomialsExt))
            algorithm = "symbolic"
        else
            algorithm = "explicit"
        end
    end
    if algorithm == "explicit"
        return _kron_pow_explicit(H, pow)
    elseif algorithm == "symbolic"
        return _kron_pow_symbolic(H, pow)
    else
        throw(ArgumentError("algorithm \"$algorithm\" is not known"))
    end
end

function _kron_pow_explicit(H::AbstractHyperrectangle, pow::Int)
    x = [IA.interval(low(H, j), high(H, j)) for j in 1:dim(H)]
    r = reduce(kron, fill(x, pow))

    low_r = inf.(r)
    high_r = sup.(r)
    return Hyperrectangle(; low=low_r, high=high_r)
end

"""
    kron_pow_stack(x::IA.Interval, pow::Int)

Return a hyperrectangle with the interval powers `[x, x^2, …, x^pow]`.

### Input

- `x`   -- interval
- `pow` -- integer power

### Output

A hyperrectangle such that the `i`-th dimension is the interval `x^i`.
"""
function kron_pow_stack(x::IA.Interval, pow::Int)
    return convert(Hyperrectangle, IntervalBox([kron_pow(x, i) for i in 1:pow]...))
end

"""
    kron_pow_stack(x::Interval, pow::Int)

Return a hyperrectangle with the interval powers `[x, x^2, …, x^pow]`.

### Input

- `x`   -- interval
- `pow` -- integer power

### Output

A hyperrectangle such that the `i`-th dimension is the interval `x^i`.
"""
function kron_pow_stack(x::Interval, pow::Int)
    return convert(Hyperrectangle, CartesianProductArray([kron_pow(x, i) for i in 1:pow]))
end

"""
    kron_pow_stack(H::AbstractHyperrectangle, pow::Int)

Return the Cartesian product array ``H × H^{⊗2} × ⋯ × H^{⊗pow}`` where ``H`` is a
hyperrectangular set and ``H^{⊗ i}`` is the `i`-th Kronecker power of ``H``.

### Input

- `H`   -- hyperrectangular set
- `pow` -- integer power

### Output

A Cartesian product array of hyperrectangles.
"""
function kron_pow_stack(H::AbstractHyperrectangle, pow::Int)
    out = [kron_pow(H, i) for i in 1:pow]
    return CartesianProductArray(out)
end

# ------------------------------------------------------------
# Functionality that requires DynamicPolynomials.jl
# ------------------------------------------------------------

# see ReachabilityAnalysisDynamicPolynomialsExt.jl
function _kron_pow_symbolic(H, pow)
    mod = Base.get_extension(parentmodule(@__MODULE__), :ReachabilityAnalysisDynamicPolynomialsExt)
    require(mod, :DynamicPolynomials; fun_name="kron_pow",
            explanation="with the \"symbolic\" algorithm")
    return error()
end

# `kron_pow(x::Vector{<:AbstractVariable}, pow::Int)` for symbolic monomials is defined in
# ReachabilityAnalysisDynamicPolynomialsExt.jl
