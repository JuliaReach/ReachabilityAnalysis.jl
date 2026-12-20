module ReachabilityAnalysisSymbolicsExt

import ReachabilityAnalysis: _jacobian_expression, _jacobian_function,
                             _hessian_expression, _hessian_function,
                             _enclose_hessian, _linearize
using ReachabilityAnalysis: AbstractRangeEnclosureMethod,
                            IntervalArithmeticEnclosure, VectorField, field
using Symbolics: Num, build_function, hessian, jacobian, substitute, value,
                 variable
using IntervalBoxes: IntervalBox
using LazySets: Hyperrectangle, Universe, center
using LinearAlgebra: I
using MathematicalSystems: AbstractContinuousSystem, BlackBoxContinuousSystem,
                           ConstrainedAffineControlContinuousSystem, IVP,
                           statedim

const BBCS = BlackBoxContinuousSystem

# ===========================================================================
# Functionalities for Jacobian matrices
# ===========================================================================

# ----------------------------------------
# Symbolic expressions for the Jacobian
# ----------------------------------------

function _jacobian_expression(f::AbstractVector{Num}, var::Vector{Num})
    Jsym = jacobian(f, var)
    return Jsym
end

function _jacobian_expression(sys::BBCS{Vector{Num}}, var)
    field = sys.f
    return _jacobian_expression(field, var)
end

# fallback for nonlinear systems: assumes in-place form f!(dx, x, p, t),
# *ignoring* p and t args and uses `var` to trace the associated symbolic function
function _jacobian_expression(sys::BBCS, var)
    n = length(var) # dimension
    expr = Vector{Num}(undef, n)
    field! = sys.f
    field!(expr, var, [], [])
    return _jacobian_expression(expr, var)
end

# fallback implementation: extract the vector field and use the symbolic variables
# `var` to trace the associated symbolic vector field
function _jacobian_expression(sys::AbstractContinuousSystem, var)
    F = field(VectorField(sys))
    expr = F(var)
    return _jacobian_expression(expr, var)
end

function _jacobian_expression(ivp::IVP, var)
    return _jacobian_expression(ivp.s, var)
end

# ------------------------------------------
# Julia functions to evaluate the Jacobian
# ------------------------------------------

# given an ODE right-hand-side, compute the Jacobian function symbolically,
# then compile a Julia function for that symbolic expression
function _jacobian_function(f::AbstractVector{Num}, var::Vector{Num})

    # compute the symbolic jacobian
    Jsym = _jacobian_expression(f, var)

    # use the out-of-place version
    Jexpr = build_function(Jsym, var)[1]

    # return the associated Julia function
    return eval(Jexpr)
end

function _jacobian_function(sys::BBCS{Vector{Num}}, var)
    field = sys.f
    return _jacobian_function(field, var)
end

# fallback for nonlinear systems: assumes in-place form f!(dx, x, p, t),
# *ignoring* p and t args and uses `var` to trace the associated symbolic function
function _jacobian_function(sys::BBCS, var)
    n = length(var) # dimension
    expr = Vector{Num}(undef, n)
    field! = sys.f
    field!(expr, var, [], [])
    return _jacobian_function(expr, var)
end

# fallback implementation: extract the vector field and use the symbolic variables
# `var` to trace the associated symbolic vector field
function _jacobian_function(sys::AbstractContinuousSystem, var)
    F = field(VectorField(sys))
    expr = F(var)
    return _jacobian_function(expr, var)
end

function _jacobian_function(ivp::IVP, var)
    return _jacobian_function(ivp.s, var)
end

# ===========================================================================
# Functionalities for Hessian matrices
# ===========================================================================

# ----------------------------------------
# Symbolic expressions for the Hessian
# ----------------------------------------

# return a vector of Hessian symbolic expressions, one for each component function
function _hessian_expression(f::AbstractVector{Num}, var::Vector{Num})
    return [_hessian_expression(fi, var) for fi in f]
end

function _hessian_expression(f::AbstractVector{Num}, i::Int, var::Vector{Num})
    return _hessian_expression(f[i], var)
end

function _hessian_expression(fi::Num, var::Vector{Num})
    Hsym = hessian(fi, var)
    return Hsym
end

function _hessian_expression(sys::BBCS{Vector{Num}}, var)
    field = sys.f
    return _hessian_expression(field, var)
end
function _hessian_expression(sys::BBCS, var)
    n = length(var) # dimension
    expr = Vector{Num}(undef, n)
    field! = sys.f
    field!(expr, var, [], [])
    return _hessian_expression(expr, var)
end

function _hessian_expression(sys::AbstractContinuousSystem, var)
    F = field(VectorField(sys))
    expr = F(var)
    return _hessian_expression(expr, var)
end

function _hessian_expression(ivp::IVP, var)
    return _hessian_expression(ivp.s, var)
end

# -----------------------------------------
# Julia functions to evaluate the Hessian
# -----------------------------------------

# return a vector of Hessian functions, one for each component function
function _hessian_function(f::AbstractVector{Num}, var::Vector{Num})
    return [_hessian_function(fi, var) for fi in f]
end

function _hessian_function(f::AbstractVector{Num}, i::Int, var::Vector{Num})
    return _hessian_function(f[i], var)
end

function _hessian_function(fi::Num, var::Vector{Num})

    # compute the symbolic jacobian
    Hsym = _hessian_expression(fi, var)

    # use the out-of-place version
    Hexpr = build_function(Hsym, var)[1]

    # return the associated Julia function
    return eval(Hexpr)
end

function _hessian_function(sys::BBCS{Vector{Num}}, var)
    field = sys.f
    return _hessian_function(field, var)
end

function _hessian_function(sys::BBCS, var)
    n = length(var) # dimension
    expr = Vector{Num}(undef, n)
    field! = sys.f
    field!(expr, var, [], [])
    return _hessian_function(expr, var)
end

function _hessian_function(sys::AbstractContinuousSystem, var)
    F = field(VectorField(sys))
    expr = F(var)
    return _hessian_function(expr, var)
end

function _hessian_function(ivp::IVP, var)
    return _hessian_function(ivp.s, var)
end

# ===========================================================================
# Conservative linearization
# ===========================================================================

# range enclosure of the Hessian using IA
function _enclose_hessian(Hsym::Vector{<:AbstractMatrix}, var, X0::IntervalBox, c,
                          alg::AbstractRangeEnclosureMethod=IntervalArithmeticEnclosure())
    d = var - c
    ex = [1 / 2 * d' * Hi * d for Hi in Hsym]
    dict = [vi => ci for (vi, ci) in zip(var, X0.v)]
    y = substitute.(ex, Ref(dict))
    return IntervalBox(value.(y))
end

_new_variables(n) = [variable(:x, i; T=Real) for i in 1:n]

function _linearize(ivp::IVP,
                    alg::AbstractRangeEnclosureMethod=IntervalArithmeticEnclosure())
    n = statedim(ivp)
    var = _new_variables(n)  # @variables x[1:n]

    J = _jacobian_function(ivp, var)
    H = _hessian_function(ivp, var)
    Hsym = _hessian_expression(ivp, var)

    # linearization center
    X0 = initial_states(ivp)
    c = center(X0)

    # evaluations
    f = ivp.s.f
    ff = eval(build_function(f, var)[1]) # TODO generalize with VectorField?
    fc = ff(c)
    Jc = J(c)
    A = Jc
    b = fc - Jc * c

    # input set
    B = Matrix(1.0I, n, n)
    UH = _enclose_hessian(Hsym, var, X0, c, alg)
    UH = convert(Hyperrectangle, UH)
    ivplin = IVP(ConstrainedAffineControlContinuousSystem(A, B, b, Universe(n), UH), X0)

    return ivplin
end

end  # module
