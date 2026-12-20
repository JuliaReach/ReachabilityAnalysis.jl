# ===========================================================================
# Conservative linearization and range enclosures
# ===========================================================================

# ------------------------------------------
# Enclosing the range of 1/2 * v' * Hi * v
# ------------------------------------------

abstract type AbstractRangeEnclosureMethod end

struct IntervalArithmeticEnclosure <: AbstractRangeEnclosureMethod end

# range enclosure of the Hessian using IA for an `IntervalBox`:
# see ReachabilityAnalysisSymbolicsExt.jl

# fallback for generic LazySet
function _enclose_hessian(Hsym::Vector{<:AbstractMatrix}, var, X0::LazySet, c,
                          alg::AbstractRangeEnclosureMethod=IntervalArithmeticEnclosure())
    B0 = box_approximation(X0)
    return convert(IntervalBox, B0)
end

# ------------------------------------------
# Conservative linearization
# ------------------------------------------

# see ReachabilityAnalysisSymbolicsExt.jl
function _linearize end

# ------------------------------------------
# Symbolic-numeric utilities for Jacobian and Hessian matrices
# ------------------------------------------

# see ReachabilityAnalysisSymbolicsExt.jl
function _jacobian_expression end
function _jacobian_function end
function _hessian_expression end
function _hessian_function end
