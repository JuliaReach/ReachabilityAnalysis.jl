# NOTE: This module is currently inactive. The algorithm in `reach.jl` is wrapped in the
# quote `load_XFZ18_reach()`, which is never evaluated. It requires the packages listed
# below (e.g., `@polyvar`, `variables`, and `differentiate` from DynamicPolynomials.jl /
# MultivariatePolynomials.jl, and an SOS solver via JuMP.jl / SumOfSquares.jl). When
# reviving it, the code should be moved to a package extension.
module XFZ18Module

using ..ReachabilityAnalysis: AbstractContinuousPost

using MathematicalSystems: PolynomialContinuousSystem
# using MultivariatePolynomials,
#       DynamicPolynomials,
#       JuMP,
#       PolyJuMP,
#       SumOfSquares,
#       MathOptInterfaceMosek,
#       SemialgebraicSets

import ..ReachabilityAnalysis: post, numtype

include("XFZ18.jl")
include("reach.jl")

export XFZ18

end  # module
