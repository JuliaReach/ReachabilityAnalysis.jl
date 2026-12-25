module ORBITModule

using ..ReachabilityAnalysis: AbstractContinuousPost, Flowpipe, ReachSet,
                              TimeInterval, compute_nsteps, homogenize, zeroT,
                              _normalize
using ..DiscretizationModule: next_set
using ..Exponentiation: _exp, Φ₁_u
using ..NoBloatingModule: NoBloating

using IntervalArithmetic.Symbols: (..)
using LazySets: AbstractSingleton, LazySet, Singleton, Universe, ZeroSet, center, sample
using LinearAlgebra: mul!
using MathematicalSystems: AbstractContinuousSystem, AbstractInput, IVP,
                           discretize, initial_state, inputset, state_matrix,
                           stateset
using Parameters: @unpack
using ReachabilityBase.Arrays: vector_type
using ReachabilityBase.Require: require

import ..ReachabilityAnalysis: post, numtype, setrep, step_size, rsetrep

include("ORBIT.jl")
include("post.jl")

export ORBIT

end  # module
