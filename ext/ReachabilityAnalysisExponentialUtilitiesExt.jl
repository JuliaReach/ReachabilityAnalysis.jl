module ReachabilityAnalysisExponentialUtilitiesExt

import ReachabilityAnalysis.Exponentiation: _phiv
import ReachabilityAnalysis.LGG09Module: reach_homog_krylov_LGG09!, reach_inhomog_krylov_LGG09!
import ReachabilityAnalysis.ORBITModule: _orbit_krylov!
using ExponentialUtilities: KrylovSubspace, arnoldi!, expv!, phiv!
using LazySets: LazySet, ρ

# ========================================
# Exponentiation
# ========================================

# Krylov approximation of the action of φ₂
function _phiv(A::AbstractMatrix, b::AbstractVector, NSTEPS, dt;
               hermitian=false, m=min(30, size(A, 1)), tol=1e-7)
    # initialization of the krylov subspace
    TA, Tb = eltype(A), eltype(b)
    T = promote_type(TA, Tb)
    Ks = KrylovSubspace{T,real(T)}(length(b), m)
    arnoldi!(Ks, A, b; m=m, ishermitian=hermitian, tol=tol)

    out = Matrix{Float64}(undef, size(A, 1), 3)
    phiv!(out, NSTEPS * dt, Ks, 2)

    return view(out, :, 3) .* dt^2
end

# # Compute out <- exp(A * NSTEPS * dt) * b  (currently not used)
# function _expv(A, b, NSTEPS, dt; hermitian=false, m=min(30, size(A, 1)), tol=1e-7)
#     # initialization of the krylov subspace
#     TA, Tb = eltype(A), eltype(b)
#     T = promote_type(TA, Tb)
#     Ks = KrylovSubspace{T,real(T)}(length(b), m)
#     arnoldi!(Ks, A, b; m=m, ishermitian=hermitian, tol=tol)
#
#     out = similar(b)
#     expv!(out, NSTEPS * dt, Ks)
#
#     return out
# end

# ========================================
# LGG09
# ========================================

function reach_homog_krylov_LGG09!(out, Ω₀::LazySet, Aᵀδ::AbstractMatrix,
                                   ℓ::AbstractVector, NSTEPS;
                                   hermitian=false, m=min(30, size(Aᵀδ, 1)), tol=1e-7)

    # initialization of the krylov subspace
    TA, Tb = eltype(Aᵀδ), eltype(ℓ)
    T = promote_type(TA, Tb)
    Ks = KrylovSubspace{T,real(T)}(length(ℓ), m)
    arnoldi!(Ks, Aᵀδ, ℓ; m=m, ishermitian=hermitian, tol=tol)

    # rᵢ stores is the cache for each vector: (Φᵀ)^i ℓ
    rᵢ = deepcopy(ℓ)

    @inbounds for i in 1:NSTEPS
        out[i] = ρ(rᵢ, Ω₀)
        expv!(rᵢ, i * 1.0, Ks)
    end
    return out
end

# Compute the sequence with constant input sets:
#
# ρ(ℓ, Ω₀), ρ(ℓ, Φ Ω₀ ⊕ V), ρ(ℓ, Φ^2 Ω₀ ⊕ Φ V ⊕ V), ρ(ℓ, Φ^3 Ω₀ ⊕ Φ^2 V ⊕ Φ V ⊕ V), ...
#
# Using Krylov subspace approximations to compute the action of Φ := exp(Aδ) over
# the direction ℓ.
#
# Method (see [1]):
#
# out[1] <- ρ(ℓ, Ω₀)
#
# out[2] <- ρ(ℓ, Φ Ω₀ ⊕ V) = ρ(ℓ, Φ Ω0) + ρ(ℓ, V) = ρ(Φᵀ ℓ, Ω₀) + ρ(ℓ, V)
#
# out[3] <- ρ(ℓ, Φ^2 Ω₀ ⊕ Φ V ⊕ V) = ρ((Φᵀ)^2 ℓ, Ω₀) + ρ(Φᵀ ℓ, V) + ρ(ℓ, V)
#
# out[4] <- ρ(ℓ, Φ^3 Ω₀ ⊕ Φ^2 V ⊕ Φ V ⊕ V) = ρ((Φᵀ)^3 ℓ, Ω₀) + ρ((Φᵀ)^2 ℓ, V) + ρ(Φᵀ ℓ, V) + ρ(ℓ, V)
#
# and so on.
#
# [1] Reach Set Approximation through Decomposition with Low-dimensional Sets and
#     High-dimensional Matrices. Sergiy Bogomolov, Marcelo Forets, Goran Frehse,
#     Frédéric Viry, Andreas Podelski and Christian Schilling (2018) HSCC'18
#     Proceedings of the 21st International Conference on Hybrid Systems: Computation
#     and Control: 41–50.
function reach_inhomog_krylov_LGG09!(out, Ω₀::LazySet, V::LazySet, Aᵀδ::AbstractMatrix,
                                     ℓ::AbstractVector, NSTEPS;
                                     hermitian=false, m=min(30, size(Aᵀδ, 1)), tol=1e-7)

    # initialization of the krylov subspace
    TA, Tb = eltype(Aᵀδ), eltype(ℓ)
    T = promote_type(TA, Tb)
    Ks = KrylovSubspace{T,real(T)}(length(ℓ), m)
    arnoldi!(Ks, Aᵀδ, ℓ; m=m, ishermitian=hermitian, tol=tol)

    # rᵢ stores is the cache for each vector: (Φᵀ)^i ℓ
    rᵢ = deepcopy(ℓ)
    out[1] = ρ(ℓ, Ω₀)

    # accumulated support vector sum due to the inputs
    s = zero(T)

    @inbounds for i in 1:(NSTEPS - 1)
        s += ρ(rᵢ, V)
        expv!(rᵢ, i * 1.0, Ks)
        out[i + 1] = ρ(rᵢ, Ω₀) + s
    end
    return out
end

# Compute the sequence with time-varying input sets:
#
# ρ(ℓ, Ω₀), ρ(ℓ, Φ Ω₀ ⊕ V₀), ρ(ℓ, Φ^2 Ω₀ ⊕ Φ V₀ ⊕ V₁), ρ(ℓ, Φ^3 Ω₀ ⊕ Φ^2 V₀ ⊕ Φ V₁ ⊕ V₂), ...
#
# Using Krylov subspace approximations to compute the action of Φ := exp(Aδ) over
# the direction ℓ.
#
# Method (see [1]):
#
# out[1] <- ρ(ℓ, Ω₀)
#
# out[2] <- ρ(ℓ, Φ Ω₀ ⊕ V₀) = ρ(ℓ, Φ Ω0) + ρ(ℓ, V₀) = ρ(Φᵀ ℓ, Ω₀) + ρ(ℓ, V₀)
#
# out[3] <- ρ(ℓ, Φ^2 Ω₀ ⊕ Φ V₀ ⊕ V₁) = ρ((Φᵀ)^2 ℓ, Ω₀) + ρ(Φᵀ ℓ, V₀) + ρ(ℓ, V₁)
#
# out[4] <- ρ(ℓ, Φ^3 Ω₀ ⊕ Φ^2 V₀ ⊕ Φ V₁ ⊕ V₂) = ρ((Φᵀ)^3 ℓ, Ω₀) + ρ((Φᵀ)^2 ℓ, V₀) + ρ(Φᵀ ℓ, V₁) + ρ(ℓ, V₂)
#
# and so on.
#
# [1] Reach Set Approximation through Decomposition with Low-dimensional Sets and
#     High-dimensional Matrices. Sergiy Bogomolov, Marcelo Forets, Goran Frehse,
#     Frédéric Viry, Andreas Podelski and Christian Schilling (2018) HSCC'18
#     Proceedings of the 21st International Conference on Hybrid Systems: Computation
#     and Control: 41–50.
function reach_inhomog_krylov_LGG09!(out, Ω₀::LazySet, V::Vector{<:LazySet},
                                     Aᵀδ::AbstractMatrix,
                                     ℓ::AbstractVector, NSTEPS;
                                     hermitian=false, m=min(30, size(Aᵀδ, 1)), tol=1e-7)

    # initialization of the krylov subspace
    TA, Tb = eltype(Aᵀδ), eltype(ℓ)
    T = promote_type(TA, Tb)
    Ks = KrylovSubspace{T,real(T)}(length(ℓ), m)
    arnoldi!(Ks, Aᵀδ, ℓ; m=m, ishermitian=hermitian, tol=tol)

    # rᵢ stores is the cache for each vector: (Φᵀ)^i ℓ
    r = [similar(ℓ) for _ in NSTEPS]
    r[1] = deepcopy(ℓ)
    out[1] = ρ(ℓ, Ω₀)

    @inbounds for i in 1:(NSTEPS - 1)
        s = zero(T)
        for j in 1:i
            s += ρ(r[i - j + 1], V[j])
        end
        expv!(r[i + 1], i * 1.0, Ks)
        out[i + 1] = ρ(r[i + 1], Ω₀) + s
    end
    return out
end

# ========================================
# ORBIT
# ========================================

# case Ω0 = 0 and vector V
function _orbit_krylov!(A::AbstractMatrix, V::AbstractVector, NSTEPS;
                        hermitian=false, m=min(30, size(A, 1)), tol=1e-7)
    T = eltype(A)
    Ks = KrylovSubspace{T,real(T)}(length(V), m)
    arnoldi!(Ks, A, V; m=m, ishermitian=hermitian, tol=tol)

    out = Vector{typeof(V)}(undef, NSTEPS)
    @inbounds for i in 1:NSTEPS
        out[i] = similar(V)
    end
    out[1] = copy(V)

    @inbounds for i in 1:(NSTEPS - 1)
        expv!(out[i + 1], i * 1.0, Ks)
        out[i + 1] += out[i]
    end
    return out
end

# TODO : general case for vectors Ω0 and V
# ...

end  # module
