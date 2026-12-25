# using SparseArrays
using Expokit
using ReachabilityAnalysis.Exponentiation
using ReachabilityAnalysis.Exponentiation: _exp

@testset "Exponentiation" begin
    A = [10.0 0; 0 20]
    δ = 0.1
    expAδ = [exp(1) 0; 0 exp(2)]

    # default algorithm
    @test _exp(A, δ) == expAδ

    # base algorithm
    @test _exp(A, δ, BaseExpAlg()) == expAδ

    # Krylov algorithm
    @test _exp(sparse(A), δ, LazyExpAlg()) == expAδ

    # interval matrix
    @test all((_exp(A, δ, IntervalExpAlg()) .- IntervalMatrix(expAδ)) .<= 1e-4)

    # Padé approximation
    @test_throws ArgumentError _exp(A, δ, PadeExpAlg())
    @test _exp(sparse(A), δ, PadeExpAlg()) ≈ expAδ

    # Φ₂ via the block-matrix method (dense and sparse) agrees with the inverse method
    Φ2 = Φ₂(A, δ, BaseExp, true)
    @test Φ₂(A, δ, BaseExp, false) ≈ Φ2
    @test Φ₂(sparse(A), δ, BaseExp, false) ≈ Φ2
end
