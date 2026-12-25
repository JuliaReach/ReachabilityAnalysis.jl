@testset "discretization: CorrectionHull" begin
    A = IntervalMatrix([interval(-1.05, -0.95) interval(-4.05, -3.95);
                        interval(3.95, 4.05) interval(-1.05, -0.95)])
    B = hcat([interval(0.99, 1.01); interval(1)])
    X0 = BallInf([1.0, 1.0], 0.1)
    δ = 0.01
    alg = CorrectionHull()

    # origin is contained in U
    U = Interval(-0.05, 0.05)
    ivp = @ivp(x' = A * x + Bu, x(0) ∈ X0, u ∈ U, x ∈ Universe(2))
    ivp = normalize(ivp)
    discretize(ivp, δ, alg)

    # origin is not contained in U
    U = Interval(0.05, 0.1)
    ivp = @ivp(x' = A * x + Bu, x(0) ∈ X0, u ∈ U, x ∈ Universe(2))
    ivp = normalize(ivp)
    discretize(ivp, δ, alg)
end

@testset "discretization: CorrectionHullMatrixZonotope" begin
    using ReachabilityAnalysis: IDGenerator
    using ReachabilityAnalysis.CorrectionHullMatrixZonotopeModule: overapproximate_discrete_input,
                                                                   overapproximate_discrete_input_split

    N = Float64
    A = MatrixZonotope(N[-1 -5; 1 -1], [N[0 0; 0.1 0]], [1])
    B = MatrixZonotope(N[1 0; 0 1], [N[0.1 0; 0 0]], [2])
    U = convert(SparsePolynomialZonotope, Zonotope(N[0, 0], N[0.1 0; 0 0.1]))
    taylor_order = 5
    A_norm = 6.0
    t = 0.01

    X = overapproximate_discrete_input(A, B, U, IDGenerator(0), taylor_order, A_norm, t)
    poly, zono = overapproximate_discrete_input_split(A, B, U, IDGenerator(0), taylor_order,
                                                      A_norm, t)
    @test X isa MinkowskiSum && dim(X) == 2
    @test X[1] == poly && X[2] == zono
end
