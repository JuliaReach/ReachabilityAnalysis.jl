import Ipopt
using ReachabilityAnalysis: ForwardBackwardModule

@testset "discretization: ForwardBackward" begin
    # an optimization solver is required
    @test_throws ArgumentError ForwardBackward()

    A = [-1.0 2; -2 -1]
    X0 = BallInf(ones(2), 0.1)
    δ = 0.01
    alg = ForwardBackward(; solver=Ipopt.Optimizer())
    dirs = [[1.0, 0], [-1.0, 0], [0, 1.0], [0, -1.0], [1.0, 1.0], [1.0, -1.0]]

    # homogeneous case
    ivp = @ivp(x' = A * x, x ∈ Universe(2), x(0) ∈ X0)
    ivp_disc = discretize(ivp, δ, alg)
    Φ = state_matrix(ivp_disc)
    @test Φ ≈ exp(A * δ)
    Ω0 = initial_state(ivp_disc)
    @test Ω0 isa ForwardBackwardModule.ContCH
    ρ_hom = [ρ(d, Ω0) for d in dirs]
    for (d, r) in zip(dirs, ρ_hom)
        # Ω0 encloses the initial set and its successor after one step
        @test r >= ρ(d, X0) - 1e-6
        @test r >= ρ(d, Φ * X0) - 1e-6
    end

    # missing solver in the discretized set
    Ω0_nosolver = ForwardBackwardModule.ContCH(Ω0.δ, Ω0.Φᵀ, Ω0.X0, Ω0.U, Ω0.E⁺, Ω0.E⁻, Ω0.Eψ)
    @test_throws ArgumentError ρ(dirs[1], Ω0_nosolver)

    # inhomogeneous case
    B = [1.0 0; 0 1]
    U = BallInf(zeros(2), 0.05)
    ivp = @ivp(x' = A * x + B * u, x ∈ Universe(2), u ∈ U, x(0) ∈ X0)
    ivp_disc = discretize(normalize(ivp), δ, alg)
    Ω0 = initial_state(ivp_disc)
    @test Ω0 isa ForwardBackwardModule.ContCH
    for (d, r_hom) in zip(dirs, ρ_hom)
        # Ω0 encloses the initial set, and the inputs (containing the origin) enlarge Ω0
        r = ρ(d, Ω0)
        @test r >= ρ(d, X0) - 1e-6
        @test r >= r_hom - 1e-6
    end

    # use within a reachability algorithm
    sol = solve(ivp; T=0.1, alg=LGG09(; δ=δ, template=BoxDirections(2), approx_model=alg))
    @test length(sol) == 10
    # the first reach set is the template (box) overapproximation of Ω0, so their support
    # functions agree in the template directions (in other directions, sol[1] is larger)
    @test all(isapprox(ρ(d, sol[1]), ρ(d, Ω0); atol=1e-6) for d in dirs[1:4])
end
