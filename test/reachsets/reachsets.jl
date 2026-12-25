using ReachabilityAnalysis: TimeInterval, zeroI
using TaylorModels: Taylor1, TaylorModel1, variables!

@testset "Reach-set constructors" begin
    X = BallInf(ones(2), 1.0)

    # constructor with a time interval
    R = ReachSet(X, 0 .. 1)
    @test tspan(R) == TimeInterval(0 .. 1)

    # constructor with a time point
    R = ReachSet(X, 1.0)
    @test tspan(R) == TimeInterval(1 .. 1)

    # if the time is an integer, it is converted to a float
    R = ReachSet(X, 1)
    @test tspan(R) == TimeInterval(1 .. 1)
end

@testset "Reach-set support function" begin
    dirs = CustomDirections([[1.0, 0.0]])
    sf = [2.0]
    Δt = TimeInterval(0.0, 1.0)
    R = TemplateReachSet(dirs, sf, Δt)
    d = [1.0, 0.0]
    @test ρ(d, R) == 2.0
    d = 2 * d
    @test ρ(d, R) == 4.0

    # vector of reach-sets
    R1 = ReachSet(BallInf(zeros(2), 1.0), 0 .. 1)
    R2 = ReachSet(BallInf(ones(2), 1.0), 1 .. 2)
    Rvec = [R1, R2]
    d = [1.0, 0.0]
    @test ρ(d, Rvec) == 2.0
    @test ρ(d, view(Rvec, 1:1)) == 1.0
    @test σ(d, Rvec)[1] == 2.0
    @test σ(d, view(Rvec, 1:1))[1] == 1.0
end

@testset "Reach-set projections" begin
    X = BallInf(zeros(5), 1.0)
    B = BallInf(zeros(2), 1.0)

    R = ReachSet(X, 0 .. 1)

    # concrete projection of a set
    p1 = project(X, [1, 2])
    p2 = project(X, (1, 2))
    p3 = project(X; vars=(1, 2))
    p4 = project(X; vars=[1, 2])
    @test all(x -> isequivalent(B, x), [p1, p2, p3, p4])

    # lazy projection of a set
    p1 = Projection(X, [1, 2])
    p2 = Projection(X, (1, 2))
    p3 = Projection(X; vars=(1, 2))
    p4 = Projection(X; vars=[1, 2])
    @test all(x -> isequivalent(B, overapproximate(x, Hyperrectangle)), [p1, p2, p3, p4])

    # concrete projection of a reach-set
    p1 = project(R, [1, 2])
    p2 = project(R, (1, 2))
    p3 = project(R; vars=(1, 2))
    p4 = project(R; vars=[1, 2])
    @test all(x -> isequivalent(B, set(x)), [p1, p2, p3, p4])

    # concrete projection of a reach-set along a spatial variable and the time variable
    Bt = Hyperrectangle(; low=[0.0, -1.0], high=[1.0, 1.0])
    p1 = project(R, [0, 1])
    p2 = project(R, (0, 1))
    p3 = project(R; vars=(0, 1))
    p4 = project(R; vars=[0, 1])
    @test all(x -> isequivalent(Bt, set(x)), [p1, p2, p3, p4])

    # lazy projection of a reach-set
    p1 = Projection(R, [1, 2])
    p2 = Projection(R, (1, 2))
    p3 = Projection(R; vars=(1, 2))
    p4 = Projection(R; vars=[1, 2])
    @test all(x -> isequivalent(B, overapproximate(set(x), Hyperrectangle)), [p1, p2, p3, p4])

    # lazy projection of a reach-set along a spatial variable and the time variable
    p1 = Projection(R, [0, 1])
    p2 = Projection(R, (0, 1))
    p3 = Projection(R; vars=(0, 1))
    p4 = Projection(R; vars=[0, 1])
    @test all(x -> isequivalent(Bt, overapproximate(set(x), Hyperrectangle)), [p1, p2, p3, p4])
end

@ts @testset "Conversion of Taylor model reach-sets" begin
    H = Hyperrectangle(ones(2), [0.2, 0.4])
    a = overapproximate(H, TaylorModelReachSet)
    b = convert(TaylorModelReachSet, H)

    @test tspan(a) == tspan(b) == TimeInterval(0 .. 0)
    @test isequivalent(set(overapproximate(a, Hyperrectangle)), H)
    @test isequivalent(set(overapproximate(b, Hyperrectangle)), H)

    X = box_approximation(a)
    Y = overapproximate(a, Hyperrectangle)
    @test tspan(X) == tspan(Y)
    @test isequivalent(set(X), set(Y))

    R = ReachSet(H, 0 .. 1)
    c = overapproximate(R, TaylorModelReachSet)
    d = convert(TaylorModelReachSet, R)

    @test tspan(c) == tspan(d) == TimeInterval(0 .. 1)
    @test isequivalent(set(overapproximate(c, Hyperrectangle)), set(R))
    @test isequivalent(set(overapproximate(d, Hyperrectangle)), set(R))

    Z = convert(Zonotope, H)
    a = overapproximate(Z, TaylorModelReachSet)
    b = convert(TaylorModelReachSet, Z)

    @test tspan(a) == tspan(b) == TimeInterval(0 .. 0)
    @test isequivalent(set(overapproximate(a, Zonotope)), Z)
    @test isequivalent(set(overapproximate(b, Zonotope)), Z)

    R = ReachSet(Z, 0 .. 1)
    c = overapproximate(R, TaylorModelReachSet)
    d = convert(TaylorModelReachSet, R)

    @test tspan(c) == tspan(d) == TimeInterval(0 .. 1)
    @test isequivalent(set(overapproximate(c, Zonotope)), set(R))
    @test isequivalent(set(overapproximate(d, Zonotope)), set(R))

    # issue #654
    Z = Zonotope([0.0, 0], [1.0; 2;;])
    TM = overapproximate(Z, TaylorModelReachSet)
    Z2 = set(overapproximate(TM, Zonotope))
    @test Z == Z2
end

@testset "Taylor model reach-sets with non-float coefficients" begin
    Δt, orderT, orderQ = 0 .. 1, 4, 3
    x = variables!(IntervalArithmetic.Interval{Float64}, "x"; order=orderQ, numvars=2, nowarn=true)
    p1 = Taylor1([0, (0 .. 0.1) + (0 .. 0.01) * x[2]], orderT)
    p2 = Taylor1([0, (0 .. 0.5) + (0 .. 0.02) * x[1] + (0 .. 0.03) * x[2]], orderT)
    vec = [TaylorModel1(p1, zeroI, zeroI, Δt), TaylorModel1(p2, zeroI, zeroI, Δt)]
    T = TaylorModelReachSet(vec, Δt)
    H = set(overapproximate(T, Hyperrectangle))
    @test isa(T, TaylorModelReachSet) && isa(H, Hyperrectangle)
end

@testset "Overapproximation of Taylor model reach-sets I" begin
    # Create a Hyperrectangle centered at 5 and of radius 1
    H = Hyperrectangle([5.0, 5.0], [1.0, 1.0]) # = (4 .. 6) × (4 .. 6)

    # Make it a reach-set assigning the time interval 0 .. 1
    R = ReachSet(H, 0 .. 1)

    # Convert to its Taylor model representation
    T = overapproximate(R, TaylorModelReachSet)

    # coordinate functions with domain [-1, 1]^2
    #    f1(x, y) = 5.0 + 1.0 x₁ + [0, 0]
    #    f2(x, y) = 5.0 + 1.0 x₂ + [0, 0]

    # evaluate the range of T using a zontope
    Z0 = set(overapproximate(T, Zonotope))
    @test isequivalent(set(Z0), H)

    # same but specifying the domain
    Z0 = overapproximate(T, Zonotope; dom=fill(-1 .. 1, 2))
    @test isequivalent(set(Z0), H)

    # evaluate over 1/4th the domain
    Z1 = overapproximate(T, Zonotope; dom=fill(0 .. 1.0, 2))
    @test isequivalent(set(Z1), Hyperrectangle([5.5, 5.5], [0.5, 0.5]))

    # evaluate over a custom domain
    doms = mince(fill(-1 .. 1, 2), (5, 6))
    Z = [overapproximate(T, Zonotope; dom=d) for d in doms]
    @test isequivalent(ConvexHullArray(set.(Z)), set(Z0))
end

@testset "Overapproximation of Taylor model reach-sets II" begin

    # Two dimensional
    # ------------------

    Z = ReachSet(rand(Zonotope), TimeInterval(0 .. 1))
    T = overapproximate(Z, TaylorModelReachSet)

    overapproximate(T, Zonotope; Δt=TimeInterval(0.5 .. 1.0))
    overapproximate(T, Zonotope; Δt=TimeInterval(0.5 .. 1.0), dom=fill(0.9 .. 1.0, 2))
    overapproximate(T, Zonotope, 2)
    overapproximate(T, Zonotope, [2, 2])

    overapproximate(T, Hyperrectangle)
    overapproximate(T, Hyperrectangle; Δt=TimeInterval(0.5 .. 1.0))

    overapproximate(T, Hyperrectangle; Δt=TimeInterval(0.5 .. 1.0), dom=fill(0.9 .. 1.0, 2))

    # One dimensional
    # ------------------
    Z = ReachSet(rand(Zonotope; dim=1), 0 .. 1)
    T = overapproximate(Z, TaylorModelReachSet)

    overapproximate(T, Zonotope)
    overapproximate(T, Zonotope; Δt=TimeInterval(0.5 .. 1.0))
    overapproximate(T, Zonotope; Δt=TimeInterval(0.5 .. 1.0), dom=[0.9 .. 1.0])
    overapproximate(T, Zonotope, 2)
    overapproximate(T, Zonotope, [2])

    overapproximate(T, Hyperrectangle)
    overapproximate(T, Hyperrectangle; Δt=TimeInterval(0.5 .. 1.0))
    overapproximate(T, Hyperrectangle; Δt=TimeInterval(0.5 .. 1.0), dom=[0.9 .. 1.0])
    overapproximate(T, Hyperrectangle; Δt=TimeInterval(0.5 .. 1.0), dom=[0.9 .. 1.0])
end
