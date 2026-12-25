using IntervalArithmetic: interval

@testset "discretization: Overapproximate" begin
    # box approximation of an interval from IntervalArithmetic
    @test box_approximation(interval(0, 1)) == Hyperrectangle([0.5], [0.5])
end
