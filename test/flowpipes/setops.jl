using ReachabilityAnalysis.ReachabilityBase.Arrays: SingleEntryVector
using StaticArrays: SArray, SVector

@testset "Intersection methods: TemplateHullIntersection" begin

    # default constructor without types
    @test TemplateHullIntersection() ==
          TemplateHullIntersection{Float64,Vector{Float64},Missing,Val{false}}(missing,
                                                                               Val{false}())

    # default constructor passing normal vector types
    @test TemplateHullIntersection{Float64,Vector{Float64}}() ==
          TemplateHullIntersection{Float64,Vector{Float64},Missing,Val{false}}(missing,
                                                                               Val{false}())
    @test TemplateHullIntersection{Float64,SVector{2,Float64}}() ==
          TemplateHullIntersection{Float64,SArray{Tuple{2},Float64,1,2},Missing,Val{false}}(missing,
                                                                                            Val{false}())

    # constructor with a given template
    td = TemplateHullIntersection(BoxDirections(2))
    @test setrep(td) == Union{HPolytope{Float64,SingleEntryVector{Float64}},
                              HPolytope{Float64,Vector{Float64}}}
end

@testset "Reconversion of sets between static and regular arrays" begin
    using ReachabilityAnalysis: _reconvert

    # static hyperrectangle to regular arrays
    H = Hyperrectangle(SVector(1.0, 2.0), SVector(0.1, 0.2))
    H2 = _reconvert(H, Val(false), missing)
    @test H2 isa Hyperrectangle{Float64,Vector{Float64},Vector{Float64}}
    @test H2 == H

    # polygon to static arrays without passing the dimension
    V = VPolygon([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    V2 = _reconvert(V, Val(true), missing)
    @test V2 isa VPolygon{Float64,SVector{2,Float64}}
    @test isequivalent(V2, V)
end
