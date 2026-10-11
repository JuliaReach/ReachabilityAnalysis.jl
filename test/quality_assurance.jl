using ReachabilityAnalysis, Test
import Aqua, ExplicitImports, JET

@testset "ExplicitImports tests" begin
    ignores_all_explicit_imports_are_public = (:AbstractDirections, :AbstractLazyReachSet,
                                               :AbstractReachSet, :AbstractReductionMethod,
                                               :DEFAULT_ALPHA, :DEFAULT_ASPECT_RATIO,
                                               :DEFAULT_COLOR, :DEFAULT_GRID, :DEFAULT_LABEL,
                                               :PLOT_POLAR_DIRECTIONS, :PLOT_PRECISION,
                                               :ReachSolution, :VPOLY,
                                               :_check_constrained_dimensions, :_expmv,
                                               :_plot_singleton_list, :plot_recipe,
                                               :shrink_wrapping!, :solve, :_exp_remainder,
                                               :correction_hull, :input_correction,
                                               :AbstractODEScheme, :AbstractPreconditioner,
                                               :AbstractTMOrder, :GIR05, :Slice, :_DEF_MINABSTOL,
                                               :default_space,
                                               # package extensions
                                               # ReachabilityAnalysisOrdinaryDiffEqExt
                                               :DTMAX_SIM_DEFAULT, :_get_tspan, :_solve_ensemble,
                                               :inplace_field!, :outofplace_field,
                                               # ReachabilityAnalysisExpokitExt
                                               :_exp_pade,
                                               # ReachabilityAnalysisExponentialUtilitiesExt
                                               :_orbit_krylov!, :_phiv, :reach_homog_krylov_LGG09!,
                                               :reach_inhomog_krylov_LGG09!,
                                               # ReachabilityAnalysisJuMPExt
                                               :ContCH, :_get_e, :get_solver, :has_solver, :ω,
                                               # ReachabilityAnalysisDynamicPolynomialsExt
                                               :_kron_pow_symbolic, :kron_pow,
                                               # ReachabilityAnalysisSymbolicsExt
                                               :AbstractRangeEnclosureMethod,
                                               :IntervalArithmeticEnclosure, :VectorField,
                                               :_enclose_hessian, :_hessian_expression,
                                               :_hessian_function, :_jacobian_expression,
                                               :_jacobian_function, :_linearize, :field)
    ignores_all_qualified_accesses_are_public = (:GIR05, :Slice, :_DEF_MINABSTOL, :_default_sampler,
                                                 :GLOBAL_RNG, :value, :taylor_expmap_remainder,
                                                 :taylor_expmap_truncation,
                                                 # package extensions
                                                 # ReachabilityAnalysisFlowstarExt
                                                 :_FLOWSTAR, :_solution,
                                                 # ReachabilityAnalysisFlowstarSymbolicsExt
                                                 :_extract_model)
    # due to reexporting multiple packages
    ignores_no_implicit_imports = (:HybridSystems, # due to reexporting HybridSystems:
                                   :AbstractHybridSystem, :AutonomousSwitching, :GraphAutomaton,
                                   :add_transition!, :guard, :mode, :nmodes, :nstates,
                                   :out_transitions, :resetmap, :source, :states, :target,
                                   # due to reexporting IntervalMatrices:
                                   :IntervalMatrices, :(..), :IntervalBox, :IntervalMatrix,
                                   :IntervalMatrixPower, :emptyinterval, :increment!, :inf,
                                   :interval, :mid, :mince, :pow, :sup,
                                   :IntervalArithmetic,  # superficially exported from IntervalMatrices
                                   # due to reexporting ReachabilityBase:
                                   :ReachabilityBase,
                                   # due to reexporting LazySets:
                                   :LazySets, :AbstractHyperrectangle, :AbstractPolyhedron,
                                   :AbstractPolytope, :AbstractSingleton, :AbstractZonotope,
                                   :Approximations, :BallInf, :BoxDirections, :CartesianProduct,
                                   :CartesianProductArray, :ConvexHull, :ConvexHullArray,
                                   :CustomDirections, :EmptySet, :ExponentialMap, :HPolygon,
                                   :HPolyhedron, :HPolytope, :HalfSpace, :Hyperplane,
                                   :Hyperrectangle, :Intersection, :LazySet, :LinearConstraint,
                                   :MatrixZonotope, :MatrixZonotopeExp, :MinkowskiSumArray,
                                   :OctDirections, :Singleton, :SparsePolynomialZonotope,
                                   :UnionSetArray, :Universe, :VPolygon, :VPolytope, :ZeroSet,
                                   :Zonotope, :affine_map, :area, :center, :complement, :concretize,
                                   :constrained_dimensions, :constraints_list, :convex_hull,
                                   :decompose, :diameter, :genmat, :high, :isbounded, :isbounding,
                                   :low, :minkowski_sum, :ngens, :order, :radius_hyperrectangle,
                                   :reduce_order, :remove_redundant_constraints!,
                                   :remove_redundant_generators, :symmetric_interval_hull, :tohrep,
                                   :translate, :vertices_list, :volume, :×, :ρ, :σ, :⊕,
                                   :Arrays,  # superficially exported from LazySets
                                   # due to reexporting MathematicalSystems:
                                   :MathematicalSystems, Symbol("@ivp"), Symbol("@map"),
                                   Symbol("@system"), :AbstractContinuousSystem,
                                   :AbstractDiscreteSystem, :AbstractInput, :AbstractMap,
                                   :AbstractSystem, :AffineContinuousSystem, :AffineDiscreteSystem,
                                   :BlackBoxContinuousSystem, :ConstantInput,
                                   :ConstrainedAffineContinuousSystem,
                                   :ConstrainedAffineControlContinuousSystem,
                                   :ConstrainedAffineControlDiscreteSystem,
                                   :ConstrainedAffineDiscreteSystem, :ConstrainedAffineMap,
                                   :ConstrainedBlackBoxContinuousSystem,
                                   :ConstrainedBlackBoxControlContinuousSystem,
                                   :ConstrainedIdentityMap, :ConstrainedLinearContinuousSystem,
                                   :ConstrainedLinearControlContinuousSystem,
                                   :ConstrainedLinearControlDiscreteSystem,
                                   :ConstrainedLinearDiscreteSystem, :ConstrainedLinearMap,
                                   :ConstrainedResetMap, :IVP, :Id, :IdentityMap, :IdentityMultiple,
                                   :LinearContinuousSystem, :LinearDiscreteSystem,
                                   :LinearParametricContinuousSystem,
                                   :LinearParametricDiscreteSystem,
                                   :SecondOrderAffineContinuousSystem,
                                   :SecondOrderConstrainedAffineControlContinuousSystem,
                                   :SecondOrderConstrainedLinearControlContinuousSystem,
                                   :SecondOrderLinearContinuousSystem, :VaryingInput, :affine_term,
                                   :input_matrix, :inputdim, :inputset, :isaffine, :islinear,
                                   :mass_matrix, :state_matrix, :stateset, :stiffness_matrix,
                                   :viscosity_matrix,
                                   # due to reexporting TaylorIntegration:
                                   :TaylorIntegration, :Taylor1, :get_numvars, :variables,
                                   :variables!)
    ignores_no_stale_explicit_imports = (:AbstractODEScheme,)
    ExplicitImports.test_explicit_imports(ReachabilityAnalysis;
                                          all_explicit_imports_are_public=(ignore=ignores_all_explicit_imports_are_public,),
                                          all_qualified_accesses_are_public=(ignore=ignores_all_qualified_accesses_are_public,),
                                          no_implicit_imports=(ignore=ignores_no_implicit_imports,),
                                          no_stale_explicit_imports=(ignore=ignores_no_stale_explicit_imports,))
end

@testset "JET tests" begin
    # false positives for Base functionality
    JET.test_package(ReachabilityAnalysis; target_modules=(ReachabilityAnalysis,))
end

@testset "Aqua tests" begin
    # note that the check `persistent_tasks` may take several minutes
    Aqua.test_all(ReachabilityAnalysis;
                  # the piracies should be resolved in the future
                  piracies=(broken=true,),
                  # persistent tasks started failing occasionally on CI runs in January 2026
                  persistent_tasks=false)
end
