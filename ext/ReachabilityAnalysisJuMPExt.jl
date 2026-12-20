module ReachabilityAnalysisJuMPExt

using ReachabilityAnalysis.ForwardBackwardModule: ContCH, _get_e, get_solver, has_solver, ω
import JuMP
using JuMP: Model, set_silent, register, optimize!, objective_value
import LazySets: ρ
using Parameters: @unpack

function ρ(d::AbstractVector, X::ContCH)
    @unpack δ, Φᵀ, X0, U, E⁺, E⁻, Eψ, solver = X

    !has_solver(X) && throw(ArgumentError("the optimization solver should be specified"))

    model = Model(typeof(get_solver(X)))
    set_silent(model)

    JuMP.@variable(model, 0 <= λ <= 1)

    E⁺ = _get_e(d, E⁺)
    E⁻ = _get_e(d, E⁻)

    _ω(λ) = ω(λ, d, Φᵀ, X0, U, Eψ, δ, E⁺, E⁻)
    register(model, :_ω, 1, _ω; autodiff=true)

    JuMP.@NLobjective(model, Max, _ω(λ))
    optimize!(model)
    return objective_value(model)
end

end  # module
