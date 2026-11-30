using PhysicalConstants.CODATA2018
using Unitful
using DifferentialEquations
using BenchmarkTools
using Revise
using HeterogeneousArrays

include("growth_only_params.jl")

# Initial conditions
abstol = 1.0e-3
# params = growth_only_params()
u0, params = unitless_growth_only_params()

abstol_struct = abstol .* oneunit.(u0)

function ode_system!(du, u, params, t)
    Ai = u.Ai
    Ae = u.Ae
    AT = u.AT
    AU = u.AU
    B = u.B

    T = (B * params.T_0 - AT) / (B * params.Vi * params.N_A)

    function r(AT)
        f_free = T / (T + AT)
        if f_free > params.f_c
            f_free / (oneunit(params.f_c) - params.f_c)
        else
            zero(params.f_c)
        end
    end

    du.B = r(AT) * B * (1 - B / params.K)
    du.Ae = -params.p * (Ae - Ai)
    du.Ai = params.p * B * (Ae - Ai) - params.k_f * Ai * T + params.k_r * AT - params.k_uf * Ai * B + params.k_ur * AU
    du.AT = params.k_f * Ai * T - params.k_r * AT
    du.AU = params.k_uf * params.k_f * Ai - params.k_r * AT
    du
end

problem = ODEProblem(ode_system!, u0, (zero(params.tspan), params.tspan), params)

@time sol = solve(problem, Tsit5(); abstol=abstol_struct, saveat=params.tsave)
@time sol = solve(problem, Rodas5P(); abstol=abstol_struct, saveat=params.tsave)
@btime solve(problem, RK4(); abstol=abstol_struct, saveat=tsave)
@profview solve(problem, RK4(); abstol=abstol_struct, saveat=tsave)
