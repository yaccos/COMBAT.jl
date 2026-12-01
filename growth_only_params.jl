using PhysicalConstants.CODATA2018
using Distributions
using LinearAlgebra
using Unitful


@refunit cell "cell" Cells Unitful.𝐍 false

function initialize_system(params)
    B_0 = params.B_0
    Ae_0 = params.Ae_0
    Ai_0 = params.Ai_0
    AT_0 = params.AT_0
    AU_0 = params.AU_0
    HeterogeneousVector(Ae=Ae_0, Ai=Ai_0, AT=AT_0, AU=AU_0, B=B_0)
end

"""
Parameters for tetracycline model as described by Wiesch et al. 2015
The arguments to this functions are parameter to be tuned when making the plot
Arguments:
    initial_antibiotic_concentration: Vary from 1-24 mg/L
    initial_bacterial_density: Vary from 0-1.0e+8 cell/mL
"""
function growth_only_params(initial_antibiotic_concentration=4.0u"mg/L", initial_bacterial_density=1e6cell/u"mL")
    # From describtion of models fitted from experimental data
    critical_ribosome_fraction = 2.6u"percent" |> NoUnits
    cell_membrane_permability = 2.0e-11u"1/s" |> u"hr^-1"
    unspecific_association_rate = 50.0u"1/s" |> u"hr^-1"
    unspecific_dissociation_rate = 0.99u"1/s" |> u"hr^-1"

    # From Table S3
    k_f = 3.0e5u"1/M/s" |> u"M^-1*hr^-1"
    k_r = 0.5u"1/s" |> u"hr^-1" # The range 0.33-0.96 1/s is given in the table
    n_targets = 55000/cell

    # Times, not directly mentioned in the paper
    treatment_length = 24.0u"hr" |> u"hr" # we convert it right now in order to avoid type conversion when simulating
    tsave = 0u"s":1u"minute":treatment_length .|> u"hr" # Saves the evolution of the system for each minute


    # Constants
    N_A = AvogadroConstant
    molecular_weight = 444.43u"g/mol" # Specific for tetracycline

    # From Table S4
    intracellular_volume = 1e-15u"L"/cell # Same as in the paper by Tran et al. 2022
    carrying_capacity = 1e+9cell/u"mL"

    # Derived numbers
    initial_molar_antibiotic_concentration = initial_antibiotic_concentration / molecular_weight |> u"mol/L"

    # Unit transformations
    B_0 = initial_bacterial_density |> cell/u"L"
    K = carrying_capacity |> cell/u"L"

    # Conditions at start
    initial_internal_antibiotic_cencentraion = zero(initial_molar_antibiotic_concentration)
    AT_0 = zero(initial_molar_antibiotic_concentration)
    AU_0 = zero(initial_molar_antibiotic_concentration)
    Ai_0 = zero(initial_molar_antibiotic_concentration)

    model_params = (f_c=critical_ribosome_fraction, p=cell_membrane_permability, k_ur=unspecific_association_rate, k_uf=unspecific_dissociation_rate, k_f=k_f, k_r=k_r,
    B_0=B_0, tspan=treatment_length, tsave=tsave, K=K, T_0=n_targets,
    Ae_0=initial_molar_antibiotic_concentration, N_A = N_A, Ai_0=Ai_0, AT_0=AT_0, AU_0=AU_0, Vi=intracellular_volume)
    u0 = initialize_system(model_params)
    return u0, model_params
end

function unitless_growth_only_params(initial_antibiotic_concentration=4.0u"mg/L", initial_bacterial_density=1e6cell/u"mL")
    u0_unitful, unitful_params = growth_only_params(initial_antibiotic_concentration, initial_bacterial_density)
    function unwrap_field(field)
        if field isa AbstractArray
            copy(field)
        else
            field[]
        end
    end
    u0_unitless = ComponentVector(;map(unwrap_field, NamedTuple(u0))...)
    unitless_params = map(ustrip, unitful_params)
    return u0_unitless, unitless_params
end
