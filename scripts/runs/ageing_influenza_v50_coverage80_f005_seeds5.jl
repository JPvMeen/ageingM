# Influenza model: five natural immunity realizations.

coverage_campaign = 0.80

include(joinpath(@__DIR__, "..", "models", "influenza_model.jl"))

run_influenza_sweep(
    forcing_values = [0.05],
    alpha_seeds = [97, 98, 99, 100, 101],
    burnin = 200.0,
    collection = 50.0,
    t_vac_start = 0.0,
    output_suffix = "seeds5"
)