# Influenza model: 80% vaccination coverage parameter sweep.
coverage_campaign = 0.8

include(joinpath(@__DIR__, "..", "models", "influenza_model.jl"))

run_influenza_sweep(
    forcing_values = [0.05],
    burnin = 200.0,
    collection = 100.0,
    t_vac_start = 0.0,
    output_suffix = "f005"
)
