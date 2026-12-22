# Influenza model: 30% vaccination coverage parameter sweep.
coverage_campaign = 0.30
include(joinpath(@__DIR__, "..", "models", "influenza_model.jl"))
run_influenza_sweep(
    burnin = 200.0,
    collection = 50.0,
    t_vac_start = 0.0
)
