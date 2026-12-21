# Influenza model: 80% vaccination coverage parameter sweep.
coverage_campaign = 0.8

include(joinpath(@__DIR__, "..", "models", "influenza_model.jl"))

run_influenza_sweep(
    forcing_values = [0.05],
    collection = 100.0,
    output_suffix = "f005"
)