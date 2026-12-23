# Influenza model: five natural immunity realizations.
# Supports standalone execution and SLURM array execution.

coverage_campaign = 0.80
seed_values = [97, 98, 99, 100, 101]

include(joinpath(@__DIR__, "..", "models", "influenza_model.jl"))

sweep_settings = (
    forcing_values = [0.05],
    burnin = 200.0,
    collection = 50.0,
    t_vac_start = 0.0
)

if haskey(ENV, "SLURM_ARRAY_TASK_ID")

    task_id = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])

    1 <= task_id <= length(seed_values) ||
        error("Invalid SLURM array task ID")

    batch_id = get(ENV, "SLURM_ARRAY_JOB_ID", "")
    occursin(r"^\d+$", batch_id) ||
        error("Invalid SLURM array job ID")

    seed = seed_values[task_id]

    part_dir = joinpath(
        output_dir,
        "seed_parts",
        "coverage80_batch$(batch_id)"
    )

    manifest_file = joinpath(
        part_dir,
        "manifest_seed$(seed).csv"
    )

    isfile(manifest_file) &&
        error("Manifest already exists: $(manifest_file)")

    df = run_influenza_sweep(;
        sweep_settings...,
        alpha_seeds = [seed],
        output_directory = part_dir,
        output_suffix = "seed$(seed)"
    )

    expected_rows =
        length(beta_vals) *
        length(nu_vals) *
        length(first_age_range)

    nrow(df) == expected_rows ||
        error("Unexpected number of rows")

    all(==(seed), df.seed) ||
        error("Incorrect seed")

    manifest = DataFrame(
        batch_id = [batch_id],
        seed = [seed],
        expected_rows = [expected_rows],
        actual_rows = [nrow(df)]
    )

    CSV.write(manifest_file, manifest)

else

    # Original standalone behaviour
    run_influenza_sweep(;
        sweep_settings...,
        alpha_seeds = seed_values,
        output_suffix = "seeds5"
    )

end