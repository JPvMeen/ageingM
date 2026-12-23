# Validate and concatenate all slices of a completed influenza array batch.
# Usage: julia --project=. scripts/runs/merge_influenza_sweeps.jl 80 123456
using CSV, DataFrames
include(joinpath(@__DIR__, "ageing_influenza_array.jl"))

function merge_array_sweeps(coverage, batch_id;
    batch_dir=array_batch_dir(coverage, batch_id),
    output_directory=joinpath(ARRAY_ROOT, "output"),
)
    plan, plan_sha = read_array_plan(joinpath(batch_dir, "plan.toml"))
    plan["coverage"] == coverage || error("Batch coverage mismatch")

    parts = Dict("mortality" => DataFrame[], "yll" => DataFrame[])
    reference_settings = nothing
    prefix = nothing
    for task_id in 1:array_task_count(plan)
        task_dir = joinpath(batch_dir, "task$(task_id)")
        marker = joinpath(task_dir, "complete.toml")
        isfile(marker) || error("Missing completion manifest: $(marker)")
        meta = TOML.parsefile(marker)
        meta["batch_id"] == batch_id || error("Batch ID mismatch: $(marker)")
        meta["task_id"] == task_id || error("Task ID mismatch: $(marker)")
        meta["plan_sha256"] == plan_sha || error("Sweep plan mismatch: $(marker)")

        settings = (meta["scenario_year"], meta["mu_twarmup"], meta["gamma"])
        if reference_settings === nothing
            reference_settings = settings
            prefix = array_result_prefix(meta["scenario_year"], plan["collection"], coverage)
        else
            isequal(settings, reference_settings) || error("Model settings differ: $(marker)")
        end

        sweep = array_task_sweep(plan, task_id)
        for outcome in ("mortality", "yll")
            path = joinpath(task_dir, "$(outcome)_$(prefix)_task$(task_id).csv")
            isfile(path) || error("Missing task result: $(path)")
            df = CSV.read(path, DataFrame)
            nrow(df) == meta["actual_rows"] || error("Manifest row count mismatch: $(path)")
            validate_array_grid(df, sweep; label=path)
            value_col = outcome == "mortality" ? :total_mortality : :total_yll
            all(x -> !ismissing(x) && isfinite(x), df[!, value_col]) ||
                error("Non-finite or missing outcome: $(path)")
            push!(parts[outcome], df)
        end
    end

    # Check the complete grid (including seeds) for both outcomes before
    # writing any final files. Use the same ordering for every partition.
    combined = Dict{String,DataFrame}()
    paths = Dict{String,String}()
    for outcome in ("mortality", "yll")
        df = vcat(parts[outcome]...; cols=:setequal)
        validate_array_grid(df, array_sweep(plan); label=outcome)
        sort!(df, collect(values(ARRAY_COLUMNS)))
        combined[outcome] = df
        paths[outcome] = joinpath(output_directory, "$(outcome)_$(prefix)_batch$(batch_id).csv")
        isfile(paths[outcome]) && error("Combined output already exists: $(paths[outcome])")
    end

    mkpath(output_directory)
    for outcome in ("mortality", "yll")
        CSV.write(paths[outcome], combined[outcome])
        println("Saved $(paths[outcome]) ($(nrow(combined[outcome])) rows)")
    end
    return paths
end

# Preserve manual merging of completed pre-manifest forcing arrays.
function merge_legacy_forcing_sweeps(coverage, batch_id)
    root = normpath(joinpath(@__DIR__, "..", ".."))
    parts_dir = joinpath(root, "output", "forcing_parts", "coverage$(coverage)_batch$(batch_id)")
    out_dir = joinpath(root, "output")
    mkpath(out_dir)

    forcing_values = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]
    forcing_tags = [lpad(string(round(Int, 100 * f)), 3, '0') for f in forcing_values]
    # Derive the output prefix from the simulation settings in the first manifest.
    first_manifest_path = joinpath(parts_dir, "manifest_f$(first(forcing_tags)).csv")
    isfile(first_manifest_path) || error("Missing completed-task manifest: $(first_manifest_path)")
    first_manifest = CSV.read(first_manifest_path, DataFrame; types=Dict(:batch_id=>String))
    nrow(first_manifest) == 1 || error("Invalid manifest: $(first_manifest_path)")

    settings_cols = (
        :scenario_year,
        :burnin_years,
        :collection_years,
        :t_vac_start,
        :mu_twarmup,
    )

    expected_settings = nothing

    if all(c -> c in propertynames(first_manifest), settings_cols)
        first_meta = first_manifest[1, :]
        collection = first_meta.collection_years
        collection_tag = isinteger(collection) ? string(Int(collection)) : string(collection)
        prefix = "influenza_$(first_meta.scenario_year)_v$(collection_tag)_forcing_sweep_coverage$(coverage)"
        expected_settings = Tuple(first_meta[c] for c in settings_cols)
    elseif any(c -> c in propertynames(first_manifest), settings_cols)
        error("Manifest has incomplete simulation settings: $(first_manifest_path)")
    else
        # Legacy manifests created before simulation settings were recorded.
        prefix = "influenza_2025_v50_forcing_sweep_coverage$(coverage)"
        @warn "Legacy manifest: temporal and demographic settings cannot be validated"
    end
    key_cols = [:beta, :nu, :first_age, :force_frac]
    expected_grids = nothing
    validated_results = Dict{String,DataFrame}()
    final_paths = Dict(outcome => joinpath(out_dir, "$(outcome)_$(prefix)_batch$(batch_id).csv") for outcome in ("mortality", "yll"))
    for (outcome, path) in final_paths
        isfile(path) && error("Combined output already exists: $(path)")
    end

    for outcome in ("mortality", "yll")
        parts = DataFrame[]
        for (forcing, tag) in zip(forcing_values, forcing_tags)
            input_path = joinpath(parts_dir, "$(outcome)_$(prefix)_f$(tag).csv")
            manifest_path = joinpath(parts_dir, "manifest_f$(tag).csv")
            isfile(input_path) || error("Missing $(outcome) result: $(input_path)")
            isfile(manifest_path) || error("Missing completed-task manifest: $(manifest_path)")

            manifest = CSV.read(manifest_path, DataFrame; types=Dict(:batch_id=>String))
            nrow(manifest) == 1 || error("Invalid manifest: $(manifest_path)")
            meta = manifest[1, :]
            string(meta.batch_id) == batch_id || error("Batch ID mismatch in $(manifest_path)")
            meta.coverage == coverage || error("Coverage mismatch in $(manifest_path)")
            isapprox(meta.force_frac, forcing; atol=1e-12) || error("Forcing mismatch in $(manifest_path)")

            # Each forcing slice must use identical temporal and demographic settings.
            if expected_settings !== nothing
                all(c -> c in propertynames(manifest), settings_cols) ||
                    error("Missing simulation settings in $(manifest_path)")
                actual_settings = Tuple(meta[c] for c in settings_cols)
                isequal(actual_settings, expected_settings) ||
                    error("Simulation settings differ in $(manifest_path)")
            elseif any(c -> c in propertynames(manifest), settings_cols)
                error("Cannot mix legacy and new manifests: $(manifest_path)")
            end

            expected = meta.n_beta * meta.n_nu * meta.n_ages
            expected == meta.expected_rows == meta.actual_rows ||
                error("Incomplete task in $(manifest_path)")

            df = CSV.read(input_path, DataFrame)
            nrow(df) == expected || error("Unexpected row count in $(input_path)")
            all(isapprox.(df.force_frac, forcing; atol=1e-12)) ||
                error("Incorrect forcing values in $(input_path)")
            nrow(unique(df, key_cols)) == nrow(df) ||
                error("Duplicate parameter combinations in $(input_path)")

            # Each forcing amplitude must use the same full R0/nu/vaccination-age grid.
            grid = select(df, :beta, :nu, :first_age)
            sort!(grid, [:beta, :nu, :first_age])
            if expected_grids === nothing
                expected_grids = grid
            else
                isequal(grid, expected_grids) || error("Parameter grids differ in $(input_path)")
            end
            push!(parts, df)
        end

        combined = vcat(parts...; cols=:setequal)
        nrow(combined) == sum(nrow, parts) || error("Merge row count mismatch")
        nrow(unique(combined, key_cols)) == nrow(combined) ||
            error("Duplicate parameter combinations after merge")

        validated_results[outcome] = combined
    end

    # Both outcomes are fully validated before any final output is written.
    for outcome in ("mortality", "yll")
        output_file = final_paths[outcome]
        combined = validated_results[outcome]
        CSV.write(output_file, combined)
        println("Saved $(output_file) ($(nrow(combined)) rows)")
    end

end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    length(ARGS) == 2 || error("Usage: merge_influenza_sweeps.jl <coverage:30|80> <array_job_id>")
    coverage = parse(Int, ARGS[1])
    coverage in (30, 80) || error("Coverage must be 30 or 80")
    batch_id = ARGS[2]
    occursin(r"^\d+$", batch_id) || error("Array job ID must be numeric")

    batch_dir = array_batch_dir(coverage, batch_id)
    if isdir(batch_dir)
        merge_array_sweeps(coverage, batch_id)
    else
        merge_legacy_forcing_sweeps(coverage, batch_id)
    end
end
