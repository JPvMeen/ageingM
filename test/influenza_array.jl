using Test, CSV, DataFrames
include(joinpath(@__DIR__, "..", "scripts", "runs", "merge_influenza_sweeps.jl"))

# Tiny deterministic grid for testing the orchestration without solving any ODEs.
function tiny_plan(split_on)
    return validate_array_plan(Dict{String,Any}(
        "version" => 1,
        "coverage" => 80,
        "burnin" => 200.0,
        "collection" => 50.0,
        "t_vac_start" => 0.0,
        "split_on" => split_on,
        "sweep" => Dict{String,Any}(
            "forcing_values" => [0.05],
            "beta_values" => [75.0, 100.0],
            "nu_values" => [0.2, 1.0, 2.0],
            "first_ages" => [65.0, 200.0],
            "alpha_seeds" => [97, 98, 99, 100, 101],
        ),
        "model_sha256" => bytes2hex(sha256(read(ARRAY_MODEL))),
    ))
end

function grid_frame(sweep)
    return DataFrame(vec([
        NamedTuple{Tuple(values(ARRAY_COLUMNS))}(row)
        for row in Iterators.product(values(sweep)...)
    ]))
end

@testset "Array partition and grid validation" begin
    seed_plan = tiny_plan(["alpha_seeds"])
    @test array_task_count(seed_plan) == 5
    @test array_task_sweep(seed_plan, 2).alpha_seeds == [98]
    @test array_task_sweep(seed_plan, 2).beta_values == [75.0, 100.0]
    @test_throws ErrorException array_task_sweep(seed_plan, 6)

    # Every split dimension, including combinations, must cover the same grid.
    for axes in (["forcing_values"], ["beta_values"], ["nu_values"],
                 ["first_ages"], ["alpha_seeds"], ["alpha_seeds", "nu_values"],
                 ["nu_values", "alpha_seeds"], String[])
        plan = tiny_plan(axes)
        parts = [grid_frame(array_task_sweep(plan, i)) for i in 1:array_task_count(plan)]
        @test isnothing(validate_array_grid(vcat(parts...), array_sweep(plan)))
    end
    plan = tiny_plan(["alpha_seeds", "nu_values"])
    @test array_task_count(plan) == 15
    @test array_task_sweep(plan, 6).alpha_seeds == [97]
    @test array_task_sweep(plan, 6).nu_values == [1.0]

    @test_throws ErrorException tiny_plan(["unknown"])
    @test_throws ErrorException tiny_plan(["alpha_seeds", "alpha_seeds"])
    df = grid_frame(array_sweep(seed_plan))
    @test_throws ErrorException validate_array_grid(df[2:end, :], array_sweep(seed_plan))
    duplicate = vcat(df[2:end, :], df[2:2, :])
    @test_throws ErrorException validate_array_grid(duplicate, array_sweep(seed_plan))
end

@testset "Frozen manifest and merge" begin
    mktempdir() do directory
        batch_dir = joinpath(directory, "batch")
        mkpath(batch_dir)
        out_dir = joinpath(directory, "results")
        plan = tiny_plan(["alpha_seeds", "nu_values"])
        plan_path = joinpath(batch_dir, "plan.toml")
        write_array_manifest(plan_path, plan)
        restored, plan_sha = read_array_plan(plan_path)
        @test restored == plan

        prefix = array_result_prefix(2025, plan["collection"], 80)
        for task_id in 1:array_task_count(plan)
            task_dir = joinpath(batch_dir, "task$(task_id)")
            mkdir(task_dir)
            df = grid_frame(array_task_sweep(plan, task_id))
            df.total_mortality = fill(1.0, nrow(df))
            df.total_yll = fill(2.0, nrow(df))
            CSV.write(joinpath(task_dir, "mortality_$(prefix)_task$(task_id).csv"),
                select(df, Not(:total_yll)))
            CSV.write(joinpath(task_dir, "yll_$(prefix)_task$(task_id).csv"),
                select(df, Not(:total_mortality)))
            write_array_manifest(joinpath(task_dir, "complete.toml"), Dict(
                "batch_id" => "123",
                "task_id" => task_id,
                "plan_sha256" => plan_sha,
                "scenario_year" => 2025,
                "mu_twarmup" => "Inf",
                "gamma" => 50.0,
                "actual_rows" => nrow(df),
            ))
        end

        # A missing completion record must prevent either final output.
        marker = joinpath(batch_dir, "task1", "complete.toml")
        mv(marker, marker * ".bak")
        @test_throws ErrorException merge_array_sweeps(80, "123";
            batch_dir=batch_dir, output_directory=out_dir)
        @test !isdir(out_dir)
        mv(marker * ".bak", marker)

        # A complete batch merges both outcomes, retains all seed keys, and
        # refuses to overwrite the results on a second invocation.
        paths = merge_array_sweeps(80, "123"; batch_dir=batch_dir, output_directory=out_dir)
        for path in values(paths)
            df = CSV.read(path, DataFrame)
            @test nrow(df) == 60
            @test sort(unique(df.seed)) == [97, 98, 99, 100, 101]
            @test isnothing(validate_array_grid(df, array_sweep(plan)))
        end
        @test_throws ErrorException merge_array_sweeps(80, "123";
            batch_dir=batch_dir, output_directory=out_dir)
    end
end
