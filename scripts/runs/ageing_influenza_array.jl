# Prepare a batch manifest or run one slice of an influenza parameter sweep.
# All sweep settings are frozen before submission; no model is loaded to plan tasks.
using TOML, SHA

const ARRAY_COLUMNS = (
    forcing_values = :force_frac,
    beta_values = :beta,
    nu_values = :nu,
    first_ages = :first_age,
    alpha_seeds = :seed,
)
const ARRAY_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const ARRAY_MODEL = joinpath(@__DIR__, "..", "models", "influenza_model.jl")

# These defaults reproduce the original forcing array. Individual vectors can
# be edited here or overridden with INFLUENZA_<UPPERCASE_KEY> (comma-separated).
function array_defaults()
    return (
        forcing_values = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30],
        beta_values = 50.0 .* collect(1.5:0.25:10.0),
        nu_values = 1.0 ./ [0.25, 0.5, 1.0, 2.0, 3.0, 5.0],
        first_ages = vcat(collect(0.0:1.0:100.0), 200.0),
        alpha_seeds = [97],
    )
end

function array_env_vector(key, defaults)
    name = "INFLUENZA_" * uppercase(String(key))
    haskey(ENV, name) || return defaults
    return parse.(eltype(defaults), strip.(split(ENV[name], ',')))
end

function array_sweep(plan)
    return (;
        (key => (key == :alpha_seeds ?
            Int.(plan["sweep"][String(key)]) :
            Float64.(plan["sweep"][String(key)]))
         for key in keys(ARRAY_COLUMNS))...
    )
end

array_split(plan) = Tuple(Symbol.(plan["split_on"]))

function validate_array_plan(plan)
    plan["version"] == 1 || error("Unsupported array manifest version")
    plan["coverage"] in (30, 80) || error("Coverage must be 30 or 80")
    Set(keys(plan["sweep"])) == Set(String.(keys(ARRAY_COLUMNS))) ||
        error("Incorrect sweep dimensions in manifest")
    sweep = array_sweep(plan)
    for (key, vector) in pairs(sweep)
        !isempty(vector) && allunique(vector) && all(isfinite, vector) ||
            error("Sweep vector $(key) must contain unique finite values")
    end
    all(f -> 0 <= f <= 1, sweep.forcing_values) ||
        error("Forcing amplitudes must be between zero and one")
    all(>(0), sweep.beta_values) || error("Beta values must be positive")
    all(>(0), sweep.nu_values) || error("Waning rates must be positive")
    all(a -> 0 <= a <= 100 || a == 200, sweep.first_ages) ||
        error("Vaccination ages must be 0–100 or 200 (no vaccination)")
    all(>=(0), sweep.alpha_seeds) || error("Seeds must be non-negative")

    split_on = array_split(plan)
    all(k -> haskey(sweep, k), split_on) ||
        error("Unknown split dimension; choose from $(keys(sweep))")
    allunique(split_on) || error("Split dimensions must be unique")
    isfinite(plan["burnin"]) && plan["burnin"] >= 0 ||
        error("Burn-in must be finite and non-negative")
    isfinite(plan["collection"]) && plan["collection"] > 0 ||
        error("Collection must be finite and positive")
    isfinite(plan["t_vac_start"]) || error("Invalid vaccination start")
    return plan
end

function array_task_count(plan)
    sweep = array_sweep(plan)
    return prod((length(getproperty(sweep, k)) for k in array_split(plan)); init=1)
end

# Decode a 1-based task index in Cartesian-product order (first axis varies
# fastest). Only selected dimensions are sliced; all others remain intact.
function array_task_sweep(plan, task_id)
    sweep = array_sweep(plan)
    1 <= task_id <= array_task_count(plan) || error("Invalid array task $(task_id)")
    index = task_id - 1
    selected = Dict{Symbol,Int}()
    for key in array_split(plan)
        n = length(getproperty(sweep, key))
        selected[key] = mod(index, n) + 1
        index = div(index, n)
    end
    return (;
        (key => (haskey(selected, key) ? [vector[selected[key]]] : vector)
         for (key, vector) in pairs(sweep))...
    )
end

function prepare_array_plan(coverage)
    defaults = array_defaults()
    sweep = Dict{String,Any}(String(k) => array_env_vector(k, v) for (k, v) in pairs(defaults))
    split_on = strip.(split(get(ENV, "INFLUENZA_SPLIT_ON", "forcing_values"), ','))
    plan = Dict{String,Any}(
        "version" => 1,
        "coverage" => coverage,
        "burnin" => 200.0,
        "collection" => 50.0,
        "t_vac_start" => 0.0,
        "split_on" => String.(split_on),
        "sweep" => sweep,
        "model_sha256" => bytes2hex(sha256(read(ARRAY_MODEL))),
    )
    return validate_array_plan(plan)
end

function read_array_plan(path)
    contents = read(path)
    digest = bytes2hex(sha256(contents))
    return validate_array_plan(TOML.parse(String(contents))), digest
end

function write_array_manifest(path, data)
    open(path, "w") do io
        TOML.print(io, data)
    end
end

array_batch_dir(coverage, batch_id) =
    joinpath(ARRAY_ROOT, "output", "array_parts", "coverage$(coverage)_batch$(batch_id)")

array_result_prefix(year, collection, coverage) =
    "influenza_$(year)_v$(isinteger(collection) ? string(Int(collection)) : string(collection))_forcing_sweep_coverage$(coverage)"

# Exact parameter-key coverage, including seeds, rather than row count alone.
# DataFrames is loaded only for workers/merging, not for submission planning.
function validate_array_grid(df, sweep; label="result")
    columns = collect(values(ARRAY_COLUMNS))
    expected = Set(Iterators.product(values(sweep)...))
    actual = Set(Tuple(row) for row in eachrow(select(df, columns)))
    nrow(df) == length(expected) && actual == expected ||
        error("Missing, duplicate or unexpected parameter combinations in $(label)")
    return nothing
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    if length(ARGS) == 3 && ARGS[1] == "--prepare"
        plan = prepare_array_plan(parse(Int, ARGS[2]))
        write_array_manifest(ARGS[3], plan)
        println(array_task_count(plan))
    elseif isempty(ARGS)
        using CSV, DataFrames

        plan_path = ENV["INFLUENZA_PLAN"]
        plan, plan_sha = read_array_plan(plan_path)
        coverage = plan["coverage"]
        task_id = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
        batch_id = ENV["SLURM_ARRAY_JOB_ID"]
        occursin(r"^\d+$", batch_id) || error("Invalid SLURM_ARRAY_JOB_ID")
        task_sweep = array_task_sweep(plan, task_id)

        bytes2hex(sha256(read(ARRAY_MODEL))) == plan["model_sha256"] ||
            error("Influenza model changed after submission; submit a new batch")
        coverage_campaign = coverage / 100
        include(ARRAY_MODEL)

        batch_dir = array_batch_dir(coverage, batch_id)
        mkpath(batch_dir)
        task_dir = joinpath(batch_dir, "task$(task_id)")
        mkdir(task_dir) # Refuse to overwrite any existing task output.

        println("Coverage=$(coverage)%, split=$(array_split(plan)), task=$(task_id), batch=$(batch_id)")
        for key in array_split(plan)
            println("  $(key) = $(getproperty(task_sweep, key))")
        end

        df = run_influenza_sweep(;
            task_sweep...,
            burnin=plan["burnin"],
            collection=plan["collection"],
            t_vac_start=plan["t_vac_start"],
            output_directory=task_dir,
            output_suffix="task$(task_id)",
        )
        validate_array_grid(df, task_sweep; label=task_dir)

        # Write the completion marker only after both CSVs have been produced.
        manifest = Dict{String,Any}(
            "batch_id" => batch_id,
            "task_id" => task_id,
            "plan_sha256" => plan_sha,
            "scenario_year" => scenario_year,
            "mu_twarmup" => string(mu_twarmup),
            "gamma" => gamma,
            "actual_rows" => nrow(df),
        )
        write_array_manifest(joinpath(task_dir, "complete.toml"), manifest)
        println("Completed task $(task_id): $(nrow(df)) rows")
    else
        error("Usage: ageing_influenza_array.jl [--prepare <coverage> <manifest_path>]")
    end
end
