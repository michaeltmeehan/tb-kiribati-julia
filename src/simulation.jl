
using OrdinaryDiffEq
using DiffEqCallbacks: PresetTimeCallback
using SciMLBase: ODEProblem, solve, remake, derivative_discontinuity!
using ADTypes

# ------------------------------------------------------------
# Numerical type inference
# ------------------------------------------------------------

function simulation_parameter_type(x)
    if x isa Real
        return typeof(x)
    elseif x isa AbstractArray{<:Real}
        return eltype(x)
    elseif x isa Tuple
        return foldl(
            promote_type,
            (simulation_parameter_type(v) for v in x);
            init=Float64,
        )
    elseif isstructtype(typeof(x)) &&
        !(x isa AbstractString)
        return foldl(
            promote_type,
            (
                simulation_parameter_type(getfield(x, i))
                for i in 1:fieldcount(typeof(x))
            );
            init=Float64,
        )
    else
        return Float64
    end
end


# ------------------------------------------------------------
# Prepared simulation
# ------------------------------------------------------------

"""
    PreparedSimulation

Reusable deterministic simulation configuration.

Contains:
- Fixed model and demographic scenario
- ODE problem template
- Annual demographic callback schedule
- Solver and numerical tolerances
- Output-saving configuration

Individual solves receive fresh parameters, initial states,
contexts and workspaces.
"""
struct PreparedSimulation{M,D,P,C,S,A,R,V}
    model::M
    demography::D
    problem::P
    callback::C
    solver::S
    abstol::A
    reltol::R
    saveat::V
    save_end::Bool
end


"""
    prepare_simulation(model, demography;
                       start_year, end_year, ...)

Prepare an ODE problem for repeated parameter evaluations.

The callback reads the current integrator context rather
than capturing any proposal-specific parameter values.
"""
function prepare_simulation(
    model,
    demography::AbstractDemography;
    start_year::Real,
    end_year::Real,
    solver=AutoTsit5(Rosenbrock23(autodiff=ADTypes.AutoFiniteDiff())),
    abstol::Real=1e-8,
    reltol::Real=1e-6,
    saveat=nothing,
)
    t0 = Float64(start_year)
    t1 = Float64(end_year)

    isfinite(t0) && isfinite(t1) && t0 < t1 ||
        throw(ArgumentError("Invalid simulation interval"))

    isinteger(t0) ||
        throw(ArgumentError(
            "Simulation must begin at an integer calendar year"
        ))

    layout = state_layout(model)

    # Placeholder values are never integrated directly.
    # remake substitutes the actual state and context.
    prototype_context = SimulationContext(
        model,
        nothing,
        demography,
        TBWorkspace(layout.nages),
    )

    problem = ODEProblem(
        tb_rhs!,
        zeros(Float64, state_dimension(layout)),
        (t0, t1),
        prototype_context,
    )

    update_times = collect(
        (t0+1.0):1.0:floor(t1)
    )

    function demographic_affect!(integrator)
        ctx = integrator.p
        previous_year = Int(round(integrator.t)) - 1

        apply_demography!(
            integrator.u,
            ctx.model,
            ctx.demography,
            previous_year,
        )

        derivative_discontinuity!(integrator, true)
        return nothing
    end

    callback = isempty(update_times) ?
               nothing :
               PresetTimeCallback(
        update_times,
        demographic_affect!;
        save_positions=(true, true),
    )

    save_end = isempty(update_times) || !isinteger(t1)

    return PreparedSimulation(
        model,
        demography,
        problem,
        callback,
        solver,
        abstol,
        reltol,
        saveat,
        save_end,
    )
end


# ------------------------------------------------------------
# Repeated parameter evaluation
# ------------------------------------------------------------

"""
    simulate(setup::PreparedSimulation, params; u0=nothing)

Run a prepared simulation with new model parameters.

If u0 is omitted, initial_state is dispatched on the model.
No model reconstruction occurs.

A fresh workspace is allocated for every solve, avoiding
shared mutable state between parameter evaluations.
"""
function simulate(
    setup::PreparedSimulation,
    params;
    u0=nothing,
)
    layout = state_layout(setup.model)

    initial = isnothing(u0) ?
              initial_state(
        setup.model,
        params,
        setup.demography;
        year=setup.problem.tspan[1],
    ) :
              u0

    initial isa AbstractVector{<:Real} ||
        throw(ArgumentError(
            "Initial state must be a real-valued vector"
        ))

    length(initial) == state_dimension(layout) ||
        throw(DimensionMismatch(
            "Initial state has incorrect dimension"
        ))

    all(isfinite, initial) ||
        throw(ArgumentError(
            "Initial state contains nonfinite values"
        ))

    T = promote_type(
        eltype(initial),
        simulation_parameter_type(params),
    )

    context = SimulationContext(
        setup.model,
        params,
        setup.demography,
        TBWorkspace(T, layout.nages),
    )

    problem = remake(
        setup.problem;
        u0=T.(initial),
        p=context,
    )

    options = (
        save_start=true,
        save_everystep=false,
        save_end=setup.save_end,
        abstol=setup.abstol,
        reltol=setup.reltol,
    )

    if !isnothing(setup.callback)
        options = merge(
            options,
            (callback=setup.callback,),
        )
    end

    if !isnothing(setup.saveat)
        options = merge(
            options,
            (saveat=setup.saveat,),
        )
    end

    return solve(
        problem,
        setup.solver;
        options...,
    )
end


"""
    simulate_from_draw(setup::PreparedSimulation, draw)

Construct parameters and solve using a prepared simulation.
"""
function simulate_from_draw(
    setup::PreparedSimulation,
    draw::NamedTuple,
)
    params = make_parameters(setup.model, draw)
    return simulate(setup, params)
end


# ------------------------------------------------------------
# Backward-compatible convenience interfaces
# ------------------------------------------------------------

function simulate(
    model,
    params,
    demography::AbstractDemography;
    u0::AbstractVector,
    tspan::Tuple{<:Real,<:Real},
    kwargs...,
)
    setup = prepare_simulation(
        model,
        demography;
        start_year=tspan[1],
        end_year=tspan[2],
        kwargs...,
    )

    return simulate(setup, params; u0=u0)
end


function simulate_from_draw(
    model,
    draw::NamedTuple,
    demography::AbstractDemography;
    start_year::Real,
    end_year::Real,
    kwargs...,
)
    setup = prepare_simulation(
        model,
        demography;
        start_year,
        end_year,
        kwargs...,
    )

    return simulate_from_draw(setup, draw)
end


using SciMLBase: successful_retcode

"""
    simulate_ensemble(setup, draws;
                      output_years,
                      variables=default_output_variables(setup.model),
                      age_breaks=nothing)

Evaluate parameter draws using a reusable PreparedSimulation.

Every draw is independently processed through:
    make_parameters -> initial_state -> simulate -> model_outputs

Failed draws retain their original positions in the output
collection and are recorded without resampling.

Only requested output variables are calculated.
"""
function simulate_ensemble(
    setup::PreparedSimulation,
    draws;
    output_years,
    variables::Tuple=default_output_variables(setup.model),
    age_breaks=nothing,
)
    # -------------------------------------------------------
    # Validate output requests
    # -------------------------------------------------------

    years = collect(output_years)

    isempty(years) &&
        throw(ArgumentError("output_years must not be empty"))

    all(y -> y isa Integer, years) ||
        throw(ArgumentError(
            "output_years must contain integer calendar years"
        ))

    length(unique(years)) == length(years) ||
        throw(ArgumentError("Duplicate output years"))

    t0, t1 = setup.problem.tspan

    all(y -> t0 <= y && y + 1 <= t1, years) ||
        throw(ArgumentError(
            "Output years must lie within the simulation interval"
        ))

    isempty(variables) &&
        throw(ArgumentError("No outputs requested"))

    all(v -> v isa Symbol, variables) ||
        throw(ArgumentError(
            "Output variables must be Symbols"
        ))

    length(unique(variables)) == length(variables) ||
        throw(ArgumentError("Duplicate output variables"))

    # -------------------------------------------------------
    # Allocate one output slot per parameter draw
    # -------------------------------------------------------

    parameter_draws = collect(draws)
    n = length(parameter_draws)

    outputs = Vector{Union{Nothing,NamedTuple}}(
        undef, n
    )
    fill!(outputs, nothing)

    failures = NamedTuple{
        (:draw, :error_type, :message),
        Tuple{Int,String,String}
    }[]

    # -------------------------------------------------------
    # Independent parameter evaluations
    # -------------------------------------------------------

    for i in eachindex(parameter_draws)
        try
            draw = parameter_draws[i]

            params = make_parameters(
                setup.model, draw
            )

            sol = simulate(setup, params)

            successful_retcode(sol) ||
                error(
                    "ODE solver returned $(sol.retcode)"
                )

            out = model_outputs(
                setup.model,
                sol;
                variables,
                years,
                age_breaks,
            )

            # Reject nonfinite predictions rather than
            # silently including them in summaries.
            for variable in variables
                values = getproperty(out, variable)

                all(isfinite, values) ||
                    throw(ArgumentError(
                        "Nonfinite predictions for $variable"
                    ))
            end

            outputs[i] = out

        catch err
            err isa InterruptException && rethrow()

            push!(failures, (
                draw=i,
                error_type=string(typeof(err)),
                message=sprint(showerror, err),
            ))
        end
    end

    return (
        draws=parameter_draws,
        outputs=outputs,
        failures=failures,
    )
end


"""
    simulate_ensemble(model, draws, demography;
                      start_year, end_year,
                      output_years, variables, ...)

Convenience interface that prepares the simulation once,
then evaluates all parameter draws.

Additional keywords configure prepare_simulation.
"""
function simulate_ensemble(
    model,
    draws,
    demography::AbstractDemography;
    start_year::Real,
    end_year::Real,
    output_years,
    variables::Tuple=default_output_variables(model),
    age_breaks=nothing,
    kwargs...,
)
    setup = prepare_simulation(
        model,
        demography;
        start_year,
        end_year,
        kwargs...,
    )

    return simulate_ensemble(
        setup,
        draws;
        output_years,
        variables,
        age_breaks,
    )
end
