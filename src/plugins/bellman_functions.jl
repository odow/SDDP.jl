# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

mutable struct Cut
    intercept::Float64
    coefficients::Dict{Symbol,Float64}
    obj_y::Union{Nothing,NTuple{N,Float64} where {N}}
    belief_y::Union{Nothing,Dict{T,Float64} where {T}}
    non_dominated_count::Int
    constraint_ref::Union{Nothing,JuMP.ConstraintRef}
    # The position of the cut in `ConvexApproximation.cuts`, or `0` if the cut
    # is not managed by cut selection.
    index::Int
end

function Cut(
    intercept::Float64,
    coefficients::Dict{Symbol,Float64},
    obj_y,
    belief_y,
    non_dominated_count::Int,
    constraint_ref,
)
    return Cut(
        intercept,
        coefficients,
        obj_y,
        belief_y,
        non_dominated_count,
        constraint_ref,
        0,
    )
end

mutable struct SampledState
    state::Dict{Symbol,Float64}
    obj_y::Union{Nothing,NTuple{N,Float64} where {N}}
    belief_y::Union{Nothing,Dict{T,Float64} where {T}}
    dominating_cut::Cut
    best_objective::Float64
end

mutable struct ConvexApproximation
    theta::JuMP.VariableRef
    states::Dict{Symbol,JuMP.VariableRef}
    objective_states::Union{Nothing,NTuple{N,JuMP.VariableRef} where {N}}
    belief_states::Union{Nothing,Dict{T,JuMP.VariableRef} where {T}}
    # Storage for cut selection
    cuts::Vector{Cut}
    sampled_states::Vector{SampledState}
    # Cuts that are in the model but are no longer non-dominated. They are
    # deleted once there are at least `deletion_minimum` of them.
    cuts_to_be_deleted::Vector{Cut}
    deletion_minimum::Int
    # Dense copies of `cuts[i].coefficients` and `sampled_states[j].state`,
    # stored column-wise in the order of `state_keys`. Cut selection evaluates
    # every cut at every sampled state, so this avoids a dictionary lookup per
    # coefficient. They are rebuilt if `cuts` or `sampled_states` are modified
    # outside `_cut_selection_update`.
    state_keys::Vector{Symbol}
    cut_coefficients::Vector{Float64}
    sampled_points::Vector{Float64}

    function ConvexApproximation(
        theta::JuMP.VariableRef,
        states::Dict{Symbol,JuMP.VariableRef},
        objective_states,
        belief_states,
        deletion_minimum::Int,
    )
        return new(
            theta,
            states,
            objective_states,
            belief_states,
            Cut[],
            SampledState[],
            Cut[],
            deletion_minimum,
            Symbol[],
            Float64[],
            Float64[],
        )
    end
end

_magnitude(x) = abs(x) > 0 ? log10(abs(x)) : 0

function _add_cut(
    V::ConvexApproximation,
    θᵏ::Float64,
    πᵏ::Dict{Symbol,Float64},
    xᵏ::Dict{Symbol,Float64},
    obj_y::Union{Nothing,NTuple{N,Float64}},
    belief_y::Union{Nothing,Dict{T,Float64}};
    cut_selection::Bool = true,
) where {N,T}
    for (key, x) in xᵏ
        θᵏ -= πᵏ[key] * x
    end
    cut = Cut(θᵏ, πᵏ, obj_y, belief_y, 1, nothing)
    is_minimization = _is_minimization(V)
    _add_cut_constraint_to_model(V, cut, is_minimization)
    if cut_selection
        _cut_selection_update(V, cut, xᵏ, is_minimization)
    end
    return
end

function _is_minimization(V::ConvexApproximation)
    model = JuMP.owner_model(V.theta)
    return JuMP.objective_sense(model) == MOI.MIN_SENSE
end

function _add_cut_constraint_to_model(
    V::ConvexApproximation,
    cut::Cut,
    is_minimization::Bool = _is_minimization(V),
)
    model = JuMP.owner_model(V.theta)
    # Build `θ + yᵀμ - πᵀx` directly. This creates the same terms, in the same
    # order, as the equivalent `@expression`, without the macro overhead.
    expr = JuMP.AffExpr(0.0)
    JuMP.add_to_expression!(expr, 1.0, V.theta)
    if V.objective_states !== nothing
        for (y, μ) in zip(cut.obj_y, V.objective_states)
            JuMP.add_to_expression!(expr, y, μ)
        end
    end
    if V.belief_states !== nothing
        for (k, μ) in V.belief_states
            JuMP.add_to_expression!(expr, cut.belief_y[k], μ)
        end
    end
    for (i, x) in V.states
        JuMP.add_to_expression!(expr, -cut.coefficients[i], x)
    end
    set = if is_minimization
        MOI.GreaterThan(cut.intercept)
    else
        MOI.LessThan(cut.intercept)
    end
    cut.constraint_ref =
        JuMP.add_constraint(model, JuMP.ScalarConstraint(expr, set))
    if cut.index > 0 && cut.non_dominated_count < 1
        # For example, `add_all_cuts` adds back a dominated cut. Cut selection
        # will delete it again.
        push!(V.cuts_to_be_deleted, cut)
    end
    return
end

"""
Internal function: calculate the height of `cut` evaluated at `state`.
"""
function _eval_height(cut::Cut, sampled_state::SampledState)
    height = cut.intercept
    for (key, value) in cut.coefficients
        height += value * sampled_state.state[key]
    end
    return height
end

"""
Internal function: check if the candidate point dominates the incumbent.
"""
function _dominates(candidate, incumbent, minimization::Bool)
    return minimization ? candidate >= incumbent : candidate <= incumbent
end

function _push_dense!(
    out::Vector{Float64},
    keys::Vector{Symbol},
    d::Dict{Symbol,Float64},
)
    for key in keys
        push!(out, get(d, key, 0.0))
    end
    return
end

# Rebuild the dense storage from `V.cuts` and `V.sampled_states`. The order of
# `state_keys` follows the coefficients of the first cut, so that the heights
# are summed in the same order as `_eval_height`.
function _rebuild_cut_selection_cache!(
    V::ConvexApproximation,
    extra::Dict{Symbol,Float64}...,
)
    keys = Symbol[]
    seen = Set{Symbol}()
    for d in Iterators.flatten((
        (c.coefficients for c in V.cuts),
        (s.state for s in V.sampled_states),
        extra,
    ))
        for key in Base.keys(d)
            if !(key in seen)
                push!(seen, key)
                push!(keys, key)
            end
        end
    end
    V.state_keys = keys
    empty!(V.cut_coefficients)
    empty!(V.sampled_points)
    for (i, cut) in enumerate(V.cuts)
        cut.index = i
        _push_dense!(V.cut_coefficients, keys, cut.coefficients)
    end
    for state in V.sampled_states
        _push_dense!(V.sampled_points, keys, state.state)
    end
    empty!(V.cuts_to_be_deleted)
    for cut in V.cuts
        if cut.non_dominated_count < 1 && cut.constraint_ref !== nothing
            push!(V.cuts_to_be_deleted, cut)
        end
    end
    return
end

function _has_same_keys(keys::Vector{Symbol}, d::Dict{Symbol,Float64})
    if length(d) != length(keys)
        return false
    end
    for key in keys
        if !haskey(d, key)
            return false
        end
    end
    return true
end

function _sync_cut_selection_cache!(
    V::ConvexApproximation,
    cut::Cut,
    state::Dict{Symbol,Float64},
)
    n = length(V.state_keys)
    in_sync =
        length(V.cut_coefficients) == n * length(V.cuts) &&
        length(V.sampled_points) == n * length(V.sampled_states) &&
        (isempty(V.cuts) || V.cuts[end].index == length(V.cuts))
    if !in_sync ||
       !_has_same_keys(V.state_keys, cut.coefficients) ||
       !_has_same_keys(V.state_keys, state)
        _rebuild_cut_selection_cache!(V, cut.coefficients, state)
    end
    return
end

# The height of the cut whose coefficients start after `offset_c` in
# `coefficients`, evaluated at the point that starts after `offset_x` in
# `points`. Summed in the same order as `_eval_height`.
function _dense_height(
    intercept::Float64,
    coefficients::Vector{Float64},
    offset_c::Int,
    points::Vector{Float64},
    offset_x::Int,
    n::Int,
)
    height = intercept
    @inbounds for k in 1:n
        height += coefficients[offset_c+k] * points[offset_x+k]
    end
    return height
end

function _decrement_non_dominated_count(V::ConvexApproximation, cut::Cut)
    cut.non_dominated_count -= 1
    if cut.non_dominated_count < 1 && cut.constraint_ref !== nothing
        push!(V.cuts_to_be_deleted, cut)
    end
    return
end

function _same_concave_point(a_obj_y, a_belief_y, b_obj_y, b_belief_y)
    return a_obj_y == b_obj_y && a_belief_y == b_belief_y
end

function _cut_selection_update(
    V::ConvexApproximation,
    cut::Cut,
    state::Dict{Symbol,Float64},
    is_minimization::Bool = _is_minimization(V),
)
    model = JuMP.owner_model(V.theta)
    # Without objective or belief states, every cut and sampled state is at
    # the same point in the concave space.
    check_concave =
        V.objective_states !== nothing || V.belief_states !== nothing
    _sync_cut_selection_cache!(V, cut, state)
    n = length(V.state_keys)
    num_cuts, num_states = length(V.cuts), length(V.sampled_states)
    cut.index = num_cuts + 1
    _push_dense!(V.cut_coefficients, V.state_keys, cut.coefficients)
    _push_dense!(V.sampled_points, V.state_keys, state)
    coefficients, points = V.cut_coefficients, V.sampled_points
    offset_new_cut, offset_new_point = n * num_cuts, n * num_states
    sampled_state = SampledState(state, cut.obj_y, cut.belief_y, cut, NaN)
    sampled_state.best_objective = _dense_height(
        cut.intercept,
        coefficients,
        offset_new_cut,
        points,
        offset_new_point,
        n,
    )
    # Loop through previously sampled states and compare the height of the most
    # recent cut against the current best. If this new cut is an improvement,
    # store this one instead.
    for (j, old_state) in enumerate(V.sampled_states)
        # Only compute cut selection at same points in concave space.
        if check_concave &&
           !_same_concave_point(
            old_state.obj_y,
            old_state.belief_y,
            cut.obj_y,
            cut.belief_y,
        )
            continue
        end
        height = _dense_height(
            cut.intercept,
            coefficients,
            offset_new_cut,
            points,
            n * (j - 1),
            n,
        )
        if _dominates(height, old_state.best_objective, is_minimization)
            _decrement_non_dominated_count(V, old_state.dominating_cut)
            cut.non_dominated_count += 1
            old_state.dominating_cut = cut
            old_state.best_objective = height
        end
    end
    push!(V.sampled_states, sampled_state)
    # Now loop through the cuts not currently in the model and find the best at
    # `sampled_state`. Ties go to the later cut. Only the best one is added
    # back to the model: adding each improvement as it is found would add rows
    # that a later cut immediately displaces.
    best_cut, best_height = nothing, sampled_state.best_objective
    for (i, old_cut) in enumerate(V.cuts)
        if old_cut.constraint_ref !== nothing
            # We only care about cuts not currently in the model.
            continue
        elseif check_concave &&
               !_same_concave_point(
            old_cut.obj_y,
            old_cut.belief_y,
            sampled_state.obj_y,
            sampled_state.belief_y,
        )
            # Only compute cut selection at same points in concave space.
            continue
        end
        height = _dense_height(
            old_cut.intercept,
            coefficients,
            n * (i - 1),
            points,
            offset_new_point,
            n,
        )
        if _dominates(height, best_height, is_minimization)
            best_cut, best_height = old_cut, height
        end
    end
    if best_cut !== nothing
        _decrement_non_dominated_count(V, sampled_state.dominating_cut)
        best_cut.non_dominated_count += 1
        sampled_state.dominating_cut = best_cut
        sampled_state.best_objective = best_height
        _add_cut_constraint_to_model(V, best_cut, is_minimization)
    end
    push!(V.cuts, cut)
    # Delete cuts that need to be deleted. `cuts_to_be_deleted` may contain
    # duplicates, and cuts that have since been re-added to the selection.
    pending = V.cuts_to_be_deleted
    filter!(pending) do c
        return c.index > 0 &&
               c.non_dominated_count < 1 &&
               c.constraint_ref !== nothing
    end
    unique!(pending)
    sort!(pending; by = c -> c.index)
    if length(pending) >= V.deletion_minimum
        _delete_cut_constraints(model, pending)
        for c in pending
            c.constraint_ref = nothing
            c.non_dominated_count = 0
        end
        empty!(pending)
    end
    return
end

function _delete_cut_constraints(model::JuMP.AbstractModel, cuts::Vector{Cut})
    if isempty(cuts)
        return
    end
    R = typeof(first(cuts).constraint_ref)
    if length(cuts) > 1 && all(c -> c.constraint_ref isa R, cuts)
        # Delete all rows in one call to the solver.
        refs = R[c.constraint_ref for c in cuts]
        JuMP.delete(model, refs)
    else
        for c in cuts
            JuMP.delete(model, c.constraint_ref)
        end
    end
    return
end

@enum(CutType, SINGLE_CUT, MULTI_CUT)

# Internal struct: this struct is just a cache for arguments until we can build
# an actual instance of the type T at a later point.
struct InstanceFactory{T}
    args::Any
    kwargs::Any
    InstanceFactory{T}(args...; kwargs...) where {T} = new{T}(args, kwargs)
end

"""
    BellmanFunction

A representation of the value function. SDDP.jl uses the following unique
representation of the value function that is undocumented in the literature.

It supports three types of state variables:

 1) x - convex "resource" states
 2) b - concave "belief" states
 3) y - concave "objective" states

In addition, we have three types of cuts:

 1) Single-cuts (also called "average" cuts in the literature), which involve
    the risk-adjusted expectation of the cost-to-go.
 2) Multi-cuts, which use a different cost-to-go term for each realization w.
 3) Risk-cuts, which correspond to the facets of the dual interpretation of a
    convex risk measure.

Therefore, ValueFunction returns a JuMP model of the following form:

```
V(x, b, y) =
    min: μᵀb + νᵀy + θ
    s.t. # "Single" / "Average" cuts
         μᵀb(j) + νᵀy(j) + θ >= α(j) + xᵀβ(j),          ∀ j ∈ J
         # "Multi" cuts
         μᵀb(k) + νᵀy(k) + φ(w) >= α(k, w) + xᵀβ(k, w), ∀w ∈ Ω, k ∈ K
         # "Risk-set" cuts
         θ ≥ Σ{p(k, w) * φ(w)}_w - μᵀb(k) - νᵀy(k),     ∀ k ∈ K
```
"""
mutable struct BellmanFunction
    cut_type::CutType
    global_theta::ConvexApproximation
    local_thetas::Vector{ConvexApproximation}
    # Cuts defining the dual representation of the risk measure.
    risk_set_cuts::Set{Vector{Float64}}
end

"""
    BellmanFunction(;
        lower_bound = -Inf,
        upper_bound = Inf,
        deletion_minimum::Int = 1,
        cut_type::CutType = MULTI_CUT,
    )
"""
function BellmanFunction(;
    lower_bound = -Inf,
    upper_bound = Inf,
    deletion_minimum::Int = 1,
    cut_type::CutType = MULTI_CUT,
)
    return InstanceFactory{BellmanFunction}(;
        lower_bound = lower_bound,
        upper_bound = upper_bound,
        deletion_minimum = deletion_minimum,
        cut_type = cut_type,
    )
end

function bellman_term(bellman_function::BellmanFunction)
    return bellman_function.global_theta.theta
end

function initialize_bellman_function(
    factory::InstanceFactory{BellmanFunction},
    model::PolicyGraph{T},
    node::Node{T},
) where {T}
    lower_bound, upper_bound, deletion_minimum, cut_type =
        -Inf, Inf, 0, SINGLE_CUT
    if length(factory.args) > 0
        error(
            "Positional arguments $(factory.args) ignored in BellmanFunction.",
        )
    end
    for (kw, value) in factory.kwargs
        if kw == :lower_bound
            lower_bound = value
        elseif kw == :upper_bound
            upper_bound = value
        elseif kw == :deletion_minimum
            deletion_minimum = value
        elseif kw == :cut_type
            cut_type = value
        else
            error(
                "Keyword $(kw) not recognised as argument to BellmanFunction.",
            )
        end
    end
    if lower_bound == -Inf && upper_bound == Inf
        error("You must specify a finite bound on the cost-to-go term.")
    end
    if length(node.children) == 0
        lower_bound = upper_bound = 0.0
    end
    Θᴳ = @variable(node.subproblem)
    lower_bound > -Inf && JuMP.set_lower_bound(Θᴳ, lower_bound)
    upper_bound < Inf && JuMP.set_upper_bound(Θᴳ, upper_bound)
    # Initialize bounds for the objective states. If objective_state==nothing,
    # this check will be skipped by dispatch.
    _add_initial_bounds(node.objective_state, Θᴳ)
    x′ = Dict(key => var.out for (key, var) in node.states)
    obj_μ = node.objective_state !== nothing ? node.objective_state.μ : nothing
    belief_μ = node.belief_state !== nothing ? node.belief_state.μ : nothing
    return BellmanFunction(
        cut_type,
        ConvexApproximation(Θᴳ, x′, obj_μ, belief_μ, deletion_minimum),
        ConvexApproximation[],
        Set{Vector{Float64}}(),
    )
end

# Internal function: helper used in _add_initial_bounds.
function _add_objective_state_constraint(
    theta::JuMP.VariableRef,
    y::NTuple{N,Float64},
    μ::NTuple{N,JuMP.VariableRef},
) where {N}
    is_finite = [-Inf < y[i] < Inf for i in 1:N]
    model = JuMP.owner_model(theta)
    lower_bound = JuMP.has_lower_bound(theta) ? JuMP.lower_bound(theta) : -Inf
    upper_bound = JuMP.has_upper_bound(theta) ? JuMP.upper_bound(theta) : Inf
    if lower_bound ≈ upper_bound ≈ 0.0
        @constraint(model, [i = 1:N], μ[i] == 0.0)
        return
    end
    expr = @expression(
        model,
        sum(y[i] * μ[i] for i in 1:N if is_finite[i]) + theta
    )
    if lower_bound > -Inf
        @constraint(model, expr >= lower_bound)
    end
    if upper_bound < Inf
        @constraint(model, expr <= upper_bound)
    end
    return
end

# Internal function: When created, θ has bounds of [-M, M], but, since we are
# adding these μ terms, we really want to bound <y, μ> + θ ∈ [-M, M]. We need to
# consider all possible values for `y`. Because the domain of `y` is
# rectangular, we want to add a constraint at each extreme point. This involves
# adding 2^N constraints where N = |μ|. This is only feasible for
# low-dimensional problems, e.g., N < 5.
_add_initial_bounds(::Nothing, ::Any) = nothing

function _add_initial_bounds(obj_state::ObjectiveState, theta)
    if length(obj_state.μ) < 5
        for y in
            Base.product(zip(obj_state.lower_bound, obj_state.upper_bound)...)
            _add_objective_state_constraint(theta, y, obj_state.μ)
        end
    else
        _add_objective_state_constraint(
            theta,
            obj_state.lower_bound,
            obj_state.μ,
        )
        _add_objective_state_constraint(
            theta,
            obj_state.upper_bound,
            obj_state.μ,
        )
    end
    return
end

function refine_bellman_function(
    model::PolicyGraph{T},
    node::Node{T},
    bellman_function::BellmanFunction,
    risk_measure::AbstractRiskMeasure,
    outgoing_state::Dict{Symbol,Float64},
    dual_variables::Vector{Dict{Symbol,Float64}},
    noise_supports::Vector,
    nominal_probability::Vector{Float64},
    objective_realizations::Vector{Float64},
) where {T}
    lock(node.lock)
    try
        return _refine_bellman_function_no_lock(
            model,
            node,
            bellman_function,
            risk_measure,
            outgoing_state,
            dual_variables,
            noise_supports,
            nominal_probability,
            objective_realizations,
        )
    finally
        unlock(node.lock)
    end
end

function _refine_bellman_function_no_lock(
    model::PolicyGraph{T},
    node::Node{T},
    bellman_function::BellmanFunction,
    risk_measure::AbstractRiskMeasure,
    outgoing_state::Dict{Symbol,Float64},
    dual_variables::Vector{Dict{Symbol,Float64}},
    noise_supports::Vector,
    nominal_probability::Vector{Float64},
    objective_realizations::Vector{Float64},
) where {T}
    # Sanity checks.
    @assert length(dual_variables) ==
            length(noise_supports) ==
            length(nominal_probability) ==
            length(objective_realizations)
    # Preliminaries that are common to all cut types.
    risk_adjusted_probability = similar(nominal_probability)
    offset = adjust_probability(
        risk_measure,
        risk_adjusted_probability,
        nominal_probability,
        noise_supports,
        objective_realizations,
        model.objective_sense == MOI.MIN_SENSE,
    )
    # Stash the risk-adjusted probabilities so that they can be used by
    # `RiskBiasedForwardPass`.
    node.risk_adjusted_probability = risk_adjusted_probability
    # The meat of the function.
    if bellman_function.cut_type == SINGLE_CUT
        return _add_average_cut(
            node,
            outgoing_state,
            risk_adjusted_probability,
            objective_realizations,
            dual_variables,
            offset,
        )
    else  # Add a multi-cut
        @assert bellman_function.cut_type == MULTI_CUT
        _add_locals_if_necessary(node, bellman_function, length(dual_variables))
        return _add_multi_cut(
            node,
            outgoing_state,
            risk_adjusted_probability,
            objective_realizations,
            dual_variables,
            offset,
        )
    end
end

_copy_value(::Nothing) = nothing
_copy_value(state::ObjectiveState) = state.state
_copy_value(state::BeliefState) = copy(state.belief)

function _add_average_cut(
    node::Node,
    outgoing_state::Dict{Symbol,Float64},
    risk_adjusted_probability::Vector{Float64},
    objective_realizations::Vector{Float64},
    dual_variables::Vector{Dict{Symbol,Float64}},
    offset::Float64,
)
    N = length(risk_adjusted_probability)
    @assert N == length(objective_realizations) == length(dual_variables)
    # Calculate the expected intercept and dual variables with respect to the
    # risk-adjusted probability distribution.
    πᵏ = Dict(key => 0.0 for key in keys(outgoing_state))
    θᵏ = offset
    for i in 1:length(objective_realizations)
        p = risk_adjusted_probability[i]
        θᵏ += p * objective_realizations[i]
        for (key, dual) in dual_variables[i]
            πᵏ[key] += p * dual
        end
    end
    # Now add the average-cut to the subproblem. We include the objective-state
    # component μᵀy and the belief state (if it exists).
    obj_y = _copy_value(node.objective_state)
    belief_y = _copy_value(node.belief_state)
    _add_cut(
        node.bellman_function.global_theta,
        θᵏ,
        πᵏ,
        outgoing_state,
        obj_y,
        belief_y,
    )
    return (
        theta = θᵏ,
        pi = πᵏ,
        x = outgoing_state,
        obj_y = obj_y,
        belief_y = belief_y,
    )
end

function _add_multi_cut(
    node::Node,
    outgoing_state::Dict{Symbol,Float64},
    risk_adjusted_probability::Vector{Float64},
    objective_realizations::Vector{Float64},
    dual_variables::Vector{Dict{Symbol,Float64}},
    offset::Float64,
)
    N = length(risk_adjusted_probability)
    @assert N == length(objective_realizations) == length(dual_variables)
    bellman_function = node.bellman_function
    μᵀy = get_objective_state_component(node)
    JuMP.add_to_expression!(μᵀy, get_belief_state_component(node))
    for i in 1:length(dual_variables)
        _add_cut(
            bellman_function.local_thetas[i],
            objective_realizations[i],
            dual_variables[i],
            outgoing_state,
            _copy_value(node.objective_state),
            _copy_value(node.belief_state),
        )
    end
    model = JuMP.owner_model(bellman_function.global_theta.theta)
    cut_expr = @expression(
        model,
        sum(
            risk_adjusted_probability[i] *
            bellman_function.local_thetas[i].theta for i in 1:N
        ) - (1 - sum(risk_adjusted_probability)) * μᵀy + offset
    )
    # TODO(odow): should we use `cut_expr` instead?
    ξ = copy(risk_adjusted_probability)
    if !(ξ in bellman_function.risk_set_cuts) || μᵀy != JuMP.AffExpr(0.0)
        push!(bellman_function.risk_set_cuts, ξ)
        if JuMP.objective_sense(model) == MOI.MIN_SENSE
            @constraint(model, bellman_function.global_theta.theta >= cut_expr)
        else
            @constraint(model, bellman_function.global_theta.theta <= cut_expr)
        end
    end
    return
end

# If we are adding a multi-cut for the first time, then the local θ variables
# won't have been added.
# TODO(odow): a way to set different bounds for each variable in the multi-cut.
function _add_locals_if_necessary(
    node::Node,
    bellman_function::BellmanFunction,
    N::Int,
)
    num_local_thetas = length(bellman_function.local_thetas)
    if num_local_thetas == N
        return # Do nothing. Already initialized.
    elseif num_local_thetas > 0
        error(
            "Expected $(N) local θ variables but there were " *
            "$(num_local_thetas).",
        )
    end
    global_theta = bellman_function.global_theta
    model = JuMP.owner_model(global_theta.theta)
    local_thetas = @variable(model, [1:N])
    if JuMP.has_lower_bound(global_theta.theta)
        JuMP.set_lower_bound.(
            local_thetas,
            JuMP.lower_bound(global_theta.theta),
        )
    end
    if JuMP.has_upper_bound(global_theta.theta)
        JuMP.set_upper_bound.(
            local_thetas,
            JuMP.upper_bound(global_theta.theta),
        )
    end
    for local_theta in local_thetas
        push!(
            bellman_function.local_thetas,
            ConvexApproximation(
                local_theta,
                global_theta.states,
                node.objective_state === nothing ? nothing :
                node.objective_state.μ,
                node.belief_state === nothing ? nothing : node.belief_state.μ,
                global_theta.deletion_minimum,
            ),
        )
    end
    return
end

"""
    write_cuts_to_file(
        model::PolicyGraph{T},
        filename::String;
        kwargs...,
    ) where {T}

Write the cuts that form the policy in `model` to `filename` in JSON format.

## Keyword arguments

 - `node_name_parser` is a function which converts the name of each node into a
    string representation. It has the signature: `node_name_parser(::T)::String`.

 - `write_only_selected_cuts` write only the selected cuts to the json file.
    Defaults to false.

See also [`SDDP.read_cuts_from_file`](@ref).
"""
function write_cuts_to_file(
    model::PolicyGraph{T},
    filename::String;
    node_name_parser::Function = string,
    write_only_selected_cuts::Bool = false,
) where {T}
    cuts = Dict{String,Any}[]
    for node_name in sort_nodes(collect(keys(model.nodes)))
        node = model.nodes[node_name]
        if node.objective_state !== nothing || node.belief_state !== nothing
            error(
                "Unable to write cuts to file because model contains " *
                "objective states or belief states.",
            )
        end
        node_cuts = Dict(
            "node" => node_name_parser(node_name),
            "single_cuts" => Dict{String,Any}[],
            "multi_cuts" => Dict{String,Any}[],
            "risk_set_cuts" => Vector{Float64}[],
        )
        oracle = node.bellman_function.global_theta
        for (cut, state) in zip(oracle.cuts, oracle.sampled_states)
            if write_only_selected_cuts && cut.constraint_ref === nothing
                continue
            end
            intercept = cut.intercept
            for (key, π) in cut.coefficients
                intercept += π * state.state[key]
            end
            push!(
                node_cuts["single_cuts"],
                Dict(
                    "intercept" => intercept,
                    "coefficients" => copy(cut.coefficients),
                    "state" => copy(state.state),
                ),
            )
        end
        for (i, theta) in enumerate(node.bellman_function.local_thetas)
            for (cut, state) in zip(theta.cuts, theta.sampled_states)
                if write_only_selected_cuts && cut.constraint_ref === nothing
                    continue
                end
                intercept = cut.intercept
                for (key, π) in cut.coefficients
                    intercept += π * state.state[key]
                end
                push!(
                    node_cuts["multi_cuts"],
                    Dict(
                        "realization" => i,
                        "intercept" => intercept,
                        "coefficients" => copy(cut.coefficients),
                        "state" => copy(state.state),
                    ),
                )
            end
        end
        for p in node.bellman_function.risk_set_cuts
            push!(node_cuts["risk_set_cuts"], p)
        end
        push!(cuts, node_cuts)
    end
    open(filename, "w") do io
        return write(io, JSON.json(cuts))
    end
    return
end

_node_name_parser(::Type{Int}, name::String) = parse(Int, name)

_node_name_parser(::Type{Symbol}, name::String) = Symbol(name)

function _node_name_parser(::Type{NTuple{N,Int}}, name::String) where {N}
    keys = parse.(Int, strip.(split(name[2:(end-1)], ",")))
    if length(keys) != N
        error("Unable to parse node called $(name). Expected $N elements.")
    end
    return tuple(keys...)
end

function _node_name_parser(::Any, name)
    return error(
        "Unable to read name $(name). Provide a custom parser to " *
        "`read_cuts_from_file` using the `node_name_parser` keyword.",
    )
end

"""
    read_cuts_from_file(
        model::PolicyGraph{T},
        filename::String;
        kwargs...,
    ) where {T}

Read cuts (saved using [`SDDP.write_cuts_to_file`](@ref)) from `filename` into
`model`.

Since `T` can be an arbitrary Julia type, the conversion to JSON is lossy. When
reading, `read_cuts_from_file` only supports `T=Int`, `T=NTuple{N, Int}`, and
`T=Symbol`. If you have manually created a policy graph with a different node
type `T`, provide a function `node_name_parser` with the signature

## Keyword arguments

 - `node_name_parser(T, name::String)::T where {T}` that returns the name of each
    node given the string name `name`.
    If `node_name_parser` returns `nothing`, those cuts are skipped.

 - `cut_selection::Bool` run or not the cut selection algorithm when adding the
    cuts to the model.

See also [`SDDP.write_cuts_to_file`](@ref).
"""
function read_cuts_from_file(
    model::PolicyGraph{T},
    filename::String;
    node_name_parser::Function = _node_name_parser,
    cut_selection::Bool = true,
) where {T}
    cuts = JSON.parsefile(filename; dicttype = Dict{String,Any})
    for node_cuts in cuts
        node_name = node_name_parser(T, node_cuts["node"])::Union{Nothing,T}
        if node_name === nothing
            continue  # Skip reading these cuts
        end
        node = model[node_name]
        bf = node.bellman_function
        # Loop through and add the single-cuts.
        for json_cut in node_cuts["single_cuts"]
            has_state = haskey(json_cut, "state")
            state = if has_state
                Dict(Symbol(k) => v for (k, v) in json_cut["state"])
            else
                Dict(Symbol(k) => 0.0 for k in keys(json_cut["coefficients"]))
            end
            _add_cut(
                bf.global_theta,
                json_cut["intercept"],
                Dict(Symbol(k) => v for (k, v) in json_cut["coefficients"]),
                state,
                nothing,
                nothing;
                cut_selection = (cut_selection && has_state),
            )
        end
        # Loop through and add the multi-cuts. There are two parts:
        #  (i) the cuts w.r.t. the state variable x
        # (ii) the cuts that define the risk set
        # There is one additional complication: if these cuts are being read
        # into a new model, the local theta variables may not exist yet.
        if length(node_cuts["risk_set_cuts"]) > 0
            _add_locals_if_necessary(
                node,
                bf,
                length(first(node_cuts["risk_set_cuts"])),
            )
        end
        for json_cut in node_cuts["multi_cuts"]
            has_state = haskey(json_cut, "state")
            state = if has_state
                Dict(Symbol(k) => v for (k, v) in json_cut["state"])
            else
                Dict(Symbol(k) => 0.0 for k in keys(json_cut["coefficients"]))
            end
            _add_cut(
                bf.local_thetas[json_cut["realization"]],
                json_cut["intercept"],
                Dict(Symbol(k) => v for (k, v) in json_cut["coefficients"]),
                state,
                nothing,
                nothing;
                cut_selection = (cut_selection && has_state),
            )
        end
        # Here is part (ii): adding the constraints that define the risk-set
        # representation of the risk measure.
        for json_cut in node_cuts["risk_set_cuts"]
            expr = @expression(
                node.subproblem,
                bf.global_theta.theta - sum(
                    p * V.theta for (p, V) in zip(json_cut, bf.local_thetas)
                )
            )
            if JuMP.objective_sense(node.subproblem) == MOI.MIN_SENSE
                @constraint(node.subproblem, expr >= 0)
            else
                @constraint(node.subproblem, expr <= 0)
            end
        end
    end
    return
end

"""
    add_all_cuts(model::PolicyGraph)

Add all cuts that may have been deleted back into the model.

## Explanation

During the solve, SDDP.jl may decide to remove cuts for a variety of reasons.

These can include cuts that define the optimal value function, particularly
around the extremes of the state-space (e.g., reservoirs empty).

This function ensures that all cuts discovered are added back into the model.

You should call this after [`train`](@ref) and before [`simulate`](@ref).
"""
function add_all_cuts(model::PolicyGraph)
    for node in values(model.nodes)
        global_theta = node.bellman_function.global_theta
        for cut in global_theta.cuts
            if cut.constraint_ref === nothing
                _add_cut_constraint_to_model(global_theta, cut)
            end
        end
        for approximation in node.bellman_function.local_thetas
            for cut in approximation.cuts
                if cut.constraint_ref === nothing
                    _add_cut_constraint_to_model(approximation, cut)
                end
            end
        end
    end
    return
end
