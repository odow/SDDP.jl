# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

module TestBellmanFunctions

using SDDP
using Test
import HiGHS
import Random

function runtests()
    for name in names(@__MODULE__; all = true)
        if startswith("$(name)", "test_")
            @testset "$(name)" begin
                getfield(@__MODULE__, name)()
            end
        end
    end
    return
end

function _create_model(graph)
    return SDDP.PolicyGraph(
        graph;
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do subproblem, _
        @variable(
            subproblem,
            5.0 <= reservoir <= 15.0,
            SDDP.State,
            initial_value = 10.0
        )
        @variables(subproblem, begin
            thermal_generation >= 0
            hydro_generation >= 0
            spill >= 0
            inflow
            demand
        end)
        @constraints(
            subproblem,
            begin
                reservoir.out ==
                reservoir.in - hydro_generation - spill + inflow
                hydro_generation + thermal_generation == demand
            end
        )
        @stageobjective(subproblem, 10 * spill + thermal_generation)
        SDDP.parameterize(
            subproblem,
            [
                (inflow = 0.0, demand = 7.5),
                (inflow = 5.0, demand = 5),
                (inflow = 10.0, demand = 2.5),
            ],
        ) do ω
            JuMP.fix(inflow, ω.inflow)
            JuMP.fix(demand, ω.demand)
            return
        end
    end
end

function test_Read_write_cuts_to_file()
    graphs = [
        (
            "Symbol",
            SDDP.Graph(
                :root_node,
                [:week],
                [(:root_node => :week, 1.0), (:week => :week, 0.9)],
            ),
        ),
        ("Int", SDDP.Graph(0, [1], [(0 => 1, 1.0), (1 => 1, 0.9)])),
        (
            "NTuple",
            SDDP.Graph(
                (0, 1),
                [(1, 1)],
                [((0, 1) => (1, 1), 1.0), ((1, 1) => (1, 1), 0.9)],
            ),
        ),
    ]
    for (T, graph) in graphs
        model = _create_model(graph)
        @test SDDP.calculate_bound(model) ≈ 9.17 atol = 0.1
        SDDP.train(model; iteration_limit = 50, print_level = 0)
        @test SDDP.calculate_bound(model) ≈ 119.167 atol = 0.1
        SDDP.write_cuts_to_file(model, "$(T).cuts.json")
        model_2 = _create_model(graph)
        @test SDDP.calculate_bound(model_2) ≈ 9.17 atol = 0.1
        SDDP.read_cuts_from_file(model_2, "$(T).cuts.json")
        @test SDDP.calculate_bound(model_2) ≈ 119.167 atol = 0.1
        rm("$(T).cuts.json")
    end
    return
end

function test_read_write_cuts_to_file_String()
    graph = SDDP.Graph(
        "root_node",
        ["week"],
        [("root_node" => "week", 1.0), ("week" => "week", 0.9)],
    )
    model = _create_model(graph)
    @test SDDP.calculate_bound(model) ≈ 9.17 atol = 0.1
    SDDP.train(model; iteration_limit = 50, cut_type = SDDP.MULTI_CUT)
    @test SDDP.calculate_bound(model) ≈ 119.167 atol = 0.1
    SDDP.write_cuts_to_file(model, "model.cuts.json")
    model_2 = _create_model(graph)
    @test SDDP.calculate_bound(model_2) ≈ 9.17 atol = 0.1
    @test_throws Exception SDDP.read_cuts_from_file(model_2, "model.cuts.json")
    SDDP.read_cuts_from_file(
        model_2,
        "model.cuts.json";
        node_name_parser = (::Type{String}, x::String) -> x,
    )
    @test SDDP.calculate_bound(model_2) ≈ 119.167 atol = 0.1
    rm("model.cuts.json")
    return
end

function test_read_write_cuts_to_file_ValueFunction()
    graph = SDDP.Graph(
        "root_node",
        ["week"],
        [("root_node" => "week", 1.0), ("week" => "week", 0.9)],
    )
    model = _create_model(graph)
    SDDP.train(model; iteration_limit = 50, print_level = 0)
    @test SDDP.calculate_bound(model) ≈ 119.167 atol = 0.1
    V = SDDP.ValueFunction(model; node = "week")
    value_f = SDDP.evaluate(V; reservoir = 10)
    SDDP.write_cuts_to_file(model, "model.cuts.json")
    model_2 = _create_model(graph)
    @test SDDP.calculate_bound(model_2) ≈ 9.17 atol = 0.1
    SDDP.read_cuts_from_file(
        model_2,
        "model.cuts.json";
        node_name_parser = (::Type{String}, x::String) -> x,
    )
    V2 = SDDP.ValueFunction(model_2; node = "week")
    @test value_f == SDDP.evaluate(V2; reservoir = 10)
    rm("model.cuts.json")
    return
end

function test_read_read_cuts_from_file_nothing()
    graph = SDDP.Graph(
        "root_node",
        ["week"],
        [("root_node" => "week", 1.0), ("week" => "week", 0.9)],
    )
    model = _create_model(graph)
    SDDP.train(model; iteration_limit = 50, print_level = 0)
    @test SDDP.calculate_bound(model) ≈ 119.167 atol = 0.1
    V = SDDP.ValueFunction(model; node = "week")
    value_f = SDDP.evaluate(V; reservoir = 10)
    SDDP.write_cuts_to_file(
        model,
        "model.cuts.json";
        node_name_parser = s -> "myname_$s",
    )
    model_2 = _create_model(graph)
    @test SDDP.calculate_bound(model_2) ≈ 9.17 atol = 0.1
    function parser(::Type{String}, x::String)
        @test startswith(x, "myname_")
        return replace(x, "myname_" => "")
    end
    SDDP.read_cuts_from_file(
        model_2,
        "model.cuts.json";
        node_name_parser = parser,
    )
    N = num_constraints(
        model_2["week"].subproblem;
        count_variable_in_set_constraints = true,
    )
    SDDP.read_cuts_from_file(
        model_2,
        "model.cuts.json";
        node_name_parser = (::Any, s) -> nothing,
    )
    N2 = num_constraints(
        model_2["week"].subproblem;
        count_variable_in_set_constraints = true,
    )
    @test N == N2
    rm("model.cuts.json")
    return
end

function test_add_all_cuts_SINGLE_CUT()
    model = SDDP.LinearPolicyGraph(;
        stages = 3,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        @variable(sp, 5 <= x <= 15, SDDP.State, initial_value = 10)
        @variable(sp, g >= 0)
        @variable(sp, h >= 0)
        @variable(sp, u >= 0)
        @constraint(sp, inflow, x.out == x.in - h - u)
        @constraint(sp, demand, h + g == 0)
        @stageobjective(sp, 10 * u + g)
        SDDP.parameterize(sp, [(0, 7.5), (5, 5.0), (10, 2.5)]) do ω
            set_normalized_rhs(inflow, ω[1])
            set_normalized_rhs(demand, ω[2])
            return
        end
    end
    SDDP.train(model; iteration_limit = 10)
    for (t, node) in model.nodes
        @test num_constraints(
            node.subproblem,
            AffExpr,
            MOI.GreaterThan{Float64},
        ) < 10
    end
    SDDP.add_all_cuts(model)
    n_iter = length(model.most_recent_training_results.log)
    for (t, node) in model.nodes
        n = num_constraints(node.subproblem, AffExpr, MOI.GreaterThan{Float64})
        @test t == 3 || n == n_iter
    end
    return
end

function test_add_all_cuts_MULTI_CUT()
    model = SDDP.LinearPolicyGraph(;
        stages = 3,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        @variable(sp, 5 <= x <= 15, SDDP.State, initial_value = 10)
        @variable(sp, g >= 0)
        @variable(sp, h >= 0)
        @variable(sp, u >= 0)
        @constraint(sp, inflow, x.out == x.in - h - u)
        @constraint(sp, demand, h + g == 0)
        @stageobjective(sp, 10 * u + g)
        SDDP.parameterize(sp, [(0, 7.5), (5, 5.0), (10, 2.5)]) do ω
            set_normalized_rhs(inflow, ω[1])
            set_normalized_rhs(demand, ω[2])
            return
        end
    end
    SDDP.train(model; iteration_limit = 10, cut_type = SDDP.MULTI_CUT)
    for (t, node) in model.nodes
        @test num_constraints(
            node.subproblem,
            AffExpr,
            MOI.GreaterThan{Float64},
        ) < 31
    end
    SDDP.add_all_cuts(model)
    n_iter = length(model.most_recent_training_results.log)
    for (t, node) in model.nodes
        n = num_constraints(node.subproblem, AffExpr, MOI.GreaterThan{Float64})
        @test t == 3 || n == (3 * n_iter + 1)
    end
    return
end

function test_belief_state_cut_selection()
    demand_values = [1.0, 2.0]
    demand_prob = Dict(:Ah => [0.2, 0.8], :Bh => [0.8, 0.2])
    graph = SDDP.Graph(
        :root_node,
        [:Ad, :Ah, :Bd, :Bh],
        [
            (:root_node => :Ad, 0.5),
            (:root_node => :Bd, 0.5),
            (:Ad => :Ah, 1.0),
            (:Bd => :Bh, 1.0),
        ],
    )
    SDDP.add_ambiguity_set(graph, [:Ad, :Bd], 1e2)
    SDDP.add_ambiguity_set(graph, [:Ah, :Bh], 1e2)
    model = SDDP.PolicyGraph(
        graph;
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do subproblem, node
        @variables(
            subproblem,
            begin
                0 <= inventory <= 2, (SDDP.State, initial_value = 0.0)
                buy >= 0
                demand
            end
        )
        @constraint(subproblem, demand == inventory.in - inventory.out + buy)
        if node == :Ad || node == :Bd || node == :D
            JuMP.fix(demand, 0)
            @stageobjective(subproblem, buy)
        else
            SDDP.parameterize(subproblem, demand_values, demand_prob[node]) do ω
                JuMP.fix(demand, ω)
                return
            end
            @stageobjective(subproblem, 2 * buy + inventory.out)
        end
    end
    SDDP.train(
        model;
        iteration_limit = 20,
        cut_deletion_minimum = 30,
        print_level = 0,
    )
    n_cuts = count(model[:Ad].bellman_function.global_theta.cuts) do cut
        return cut.constraint_ref !== nothing
    end
    @test n_cuts == length(model.most_recent_training_results.log)
    SDDP.train(
        model;
        iteration_limit = 1,
        add_to_existing_cuts = true,
        print_level = 0,
    )
    n_cuts_2 = count(model[:Ad].bellman_function.global_theta.cuts) do cut
        return cut.constraint_ref !== nothing
    end
    @test n_cuts_2 < n_cuts
    return
end

function test_biobjective_cut_selection()
    model = SDDP.LinearPolicyGraph(;
        stages = 3,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do subproblem, _
        @variable(subproblem, 0 <= v <= 200, SDDP.State, initial_value = 50)
        @variables(subproblem, begin
            0 <= g[i = 1:2] <= 100
            0 <= u <= 150
            s >= 0
            shortage_cost >= 0
        end)
        @expressions(subproblem, begin
            objective_1, g[1] + 10 * g[2]
            objective_2, shortage_cost
        end)
        @constraints(subproblem, begin
                inflow_constraint, v.out == v.in - u - s
                g[1] + g[2] + u == 150
                shortage_cost >= 40 - v.out
                shortage_cost >= 60 - 2 * v.out
                shortage_cost >= 80 - 4 * v.out
            end)
        ## You must call this for a biobjective problem!
        SDDP.initialize_biobjective_subproblem(subproblem)
        SDDP.parameterize(subproblem, 0.0:5:50.0) do ω
            JuMP.set_normalized_rhs(inflow_constraint, ω)
            ## You must call `set_biobjective_functions` from within
            ## `SDDP.parameterize`.
            SDDP.set_biobjective_functions(subproblem, objective_1, objective_2)
            return
        end
    end
    ret = SDDP.train_biobjective(
        model;
        solution_limit = 10,
        iteration_limit = 10,
        print_level = 0,
    )
    @test ret isa Dict{Float64,Float64}
    n_cuts = count(model[1].bellman_function.global_theta.cuts) do cut
        return cut.constraint_ref !== nothing
    end
    @test n_cuts < 100
    ret = SDDP.train_biobjective(
        model;
        solution_limit = 10,
        iteration_limit = 10,
        print_level = 0,
        include_timing = true,
    )
    @test ret isa Dict{Float64,Tuple{Float64,Float64}}
    return
end

function test_cut_selection_flags()
    graph = SDDP.Graph(
        :root_node,
        [:week],
        [(:root_node => :week, 1.0), (:week => :week, 0.9)],
    )
    model = _create_model(graph)
    @test SDDP.calculate_bound(model) ≈ 9.17 atol = 0.1
    SDDP.train(model; iteration_limit = 50, cut_type = SDDP.MULTI_CUT)
    @test SDDP.calculate_bound(model) ≈ 119.167 atol = 0.1
    SDDP.write_cuts_to_file(
        model,
        "model.cuts.json";
        write_only_selected_cuts = true,
    )
    model_2 = _create_model(graph)
    @test SDDP.calculate_bound(model_2) ≈ 9.17 atol = 0.1
    SDDP.read_cuts_from_file(model_2, "model.cuts.json"; cut_selection = false)
    @test SDDP.calculate_bound(model_2) ≈ 119.167 atol = 0.1
    rm("model.cuts.json")
    return
end

function test_issue_892()
    graph = SDDP.Graph(
        :root_node,
        [:Ad, :Ah, :Bd, :Bh],
        [
            (:root_node => :Ad, 0.5),
            (:root_node => :Bd, 0.5),
            (:Ad => :Ah, 1.0),
            (:Ah => :Ad, 0.9),
            (:Bd => :Bh, 1.0),
            (:Bh => :Bd, 0.9),
        ],
    )
    SDDP.add_ambiguity_set(graph, [:Ad, :Bd], 1e2)
    SDDP.add_ambiguity_set(graph, [:Ah, :Bh], 1e2)
    model = SDDP.PolicyGraph(
        graph;
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, node
        @variable(sp, 0 <= x <= 2, SDDP.State, initial_value = 0.0)
        @variable(sp, u >= 0)
        @variable(sp, w == 0)
        @constraint(sp, w == x.in - x.out + u)
        if node == :Ad || node == :Bd
            @stageobjective(sp, u)
        else
            P = Dict(:Ah => [0.2, 0.8], :Bh => [0.8, 0.2])
            SDDP.parameterize(ω -> fix(w, ω), sp, 1:2, P[node])
            @stageobjective(sp, 2 * u + x.out)
        end
    end
    SDDP.train(model; iteration_limit = 200, print_level = 0)
    simulations = SDDP.simulate(
        model,
        100;
        sampling_scheme = SDDP.InSampleMonteCarlo(;
            max_depth = 50,
            terminate_on_dummy_leaf = false,
        ),
    )
    function calculate_objective(sim)
        ρ(t) = 0.9^div(t - 1, 2)
        return sum(ρ(t) * s[:stage_objective] for (t, s) in enumerate(sim))
    end
    objectives = calculate_objective.(simulations)
    @test minimum(objectives) < 12
    @test SDDP.calculate_bound(model) < 19
    return
end

# A reference implementation of Level-1 cut selection, written with
# dictionaries, against which `SDDP._cut_selection_update` is checked.
mutable struct _ReferenceCutSelection
    cuts::Vector{Tuple{Float64,Dict{Symbol,Float64}}}
    states::Vector{Dict{Symbol,Float64}}
    count::Vector{Int}
    in_model::Vector{Bool}
    dominating::Vector{Int}
    best::Vector{Float64}
end

function _reference_height(cut, state)
    height = cut[1]
    for (key, value) in cut[2]
        height += value * state[key]
    end
    return height
end

function _reference_add_cut(r::_ReferenceCutSelection, θ, π, x, minimum)
    for (key, value) in x
        θ -= π[key] * value
    end
    cut = (θ, π)
    c = length(r.cuts) + 1
    push!(r.count, 1)
    push!(r.in_model, true)
    best = _reference_height(cut, x)
    for (j, state) in enumerate(r.states)
        height = _reference_height(cut, state)
        if height >= r.best[j]
            r.count[r.dominating[j]] -= 1
            r.count[c] += 1
            r.dominating[j] = c
            r.best[j] = height
        end
    end
    push!(r.states, x)
    push!(r.best, best)
    push!(r.dominating, c)
    # Only the best cut not in the model is added back. Ties go to the later cut.
    best_i = 0
    for (i, old_cut) in enumerate(r.cuts)
        if r.in_model[i]
            continue
        end
        height = _reference_height(old_cut, x)
        if height >= r.best[end]
            best_i = i
            r.best[end] = height
        end
    end
    if best_i > 0
        r.count[r.dominating[end]] -= 1
        r.count[best_i] += 1
        r.dominating[end] = best_i
        r.in_model[best_i] = true
    end
    push!(r.cuts, cut)
    to_delete =
        [i for i in eachindex(r.cuts) if r.count[i] < 1 && r.in_model[i]]
    if length(to_delete) >= minimum
        r.in_model[to_delete] .= false
        r.count[to_delete] .= 0
    end
    return
end

function test_cut_selection_matches_reference()
    rng = Random.MersenneTwister(1234)
    for deletion_minimum in (0, 1, 5)
        model = Model()
        @variable(model, θ >= 0)
        @variable(model, x[1:3])
        @objective(model, Min, θ)
        states = Dict(Symbol("x$i") => x[i] for i in 1:3)
        V = SDDP.ConvexApproximation(
            θ,
            states,
            nothing,
            nothing,
            deletion_minimum,
        )
        r = _ReferenceCutSelection([], [], Int[], Bool[], Int[], Float64[])
        for k in 1:200
            π = Dict(key => randn(rng) for key in keys(states))
            x_k = Dict(key => 10 * rand(rng) for key in keys(states))
            θ_k = 100 * rand(rng)
            SDDP._add_cut(V, θ_k, copy(π), copy(x_k), nothing, nothing)
            _reference_add_cut(r, θ_k, copy(π), copy(x_k), deletion_minimum)
            if k == 100
                # Like `SDDP.add_all_cuts`: dominated cuts are added back, and
                # the next update deletes them again.
                for (i, cut) in enumerate(V.cuts)
                    if cut.constraint_ref === nothing
                        SDDP._add_cut_constraint_to_model(V, cut)
                        r.in_model[i] = true
                    end
                end
            end
            @test [c.constraint_ref !== nothing for c in V.cuts] == r.in_model
            @test [c.non_dominated_count for c in V.cuts] == r.count
            @test [s.best_objective for s in V.sampled_states] == r.best
            n_rows = num_constraints(model, AffExpr, MOI.GreaterThan{Float64})
            @test n_rows == count(r.in_model)
        end
        # Modifying the cuts outside cut selection rebuilds the dense storage.
        pop!(V.cuts)
        pop!(V.sampled_states)
        π = Dict(key => randn(rng) for key in keys(states))
        x_k = Dict(key => 10 * rand(rng) for key in keys(states))
        SDDP._add_cut(V, 1.0, π, x_k, nothing, nothing)
        @test length(V.cut_coefficients) == 3 * length(V.cuts)
        @test length(V.sampled_points) == 3 * length(V.sampled_states)
        @test [c.index for c in V.cuts] == 1:length(V.cuts)
    end
    return
end

function test_cut_constraint_matches_expression()
    model = Model()
    @variable(model, θ)
    @variable(model, x[1:2])
    @objective(model, Max, θ)
    states = Dict(:a => x[1], :b => x[2])
    V = SDDP.ConvexApproximation(θ, states, nothing, nothing, 1)
    SDDP._add_cut(
        V,
        5.0,
        Dict(:a => 2.0, :b => -1.0),
        Dict(:a => 1.0, :b => 1.0),
        nothing,
        nothing,
    )
    c = constraint_object(only(V.cuts).constraint_ref)
    @test isequal_canonical(c.func, θ - 2.0 * x[1] + 1.0 * x[2])
    @test c.set == MOI.LessThan(4.0)
    return
end

end  # module

TestBellmanFunctions.runtests()
