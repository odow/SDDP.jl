# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

module TestForwardPasses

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

function test_DefaultForwardPass()
    model = SDDP.LinearPolicyGraph(;
        stages = 2,
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1, 3], [0.5, 0.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    forward_trajectory = SDDP.forward_pass(
        model,
        SDDP.Options(model, Dict(:x => 1.0)),
        SDDP.DefaultForwardPass(),
    )
    simulated_value = 0.0
    for ((node_index, noise), state) in
        zip(forward_trajectory.scenario_path, forward_trajectory.sampled_states)
        @test state[:x] == noise
        simulated_value += noise
    end
    @test simulated_value == forward_trajectory.cumulative_value
    return
end

function test_RevisitingForwardPass()
    model = SDDP.LinearPolicyGraph(;
        stages = 2,
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1, 3], [0.5, 0.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    fp = SDDP.RevisitingForwardPass(2; sub_pass = SDDP.DefaultForwardPass())
    @test length(fp.archive) == 0
    for i in 1:5
        pass = SDDP.forward_pass(
            model,
            SDDP.Options(model, Dict(:x => 1.0); forward_pass = fp),
            fp,
        )
        if i <= 2
            @test length(fp.archive) == i
        elseif i == 3
            @test length(fp.archive) == 2
            @test pass.cumulative_value == fp.archive[1].cumulative_value
        elseif i == 4
            @test length(fp.archive) == 2
            @test pass.cumulative_value == fp.archive[2].cumulative_value
        elseif i == 5
            @test length(fp.archive) == 3
        end
    end
    return
end

function test_RiskAdjustedForwardPass()
    model = SDDP.LinearPolicyGraph(;
        stages = 2,
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1, 3], [0.5, 0.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    @test_throws ArgumentError SDDP.train(
        model;
        iteration_limit = 5,
        forward_pass_resampling_probability = 0.0,
    )
    @test_throws ArgumentError SDDP.train(
        model;
        iteration_limit = 5,
        forward_pass_resampling_probability = 1.0,
    )

    forward_pass = SDDP.RiskAdjustedForwardPass(;
        forward_pass = SDDP.DefaultForwardPass(),
        risk_measure = SDDP.WorstCase(),
        resampling_probability = 0.9,
    )
    SDDP.train(
        model;
        print_level = 0,
        iteration_limit = 20,
        forward_pass = forward_pass,
    )
    @test length(forward_pass.archive) < 10
    SDDP.train(
        model;
        iteration_limit = 10,
        print_level = 0,
        forward_pass_resampling_probability = 0.9,
    )
    @test SDDP.termination_status(model) == :iteration_limit
    return
end

function test_DefaultForwardPass_cyclic()
    graph = SDDP.LinearGraph(3)
    SDDP.add_edge(graph, 3 => 1, 0.9)
    model = SDDP.PolicyGraph(
        graph;
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    pass = SDDP.DefaultForwardPass()
    options = SDDP.Options(
        model,
        Dict(:x => 1.0);
        sampling_scheme = SDDP.InSampleMonteCarlo(; terminate_on_cycle = true),
        forward_pass = pass,
    )
    forward_trajectory = SDDP.forward_pass(model, options, pass)
    @test length(forward_trajectory.scenario_path) == 4
    @test length(forward_trajectory.sampled_states) == 4
    @test options.starting_states[1] == [Dict(:x => 4.5)]
    @test isempty(options.starting_states[2])
    @test isempty(options.starting_states[3])
    return
end

function test_DefaultForwardPass_cyclic_include_last_node()
    graph = SDDP.LinearGraph(3)
    SDDP.add_edge(graph, 3 => 1, 0.9)
    model = SDDP.PolicyGraph(
        graph;
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    pass = SDDP.DefaultForwardPass(; include_last_node = false)
    options = SDDP.Options(
        model,
        Dict(:x => 1.0);
        sampling_scheme = SDDP.InSampleMonteCarlo(; terminate_on_cycle = true),
        forward_pass = pass,
    )
    forward_trajectory = SDDP.forward_pass(model, options, pass)
    @test length(forward_trajectory.scenario_path) == 3
    @test length(forward_trajectory.sampled_states) == 3
    @test options.starting_states[1] == [Dict(:x => 4.5)]
    @test isempty(options.starting_states[2])
    @test isempty(options.starting_states[3])
    return
end

function test_DefaultForwardPass_acyclic_include_last_node()
    graph = SDDP.LinearGraph(3)
    model = SDDP.PolicyGraph(
        graph;
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    pass = SDDP.DefaultForwardPass(; include_last_node = false)
    options = SDDP.Options(
        model,
        Dict(:x => 1.0);
        sampling_scheme = SDDP.InSampleMonteCarlo(; terminate_on_cycle = true),
        forward_pass = pass,
    )
    forward_trajectory = SDDP.forward_pass(model, options, pass)
    @test length(forward_trajectory.scenario_path) == 3
    @test length(forward_trajectory.sampled_states) == 3
    @test isempty(options.starting_states[1])
    @test isempty(options.starting_states[2])
    @test isempty(options.starting_states[3])
    return
end

function test_RegularizedForwardPass()
    function main(capacity_cost, forward_pass, hint)
        Random.seed!(1245)
        graph = SDDP.LinearGraph(2)
        SDDP.add_edge(graph, 2 => 2, 0.95)
        model = SDDP.PolicyGraph(
            graph;
            sense = :Min,
            lower_bound = 0.0,
            optimizer = HiGHS.Optimizer,
        ) do sp, node
            @variable(sp, 0 <= x <= 400, SDDP.State, initial_value = hint)
            @variable(sp, 0 <= y, SDDP.State, initial_value = 0)
            if node == 1
                @stageobjective(sp, capacity_cost * x.out)
                @constraint(sp, y.out == y.in)
            else
                @variable(sp, 0 <= u_prod <= 200)
                @variable(sp, u_overtime >= 0)
                @stageobjective(sp, 100u_prod + 300u_overtime + 50y.out)
                @constraint(sp, x.out == x.in)
                @constraint(sp, y.out <= x.in)
                @constraint(sp, c_bal, y.out == y.in + u_prod + u_overtime)
                SDDP.parameterize(sp, [100, 300]) do ω
                    set_normalized_rhs(c_bal, -ω)
                    return
                end
            end
            return
        end
        SDDP.train(
            model;
            print_level = 0,
            forward_pass = forward_pass,
            iteration_limit = 10,
            parallel_scheme = SDDP.Serial(),
        )
        return SDDP.calculate_bound(model)
    end
    for (cost, hint) in [(0, 400), (200, 100), (400, 0)]
        fp = SDDP.RegularizedForwardPass()
        reg_bound = main(cost, fp, hint)
        bound = main(cost, SDDP.DefaultForwardPass(), hint)
        @test reg_bound >= bound - 1.0
    end
    # Test that initializing with a bad guess performs poorly
    fp = SDDP.RegularizedForwardPass()
    reg_bound = main(400, fp, 400)
    bound = main(400, SDDP.DefaultForwardPass(), 0)
    @test reg_bound < bound
    return
end

function test_ImportanceSamplingForwardPass()
    model = SDDP.LinearPolicyGraph(;
        stages = 2,
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @stageobjective(node, x.out)
        SDDP.parameterize(node, stage * [1, 3], [0.5, 0.5]) do ω
            JuMP.set_upper_bound(x.out, ω)
            return
        end
    end
    forward_trajectory = SDDP.forward_pass(
        model,
        SDDP.Options(model, Dict(:x => 1.0)),
        SDDP.ImportanceSamplingForwardPass(),
    )
    simulated_value = 0.0
    for ((node_index, noise), state) in
        zip(forward_trajectory.scenario_path, forward_trajectory.sampled_states)
        @test state[:x] == noise
        simulated_value += noise
    end
    @test simulated_value == forward_trajectory.cumulative_value
    SDDP.train(model; cut_type = SDDP.MULTI_CUT, iteration_limit = 1)
    forward_trajectory = SDDP.forward_pass(
        model,
        SDDP.Options(model, Dict(:x => 1.0)),
        SDDP.ImportanceSamplingForwardPass(),
    )
    simulated_value = 0.0
    for ((node_index, noise), state) in
        zip(forward_trajectory.scenario_path, forward_trajectory.sampled_states)
        @test state[:x] == noise
        simulated_value += noise
    end
    @test simulated_value == forward_trajectory.cumulative_value
    return
end

function test_LoggingForwardPass()
    model = SDDP.PolicyGraph(
        SDDP.UnicyclicGraph(0.5; num_nodes = 5);
        sense = :Max,
        upper_bound = 100.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 3.0)
        @variable(node, y, SDDP.State, initial_value = 3.0)
        @stageobjective(node, x.out + 2 * y.out)
        @constraint(node, x.out + y.out <= x.in + y.in)
        SDDP.parameterize(node, stage * [1, 3], [0.5, 0.5]) do ω
            set_upper_bound(x.out, ω)
            set_upper_bound(y.out, 4 - ω)
            return
        end
    end
    filename = joinpath(mktempdir(), "states.csv")
    SDDP.train(model; forward_pass = SDDP.LoggingForwardPass(; filename))
    contents = read(filename, String)
    @test occursin("iteration,index,x,y\n", contents)
    for iteration in 1:length(model.most_recent_training_results.log)
        for t in 1:5
            @test occursin("$iteration,$t,", contents)
        end
    end
    return
end

function _cycle_model(probability)
    # x.out = x.in + 1, and the stage objective is x.out.
    graph = SDDP.LinearGraph(3)
    SDDP.add_edge(graph, 3 => 1, probability)
    return SDDP.PolicyGraph(
        graph;
        sense = :Max,
        upper_bound = 1_000.0,
        optimizer = HiGHS.Optimizer,
    ) do node, stage
        @variable(node, x, SDDP.State, initial_value = 0.0)
        @constraint(node, x.out == x.in + 1)
        @stageobjective(node, x.out)
    end
end

function test_CycleForwardPass_resumes_after_cycle()
    model = _cycle_model(1.0)
    pass = SDDP.CycleForwardPass()
    options = SDDP.Options(model, Dict(:x => 0.0); forward_pass = pass)
    for k in 0:2
        ret = SDDP.forward_pass(model, options, pass)
        # Each call stops before re-visiting node 1, and the next call resumes
        # with the state where the previous one stopped.
        @test [node for (node, _) in ret.scenario_path] == [1, 2, 3]
        @test [s[:x] for s in ret.sampled_states] == 3k .+ [1.0, 2.0, 3.0]
        @test isnan(ret.cumulative_value)
        @test length(pass.trajectories) == 1
    end
    return
end

function test_CycleForwardPass_max_depth()
    model = _cycle_model(1.0)
    pass = SDDP.CycleForwardPass(; max_depth = 2)
    options = SDDP.Options(model, Dict(:x => 0.0); forward_pass = pass)
    ret = SDDP.forward_pass(model, options, pass)
    @test [node for (node, _) in ret.scenario_path] == [1, 2]
    ret = SDDP.forward_pass(model, options, pass)
    @test [node for (node, _) in ret.scenario_path] == [3, 1]
    @test [s[:x] for s in ret.sampled_states] == [3.0, 4.0]
    ret = SDDP.forward_pass(model, options, pass)
    @test [node for (node, _) in ret.scenario_path] == [2, 3]
    return
end

function test_CycleForwardPass_acyclic()
    model = _cycle_model(0.0)
    pass = SDDP.CycleForwardPass()
    options = SDDP.Options(model, Dict(:x => 0.0); forward_pass = pass)
    for _ in 1:2
        # The trajectory terminates at node 3, so every call starts at the
        # root with the initial state.
        ret = SDDP.forward_pass(model, options, pass)
        @test [node for (node, _) in ret.scenario_path] == [1, 2, 3]
        @test [s[:x] for s in ret.sampled_states] == [1.0, 2.0, 3.0]
        @test ret.cumulative_value == 6.0
        @test isempty(pass.trajectories)
    end
    return
end

function test_CycleForwardPass_trajectory_cost()
    Random.seed!(1234)
    model = _cycle_model(0.5)
    pass = SDDP.CycleForwardPass()
    options = SDDP.Options(model, Dict(:x => 0.0); forward_pass = pass)
    n_terminated = 0
    total = 0.0
    for _ in 1:100
        ret = SDDP.forward_pass(model, options, pass)
        # The trajectory continues across calls, so the stage objective
        # (x.out) of the whole trajectory is the sum over all calls since the
        # last termination.
        total += sum(s[:x] for s in ret.sampled_states)
        if !isnan(ret.cumulative_value)
            @test ret.cumulative_value == total
            total = 0.0
            n_terminated += 1
        end
    end
    @test n_terminated > 10
    return
end

function test_CycleForwardPass_train()
    Ω = [
        (inflow = 0.0, demand = 7.5),
        (inflow = 5.0, demand = 5),
        (inflow = 10.0, demand = 2.5),
    ]
    graph = SDDP.Graph(
        :root_node,
        [:week],
        [(:root_node => :week, 1.0), (:week => :week, 0.9)],
    )
    model = SDDP.PolicyGraph(
        graph;
        lower_bound = 0,
        optimizer = HiGHS.Optimizer,
    ) do sp, node
        @variable(sp, 5.0 <= reservoir <= 15.0, SDDP.State, initial_value = 10)
        @variables(sp, begin
            thermal_generation >= 0
            hydro_generation >= 0
            spill >= 0
            inflow
            demand
        end)
        @constraints(
            sp,
            begin
                reservoir.out == reservoir.in - hydro_generation - spill + inflow
                hydro_generation + thermal_generation == demand
            end
        )
        @stageobjective(sp, 10 * spill + thermal_generation)
        SDDP.parameterize(sp, Ω) do ω
            JuMP.fix(inflow, ω.inflow)
            JuMP.fix(demand, ω.demand)
            return
        end
    end
    Random.seed!(1234)
    SDDP.train(
        model;
        forward_pass = SDDP.CycleForwardPass(),
        iteration_limit = 1_000,
        print_level = 0,
    )
    # The optimal value is from docs/src/examples/infinite_horizon_hydro_thermal.jl
    @test isapprox(SDDP.calculate_bound(model), 119.167; atol = 0.1)
    log = model.most_recent_training_results.log
    # A one-node cycle means one stage per iteration. On average, 1 in 10
    # iterations ends a trajectory and reports a simulation value.
    @test 50 < count(l -> !isnan(l.simulation_value), log) < 200
    return
end

end  # module

TestForwardPasses.runtests()
