# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

module TestGlobalCVaR

module TestNativeGlobalCVaR
using Test, SDDP, HiGHS
const J = SDDP.JuMP

function benchmark(recombine)
    g=SDDP.Graph(:virtual)
    ids=recombine ? (:root, :A, :B, :M, :terminal) : (:root, :A, :B, :TA, :TB)
    for id in ids
        SDDP.add_node(g, id)
    end
    SDDP.add_edge(g, :virtual=>:root, 1.0)
    SDDP.add_edge(g, :root=>:A, 0.6)
    SDDP.add_edge(g, :root=>:B, 0.4)
    if recombine
        SDDP.add_edge(g, :A=>:M, 1.0)
        SDDP.add_edge(g, :B=>:M, 1.0)
        SDDP.add_edge(g, :M=>:terminal, 1.0)
    else
        SDDP.add_edge(g, :A=>:TA, 1.0)
        SDDP.add_edge(g, :B=>:TB, 1.0)
    end
    return SDDP.PolicyGraph(
        g;
        sense = :Min,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, id
        J.@variable(sp, 0<=stock<=15, SDDP.State, initial_value = 0.0)
        # A second physical state to verify vector cut coefficients.
        J.@variable(sp, 0<=account<=1, SDDP.State, initial_value = 0.0)
        J.@constraint(sp, account.out==account.in)
        if id==:root
            J.@constraint(sp, stock.out <= (recombine ? 8.0 : 10.0))
            SDDP.@stageobjective(sp, 0.25*stock.out)
        elseif id in (:A, :B, :M)
            cost=id==:M ? 0.2 :
                 id==:A ? (recombine ? 0.1 : 0.15) : (recombine ? 0.4 : 0.45)
            ymax=id==:M ? 2.0 : recombine ? 3.0 : 5.0
            J.@variable(sp, 0<=buy<=ymax)
            J.@constraint(sp, stock.out==stock.in+buy)
            SDDP.@stageobjective(sp, cost*buy)
        else
            J.@constraint(sp, stock.out==stock.in)
            J.@variable(sp, loss>=0)
            J.@variable(sp, target)
            J.@constraint(sp, loss>=stock.in-target)
            J.@constraint(sp, loss>=target-stock.in)
            outcomes=id==:TA ? [(0.0, 0.0), (3.0, 2.0)] :
                     id==:TB ? [(8.0, 1.0), (10.0, 3.0)] :
                     [(2.0, 0.0), (8.0, 1.0)]
            probs=recombine ? [0.3, 0.7] : [0.25, 0.75]
            SDDP.parameterize(sp, outcomes, probs) do w
                J.fix(target, w[1]; force = true)
                SDDP.@stageobjective(sp, loss+w[2])
            end
        end
    end
end

# Independent extensive-form CVaR LP; only used for verification.
function reference(beta, recombine)
    p=recombine ? [0.18, 0.42, 0.12, 0.28] : [0.15, 0.45, 0.10, 0.30]
    target=recombine ? [2.0, 8.0, 2.0, 8.0] : [0.0, 3.0, 8.0, 10.0]
    offset=recombine ? [0.0, 1.0, 0.0, 1.0] : [0.0, 2.0, 1.0, 3.0]
    cy=recombine ? [0.1, 0.4] : [0.15, 0.45]
    m=J.Model(HiGHS.Optimizer)
    J.set_silent(m)
    J.@variable(m, 0<=x<=(recombine ? 8.0 : 10.0))
    J.@variable(m, 0<=y[1:2]<=(recombine ? 3.0 : 5.0))
    J.@variable(m, 0<=z[1:2]<=(recombine ? 2.0 : 0.0))
    J.@variable(m, loss[1:4]>=0)
    J.@variable(m, excess[1:4]>=0)
    J.@variable(m, a)
    for i in 1:4
        j=i<=2 ? 1 : 2
        J.@constraint(m, loss[i]>=x+y[j]+z[j]-target[i])
        J.@constraint(m, loss[i]>=target[i]-x-y[j]-z[j])
        J.@constraint(
            m,
            excess[i]>=0.25*x+cy[j]*y[j]+0.2*z[j]+loss[i]+offset[i]-a
        )
    end
    J.@objective(m, Min, a+sum(p[i]*excess[i]/beta for i in 1:4))
    J.optimize!(m)
    @test J.termination_status(m)==J.MOI.OPTIMAL
    return J.objective_value(m)
end

# Two actual physical state dimensions, not merely a dummy state.
# At stage 1 choose a,b>=0, a+b<=4 at cost a+b.
# Stage 2 has two demands with probabilities 0.75 and 0.25 (4,0) and (0,4)
# with a shortage penalty 3. Expected-cost optimum = 7;
# worst-tail optimum = 10 (a=b=2, total first-stage cost 4).
function two_state_model()
    return SDDP.LinearPolicyGraph(;
        stages = 2,
        sense = :Min,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        J.@variable(sp, 0<=a<=4, SDDP.State, initial_value = 0.0)
        J.@variable(sp, 0<=b<=4, SDDP.State, initial_value = 0.0)
        if t==1
            J.@constraint(sp, a.out+b.out<=4)
            SDDP.@stageobjective(sp, a.out+b.out)
        else
            J.@constraint(sp, a.out==a.in)
            J.@constraint(sp, b.out==b.in)
            J.@variable(sp, short[1:2]>=0)
            J.@variable(sp, dem[1:2])
            J.@constraint(sp, short[1]>=dem[1]-a.in)
            J.@constraint(sp, short[2]>=dem[2]-b.in)
            SDDP.parameterize(sp, [(4.0, 0.0), (0.0, 4.0)], [0.75, 0.25]) do d
                J.fix(dem[1], d[1]; force = true)
                return J.fix(dem[2], d[2]; force = true)
            end
            SDDP.@stageobjective(sp, 3*sum(short))
        end
    end
end

@testset "Native global CVaR saddle cuts" begin
    for recombine in (false, true), beta in (1.0, 0.5, 0.25)
        pg=benchmark(recombine)
        ref=reference(beta, recombine)
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:stock=>(0.0, 15.0), :account=>(0.0, 1.0)),
            state_lipschitz = Dict(:stock=>1/beta, :account=>0.0),
            cost_lipschitz = 25.0,
            iteration_limit = 500,
            tolerance = 1e-6,
            print_level = 0,
        )
        println(
            "recombining=$recombine beta=$beta iterations=$(length(r.trace)) bounds=[$(r.lower_bound),$(r.upper_bound)] reference=$ref converged=$(r.converged)",
        )
        @test r.converged
        @test all(t.lower<=ref+1e-5 && t.upper>=ref-1e-5 for t in r.trace)
        @test isapprox(r.lower_bound, ref; atol = 1e-5)
        @test isapprox(r.upper_bound, ref; atol = 1e-5)
        @test all(
            r.trace[i+1].lower>=r.trace[i].lower-1e-6 &&
                r.trace[i+1].upper<=r.trace[i].upper+1e-6 for
            i in 1:(length(r.trace)-1)
        )
        if recombine
            @test count(k->k!==nothing && k[1]==:M, keys(r.store.cuts))==1
        end
    end
    for (beta, ref) in ((1.0, 7.0), (0.25, 10.0))
        pg=two_state_model()
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:a=>(0.0, 4.0), :b=>(0.0, 4.0)),
            state_lipschitz = Dict(:a=>3/beta, :b=>3/beta),
            cost_lipschitz = 16.0,
            iteration_limit = 500,
            tolerance = 1e-6,
            print_level = 0,
        )
        println(
            "coupled two-state beta=$beta bounds=[$(r.lower_bound),$(r.upper_bound)] reference=$ref converged=$(r.converged)",
        )
        @test r.converged
        @test all(t.lower<=ref+1e-5 && t.upper>=ref-1e-5 for t in r.trace)
        @test isapprox(r.lower_bound, ref; atol = 1e-5)
        @test isapprox(r.upper_bound, ref; atol = 1e-5)
    end
    # Ordinary SDDP remains usable.
    pg=benchmark(false)
    SDDP.train(pg; iteration_limit = 100, print_level = 0)
    @test isapprox(SDDP.calculate_bound(pg), reference(1.0, false); atol = 1e-5)
end
end

module TestGlobalCVaRPolicy
using Test, SDDP, HiGHS, Random
using ..TestNativeGlobalCVaR: benchmark, reference, two_state_model

@testset "Saddle-cut policy recovery" begin
    for recombine in (false, true), beta in (1.0, 0.5, 0.25)
        pg=benchmark(recombine)
        ref=reference(beta, recombine)
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:stock=>(0.0, 15.0), :account=>(0.0, 1.0)),
            state_lipschitz = Dict(:stock=>1/beta, :account=>0.0),
            cost_lipschitz = 25.0,
            iteration_limit = 500,
            tolerance = 1e-6,
            print_level = 0,
        )
        policy=SDDP.recover_global_cvar_policy(pg)
        ev=SDDP.evaluate_global_cvar_policy(policy)
        println(
            "recombining=$recombine beta=$beta LB=$(r.lower_bound) threshold=$(policy.threshold) policy CVaR=$(ev.cvar) fixed=$(ev.fixed_threshold_value) exact=$ref paths=$(ev.paths)",
        )
        @test r.converged
        @test isapprox(policy.surrogate_value, r.upper_bound; atol = 1e-6)
        @test isapprox(ev.cvar, ref; atol = 1e-5)
        @test isapprox(ev.fixed_threshold_value, ref; atol = 1e-5)
        @test ev.paths==4
        paths=SDDP.simulate_global_cvar(policy, 30; rng = MersenneTwister(44))
        @test all(length(path)==(recombine ? 4 : 3) for path in paths)
        @test all(
            any(
                c->isapprox(
                    c,
                    sum(s[:stage_objective] for s in path);
                    atol = 1e-6,
                ),
                ev.costs,
            ) for path in paths
        )
        @test all(
            isapprox(
                path[end][:residual_out],
                policy.threshold-sum(s[:stage_objective] for s in path);
                atol = 1e-6,
            ) for path in paths
        )
        @test all(
            path[t][:stock].in≈path[t-1][:stock].out for path in paths for
            t in 2:length(path)
        )
        @test all(!haskey(s, :q) for path in paths for s in path)
    end
    for (beta, ref) in ((1.0, 7.0), (0.25, 10.0))
        pg=two_state_model()
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:a=>(0.0, 4.0), :b=>(0.0, 4.0)),
            state_lipschitz = Dict(:a=>3/beta, :b=>3/beta),
            cost_lipschitz = 16.0,
            iteration_limit = 500,
            tolerance = 1e-6,
            print_level = 0,
        )
        policy=SDDP.recover_global_cvar_policy(pg)
        ev=SDDP.evaluate_global_cvar_policy(policy)
        println(
            "two-state beta=$beta threshold=$(policy.threshold) policy CVaR=$(ev.cvar) exact=$ref",
        )
        @test isapprox(ev.cvar, ref; atol = 1e-5)
        @test isapprox(ev.fixed_threshold_value, ref; atol = 1e-5)
    end
    # Incomplete training: evaluation is a feasible policy upper bound,
    # not a claim that the saddle upper envelope certifies the policy.
    pg=benchmark(true)
    r=SDDP.train_global_cvar(
        pg;
        beta = 0.25,
        optimizer = HiGHS.Optimizer,
        state_bounds = Dict(:stock=>(0.0, 15.0), :account=>(0.0, 1.0)),
        state_lipschitz = Dict(:stock=>4.0, :account=>0.0),
        cost_lipschitz = 25.0,
        iteration_limit = 1,
        tolerance = 1e-6,
        print_level = 0,
    )
    policy=SDDP.recover_global_cvar_policy(pg)
    ev=SDDP.evaluate_global_cvar_policy(policy)
    ref=reference(0.25, true)
    @test !r.converged
    @test r.lower_bound<=ref+1e-6<=ev.cvar+2e-6
    @test ev.fixed_threshold_value>=ev.cvar-1e-6
    @test ev.policy_gap>=0
    println(
        "Early stop: bounds=[$(r.lower_bound),$(r.upper_bound)] feasible policy CVaR=$(ev.cvar) exact=$ref",
    )
    @test_throws ErrorException SDDP.evaluate_global_cvar_policy(
        policy;
        max_paths = 1,
    )
    # Large reproducible sample; compare against the exact policy distribution.
    paths=SDDP.simulate_global_cvar(policy, 5000; rng = MersenneTwister(512))
    stats=SDDP.global_cvar_statistics(policy, paths)
    @test stats.replications==5000
    @test abs(stats.mean-ev.mean)<0.2
    @test abs(stats.cvar-ev.cvar)<0.2
    @test abs(stats.fixed_threshold_value-ev.fixed_threshold_value)<0.4
    # Fractional tail atom and signed costs.
    wc=SDDP.GlobalCVaRPolicy.weighted_cvar
    @test isapprox(
        wc([-3.0, 2.0, 10.0], [0.5, 0.3, 0.2], 0.25),
        8.4;
        atol = 1e-12,
    )
    @test isapprox(
        wc([-3.0, 2.0, 10.0], [0.5, 0.3, 0.2], 1.0),
        1.1;
        atol = 1e-12,
    )
end
end

module TestGlobalCVaRLipschitz
using Test, SDDP, HiGHS
using ..TestNativeGlobalCVaR: benchmark, reference, two_state_model
const B=SDDP.GlobalCVaRBaucke
const J=SDDP.JuMP

@testset "Automatic global CVaR Lipschitz bounds" begin
    for recombine in (false, true), beta in (1.0, 0.5, 0.25)
        pg=benchmark(recombine)
        ref=reference(beta, recombine)
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:stock=>(0.0, 15.0), :account=>(0.0, 1.0)),
            iteration_limit = 1000,
            tolerance = 1e-6,
            print_level = 0,
        )
        ev=SDDP.evaluate_global_cvar_policy(SDDP.recover_global_cvar_policy(pg))
        println(
            "recombining=$recombine beta=$beta auto=$(r.lipschitz.state), Lq=$(r.lipschitz.distortion) iterations=$(length(r.trace)) bounds=[$(r.lower_bound),$(r.upper_bound)] policy=$(ev.cvar) reference=$ref",
        )
        @test r.converged
        @test r.lipschitz.state[:stock]>=1/beta
        @test r.lipschitz.distortion>=0
        @test all(t.lower<=ref+1e-5 && t.upper>=ref-1e-5 for t in r.trace)
        @test isapprox(r.lower_bound, ref; atol = 1e-5)
        @test isapprox(r.upper_bound, ref; atol = 1e-5)
        @test isapprox(ev.cvar, ref; atol = 1e-5)
    end
    for (beta, ref) in ((1.0, 7.0), (0.25, 10.0))
        pg=two_state_model()
        r=SDDP.train_global_cvar(
            pg;
            beta = beta,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:a=>(0.0, 4.0), :b=>(0.0, 4.0)),
            iteration_limit = 1000,
            tolerance = 1e-6,
            print_level = 0,
        )
        ev=SDDP.evaluate_global_cvar_policy(SDDP.recover_global_cvar_policy(pg))
        println(
            "two-state beta=$beta auto=$(r.lipschitz.state), Lq=$(r.lipschitz.distortion) bounds=[$(r.lower_bound),$(r.upper_bound)] policy=$(ev.cvar) reference=$ref",
        )
        @test r.converged
        @test isapprox(r.lower_bound, ref; atol = 1e-5)
        @test isapprox(r.upper_bound, ref; atol = 1e-5)
        @test isapprox(ev.cvar, ref; atol = 1e-5)
    end
    # Mixed automatic/manual mode and budget failure.
    box=Dict(:a=>(0.0, 4.0), :b=>(0.0, 4.0))
    @test_throws ErrorException SDDP.train_global_cvar(
        two_state_model();
        beta = 1.0,
        optimizer = HiGHS.Optimizer,
        state_bounds = box,
        lipschitz_max_bases = 1,
        iteration_limit = 1,
        print_level = 0,
    )
    r=SDDP.train_global_cvar(
        two_state_model();
        beta = 1.0,
        optimizer = HiGHS.Optimizer,
        state_bounds = box,
        state_lipschitz = Dict(:a=>3.0, :b=>3.0),
        iteration_limit = 100,
        print_level = 0,
    )
    @test r.converged
    @test r.lipschitz.state==Dict(:a=>3.0, :b=>3.0)
    @test isempty(r.lipschitz.automatic.node_state_bounds)
    r=SDDP.train_global_cvar(
        two_state_model();
        beta = 1.0,
        optimizer = HiGHS.Optimizer,
        state_bounds = box,
        cost_lipschitz = 16.0,
        iteration_limit = 100,
        print_level = 0,
    )
    @test r.converged
    @test r.lipschitz.distortion==16.0
    @test isempty(r.lipschitz.automatic.node_cost_bounds)
end

# Small explicit LP with a coefficient 0.125 and redundant constraints.
# v=(xin,xout,y), 0.125*y=xin; xout=xin. Raw cost = 2y-3.
# At q<=4 the state slope can be 64; absolute cost on [0,1] is 13.
@testset "Exact basis sensitivity checks" begin
    stage=B.Stage(
        [0.0 1.0 0.0; 0.0 -1.0 0.0],
        [0.0, -1.0],
        [-1.0 0.0 0.125; -1.0 1.0 0.0; -2.0 0.0 0.25],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 2.0],
        -3.0,
        [1],
        [2],
        Tuple{Any,Float64}[],
    )
    L, diag=B._adjustment_bound(stage, [0.0], [1.0], [0.0, 0.0, 8.0], 10000)
    Q, _=B._stage_abs_cost(stage, [0.0], [1.0], 10000)
    @test L[1]>=64.0
    @test Q>=13.0
    @test diag.bases>0
    # Propagation through 2 stages: child value slope 4, dynamics xout=2*xin.
    parent=B.Stage(
        [0.0 1.0; 0.0 -1.0],
        [0.0, -2.0],
        [-2.0 1.0],
        [0.0],
        [0.0, 0.0],
        0.0,
        [1],
        [2],
        Tuple{Any,Float64}[],
    )
    L, _=B._adjustment_bound(parent, [0.0], [1.0], [0.0, 4.0], 10000)
    @test L[1]>=8.0
    # Row-span rank deficiency: unconstrained, cost-neutral variable.
    stage=B.Stage(
        [0.0 1.0 0.0],
        [0.0],
        [-1.0 1.0 0.0],
        [0.0],
        [0.0, 1.0, 0.0],
        0.0,
        [1],
        [2],
        Tuple{Any,Float64}[],
    )
    L, _=B._adjustment_bound(stage, [0.0], [1.0], [0.0, 1.0, 0.0], 10000)
    @test L[1]>=1.0
end
end

module TestGlobalCVaRLocalBounds
using Test, SDDP, HiGHS, Random
const B=SDDP.GlobalCVaRBaucke
const J=SDDP.JuMP

@testset "Analytic scalar lower envelope" begin
    rng=MersenneTwister(19)
    for n in (1, 2, 5, 20), q in (0.0, 0.17, 0.5, 1.0, 2.0)
        cuts=[
            B.Sample(
                rand(rng, 2),
                2rand(rng),
                randn(rng),
                0.0,
                randn(rng, 2),
                0.0,
            ) for _ in 1:n
        ]
        x=rand(rng, 2)
        L=7.0
        m=J.Model(HiGHS.Optimizer)
        J.set_silent(m)
        J.@variable(m, nu)
        J.@variable(m, -L<=lam<=L)
        for a in cuts
            J.@constraint(
                m,
                nu+lam*a.q>=a.lower+sum(
                    a.gx[i]*(x[i]-a.x[i]) for i in eachindex(x)
                )
            )
        end
        J.@objective(m, Min, nu+lam*q)
        expected=B.solve!(m)
        @test isapprox(
            B.lower_envelope(cuts, x, q, L),
            expected;
            atol = 1e-8,
            rtol = 0.0,
        )
    end
    # A tiny positive distortion must not be rounded to zero by the LP solver.
    cuts=[
        B.Sample([0.0], 0.0, 0.0, 0.0, [0.0], 0.0),
        B.Sample([0.0], 1e-8, 5e-5, 5e-5, [0.0], 5000.0),
    ]
    @test isapprox(
        B.lower_envelope(cuts, [0.0], 0.0, 5000.0),
        0.0;
        atol = 1e-15,
    )
    @test isapprox(
        B.lower_envelope(cuts, [0.0], 5e-9, 5000.0),
        2.5e-5;
        atol = 1e-15,
    )
end

@testset "Local Lipschitz bounds and policy recovery" begin
    function model()
        SDDP.LinearPolicyGraph(
            stages = 3,
            sense = :Min,
            lower_bound = 0.0,
            optimizer = HiGHS.Optimizer,
        ) do sp, t
            J.@variable(sp, 0<=stock<=5, SDDP.State, initial_value = 2.0)
            J.@constraint(sp, stock.out==stock.in)
            SDDP.@stageobjective(sp, t*stock.in)
        end
    end
    for use_local in (true, false)
        pg=model()
        r=SDDP.train_global_cvar(
            pg;
            beta = 0.25,
            optimizer = HiGHS.Optimizer,
            state_bounds = Dict(:stock=>(0.0, 5.0)),
            local_lipschitz = use_local,
            iteration_limit = 100,
            print_level = 0,
        )
        @test r.converged
        @test isapprox(r.lower_bound, 12.0; atol = 1e-6)
        @test isapprox(r.upper_bound, 12.0; atol = 1e-6)
        @test isempty(r.store.node_lx)==!use_local
        @test isempty(r.store.node_lq)==!use_local
        if use_local
            @test B.state_bound(r.store, (3, 1))[1] < r.store.lx[1]
            @test B.cost_bound(r.store, (3, 1)) < r.store.lq
        end
        policy=SDDP.recover_global_cvar_policy(pg)
        @test policy.store.node_lx==r.store.node_lx
        @test policy.store.node_lq==r.store.node_lq
        @test isapprox(
            SDDP.evaluate_global_cvar_policy(policy).cvar,
            12.0;
            atol = 1e-6,
        )
    end
end
end

module TestGlobalCVaRBellmanReuse
using Test, SDDP, HiGHS
const B=SDDP.GlobalCVaRBaucke
const J=SDDP.JuMP

# Four terminal paths, signed cost constants, and a nonzero state.
function model()
    SDDP.LinearPolicyGraph(;
        stages = 3,
        sense = :Min,
        lower_bound = -10.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        J.@variable(sp, 0<=stock<=5, SDDP.State, initial_value = 2.0)
        J.@constraint(sp, stock.out==stock.in)
        if t==1
            SDDP.@stageobjective(sp, stock.in)
        else
            values=t==2 ? [-2.0, 3.0] : [-1.0, 4.0]
            probs=t==2 ? [0.6, 0.4] : [0.5, 0.5]
            SDDP.parameterize(sp, values, probs) do w
                SDDP.@stageobjective(sp, t*stock.in+w)
            end
        end
    end
end

@testset "Reused Bellman LPs and rebuilt LPs" begin
    for (beta, ref) in ((1.0, 13.5), (0.25, 18.0))
        results=map((false, true)) do reuse
            pg=model()
            r=SDDP.train_global_cvar(
                pg;
                beta = beta,
                optimizer = HiGHS.Optimizer,
                state_bounds = Dict(:stock=>(0.0, 5.0)),
                reuse_bellman = reuse,
                iteration_limit = 200,
                print_level = 0,
            )
            @test r.converged
            @test all(z.lower<=ref+1e-6 && z.upper>=ref-1e-6 for z in r.trace)
            @test isapprox(r.lower_bound, ref; atol = 1e-6)
            @test isapprox(r.upper_bound, ref; atol = 1e-6)
            @test isapprox(
                SDDP.evaluate_global_cvar_policy(
                    SDDP.recover_global_cvar_policy(pg),
                ).cvar,
                ref;
                atol = 1e-6,
            )
            st=r.bellman_statistics
            @test st.reuse==reuse
            @test st.lp_solves>=st.models_built
            if reuse
                expected=sum(
                    isempty(s.children) ? 1 : 2 for s in values(r.store.stages)
                )
                @test st.models_built==expected
                @test st.lp_solves>st.models_built
                @test st.appended_rows>0
            else
                @test st.models_built==st.lp_solves
                @test st.appended_rows==0
            end
            println(
                "beta=$beta reuse=$reuse bounds=[$(r.lower_bound),$(r.upper_bound)] $st",
            )
            r
        end
        @test isapprox(
            results[1].lower_bound,
            results[2].lower_bound;
            atol = 1e-6,
        )
        @test isapprox(
            results[1].upper_bound,
            results[2].upper_bound;
            atol = 1e-6,
        )
        # Compare *identical* cut sets and queries, including re-visits,
        # changed RHSs, changed constant and slope objective terms, and zero q.
        store=results[2].store
        cache=B.BellmanCache(true)
        for key in [(2, 1), (3, 1), nothing]
            for (x, q) in (
                ([1.0], 0.0),
                ([3.0], store.cap),
                ([2.0], store.cap/2),
                ([1.0], 0.0),
            )
                a=B.bellman(store, key, x, q, cache).sample
                b=B.bellman(store, key, x, q).sample
                @test isapprox(a.lower, b.lower; atol = 1e-7)
                @test isapprox(a.upper, b.upper; atol = 1e-7)
            end
        end
        # Append to a child after parent cache creation. No rebuilding.
        key=(2, 1)
        child=first(store.stages[key].children)[1]
        new=B.bellman(store, child, [4.0], store.cap/3).sample
        push!(store.cuts[child], new)
        before=cache.builds
        rows=cache.appended_rows
        a=B.bellman(store, key, [4.0], store.cap/3, cache).sample
        b=B.bellman(store, key, [4.0], store.cap/3).sample
        @test isapprox(a.lower, b.lower; atol = 1e-7)
        @test isapprox(a.upper, b.upper; atol = 1e-7)
        @test cache.builds==before
        @test cache.appended_rows==rows+2
        B.bellman(store, key, [4.0], store.cap/3, cache)
        @test cache.appended_rows==rows+2
    end
end
end

module TestGlobalCVaRCutManagement
using Test, SDDP, HiGHS
const B=SDDP.GlobalCVaRBaucke
const J=SDDP.JuMP

function model()
    SDDP.LinearPolicyGraph(;
        stages = 3,
        sense = :Min,
        lower_bound = -10.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        J.@variable(sp, 0<=stock<=5, SDDP.State, initial_value = 2.0)
        J.@constraint(sp, stock.out==stock.in)
        if t==1
            SDDP.@stageobjective(sp, stock.in)
        else
            values=t==2 ? [-2.0, 3.0] : [-1.0, 4.0]
            probs=t==2 ? [0.6, 0.4] : [0.5, 0.5]
            SDDP.parameterize(sp, values, probs) do w
                SDDP.@stageobjective(sp, t*stock.in+w)
            end
        end
    end
end

@testset "Global dominance certificate" begin
    s=B.Store(
        Dict{Any,B.Stage}(),
        Dict{Any,Vector{B.Sample}}(),
        [:stock],
        [0.0],
        [5.0],
        [2.0],
        3.0,
        Dict{Any,Vector{Float64}}(),
        Dict{Any,Float64}(),
        4.0,
        HiGHS.Optimizer,
        nothing,
        [2.0],
    )
    key=:test
    a=B.Sample([1.0], 1.0, -20.0, 20.0, [1.0], 1.0)
    b=B.Sample([2.0], 2.0, 0.0, 0.0, [2.0], -1.0)
    @test B.redundant(a, b, s, key)
    @test !B.redundant(b, a, s, key)
    # A stronger lower plane alone is insufficient to delete the paired sample.
    c=B.Sample([1.0], 1.0, 0.0, 30.0, [1.0], 1.0)
    @test !B.redundant(a, c, s, key)
    # A stronger upper plane alone is also insufficient.
    d=B.Sample([1.0], 1.0, -30.0, 0.0, [1.0], 1.0)
    @test !B.redundant(a, d, s, key)
    # Same point and slopes; reject a duplicate, not a numerically weaker row.
    @test B.redundant(a, deepcopy(a), s, key)
    e=B.Sample([1.0], 1.0, prevfloat(a.lower), a.upper, [1.0], 1.0)
    @test !B.redundant(a, e, s, key)
    s.cuts[key]=[a]
    st=B.CutStatistics(1, 0, 0)
    @test !B.insert_sample!(s, key, deepcopy(a), st, :dominance)
    @test B.insert_sample!(s, key, b, st, :dominance)
    @test s.cuts[key]==[b]
    @test (st.generated, st.rejected, st.removed)==(3, 1, 1)
    # Analytic minimum verified at every vertex of the joint boxes.
    l, u=B.dominance_margins(
        Rational{BigInt},
        a,
        b,
        s.lo,
        s.hi,
        s.lx,
        s.lq,
        s.cap,
    )
    @test l>=0 && u>=0
    for x in (0.0, 5.0), q in (0.0, 4.0), lam in (-3.0, 3.0), kap in (-2.0, 2.0)
        @test (b.lower+b.gx[1]*(x-b.x[1])-lam*b.q) >=
              (a.lower+a.gx[1]*(x-a.x[1])-lam*a.q)
        @test (b.upper+b.gq*(q-b.q)-kap*b.x[1]) <=
              (a.upper+a.gq*(q-a.q)-kap*a.x[1])
    end
end

@testset "Pruned Bellman rows and policy recovery" begin
    for (beta, ref) in ((1.0, 13.5), (0.25, 18.0))
        for mode in (:none, :dominance), reuse in (false, true)
            pg=model()
            r=SDDP.train_global_cvar(
                pg;
                beta = beta,
                optimizer = HiGHS.Optimizer,
                state_bounds = Dict(:stock=>(0.0, 5.0)),
                reuse_bellman = reuse,
                cut_management = mode,
                iteration_limit = 200,
                print_level = 0,
            )
            @test r.converged
            @test all(z.lower<=ref+1e-6 && z.upper>=ref-1e-6 for z in r.trace)
            @test isapprox(r.lower_bound, ref; atol = 1e-6)
            @test isapprox(r.upper_bound, ref; atol = 1e-6)
            @test isapprox(
                SDDP.evaluate_global_cvar_policy(
                    SDDP.recover_global_cvar_policy(pg),
                ).cvar,
                ref;
                atol = 1e-6,
            )
            st=r.cut_statistics
            @test st.generated==st.retained+st.rejected+st.removed
            @test st.retained==sum(length, values(r.store.cuts))
            if mode===:none
                @test st.removed==st.rejected==0
            else
                @test st.removed+st.rejected>0
            end
            println(
                "beta=$beta mode=$mode reuse=$reuse bounds=[$(r.lower_bound),$(r.upper_bound)] $st",
            )
            if mode===:dominance && reuse
                store=r.store
                key=(2, 1)
                child=first(store.stages[key].children)[1]
                a=B.bellman(store, child, [2.0], store.cap/2).sample
                weak=B.Sample(
                    copy(a.x),
                    a.q,
                    a.lower-1.0,
                    a.upper+1.0,
                    copy(a.gx),
                    a.gq,
                )
                store.cuts[child]=[weak]
                cache=B.BellmanCache(true)
                B.bellman(store, key, [2.0], store.cap/2, cache)
                stats=B.CutStatistics(1, 0, 0)
                @test B.insert_sample!(store, child, a, stats, :dominance)
                @test stats.removed==1
                @test length(store.cuts[child])==1
                before=cache.builds
                for x in ([0.0], [2.0], [5.0]),
                    q in (0.0, store.cap/2, store.cap)
                    # Compare retained rows, including a cached deletion,
                    # against the original full constraint set at identical queries.
                    got=B.bellman(store, key, x, q, cache).sample
                    store.cuts[child]=[weak, a]
                    expected=B.bellman(store, key, x, q).sample
                    store.cuts[child]=[a]
                    @test isapprox(got.lower, expected.lower; atol = 1e-7)
                    @test isapprox(got.upper, expected.upper; atol = 1e-7)
                end
                @test cache.builds==before
                @test cache.deleted_rows==2
                @test cache.appended_rows==2
            end
        end
    end
end
end

module TestGlobalCVaRDistortionBounds
using Test, SDDP, HiGHS
const B=SDDP.GlobalCVaRBaucke
const J=SDDP.JuMP

@testset "Signed stage cost certificates" begin
    kids=Tuple{Any,Float64}[]
    # y = 8xin, xout = xin, signed cost 2y-3. Redundant equality.
    s=B.Stage(
        [0.0 1.0 0.0; 0.0 -1.0 0.0],
        [0.0, -1.0],
        [-1.0 0.0 0.125; -1.0 1.0 0.0; -2.0 0.0 0.25],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 2.0],
        -3.0,
        [1],
        [2],
        kids,
    )
    a, b, d=B._stage_greedy_cost_range(s, [0.0], [1.0], 10000)
    @test a==-3 && b==13 && d.feasible_bases>0
    # Outgoing can be chosen freely: min 5*xout-10 with xout in [0,2].
    s=B.Stage(
        [0.0 1.0; 0.0 -1.0],
        [0.0, -2.0],
        zeros(0, 2),
        Float64[],
        [0.0, 5.0],
        -10.0,
        [1],
        [2],
        kids,
    )
    a, b, _=B._stage_greedy_cost_range(s, [0.0], [2.0], 10000)
    @test a==b==-10.0
    # Convex immediate cost |xin-1|: maximum must be exactly 1;
    # lower bound may be loose but must be <=0.
    s=B.Stage(
        [-1.0 0.0 1.0; 1.0 0.0 1.0; 0.0 1.0 0.0; 0.0 -1.0 0.0],
        [-1.0, 1.0, 0.0, -2.0],
        zeros(0, 3),
        Float64[],
        [0.0, 0.0, 1.0],
        0.0,
        [1],
        [2],
        kids,
    )
    a, b, _=B._stage_greedy_cost_range(s, [0.0], [2.0], 10000)
    @test a<=0 && b==1.0
    # All costs negative, neutral unbounded variable: rank deficiency.
    s=B.Stage(
        [0.0 1.0 0.0; 0.0 -1.0 0.0],
        [0.0, -2.0],
        [-1.0 1.0 0.0],
        [0.0],
        [-2.0, 0.0, 0.0],
        -1.0,
        [1],
        [2],
        kids,
    )
    a, b, _=B._stage_greedy_cost_range(s, [0.0], [2.0], 10000)
    @test a==-5 && b==-1
end

function model()
    SDDP.LinearPolicyGraph(;
        stages = 3,
        sense = :Min,
        lower_bound = -20.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        J.@variable(sp, 0<=stock<=5, SDDP.State, initial_value = 2.0)
        J.@constraint(sp, stock.out==stock.in)
        if t==1
            SDDP.@stageobjective(sp, stock.in-10)
        else
            values=t==2 ? [-2.0, 3.0] : [-1.0, 4.0]
            probs=t==2 ? [0.6, 0.4] : [0.5, 0.5]
            SDDP.parameterize(sp, values, probs) do w
                SDDP.@stageobjective(sp, t*stock.in+w-10)
            end
        end
    end
end

@testset "Signed cumulative costs, exact global CVaR and baseline option" begin
    for (beta, ref) in ((1.0, -16.5), (0.25, -12.0))
        for mode in (:basis, :greedy), backward in (false, true)
            pg=model()
            r=SDDP.train_global_cvar(
                pg;
                beta = beta,
                optimizer = HiGHS.Optimizer,
                state_bounds = Dict(:stock=>(0.0, 5.0)),
                distortion_bounds = mode,
                backward_refinement = backward,
                iteration_limit = 400,
                print_level = 0,
            )
            @test r.converged
            @test all(z.lower<=ref+1e-6 && z.upper>=ref-1e-6 for z in r.trace)
            @test isapprox(r.lower_bound, ref; atol = 1e-6)
            @test isapprox(r.upper_bound, ref; atol = 1e-6)
            @test isapprox(
                SDDP.evaluate_global_cvar_policy(
                    SDDP.recover_global_cvar_policy(pg),
                ).cvar,
                ref;
                atol = 1e-6,
            )
            auto=r.lipschitz.automatic
            @test auto.distortion_bounds===mode
            @test r.refinement.backward==backward
            if mode===:greedy
                @test auto.path_cost_lower[(1, 1)]<=-33.0
                @test auto.greedy_path_cost_upper[(1, 1)]>=7.0
                # Root cumulative worst cost: 5+10+15+3+4-30 = 7.
                @test r.lipschitz.distortion==33.0
            end
            println(
                "beta=$beta mode=$mode backward=$backward Lq=$(r.lipschitz.distortion) bounds=[$(r.lower_bound),$(r.upper_bound)] iterations=$(length(r.trace))",
            )
        end
    end
end
end

using Test, SDDP, HiGHS
@testset "Public API validation" begin
    pg = TestNativeGlobalCVaR.two_state_model()
    @test_throws ArgumentError SDDP.recover_global_cvar_policy(pg)
    @test_throws ArgumentError SDDP.train_global_cvar(
        pg;
        beta = 0.0,
        optimizer = HiGHS.Optimizer,
        state_bounds = Dict(:a => (0.0, 4.0), :b => (0.0, 4.0)),
    )
    @test_throws ErrorException SDDP.train_global_cvar(
        pg;
        beta = 0.25,
        optimizer = HiGHS.Optimizer,
        state_bounds = Dict(:a => (0.0, 4.0)),
    )
end
end # module
