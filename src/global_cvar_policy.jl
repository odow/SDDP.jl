# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

# Policy extraction from trained saddle envelopes by partial conjugation
# in the adversary's likelihood-ratio state. No adversarial state is observed.
module GlobalCVaRPolicy

import ..SDDP
import ..SDDP.JuMP
import ..GlobalCVaRBaucke as B
import Random

struct Policy
    store::B.Store
    threshold::Float64
    surrogate_value::Float64
    lower_bound::Float64
    training_upper_bound::Float64
    noise::Dict{Any,Any}
    variable_names::Dict{Any,Vector{String}}
end

# Hbar(x,r)=max_{0<=q<=cap} [U(x,q)-r*q].
# U is the upper saddle envelope (4.12).
# Its LP dual is an epigraph in physical x and residual threshold r.
function conjugate_epigraph(m, store, key, x, r)
    cuts=store.cuts[key]
    D=length(x)
    N=length(cuts)
    a=JuMP.@variable(m, [1:N], lower_bound = 0.0)
    hp=JuMP.@variable(m, [1:D], lower_bound = 0.0)
    hm=JuMP.@variable(m, [1:D], lower_bound = 0.0)
    z=JuMP.@variable(m, lower_bound = 0.0)
    JuMP.@constraint(m, sum(a)==1)
    JuMP.@constraint(
        m,
        [i=1:D],
        sum(a[j]*cuts[j].x[i] for j in 1:N)+hp[i]-hm[i]==x[i]
    )
    JuMP.@constraint(m, z-sum(a[j]*cuts[j].gq for j in 1:N)>=-r)
    return JuMP.@expression(
        m,
        sum(a[j]*(cuts[j].upper-cuts[j].gq*cuts[j].q) for j in 1:N) +
        sum(B.state_bound(store, key)[i]*(hp[i]+hm[i]) for i in 1:D) +
        store.cap*z
    )
end

function recover(pg, result)
    get(pg.ext, :global_cvar_baucke, nothing)===result ||
        error("Supply the current training result of this PolicyGraph")
    store=result.store
    # Freeze all saddle cut samples and snapshots: later training cannot
    # silently change the policy. Keep the optimizer factory unchanged.
    store=B.Store(
        deepcopy(store.stages),
        deepcopy(store.cuts),
        copy(store.names),
        copy(store.lo),
        copy(store.hi),
        copy(store.lx),
        store.lq,
        deepcopy(store.node_lx),
        copy(store.node_lq),
        store.cap,
        store.optimizer,
        store.root,
        copy(store.x0),
    )
    m=B.lp(store)
    JuMP.@variable(m, r)
    kids=store.stages[store.root].children
    expr=JuMP.AffExpr(0.0)
    for (kid, p) in kids
        expr+=p*conjugate_epigraph(m, store, kid, store.x0, r)
    end
    JuMP.@objective(m, Min, r+expr)
    surrogate=B.solve!(m)
    abs(surrogate-result.upper_bound)<=1e-6*max(1.0, abs(surrogate)) || error(
        "Root conjugate duality mismatch: $surrogate vs $(result.upper_bound)",
    )
    threshold=JuMP.value(r)
    noises=Dict{Any,Any}()
    names=Dict{Any,Vector{String}}()
    for (key, stage) in store.stages
        key===store.root && continue
        node=pg[key[1]]
        noise=node.noise_terms[key[2]].term
        node.parameterize(noise)
        theta=node.bellman_function.global_theta.theta
        vars=filter(!=(theta), JuMP.all_variables(node.subproblem))
        # Verify that labels correspond to the same numerical snapshot.
        check=B.extract(node, store.names, store.lo, store.hi, stage.children)
        all(
            getfield(check, k)==getfield(stage, k) for k in fieldnames(B.Stage)
        ) || error("Model changed since training at $key; retrain first")
        noises[key]=deepcopy(noise)
        names[key]=JuMP.name.(vars)
    end
    return Policy(
        store,
        threshold,
        surrogate,
        result.lower_bound,
        result.upper_bound,
        noises,
        names,
    )
end

function decision(policy, key, x, r)
    store=policy.store
    x, _=B.point(store, x, 0.0)
    isfinite(r) || error("Residual threshold must be finite")
    s=store.stages[key]
    m=B.lp(store)
    n=length(s.c)
    JuMP.@variable(m, v[1:n])
    JuMP.@constraint(
        m,
        [i in eachindex(s.b)],
        sum(s.A[i, j]*v[j] for j in 1:n)>=s.b[i]
    )
    JuMP.@constraint(
        m,
        [i in eachindex(s.d)],
        sum(s.E[i, j]*v[j] for j in 1:n)==s.d[i]
    )
    JuMP.@constraint(m, [i in eachindex(x)], v[s.incoming[i]]==x[i])
    c=JuMP.@expression(m, s.c0+sum(s.c[j]*v[j] for j in 1:n))
    if isempty(s.children)
        # Exact terminal minimization, also a valid tie-breaker when
        # the residual-loss objective is flat.
        JuMP.@objective(m, Min, c)
    else
        expr=JuMP.AffExpr(0.0)
        for (kid, p) in s.children
            expr+=p*conjugate_epigraph(m, store, kid, v[s.outgoing], r-c)
        end
        JuMP.@objective(m, Min, expr)
    end
    B.solve!(m)
    vv=JuMP.value.(v)
    cost=JuMP.value(c)
    xout, _=B.point(store, vv[s.outgoing], 0.0)
    return (state = xout, cost = cost, residual = r-cost, values = vv)
end

function record(policy, key, x, r, d)
    store=policy.store
    out=Dict{Symbol,Any}(
        :node_index=>key[1],
        :noise_term=>deepcopy(policy.noise[key]),
        :noise_index=>key[2],
        :stage_objective=>d.cost,
        :residual_in=>r,
        :residual_out=>d.residual,
        :variables=>[
            name=>val for
            (name, val) in zip(policy.variable_names[key], d.values)
        ],
    )
    states=Dict(
        k=>SDDP.State(x[i], d.state[i]) for (i, k) in enumerate(store.names)
    )
    out[:states]=states
    for (k, v) in states
        haskey(out, k) || (out[k]=v)
    end
    return out
end

function draw(rng, kids)
    u=rand(rng)
    for (k, p) in kids
        u-=p
        u<=0 && return k
    end
    return last(kids)[1]
end

function simulate(policy, N; rng = Random.default_rng(), cache_decisions = true)
    N>0 || throw(ArgumentError("Number of replications must be positive"))
    paths=Vector{Vector{Dict{Symbol,Any}}}(undef, N)
    store=policy.store
    cache=Dict{Any,Any}()
    for i in 1:N
        path=Dict{Symbol,Any}[]
        x=copy(store.x0)
        r=policy.threshold
        kids=store.stages[store.root].children
        while !isempty(kids)
            key=draw(rng, kids)
            d=if cache_decisions
                get!(cache, (key, Tuple(x), r)) do
                    return decision(policy, key, x, r)
                end
            else
                decision(policy, key, x, r)
            end
            push!(path, record(policy, key, x, r, d))
            x, r=d.state, d.residual
            kids=store.stages[key].children
        end
        paths[i]=path
    end
    return paths
end

# CVaR (upper-tail mass beta), with fractional atoms at the tail boundary.
function weighted_cvar(costs, probabilities, beta)
    length(costs)==length(probabilities)>0 ||
        throw(ArgumentError("Empty or inconsistent distribution"))
    0<beta<=1 || throw(ArgumentError("Invalid tail probability"))
    all(isfinite, costs) && all(p->isfinite(p)&&p>=0, probabilities) ||
        throw(ArgumentError("Invalid probability distribution"))
    mass=sum(probabilities)
    isapprox(mass, 1.0; atol = 1e-8, rtol = 0) ||
        error("Probabilities sum to $mass")
    remain=beta
    tail=0.0
    for i in sortperm(costs; rev = true)
        q=min(remain, probabilities[i]/mass)
        tail+=q*costs[i]
        remain-=q
        remain<=1e-14*beta && break
    end
    remain<=1e-10*beta || error("Insufficient probability mass")
    return tail/beta
end

# Exact evaluation is intentionally confined to an optional small-graph
# audit. Neither training nor simulation enumerates complete paths.
function evaluate(policy; max_paths = 100_000)
    max_paths>=1 || throw(ArgumentError("max_paths must be positive"))
    store=policy.store
    costs=Float64[]
    probs=Float64[]
    function visit(key, x, r, p, total)
        d=decision(policy, key, x, r)
        total+=d.cost
        kids=store.stages[key].children
        if isempty(kids)
            length(costs)<max_paths ||
                error("Path limit exceeded; use simulate_global_cvar instead")
            push!(costs, total)
            push!(probs, p)
        else
            for (kid, w) in kids
                visit(kid, d.state, d.residual, p*w, total)
            end
        end
    end
    for (kid, p) in store.stages[store.root].children
        visit(kid, store.x0, policy.threshold, p, 0.0)
    end
    beta=1/store.cap
    cvar=weighted_cvar(costs, probs, beta)
    fixed=policy.threshold+sum(probs .* max.(costs .- policy.threshold, 0.0))/beta
    cvar>=policy.lower_bound-1e-6*max(1.0, abs(cvar)) || error(
        "Policy value violates the training lower bound; investigate slope assumptions",
    )
    return (
        cvar = cvar,
        mean = sum(costs .* probs),
        fixed_threshold_value = fixed,
        lower_bound = policy.lower_bound,
        policy_gap = cvar-policy.lower_bound,
        costs = costs,
        probabilities = probs,
        paths = length(costs),
    )
end
end

"""
    global_cvar_statistics(policy, trajectories)

Summarize nominal simulations. The empirical CVaR and the fixed-threshold
sample objective are statistical estimates, not certified upper bounds.
"""
function global_cvar_statistics(policy::GlobalCVaRPolicy.Policy, trajectories)
    isempty(trajectories) &&
        throw(ArgumentError("Supply at least one trajectory"))
    costs=[
        sum(stage[:stage_objective] for stage in path; init = 0.0) for
        path in trajectories
    ]
    n=length(costs)
    beta=1/policy.store.cap
    threshold=policy.threshold
    return (
        replications = n,
        mean = sum(costs)/n,
        cvar = GlobalCVaRPolicy.weighted_cvar(costs, fill(1/n, n), beta),
        fixed_threshold_value = threshold+sum(max.(costs .- threshold, 0.0))/(
            n*beta
        ),
        threshold = threshold,
        costs = costs,
    )
end

"""
    recover_global_cvar_policy(model::PolicyGraph; result=get(model.ext, :global_cvar_baucke, nothing))

Recover a nonanticipative policy from trained upper saddle envelopes. The
root threshold and residual threshold recursion remove any dependence on
unobservable adversarial likelihood ratios. The training upper bound is
not necessarily a bound on this approximate policy's cost; evaluate it.
"""
function recover_global_cvar_policy(
    model::PolicyGraph;
    result = get(model.ext, :global_cvar_baucke, nothing),
)
    result === nothing && throw(
        ArgumentError("Call SDDP.train_global_cvar before recovering a policy"),
    )
    return GlobalCVaRPolicy.recover(model, result)
end

"""
    simulate_global_cvar(policy, replications; rng=Random.default_rng())

Simulate the recovered policy under nominal transition and noise probabilities.
Each stage record contains the original stage objective and physical states.
"""
function simulate_global_cvar(
    policy::GlobalCVaRPolicy.Policy,
    replications::Integer;
    kwargs...,
)
    return GlobalCVaRPolicy.simulate(policy, replications; kwargs...)
end

"""
    evaluate_global_cvar_policy(policy; max_paths=100_000)

Exactly evaluate the recovered policy by enumerating the finite nominal
path distribution. For small benchmarks only. Returns its feasible CVaR
upper bound and gap to the training lower bound, conditional on model assumptions.
"""
function evaluate_global_cvar_policy(policy::GlobalCVaRPolicy.Policy; kwargs...)
    return GlobalCVaRPolicy.evaluate(policy; kwargs...)
end
