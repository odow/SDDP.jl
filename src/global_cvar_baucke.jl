# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

# Experimental finite-horizon global CVaR saddle-envelope trainer.
# All economics are obtained from native, parameterized JuMP stage models.
module GlobalCVaRBaucke

import ..SDDP
import ..SDDP.JuMP
const MOI = JuMP.MOI

# A physical stage in standard form A*v >= b, E*v == d.
# State-in and state-out indices refer to the same ordering at every node.
struct Stage
    A::Matrix{Float64}
    b::Vector{Float64}
    E::Matrix{Float64}
    d::Vector{Float64}
    c::Vector{Float64}
    c0::Float64
    incoming::Vector{Int}
    outgoing::Vector{Int}
    children::Vector{Tuple{Any,Float64}}
end

struct Sample
    x::Vector{Float64}
    q::Float64
    lower::Float64
    upper::Float64
    gx::Vector{Float64}
    gq::Float64
end

struct Store
    stages::Dict{Any,Stage}
    cuts::Dict{Any,Vector{Sample}}
    names::Vector{Symbol}
    lo::Vector{Float64}
    hi::Vector{Float64}
    lx::Vector{Float64}
    lq::Float64
    node_lx::Dict{Any,Vector{Float64}}
    node_lq::Dict{Any,Float64}
    cap::Float64
    optimizer::Any
    root::Any
    x0::Vector{Float64}
end

# Local constants are derived by the same backward induction as the
# global maximum. Manual constants remain uniform at every node.
state_bound(store, key) = get(store.node_lx, key, store.lx)
cost_bound(store, key) = get(store.node_lq, key, store.lq)

function affine(f, vars, index)
    a = zeros(length(vars))
    if f isa Real
        return a, Float64(f)
    elseif f isa JuMP.VariableRef
        a[index[f]] = 1.0
        return a, 0.0
    elseif f isa JuMP.GenericAffExpr
        for (coef, v) in JuMP.linear_terms(f)
            a[index[v]] += coef
        end
        return a, Float64(JuMP.constant(f))
    end
    return error(
        "Global CVaR supports scalar affine LP expressions only; got $(typeof(f))",
    )
end

function children(pg, arcs)
    out = Tuple{Any,Float64}[]
    for arc in arcs
        isfinite(arc.probability) && arc.probability >= 0 ||
            error("Invalid transition probability")
        noises=pg[arc.term].noise_terms
        all(n->isfinite(n.probability) && n.probability>=0, noises) &&
        isapprox(sum(n->n.probability, noises), 1.0; atol = 1e-10, rtol = 0) ||
            error("Invalid noise probabilities at node $(arc.term)")
        for (i, noise) in enumerate(noises)
            p = arc.probability * noise.probability
            p > 0 && push!(out, ((arc.term, i), p))
        end
    end
    isempty(arcs) ||
        isapprox(sum(last, out), 1.0; atol = 1e-10, rtol = 0) ||
        error(
            "Global CVaR requires unit total conditional probabilities (no discounted or implicit termination arcs)",
        )
    return out
end

function extract(node, names, lo, hi, kids)
    m = node.subproblem
    theta = node.bellman_function.global_theta.theta
    vars = filter(!=(theta), JuMP.all_variables(m))
    index = Dict(v => i for (i, v) in enumerate(vars))
    n = length(vars)
    incoming = [index[node.states[k].in] for k in names]
    outgoing = [index[node.states[k].out] for k in names]
    A = Vector{Float64}[]
    b = Float64[]
    E = Vector{Float64}[]
    d = Float64[]
    for (F, S) in JuMP.list_of_constraint_types(m)
        for ref in JuMP.all_constraints(m, F, S)
            obj = JuMP.constraint_object(ref)
            f, s = obj.func, obj.set
            # The ordinary SDDP Bellman variable is not part of the stage LP.
            f isa JuMP.VariableRef && f == theta && continue
            a, k = affine(f, vars, index)
            if s isa MOI.GreaterThan
                push!(A, a)
                push!(b, s.lower-k)
            elseif s isa MOI.LessThan
                push!(A, -a)
                push!(b, k-s.upper)
            elseif s isa MOI.EqualTo
                push!(E, a)
                push!(d, s.value-k)
            elseif s isa MOI.Interval
                push!(A, a)
                push!(b, s.lower-k)
                push!(A, -a)
                push!(b, k-s.upper)
            else
                error(
                    "Unsupported stage constraint set $(typeof(s)) at node $(node.index)",
                )
            end
        end
    end
    # Declared common state domain: constrain outgoing states to stay in it.
    for (j, i) in enumerate(outgoing)
        a=zeros(n)
        a[i]=1
        push!(A, a)
        push!(b, lo[j])
        push!(A, -a)
        push!(b, -hi[j])
    end
    c, c0 = affine(node.stage_objective, vars, index)
    mat(rows) = isempty(rows) ? zeros(0, n) : reduce(vcat, permutedims.(rows))
    return Stage(mat(A), b, mat(E), d, c, c0, incoming, outgoing, kids)
end

function snapshot(pg, names, lo, hi)
    stages = Dict{Any,Stage}()
    order = Any[]
    visiting = Set{Any}()
    function visit(key)
        haskey(stages, key) && return
        key in visiting && error("Global CVaR requires an acyclic policy graph")
        push!(visiting, key)
        node = pg[key[1]]
        node.objective_state === nothing && node.belief_state === nothing ||
            error("Objective and belief states are not supported")
        node.has_integrality && error("Integer stages are not supported")
        node.pre_optimize_hook === nothing &&
        node.post_optimize_hook === nothing ||
            error("Optimize hooks are not supported")
        Set(keys(node.states)) == Set(names) ||
            error("All nodes must have the same physical state names")
        bf = node.bellman_function
        bf isa SDDP.BellmanFunction ||
            error("Custom Bellman functions are not supported")
        isempty(bf.global_theta.cuts) && isempty(bf.local_thetas) ||
            error("Use a fresh, untrained PolicyGraph")
        kids = children(pg, node.children)
        for (kid, _) in kids
            visit(kid)
        end
        node.parameterize(node.noise_terms[key[2]].term)
        stages[key] = extract(node, names, lo, hi, kids)
        push!(order, key)
        return delete!(visiting, key)
    end
    root = nothing
    rootkids = children(pg, pg.root_children)
    isempty(rootkids) && error("Empty root")
    for (kid, _) in rootkids
        visit(kid)
    end
    # Virtual root: physical state is unchanged, and total distortion is 1.
    n=length(names)
    stages[root] = Stage(
        zeros(0, n),
        Float64[],
        zeros(0, n),
        Float64[],
        zeros(n),
        0.0,
        collect(1:n),
        collect(1:n),
        rootkids,
    )
    return stages, order, root
end

function lp(store)
    m=JuMP.Model(store.optimizer)
    JuMP.set_silent(m)
    return m
end
function solve!(m)
    JuMP.optimize!(m)
    JuMP.termination_status(m) == MOI.OPTIMAL || error(
        "Global CVaR LP failed: $(JuMP.termination_status(m)); check complete recourse and state bounds",
    )
    JuMP.dual_status(m) == MOI.FEASIBLE_POINT ||
        error("Global CVaR requires LP dual solutions")
    return JuMP.objective_value(m)
end

function point(store, x, q)
    all(store.lo .- 1e-7 .<= x .<= store.hi .+ 1e-7) ||
        error("Physical state outside declared domain: $x")
    -1e-7 <= q <= store.cap+1e-7 || error("Distortion outside its domain: $q")
    return clamp.(Float64.(x), store.lo, store.hi),
    clamp(Float64(q), 0.0, store.cap)
end

# Training-local cache. The returned Store and recovered policy contain
# only numerical data, never solver instances or mutable JuMP references.
mutable struct BellmanCache
    reuse::Bool
    models::Dict{Any,Any}
    builds::Int
    solves::Int
    appended_rows::Int
    deleted_rows::Int
end
BellmanCache(reuse = true) = BellmanCache(reuse, Dict{Any,Any}(), 0, 0, 0, 0)

function add_lower_row!(lo, v, nu, lam, s, j, a)
    return JuMP.@constraint(
        lo,
        nu[j]+lam[j]*a.q>=a.lower + sum(
            a.gx[i]*(v[s.outgoing[i]]-a.x[i]) for i in eachindex(a.x)
        )
    )
end

function add_upper_row!(hi, mu, kap, mass, j, a)
    return JuMP.@constraint(
        hi,
        mu[j]+sum(kap[j, i]*a.x[i] for i in eachindex(a.x)) <=
        a.upper+a.gq*(mass[j]-a.q)
    )
end

# Equations (4.9)-(4.12): dualize the adversary in the lower problem,
# and the physical minimization in the upper problem. Both are LPs.
function build_bellman(store, key, x, q, cache)
    s=store.stages[key]
    n=length(s.c)
    D=length(x)
    K=length(s.children)
    p=last.(s.children)
    lo=lp(store)
    cache.builds+=1
    JuMP.@variable(lo, v[1:n])
    JuMP.@constraint(
        lo,
        [i in eachindex(s.b)],
        sum(s.A[i, j]*v[j] for j in 1:n)>=s.b[i]
    )
    JuMP.@constraint(
        lo,
        [i in eachindex(s.d)],
        sum(s.E[i, j]*v[j] for j in 1:n)==s.d[i]
    )
    fixx=JuMP.@constraint(lo, [i in 1:D], v[s.incoming[i]]==x[i])
    stage_cost=JuMP.@expression(lo, s.c0+sum(s.c[j]*v[j] for j in 1:n))
    if K==0
        JuMP.@objective(lo, Min, stage_cost)
        return (
            lo = lo,
            v = v,
            fixx = fixx,
            hi = nothing,
            last_x = copy(x),
            last_q = Ref(q),
        )
    end
    JuMP.@variable(lo, nu[1:K])
    JuMP.@variable(
        lo,
        -cost_bound(store, s.children[j][1])<=lam[j=1:K]<=cost_bound(
            store,
            s.children[j][1],
        )
    )
    JuMP.@variable(lo, z)
    JuMP.@variable(lo, w[1:K]>=0)
    lower_rows=[JuMP.ConstraintRef[] for _ in 1:K]
    for (j, (kid, _)) in enumerate(s.children)
        for a in store.cuts[kid]
            push!(lower_rows[j], add_lower_row!(lo, v, nu, lam, s, j, a))
        end
        JuMP.@constraint(lo, z+w[j]>=lam[j])
    end
    lower_fixed=JuMP.@expression(
        lo,
        sum(p[j]*nu[j] for j in 1:K) + store.cap*sum(p[j]*w[j] for j in 1:K)
    )
    JuMP.@objective(lo, Min, q*stage_cost+lower_fixed+q*z)

    hi=lp(store)
    cache.builds+=1
    JuMP.@variable(hi, 0<=mass[1:K]<=store.cap)
    JuMP.@variable(hi, qq)
    qfix=JuMP.@constraint(hi, qq==q)
    JuMP.@constraint(hi, sum(p[j]*mass[j] for j in 1:K)==qq)
    JuMP.@variable(hi, mu[1:K])
    JuMP.@variable(
        hi,
        -state_bound(store, s.children[j][1])[i]<=kap[j=1:K, i=1:D]<=state_bound(
            store,
            s.children[j][1],
        )[i]
    )
    upper_rows=[JuMP.ConstraintRef[] for _ in 1:K]
    for (j, (kid, _)) in enumerate(s.children)
        for a in store.cuts[kid]
            push!(upper_rows[j], add_upper_row!(hi, mu, kap, mass, j, a))
        end
    end
    JuMP.@variable(hi, r[1:length(s.b)]>=0)
    JuMP.@variable(hi, t[1:length(s.d)])
    JuMP.@variable(hi, f[1:D])
    for j in 1:n
        JuMP.@constraint(
            hi,
            sum(s.A[i, j]*r[i] for i in eachindex(s.b); init = 0.0) +
            sum(s.E[i, j]*t[i] for i in eachindex(s.d); init = 0.0) +
            sum(f[i] for i in 1:D if s.incoming[i]==j; init = 0.0) ==
            qq*s.c[j]+sum(
                p[k]*kap[k, i] for k in 1:K for i in 1:D if s.outgoing[i]==j;
                init = 0.0,
            )
        )
    end
    upper_fixed=JuMP.@expression(
        hi,
        qq*s.c0 +
        sum(p[j]*mu[j] for j in 1:K) +
        sum(s.b[i]*r[i] for i in eachindex(s.b); init = 0.0) +
        sum(s.d[i]*t[i] for i in eachindex(s.d); init = 0.0)
    )
    JuMP.@objective(hi, Max, upper_fixed+sum(x[i]*f[i] for i in 1:D))
    samples=[copy(store.cuts[kid]) for (kid, _) in s.children]
    return (
        lo = lo,
        v = v,
        fixx = fixx,
        hi = hi,
        nu = nu,
        lam = lam,
        z = z,
        stage_cost = stage_cost,
        lower_fixed = lower_fixed,
        qfix = qfix,
        mass = mass,
        mu = mu,
        kap = kap,
        f = f,
        samples = samples,
        lower_rows = lower_rows,
        upper_rows = upper_rows,
        last_x = copy(x),
        last_q = Ref(q),
    )
end

function update_bellman!(m, store, key, x, q, cache)
    s=store.stages[key]
    # Only update the numerical parameters that actually changed.
    for i in eachindex(x)
        if x[i]!=m.last_x[i]
            JuMP.set_normalized_rhs(m.fixx[i], x[i])
            m.hi===nothing || JuMP.set_objective_coefficient(m.hi, m.f[i], x[i])
        end
    end
    m.last_x .= x
    m.hi===nothing && return
    if q!=m.last_q[]
        JuMP.set_normalized_rhs(m.qfix, q)
        # Affine constant q*c0 changes too; replace the objective, not the LP.
        JuMP.set_objective_function(m.lo, q*m.stage_cost+m.lower_fixed+q*m.z)
        m.last_q[]=q
    end
    for (j, (kid, _)) in enumerate(s.children)
        cuts=store.cuts[kid]
        # Old retained samples are an ordered subsequence; new ones are
        # appended. Keep existing row references and delete only obsolete rows.
        old=m.samples[j]
        next=1
        keep_lo=JuMP.ConstraintRef[]
        keep_hi=JuMP.ConstraintRef[]
        for i in eachindex(old)
            if next<=length(cuts) && old[i]===cuts[next]
                push!(keep_lo, m.lower_rows[j][i])
                push!(keep_hi, m.upper_rows[j][i])
                next+=1
            else
                JuMP.delete(m.lo, m.lower_rows[j][i])
                JuMP.delete(m.hi, m.upper_rows[j][i])
                cache.deleted_rows+=2
            end
        end
        for i in next:length(cuts)
            a=cuts[i]
            push!(keep_lo, add_lower_row!(m.lo, m.v, m.nu, m.lam, s, j, a))
            push!(keep_hi, add_upper_row!(m.hi, m.mu, m.kap, m.mass, j, a))
            cache.appended_rows+=2
        end
        m.samples[j]=copy(cuts)
        m.lower_rows[j]=keep_lo
        m.upper_rows[j]=keep_hi
    end
    return
end

function bellman(store, key, x, q, cache = BellmanCache(false))
    x, q=point(store, x, q)
    s=store.stages[key]
    m=if cache.reuse && haskey(cache.models, key)
        cached=cache.models[key]
        update_bellman!(cached, store, key, x, q, cache)
        cached
    else
        built=build_bellman(store, key, x, q, cache)
        cache.reuse && (cache.models[key]=built)
        built
    end
    raw=solve!(m.lo)
    cache.solves+=1
    gx=JuMP.dual.(m.fixx)
    xout=JuMP.value.(m.v[s.outgoing])
    if m.hi===nothing
        return (
            sample = Sample(x, q, q*raw, q*raw, q .* gx, raw),
            xout = xout,
            masses = Float64[],
        )
    end
    lower=raw
    upper=solve!(m.hi)
    cache.solves+=1
    gq=-JuMP.dual(m.qfix)
    lower<=upper+1e-6*max(1.0, abs(lower), abs(upper)) || error(
        "Crossed saddle bounds at $key: $lower > $upper; verify slope bounds",
    )
    return (
        sample = Sample(x, q, lower, upper, gx, gq),
        xout = xout,
        masses = JuMP.value.(m.mass),
    )
end

# Exact formula for the scalar lower-envelope LP, as a maximization
# over probability weights on samples. An extreme solution is one sample
# (with Lipschitz extrapolation) or two samples straddling q (interpolation).
# This avoids LP feasibility tolerances on small mass coefficients.
function lower_envelope(cuts, x, q, L)
    a=[s.lower+sum(s.gx[i]*(x[i]-s.x[i]) for i in eachindex(x)) for s in cuts]
    ans=maximum(a[j]-L*abs(q-cuts[j].q) for j in eachindex(cuts))
    for j in eachindex(cuts)
        qj=cuts[j].q
        qj<q || continue
        for k in eachindex(cuts)
            qk=cuts[k].q
            qk>q || continue
            w=(q-qj)/(qk-qj)
            ans=max(ans, (1-w)*a[j]+w*a[k])
        end
    end
    return ans
end

function envelope(store, key, x, q)
    x, q=point(store, x, q)
    cuts=store.cuts[key]
    lower=lower_envelope(cuts, x, q, cost_bound(store, key))
    hi=lp(store)
    L=state_bound(store, key)
    JuMP.@variable(hi, mu)
    JuMP.@variable(hi, -L[i]<=kap[i=eachindex(x)]<=L[i])
    # Center at the evaluation state; mu is the actual envelope value.
    for a in cuts
        JuMP.@constraint(
            hi,
            mu+sum(kap[i]*(a.x[i]-x[i]) for i in eachindex(x))<=a.upper+a.gq*(
                q-a.q
            )
        )
    end
    JuMP.@objective(hi, Max, mu)
    upper=solve!(hi)
    lower<=upper+1e-6*max(1.0, abs(lower), abs(upper)) || error(
        "Crossed child envelopes at $key: x=$x q=$q lower=$lower upper=$upper",
    )
    return upper-lower
end

include("global_cvar_lipschitz.jl")

# Conservative pairwise redundancy of both LP rows. For sample a to be
# removable with witness b, the lower row from b must imply that from a
# for all physical states x and all |lambda| <= Lq, and the upper row from
# b must imply that from a for all q in [0,cap], |kappa_i| <= Lx_i.
# Affine minima are attained at box endpoints. Exact rational arithmetic
# on the stored Float64 inputs certifies candidates; the Float64 screen
# can miss a deletion but cannot authorize one.
function dominance_margins(::Type{T}, a, b, lo, hi, Lx, Lq, cap) where {T}
    lower=T(b.lower)-T(a.lower)-T(Lq)*abs(T(b.q)-T(a.q))
    upper=T(a.upper)-T(b.upper)
    ga=T(a.gq)
    gb=T(b.gq)
    upper+=min(-ga*T(a.q)+gb*T(b.q), ga*(T(cap)-T(a.q))-gb*(T(cap)-T(b.q)))
    for i in eachindex(lo)
        ax=T(a.x[i])
        bx=T(b.x[i])
        ag=T(a.gx[i])
        bg=T(b.gx[i])
        l=T(lo[i])
        h=T(hi[i])
        lower+=min(bg*(l-bx)-ag*(l-ax), bg*(h-bx)-ag*(h-ax))
        upper-=T(Lx[i])*abs(ax-bx)
    end
    return lower, upper
end

function redundant(a, b, store, key)
    if a.x==b.x && a.q==b.q && a.gx==b.gx && a.gq==b.gq
        return b.lower>=a.lower && b.upper<=a.upper
    end
    args=(
        a,
        b,
        store.lo,
        store.hi,
        state_bound(store, key),
        cost_bound(store, key),
        store.cap,
    )
    l, u=dominance_margins(Float64, args...)
    l>=0 && u>=0 || return false
    l, u=dominance_margins(Rational{BigInt}, args...)
    return l>=0 && u>=0
end

mutable struct CutStatistics
    generated::Int
    rejected::Int
    removed::Int
end

function insert_sample!(store, key, a, stats, mode)
    cuts=store.cuts[key]
    stats.generated+=1
    if mode===:dominance
        # Reject if a currently retained witness makes both rows redundant.
        if any(b->redundant(a, b, store, key), cuts)
            stats.rejected+=1
            return false
        end
        # The new sample will be retained, so it is a valid witness for
        # every old sample it dominates. Preserve original order.
        old=length(cuts)
        filter!(b->!redundant(b, a, store, key), cuts)
        stats.removed+=old-length(cuts)
    end
    push!(cuts, a)
    return true
end

function train(
    pg;
    beta,
    optimizer,
    state_bounds,
    state_lipschitz = :auto,
    cost_lipschitz = :auto,
    lipschitz_max_bases = 100_000,
    local_lipschitz = true,
    distortion_bounds = :greedy,
    reuse_bellman = true,
    cut_management = :dominance,
    backward_refinement = true,
    iteration_limit = 200,
    tolerance = 1e-6,
    print_level = 1,
)
    distortion_bounds in (:basis, :greedy) ||
        throw(ArgumentError("distortion_bounds must be :basis or :greedy"))
    cut_management in (:none, :dominance) ||
        throw(ArgumentError("cut_management must be :none or :dominance"))
    pg.objective_sense==MOI.MIN_SENSE || error("Only minimization is supported")
    0 < beta <= 1 || throw(ArgumentError("beta must belong to (0,1]"))
    iteration_limit>=1 && tolerance>0 ||
        throw(ArgumentError("Invalid stopping criteria"))
    pg.most_recent_training_results===nothing ||
        error("Use a fresh untrained PolicyGraph")
    names=sort!(collect(keys(pg.initial_root_state)))
    isempty(names) && error("At least one state is required")
    Set(keys(state_bounds))==Set(names) ||
        error("Provide bounds for each state")
    state_lipschitz===:auto ||
        Set(keys(state_lipschitz))==Set(names) ||
        error("Provide Lipschitz constants for each state or use :auto")
    lo=Float64[state_bounds[k][1] for k in names]
    hi=Float64[state_bounds[k][2] for k in names]
    all(isfinite, lo) && all(isfinite, hi) && all(lo .<= hi) ||
        error("Finite ordered state bounds required")
    x0=[pg.initial_root_state[k] for k in names]
    stages, order, root=snapshot(pg, names, lo, hi)
    cap=1/Float64(beta)
    isfinite(cap) || error("beta is too small")
    auto=nothing
    if state_lipschitz===:auto || cost_lipschitz===:auto
        auto=automatic_lipschitz(
            stages,
            order,
            names,
            lo,
            hi,
            cap;
            need_state = state_lipschitz===:auto,
            need_cost = cost_lipschitz===:auto,
            max_bases = lipschitz_max_bases,
            distortion_bounds = distortion_bounds,
        )
        state_lipschitz===:auto && (state_lipschitz=auto.state_lipschitz)
        cost_lipschitz===:auto && (cost_lipschitz=auto.cost_lipschitz)
        print_level>0 && println(
            "Automatic Lipschitz bounds: state=$state_lipschitz, distortion=$cost_lipschitz",
        )
    end
    lx=Float64[state_lipschitz[k] for k in names]
    lq=Float64(cost_lipschitz)
    all(isfinite, lx) && all(lx .>= 0) && isfinite(lq) && lq>=0 ||
        error("Finite nonnegative Lipschitz constants required")
    node_lx=local_lipschitz && auto!==nothing ? auto.node_state_bounds :
            Dict{Any,Vector{Float64}}()
    node_lq=local_lipschitz && auto!==nothing ? auto.node_cost_bounds :
            Dict{Any,Float64}()
    store=Store(
        stages,
        Dict{Any,Vector{Sample}}(),
        names,
        lo,
        hi,
        lx,
        lq,
        node_lx,
        node_lq,
        cap,
        optimizer,
        root,
        x0,
    )
    point(store, x0, 1.0)
    cache=BellmanCache(reuse_bellman)
    cut_stats=CutStatistics(0, 0, 0)
    # Bottom-up initialization with one-stage Bellman LPs, not subtree solves.
    for key in order
        a=bellman(store, key, (lo+hi)/2, store.cap/2, cache).sample
        store.cuts[key]=[a]
        cut_stats.generated+=1
    end
    trace=NamedTuple[]
    converged=false
    for it in 1:iteration_limit
        ret=bellman(store, root, x0, 1.0, cache)
        s=ret.sample
        gap=s.upper-s.lower
        if !isempty(trace)
            s.lower>=last(trace).lower-1e-5 || error("Lower bound decreased")
            s.upper<=last(trace).upper+1e-5 || error("Upper bound increased")
        end
        push!(
            trace,
            (iteration = it, lower = s.lower, upper = s.upper, gap = gap),
        )
        print_level>0 && println(
            "Global CVaR iteration $it | lower=$(s.lower) | upper=$(s.upper) | gap=$gap",
        )
        if gap<=tolerance
            converged=true
            break
        end
        it==iteration_limit && break
        # Algorithm 4.2 problem-child selection at the crossed state.
        key=root
        visited=Tuple{Any,Vector{Float64},Float64}[]
        while !isempty(store.stages[key].children)
            kids=store.stages[key].children
            scores=[
                p*max(0.0, envelope(store, k, ret.xout, ret.masses[j])) for
                (j, (k, p)) in enumerate(kids)
            ]
            j=argmax(scores)
            key=kids[j][1]
            ret=bellman(store, key, ret.xout, ret.masses[j], cache)
            insert_sample!(store, key, ret.sample, cut_stats, cut_management)
            backward_refinement &&
                push!(visited, (key, copy(ret.sample.x), ret.sample.q))
        end
        # Re-evaluate the visited ancestors in reverse order, using the
        # new downstream samples. The terminal sample is already exact.
        if backward_refinement
            for i in (length(visited)-1):-1:1
                k, x, q=visited[i]
                a=bellman(store, k, x, q, cache).sample
                insert_sample!(store, k, a, cut_stats, cut_management)
            end
        end
    end
    result=(
        converged = converged,
        lower_bound = last(trace).lower,
        upper_bound = last(trace).upper,
        trace = trace,
        store = store,
        bellman_statistics = (
            reuse = reuse_bellman,
            models_built = cache.builds,
            lp_solves = cache.solves,
            appended_rows = cache.appended_rows,
            deleted_rows = cache.deleted_rows,
        ),
        cut_statistics = (
            mode = cut_management,
            generated = cut_stats.generated,
            rejected = cut_stats.rejected,
            removed = cut_stats.removed,
            retained = sum(length, values(store.cuts)),
        ),
        refinement = (backward = backward_refinement,),
        lipschitz = (
            state = Dict(k=>lx[i] for (i, k) in enumerate(names)),
            distortion = lq,
            automatic = auto,
        ),
    )
    print_level>0 &&
        println("Bellman LP statistics: ", result.bellman_statistics)
    print_level>0 && println("Saddle cut statistics: ", result.cut_statistics)
    pg.ext[:global_cvar_baucke]=result
    return result
end
end

"""
    train_global_cvar(model::PolicyGraph; beta, optimizer, state_bounds,
        state_lipschitz=:auto, cost_lipschitz=:auto, lipschitz_max_bases=100_000, local_lipschitz=true, distortion_bounds=:greedy,
        reuse_bellman=true, cut_management=:dominance, backward_refinement=true, iteration_limit=200, tolerance=1e-6,
        print_level=1)

Experimental Baucke saddle-envelope solver for global upper-tail CVaR of
total cost on a finite acyclic continuous linear PolicyGraph. beta is the
tail probability. Supply a common box containing every reachable state.
By default conservative global Lipschitz constants are computed by exact
row-basis enumeration; manual constants can be supplied for larger LPs.
The enumeration budget limits row subsets per stage. Automatically computed
node-specific constants are used by default; set local_lipschitz=false to
use their global maxima. Manual constants always apply uniformly. For automatic
distortion bounds, :greedy uses signed dual bases and feasible immediate-cost
minimizing policies; :basis restores the previous absolute basis bound.
Bellman LPs are reused within training by default; set reuse_bellman=false
to rebuild each LP for comparison. By default paired saddle samples are
removed only by a global pairwise dominance certificate. Set
cut_management=:none to retain every sample. Backward refinement propagates
new samples back along the visited trajectory; set backward_refinement=false
for the original forward-only algorithm. Relatively complete recourse on that box is required. Bounds are conditional
on these assumptions. The result is a saddle value bracket; standard
SDDP.train/simulate are not modified. Use recover_global_cvar_policy for policy extraction.
"""
function train_global_cvar(model::PolicyGraph; kwargs...)
    return GlobalCVaRBaucke.train(model; kwargs...)
end
