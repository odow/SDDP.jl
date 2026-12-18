# Copyright (c) 2017-26: Oscar Dowson and SDDP.jl contributors.
#
# This Source Code Form is subject to the terms of the Mozilla Public License,
# v2.0. If a copy of the MPL was not distributed with this file, You can obtain
# one at http://mozilla.org/MPL/2.0/.

# Automatic conservative Lipschitz bounds for continuous finite-horizon LPs.
# Included in GlobalCVaRBaucke, uses its native Stage snapshots.
import LinearAlgebra

const _Exact = Rational{BigInt}
_exact(x::Real) = rationalize(BigInt, Float64(x); tol = 0)
_exact(x::_Exact) = x

# Upper round when returning exact rational bounds to the Float64 trainer.
function _round_up(x::_Exact)
    y=Float64(x)
    isfinite(y) ||
        error("Automatic Lipschitz bound overflow; supply manual bounds")
    if _exact(y)<x
        y=nextfloat(y)
    end
    isfinite(y) ||
        error("Automatic Lipschitz bound overflow; supply manual bounds")
    return y
end

# Unique normalized row normals. Keep the largest absolute normalized RHS
# for each normal, including variable state RHSs. This deliberately relaxes
# signs and feasibility when bounding dual solutions, never restricts them.
function _normals(s::Stage, lo, hi; fix_outgoing = false)
    n=length(s.c)
    rows=Vector{Vector{_Exact}}()
    rhs=_Exact[]
    ids=Dict{Tuple,Int}()
    function add(row, b)
        v=_exact.(row)
        firstnz=findfirst(!iszero, v)
        firstnz===nothing && return 0
        scale=v[firstnz]
        v./=scale
        key=Tuple(v)
        bb=abs(_exact(b)/scale)
        if haskey(ids, key)
            j=ids[key]
            rhs[j]=max(rhs[j], bb)
            return j
        end
        push!(rows, v)
        push!(rhs, bb)
        ids[key]=length(rows)
        return length(rows)
    end
    for i in eachindex(s.b)
        add(s.A[i, :], s.b[i])
    end
    for i in eachindex(s.d)
        add(s.E[i, :], s.d[i])
    end
    incoming=Int[]
    for (i, j) in enumerate(s.incoming)
        row=zeros(n)
        row[j]=1
        push!(incoming, add(row, max(abs(lo[i]), abs(hi[i]))))
    end
    if fix_outgoing
        for (i, j) in enumerate(s.outgoing)
            row=zeros(n)
            row[j]=1
            add(row, max(abs(lo[i]), abs(hi[i])))
        end
    end
    return (
        matrix = reduce(vcat, permutedims.(rows)),
        rhs = rhs,
        incoming = incoming,
    )
end

# Exact rank and a set of independent columns. Keeping these same pivot
# columns for all row bases gives a square nonsingular submatrix per basis.
function _pivot_columns(A)
    M=copy(A)
    m, n=size(M)
    piv=Int[]
    k=1
    for j in 1:n
        k>m && break
        t=findfirst(i->!iszero(M[i, j]), k:m)
        t===nothing && continue
        i=k+t-1
        tmp=copy(M[k, :])
        M[k, :]=M[i, :]
        M[i, :]=tmp
        M[k, :]./=M[k, j]
        for i in (k+1):m
            a=M[i, j]
            iszero(a) || (M[i, :].-=a .* M[k, :])
        end
        push!(piv, j)
        k+=1
    end
    return piv
end

# Visit all row bases, using exact rational arithmetic. A feasible dual
# optimum of an LP can be represented on a linearly independent set of
# normals, extended if needed with zero basic coefficients.
function _foreach_basis(f, A, max_bases)
    columns=_pivot_columns(A)
    r=length(columns)
    m=size(A, 1)
    count=binomial(BigInt(m), r)
    count<=max_bases || error(
        "Automatic Lipschitz enumeration needs $count row subsets (limit $max_bases). " *
        "Raise lipschitz_max_bases for small LPs or supply manual bounds.",
    )
    R=A[:, columns]
    I=Vector{Int}(undef, r)
    visited=0
    function visit(k, start)
        if k>r
            N=Matrix(transpose(R[I, :]))
            invN=try
                LinearAlgebra.inv(N)
            catch e
                e isa LinearAlgebra.SingularException || rethrow()
                return
            end
            f(I, columns, invN)
            visited+=1
            return
        end
        for j in start:(m-r+k)
            I[k]=j
            visit(k+1, j+1)
        end
    end
    visit(1, 1)
    visited>0 || error("No independent row basis found")
    return (candidates = Int(count), bases = visited)
end

# Weighted adjustment bound:
# min sum(w_j |delta_j|) subject to A*delta>=b-A*v,
# E*delta=0 and delta_in=x'-x. Its dual stationarity vector g is
# in [-w,w]. For a dual basis the incoming coefficient is bounded by
# the weighted absolute row sum of the inverse. Thus the bound holds
# uniformly for all feasible physical v and all feasible incoming x'.
function _adjustment_bound(s, lo, hi, w, max_bases)
    data=_normals(s, lo, hi)
    W=_exact.(w)
    L=fill(zero(_Exact), length(s.incoming))
    stat=_foreach_basis(data.matrix, max_bases) do ids, columns, invN
        for (i, j) in enumerate(data.incoming)
            row=findfirst(==(j), ids)
            row===nothing && continue
            b=sum(abs(invN[row, k])*W[columns[k]] for k in eachindex(columns))
            L[i]=max(L[i], b)
        end
    end
    # Fixed dimensions never vary on the declared domain.
    for i in eachindex(L)
        lo[i]==hi[i] && (L[i]=zero(_Exact))
    end
    return (_round_up.(L), stat)
end

# Bound the absolute optimal raw stage cost for every feasible (x,xout).
# Both state vectors are fixed in the physical LP, and its dual objective
# is bounded by the maximum over row bases of the absolute RHS products.
# Feasible and finite recourse is still a modeling assumption.
function _stage_abs_cost(s, lo, hi, max_bases)
    data=_normals(s, lo, hi; fix_outgoing = true)
    A=data.matrix
    c=_exact.(s.c)
    length(_pivot_columns(vcat(A, permutedims(c))))==length(
        _pivot_columns(A),
    ) || error(
        "Stage objective outside the physical normal span: unbounded stage cost",
    )
    M=zero(_Exact)
    stat=_foreach_basis(A, max_bases) do ids, columns, invN
        multipliers=invN*c[columns]
        b=sum(abs(multipliers[k])*data.rhs[ids[k]] for k in eachindex(ids))
        return M=max(M, b)
    end
    return (_round_up(abs(_exact(s.c0))+M), stat)
end

# Signed dual-basis bounds on the optimal *immediate* stage cost with
# incoming state fixed, outgoing state free within the declared box.
# For feasible x the optimum is the maximum of the affine objectives of
# sign-feasible dual bases. Each affine objective is bounded exactly over
# the box. Duplicate constraint rows are removed without changing the LP.
function _stage_greedy_cost_range(s, lo, hi, max_bases)
    n=length(s.c)
    D=length(lo)
    rows=Vector{Vector{_Exact}}()
    rhs=_Exact[]
    slopes=Vector{Vector{_Exact}}()
    nonnegative=Bool[]
    seen=Set{Any}()
    function add(row, b, g, nonneg)
        v=_exact.(row)
        bb=_exact(b)
        gg=_exact.(g)
        any(!iszero, v) || return
        key=(Tuple(v), bb, Tuple(gg), nonneg)
        key in seen && return
        push!(seen, key)
        push!(rows, v)
        push!(rhs, bb)
        push!(slopes, gg)
        return push!(nonnegative, nonneg)
    end
    for i in eachindex(s.b)
        add(s.A[i, :], s.b[i], zeros(D), true)
    end
    for i in eachindex(s.d)
        add(s.E[i, :], s.d[i], zeros(D), false)
    end
    for (i, j) in enumerate(s.incoming)
        row=zeros(n)
        row[j]=1
        g=zeros(D)
        g[i]=1
        add(row, 0.0, g, false)
    end
    A=reduce(vcat, permutedims.(rows))
    c=_exact.(s.c)
    length(_pivot_columns(vcat(A, permutedims(c))))==length(
        _pivot_columns(A),
    ) || error(
        "Stage objective outside the physical normal span: unbounded stage cost",
    )
    lower=nothing
    upper=nothing
    feasible_bases=0
    l=_exact.(lo)
    h=_exact.(hi)
    stat=_foreach_basis(A, max_bases) do ids, columns, invN
        y=invN*c[columns]
        any(nonnegative[ids[k]] && y[k]<0 for k in eachindex(ids)) && return
        feasible_bases+=1
        b=_exact(s.c0)+sum(y[k]*rhs[ids[k]] for k in eachindex(ids))
        g=[sum(y[k]*slopes[ids[k]][i] for k in eachindex(ids)) for i in 1:D]
        mn=b+sum(min(g[i]*l[i], g[i]*h[i]) for i in 1:D)
        mx=b+sum(max(g[i]*l[i], g[i]*h[i]) for i in 1:D)
        lower=lower===nothing ? mn : max(lower, mn)
        return upper=upper===nothing ? mx : max(upper, mx)
    end
    feasible_bases>0 ||
        error("No sign-feasible dual basis; check bounded stage recourse")
    return (
        -_round_up(-lower),
        _round_up(upper),
        merge(stat, (feasible_bases = feasible_bases,)),
    )
end

function automatic_lipschitz(
    stages,
    order,
    names,
    lo,
    hi,
    cap;
    need_state = true,
    need_cost = true,
    max_bases = 100_000,
    distortion_bounds = :greedy,
)
    max_bases>=1 || throw(ArgumentError("lipschitz_max_bases must be positive"))
    distortion_bounds in (:basis, :greedy) ||
        throw(ArgumentError("distortion_bounds must be :basis or :greedy"))
    local_x=Dict{Any,Vector{Float64}}()
    local_q=Dict{Any,Float64}()
    diagnostics=Dict{Any,NamedTuple}()
    path_min=Dict{Any,Float64}()
    path_max=Dict{Any,Float64}()
    for key in order
        s=stages[key]
        # All weights are rounded upward before use in the exact basis bound.
        xstat=nothing
        qstat=nothing
        if need_state
            w=[_exact(cap)*abs(_exact(c)) for c in s.c]
            for (kid, p) in s.children, (i, j) in enumerate(s.outgoing)
                w[j]+=_exact(p)*_exact(local_x[kid][i])
            end
            local_x[key], xstat=_adjustment_bound(s, lo, hi, w, max_bases)
        end
        if need_cost
            if distortion_bounds===:basis
                m, qstat=_stage_abs_cost(s, lo, hi, max_bases)
                downstream=isempty(s.children) ? 0.0 :
                           maximum(local_q[k] for (k, _) in s.children)
                local_q[key]=_round_up(_exact(m)+_exact(downstream))
            else
                a, b, qstat=_stage_greedy_cost_range(s, lo, hi, max_bases)
                # All policies have cumulative cost >= path_min; the feasible
                # immediate-cost-minimizing policy has cost <= path_max.
                # V(x,0)=0, V is concave in q, V(x,q)<=q*path_max, and
                # V(x,q)-q*path_min is nondecreasing. Hence every secant in
                # q lies between these constants, including at the endpoints.
                da=isempty(s.children) ? 0.0 :
                   minimum(path_min[k] for (k, _) in s.children)
                db=isempty(s.children) ? 0.0 :
                   maximum(path_max[k] for (k, _) in s.children)
                path_min[key]=-_round_up(-(_exact(a)+_exact(da)))
                path_max[key]=_round_up(_exact(b)+_exact(db))
                local_q[key]=max(abs(path_min[key]), abs(path_max[key]))
            end
        end
        diagnostics[key]=(state_bases = xstat, cost_bases = qstat)
    end
    return (
        state_lipschitz = need_state ?
                          Dict(
            k=>maximum(v[i] for v in values(local_x)) for
            (i, k) in enumerate(names)
        ) : nothing,
        cost_lipschitz = need_cost ? maximum(values(local_q)) : nothing,
        node_state_bounds = local_x,
        node_cost_bounds = local_q,
        diagnostics = diagnostics,
        distortion_bounds = distortion_bounds,
        path_cost_lower = path_min,
        greedy_path_cost_upper = path_max,
    )
end
