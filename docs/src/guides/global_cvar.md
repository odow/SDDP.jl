# Global CVaR of total cost (experimental)

!!! warning
    This feature is experimental. It is not a new local risk measure for
    `SDDP.train`. It uses a separate saddle-envelope solver and policy recovery
    procedure. The API and implementation are open to revision.

## The objective

For an admissible nonanticipative policy with total cost
``C=\sum_{t=1}^T c_t``, the objective is to minimize

```math
\operatorname{CVaR}_{\beta}(C)
=\min_{\eta\in\mathbb R}
\left\{\eta+\frac{1}{\beta}\mathbb E[(C-\eta)_+]\right\}.
```

Here ``0<\beta\leq 1`` is the upper-tail **probability**, not the confidence
level. For example, `beta = 0.25` averages the largest quarter of total costs,
with fractional mass at a quantile for discrete distributions. At `beta = 1`
the objective is expected total cost.

This differs from applying `SDDP.AVaR(beta)` as the risk measure at every
node, which gives a nested risk measure. Global CVaR applies the risk
measure only once, to the distribution of the sum of costs.

## A two-stage example

Choose two stocks before observing which product is demanded. The products
share a capacity of 4. Demand is either 4 units of the first product
(probability 0.75) or 4 units of the second (probability 0.25).
Each stock unit costs 1 and each shortage costs 3.

```julia
using SDDP, HiGHS, Random

function build_model()
    return SDDP.LinearPolicyGraph(
        stages = 2,
        sense = :Min,
        lower_bound = 0.0,
        optimizer = HiGHS.Optimizer,
    ) do sp, t
        @variable(sp, 0 <= a <= 4, SDDP.State, initial_value = 0.0)
        @variable(sp, 0 <= b <= 4, SDDP.State, initial_value = 0.0)
        if t == 1
            @constraint(sp, a.out + b.out <= 4)
            SDDP.@stageobjective(sp, a.out + b.out)
        else
            @constraint(sp, a.out == a.in)
            @constraint(sp, b.out == b.in)
            @variable(sp, short[1:2] >= 0)
            @variable(sp, demand[1:2])
            @constraint(sp, short[1] >= demand[1] - a.in)
            @constraint(sp, short[2] >= demand[2] - b.in)
            SDDP.parameterize(
                sp,
                [(4.0, 0.0), (0.0, 4.0)],
                [0.75, 0.25],
            ) do w
                fix(demand[1], w[1]; force = true)
                fix(demand[2], w[2]; force = true)
            end
            SDDP.@stageobjective(sp, 3 * sum(short))
        end
    end
end

model = build_model()
result = SDDP.train_global_cvar(
    model;
    beta = 0.25,
    optimizer = HiGHS.Optimizer,
    state_bounds = Dict(:a => (0.0, 4.0), :b => (0.0, 4.0)),
    iteration_limit = 100,
    tolerance = 1e-6,
    print_level = 0,
)

policy = SDDP.recover_global_cvar_policy(model)
evaluation = SDDP.evaluate_global_cvar_policy(policy)

@assert result.converged
@assert isapprox(result.lower_bound, 10.0; atol = 1e-6)
@assert isapprox(result.upper_bound, 10.0; atol = 1e-6)
@assert isapprox(evaluation.cvar, 10.0; atol = 1e-6)

trajectories = SDDP.simulate_global_cvar(
    policy,
    1000;
    rng = MersenneTwister(42),
)
statistics = SDDP.global_cvar_statistics(policy, trajectories)
```

The solution purchases two units of each product and incurs exactly 10
in total cost regardless of the demand. If the example is retrained from a
fresh graph with `beta = 1`, the optimal expected cost is 7, attained by
purchasing four units of the first product. Its worst-quarter cost is 16.

## Training and policy evaluation

- `result.lower_bound` and `result.upper_bound` bracket the optimal saddle
  value, up to numerical tolerances and conditional on the assumptions below.
- `result.converged` is true if the absolute bracket width meets `tolerance`.
  An iteration limit may leave a nonzero gap.
- `result.trace` contains the root bound history; `result.cut_statistics`,
  `result.bellman_statistics`, and `result.lipschitz` expose diagnostics.
  The numerical store is internal and must not be modified.
- Exact policy evaluation enumerates the nominal paths (limited by
  `max_paths`). Its feasible policy cost is an upper bound on the optimal
  objective. It can differ from the saddle upper bound.
- Simulation uses nominal probabilities, not adversarial probabilities.
  Its empirical CVaR is a statistical estimate, **not** a certified upper
  bound. Stage records include physical states, raw costs, residual thresholds,
  and variable name/value pairs.
- Policy recovery uses the upper saddle envelope's partial conjugate to
  obtain a nonanticipative policy. It does not require observing the
  adversary's likelihood ratio.

## Model assumptions and limitations

The current implementation supports finite, acyclic, fully observed
policy graphs with scalar linear or affine costs and continuous linear
subproblems. Transition and noise probabilities must be nonnegative and
sum to one at each nonterminal stage. All nodes must use the same physical
state names.

Use a fresh graph with no ordinary SDDP cuts. The supplied `state_bounds`
must contain all feasible states relevant to the intended problem;
the solver constrains outgoing states to the supplied box. Relatively
complete recourse and finite optimal values must hold on that box, including
states that may be unreachable under the optimal policy. The solver does
not prove complete recourse. The LP optimizer must provide primal and dual
solutions. Objective states, belief states, integer or nonlinear stages,
discounted/implicit termination arcs, cycles, optimization hooks and
custom Bellman functions are not supported.

By default, the solver computes conservative Lipschitz bounds using exact
rational row-basis enumeration for each numerical stage LP. The LP
optimization itself uses floating-point arithmetic. Enumeration is
combinatorial: `lipschitz_max_bases` is a per-stage-subset limit, not a time
limit. For larger models, the user may supply justified `state_lipschitz`
(a dictionary) and `cost_lipschitz` (a scalar). Underestimating these
constants can invalidate the bounds. There is no automatic certificate
for user-supplied constants.

The solver currently uses a deterministic trajectory and problem-child
selection, an LP cache, globally certified pairwise sample dominance,
and backward refinement. It does not use the sampled forward/backward
pass, parallel execution, stopping rules or cut serialization from
ordinary SDDP training. Those features would require additional integration.

## Saddle formulation

For global CVaR, introduce a likelihood-ratio state ``q`` with
``0\leq q\leq 1/\beta`` and initial mass 1. Conditional on the
current history, admissible successor likelihood ratios satisfy
``\sum_j p_j q_j=q``. A post-observation stage with incoming physical
state ``x`` solves a convex-concave Bellman problem of the form

```math
V_i(x,q)=\min_{u\in U_i(x)}
\max_{\substack{0\leq q_j\leq 1/\beta\\
                     \sum_j p_jq_j=q}}
\left[q\,c_i(x,u)+\sum_j p_j V_j(x'_i,q_j)\right].
```

The terminal function is ``q\min_{u\in U_i(x)}c_i(x,u)``. The
virtual root averages successor functions subject to the same conservation
constraint and fixed initial likelihood ratio 1. The value functions are
convex in the physical state and concave in the distortion state;
ordinary convex lower cuts alone are insufficient.

The implementation uses paired upper and lower saddle envelopes based
on the approach of Baucke, Downward and Zakeri, [A deterministic algorithm
for solving stochastic minimax dynamic programmes](https://optimization-online.org/2018/01/6449/).
Its adaptations include likelihood-ratio states, native policy graph
snapshots, deterministic bound refinement, Lipschitz
certification and policy extraction. The full finite path distribution
is not constructed during training.
