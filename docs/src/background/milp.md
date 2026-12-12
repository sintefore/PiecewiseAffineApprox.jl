# MILP

[`MILP`](@ref) finds the best convex fit for a given number of planes by
mixed-integer linear programming, following Toriello & Vielma (2012). It is
the method of choice for small data sets where every plane counts, and a
reference to judge the heuristics against.

## Which points share a plane?

Once the points of each plane are known, each plane is an easy fit. But there
are ``K^N`` ways to assign ``N`` points to ``K`` planes, and a natural guess is
often far from the best:

| Equal groups of consecutive points | Optimal assignment from the MILP |
|:--:|:--:|
| ![Equal groups of six points, each with a fitted line](../assets/figures/milp_assign_naive.png) | ![The optimal assignment of the points to planes](../assets/figures/milp_assign_opt.png) |
| Mean absolute error 0.169 | Mean absolute error 0.143 (−15%) |

*24 noisy points and 4 planes. The colours show the plane of each point.*

The MILP searches all assignments implicitly, with one binary variable for
each point and plane.

## The formulation

For each data point ``(x_p, z_p)`` and plane ``k``, with the plane
coefficients ``a_k, b_k``, the value ``\hat z_p`` of the approximation at the
point and the binary ``u_{pk}`` for point ``p`` using plane ``k``:

```math
\begin{aligned}
\hat z_p &\ge a_k^\top x_p + b_k && \text{for all } k && \text{(never below a plane)} \\
\hat z_p &\le a_k^\top x_p + b_k + M_p (1 - u_{pk}) && \text{for all } k && \text{(equal to the assigned plane)} \\
\textstyle\sum_k u_{pk} &= 1 && && \text{(exactly one plane per point)}
\end{aligned}
```

![The plane values at one point, with the approximation on the active plane](../assets/figures/milp_formulation.png)

The objective minimizes the deviation between ``\hat z_p`` and ``z_p`` in the
`metric`: the sum of absolute deviations (`:l1`, the default), the largest
deviation (`:max`), or the sum of squares (`:l2`, a mixed-integer quadratic
program, which needs a solver that handles those; HiGHS does not). The option
`strict` adds constraints: with `:outer` every plane lies below every data
point, and with `:inner` the approximation lies above every data point.

| `metric = :l1` | `metric = :max` | `strict = :outer` | `strict = :inner` |
|:--:|:--:|:--:|:--:|
| ![Fit with the sum of absolute errors](../assets/figures/milp_metric_l1.png) | ![Fit with the largest error](../assets/figures/milp_metric_max.png) | ![All planes below the data](../assets/figures/milp_strict_outer.png) | ![The approximation above the data](../assets/figures/milp_strict_inner.png) |
| The outlier (circled) is ignored. | The outlier pulls the whole fit. | All planes below every point. | Above every point. |

## Big-M values from the data

``M_p`` must be large enough to cover the distance from point ``p`` down to the
lowest plane. Too small a value cuts off the optimum, and too large a value
weakens the relaxation. The values are computed for each point from the data,
scaled to the unit box:

1. **Candidates.** Lines through neighbouring points with no point in between,
   and in two variables, planes through triangles of points with no point
   inside, skipping slivers.
2. **Per point.** ``M_p`` is the largest drop from point ``p`` down to a
   candidate, plus 10%, then doubled.
3. **Safe for the start.** ``M_p`` is never smaller than the gap of the warm
   start at that point. With more than two variables, the warm start gives the
   values.
4. **Adaptive.** If a big-M constraint is tight for a plane that is not
   active, all ``M_p`` are doubled and the MILP solved again, up to three
   times while the objective improves.
   With more than two variables, too small values do not always show as a
   tight constraint, and the values are doubled until the objective no
   longer improves, which takes at least one more solve.

These values are heuristic. With the tightening described under
[Well-behaved solutions](@ref), they are never larger than values that are
known to be safe.

![Candidate lines and the big-M value of one point](../assets/figures/milp_bigm.png)

### Indicator constraints

With `formulation = :indicator`, the big-M constraints are replaced by
indicator constraints on the distance ``s_{pk}`` from the approximation down
to each plane,

```math
s_{pk} = \hat z_p - a_k^\top x_p - b_k \ge 0, \qquad
u_{pk} = 1 \implies s_{pk} \le 0 ,
```

so no heuristic big-M values are needed, none can cut off the optimum, and
the problem is solved once. How the constraints are handled is left to the
solver, which typically derives big-M values of its own from the bounds on
the variables, or branches on the constraints. With the tightening described
under [Well-behaved solutions](@ref), the limit for ``M_p`` is given as an
upper bound on ``s_{pk}``, while the bounds on the planes are left out.

This is intended for solvers with native indicator constraints, such as
Gurobi, Xpress, CPLEX and SCIP. For solvers without them, such as HiGHS,
MathOptInterface reformulates the constraints to big-M constraints with the
bounds on ``s_{pk}`` as big-M values, which requires the tightening. The
limits of the tightening are safe but can be very large, in particular with
more than two variables where many subsets of points are close to a
hyperplane. The solver can then satisfy the big-M constraints with binary
variables that are within its integrality tolerance of one, and the result is
unreliable. A warning is given when the solution violates the indicator
constraints.

## A heuristic warm start

With `warmstart = true` (the default), two heuristic fits are tried: a least
squares [`Cluster`](@ref) fit and, in one variable, an [`Interpol`](@ref) fit
in the same metric. They are shifted if needed to satisfy `strict`, and the
best is passed to the solver as a starting solution. Its error ``r`` also
bounds the deviation at every point, ``|\hat z_p - z_p| \le r``, which tightens
the model. The warm start is required for more than two variables.

![The Cluster and Interpol starts against the MILP optimum](../assets/figures/milp_warmstart.png)

## Breaking symmetry in one variable

Relabelling the planes gives ``K!`` equivalent solutions. In one variable, the
planes are sorted by slope, and then the active plane can only change in one
direction along ``x``: the points of each plane are consecutive, a staircase.
Requiring this removes the equivalent solutions, and speeds up the solver
considerably.

![The assignment of sorted points to planes forms a staircase](../assets/figures/milp_staircase.png)

| Planes | Solve time with symmetry breaking | Without |
|:--|:--|:--|
| 4 | 1.1 s | > 60 s (time limit) |
| 5 | 1.9 s | > 60 s |
| 6 | 11.7 s | > 60 s |

*40 points, metric `:l1`, HiGHS on a laptop. Indicative only.*

## Well-behaved solutions

A plane that is active in fewer than ``D + 1`` points, with ``D`` variables, is
not determined by the data: it can be tilted until it meets more points,
without changing the approximation in any data point. Ploussard, Li &
Pavičević (2025) call a solution *well-behaved* when every plane is fixed by
``D + 1`` points, show that every solution has a well-behaved version, and use
this to tighten the formulation. Their model is for a difference of convex
functions, and the convex fit here is the special case where the concave part
is a single plane fixed to zero. With a warm start, the option `tighten`
selects what is used:

1. **Limits for the big-M values** (`:bounds`, the default). A plane of a well-behaved solution passes
   through ``D + 1`` points with values at most ``r`` from the data, where
   ``r`` is the error of the warm start. The lowest such plane, over all
   subsets of ``D + 1`` points, gives a value of ``M_p`` that cannot cut off
   the optimum. The values from the data above are heuristic, and are never
   increased beyond these limits.
2. **Bounds on the planes** (`:bounds`). In the same way, the steepest and the
   highest and lowest of the planes through the subsets bound the
   coefficients ``a_k`` and ``b_k``.
3. **Points per plane** (`:points`, in addition to the bounds). Every plane is
   active in at least ``D + 1`` points, ``\sum_p u_{pk} \ge D + 1``. A point
   on the boundary between planes belongs to all of them, so a point is
   assigned to *at least* one plane, ``\sum_k u_{pk} \ge 1``, and in one
   variable the staircase below is adapted to points with several planes.

The warm start is replaced by its well-behaved version, found with one small
linear program per plane. `tighten = :none` turns the tightening off.

Branch-and-bound nodes to prove optimality with HiGHS, which unlike the solve
time do not depend on the load of the machine:

| Data, planes, metric | `:none` | `:bounds` | `:points` |
|:--|--:|--:|--:|
| 1 variable, 60 noisy points, 5, `:l1` | 3 701 | 4 581 | 5 921 |
| 1 variable, 60 noisy points, 5, `:max` | 1 014 | 1 | 107 |
| 2 variables, 5 × 5 grid, 5, `:l1` | 35 570 | 24 041 | 37 804 |
| 2 variables, 5 × 5 grid, 5, `:max` | 543 | 701 | 570 |
| 2 variables, 25 scattered points, 4, `:l1` | 27 634 | 2 352 | 7 517 |
| 2 variables, 25 scattered points, 4, `:max` | 1 607 | 480 | 414 |
| 2 variables, 6 × 6 grid, 4, `:l1` | > 70 232 (time limit) | 37 062 | 20 360 |
| 2 variables, 6 × 6 grid, 4, `:max` | 4 654 | 799 | 891 |
| 3 variables, 20 scattered points, 3, `:l1` | 2 412 | 967 | 747 |
| 3 variables, 20 scattered points, 3, `:max` | 199 | 76 | 390 |

*The optimal value is the same in all columns. Indicative only.*

The bounds help most on the harder problems and seldom hurt, and are the
default. The constraints on the points per plane, the most effective strategy
in the paper (with Gurobi), help further on some of the larger problems but
not consistently.

The number of subsets grows as ``N^{D+1}``, and the tightening is skipped when
enumerating them is too much work, and when the points lie in a line or plane
of lower dimension. Of the other strategies in the paper, sorting the planes
by slope is used in one variable only, as the authors found it to slow down
the solver in more variables.

## Two or more variables

The formulation is the same for any number of variables, only the big-M values
are computed differently. The cost grows quickly with the data: proving
optimality took 27 s for 25 points and 4 planes in two variables, while 36
points and 5 planes were not solved to optimality within 120 s.

| Regions where each plane is active | Fitted surface |
|:--:|:--:|
| ![The regions of the domain where each plane is active](../assets/figures/milp_2d_regions.png) | ![The fitted surface, coloured by plane](../assets/figures/milp_2d_surface.png) |

## The price of optimality

The model has one binary variable per point and plane, so the solve time grows
quickly with both:

| Points | 3 planes | 5 planes | 7 planes |
|:--|:--|:--|:--|
| 10 | 0.2 s | 0.2 s | 0.8 s |
| 20 | 0.3 s | 0.9 s | 3.9 s |
| 40 | 0.5 s | 2.9 s | 34 s |
| 80 | 1.6 s | 17 s | > 60 s |
| 160 | 8.0 s | > 60 s | > 60 s |

*Time to fit, including the warm start, metric `:l1`, HiGHS on a laptop.
Indicative only.*

The total time is limited by `maxtime` (default 60 s). At the limit, the best
solution found is returned with a warning. The `details` of the
[`FitResult`](@ref) from [`fit`](@ref) report the `status`, `objective`,
`relative_gap`, `nodes`, `big_M_rounds`, `solve_time`, `tightened` and `formulation`; the gap shows how far the
result may be from optimal.

## When to use MILP

**Good for** small data sets of tens of points, few planes where every plane
counts, fits that must stay on one side of the data, and as a reference for
the heuristics.

**Consider instead** [`Interpol`](@ref) for one variable (fast, and exact for
its search space), [`Cluster`](@ref) for many points or variables, and
[`Progressive`](@ref) when you know the accuracy you need.

`Select(MILP(; optimizer, planes = 6); criterion = :tolerance, tolerance = 0.01)`
finds the fewest planes within a tolerance, see
[Choose the number of planes](@ref).
