# Optimal convex approximation using mixed integer optimization
function _fit(options::MILP, input::FunctionEvaluations{D}) where {D}
    _validate(options)
    # Solve on normalized data, to make the solver tolerances, big-M values
    # and margins independent of the scale of the data
    normalized, n = _normalize(input)
    a, b, details = _milp(normalized, options)
    pwa = PWAFunc{Convex,D}([Plane(Tuple(a[:, k]), b[k]) for k ∈ axes(a, 2)])
    return _denormalize(pwa, n), details
end

supported_metrics(::MILP) = (:l1, :l2, :max)

# Maximum number of times the big-M values are doubled when they may cut off
# the optimal solution
const _MILP_BIG_M_ROUNDS = 3

# Solve the MILP for the (normalized) input, returning the plane coefficients
# as a D × K matrix a and a vector b. The initial big-M values Mᵖ, the
# maximum number of times they are doubled, whether to add symmetry
# breaking constraints and how to tighten the formulation (see
# _milp_tightening) can be given for testing.
function _milp(
    input::FunctionEvaluations{D},
    options::MILP;
    Mᵖ = nothing,
    rounds = _MILP_BIG_M_ROUNDS,
    symmetry = true,
    tighten = options.tighten,
    formulation = options.formulation,
) where {D}
    x = input.points
    z = input.values
    𝒫 = eachindex(x)
    𝒦 = 1:options.planes
    ℐₚ = 1:D

    # A heuristic solution is used as a start for the solver, to bound the
    # deviation of the approximation from the data, and to make sure that the
    # big-M values do not cut it off
    start =
        options.warmstart ?
        _milp_start(input, options; tighten = tighten != :none) : nothing

    # Tightening of the formulation to well-behaved solutions, where every
    # plane is active in at least D + 1 points (Ploussard et al., 2025). It
    # needs the bound on the deviation from the start.
    tight =
        tighten != :none && !isnothing(start) && isnothing(Mᵖ) ?
        _milp_tightening(input, options, start) : nothing

    # With indicator constraints, the solver handles the planes that are not
    # active in a point, and no big-M values are needed
    indicator = formulation == :indicator

    # Big-M for each point, bounding the distance from the approximation down to
    # the planes that are not active in the point
    Mᵖ = if !isnothing(Mᵖ)
        copy(Mᵖ)
    elseif indicator
        fill(Inf, length(x))
    elseif D ≤ 2
        2 .* _linear_big_M_points(input)
    elseif !isnothing(start)
        fill(2 * maximum(start.gap), length(x))
    else
        throw(
            ArgumentError(
                "MILP without warmstart only supports 1D and 2D, got $D dimensions",
            ),
        )
    end
    # The big-M values of the tightening are valid, and hence upper limits
    # for the heuristic values
    Mᵐᵃˣ = isnothing(tight) ? fill(Inf, length(x)) : tight.M
    Mᵖ = min.(Mᵖ, Mᵐᵃˣ)
    if !isnothing(start)
        Mᵖ = max.(Mᵖ, start.gap)
        Mᵐᵃˣ = max.(Mᵐᵃˣ, start.gap)
    end

    m = Model()

    @variable(m, 𝑧̂[𝒫])
    @variable(m, a[ℐₚ, 𝒦])
    @variable(m, b[𝒦])

    @variable(m, 𝑢[𝒫, 𝒦], Bin)

    if !isnothing(tight) && formulation != :indicator
        # Bounds on the coefficients of the planes. With indicator
        # constraints, the tightening is used through the bounds on the
        # distances down to the planes instead: the bounds on the coefficients
        # can be very large when subsets of points are close to a hyperplane,
        # which gave wrong results with some solvers in tests.
        for k ∈ 𝒦
            for j ∈ ℐₚ
                set_lower_bound(a[j, k], min(tight.aˡᵒ[j], start.a[j, k]))
                set_upper_bound(a[j, k], max(tight.aʰⁱ[j], start.a[j, k]))
            end
            set_lower_bound(b[k], min(tight.bˡᵒ, start.b[k]))
            set_upper_bound(b[k], max(tight.bʰⁱ, start.b[k]))
        end
    end

    if options.metric == :l2
        @objective(m, Min, sum((z[p] - 𝑧̂[p])^2 for p ∈ 𝒫))
    elseif options.metric == :max
        𝑡 = m[:𝑡] = @variable(m)
        @objective(m, Min, 𝑡)
        for p ∈ 𝒫
            @constraint(m, 𝑡 ≥ (z[p] - 𝑧̂[p]))
            @constraint(m, 𝑡 ≥ (𝑧̂[p] - z[p]))
        end
    elseif options.metric == :l1
        𝑡 = m[:𝑡] = @variable(m, [𝒫])
        @objective(m, Min, sum(𝑡))
        for p ∈ 𝒫
            @constraint(m, 𝑡[p] ≥ (z[p] - 𝑧̂[p]))
            @constraint(m, 𝑡[p] ≥ (𝑧̂[p] - z[p]))
        end
    end

    if indicator
        # The distance from the approximation down to each plane is zero for
        # the plane the point is assigned to. The distance is a variable of
        # its own, so that the limit of the tightening, which is a valid
        # big-M value, is a bound on a single variable. Solvers use such
        # bounds to strengthen the indicator constraints, and for solvers
        # without indicator constraints a bridge in MathOptInterface turns
        # them into big-M constraints with the bounds as big-M values.
        𝑠 = m[:𝑠] = @variable(m, [𝒫, 𝒦], lower_bound = 0)
        for p ∈ 𝒫, k ∈ 𝒦
            isfinite(Mᵐᵃˣ[p]) && set_upper_bound(𝑠[p, k], Mᵐᵃˣ[p])
            @constraint(
                m,
                𝑧̂[p] - sum(a[j, k] * x[p][j] for j ∈ ℐₚ) - b[k] == 𝑠[p, k]
            )
            @constraint(m, 𝑢[p, k] --> {𝑠[p, k] ≤ 0})
        end
    else
        for p ∈ 𝒫, k ∈ 𝒦
            @constraint(m, 𝑧̂[p] ≥ sum(a[j, k] * x[p][j] for j ∈ ℐₚ) + b[k])
        end
        @constraint(
            m,
            bigM[p ∈ 𝒫, k ∈ 𝒦],
            𝑧̂[p] ≤
            sum(a[j, k] * x[p][j] for j ∈ ℐₚ) + b[k] + Mᵖ[p] * (1 - 𝑢[p, k])
        )
    end

    if isnothing(start)
        # Workaround for infeasibility (really unbounded?) when options.strict == :none.
        # The bound is relative to the range of z to be invariant to shifts in z.
        𝑧ᵐᵃˣ = maximum(z) + (maximum(z) - minimum(z))
        for p ∈ 𝒫
            @constraint(m, 𝑧̂[p] <= 𝑧ᵐᵃˣ)
        end
    else
        # An optimal solution deviates at most r from the data in each point
        for p ∈ 𝒫
            set_lower_bound(𝑧̂[p], z[p] - start.r)
            set_upper_bound(𝑧̂[p], z[p] + start.r)
        end
    end

    if options.strict == :outer
        # All planes below the data, i.e. the approximation is below the data
        for p ∈ 𝒫, k ∈ 𝒦
            @constraint(m, z[p] ≥ sum(a[j, k] * x[p][j] for j ∈ ℐₚ) + b[k])
        end
    elseif options.strict == :inner
        # The approximation is above the data
        for p ∈ 𝒫
            @constraint(m, 𝑧̂[p] ≥ z[p])
        end
    end

    multiple = !isnothing(tight) && tighten == :points
    if !multiple
        for p ∈ 𝒫
            @constraint(m, sum(𝑢[p, k] for k ∈ 𝒦) == 1)
        end
    else
        # A point can be assigned to several planes, e.g. at the boundary
        # between them, which is needed for every plane to be active in at
        # least D + 1 points
        for p ∈ 𝒫
            @constraint(m, sum(𝑢[p, k] for k ∈ 𝒦) ≥ 1)
        end
        for k ∈ 𝒦
            @constraint(m, sum(𝑢[p, k] for p ∈ 𝒫) ≥ D + 1)
        end
    end

    if D == 1
        # For one-dimensional approximation, keep planes sorted by gradient
        for k ∈ 𝒦, j ∈ ℐₚ
            if k > 1
                @constraint(m, a[j, k-1] ≤ a[j, k])
            end
        end
    end

    if symmetry && D == 1 && !multiple
        # With the planes sorted by gradient, the lowest numbered of the
        # planes that are maximal in a point is nondecreasing along x. Hence
        # the active plane can be required to be nondecreasing along x, i.e.
        # the points of each plane are consecutive.
        order = sortperm(𝒫; by = p -> x[p][1])
        for i ∈ 2:length(order), k ∈ 1:options.planes-1
            @constraint(
                m,
                sum(𝑢[order[i], l] for l ∈ 1:k) ≤ sum(𝑢[order[i-1], l] for l ∈ 1:k)
            )
        end
    elseif symmetry && D == 1
        # With several planes for a point, the same holds for the set of all
        # planes that are maximal in a point: if plane k is maximal in a
        # point, a plane l ≤ k is maximal in the previous point, and a plane
        # l ≥ k in the next (if planes k < l are maximal in a point and the
        # next, respectively, they coincide in both, as l is at least as steep)
        order = sortperm(𝒫; by = p -> x[p][1])
        for i ∈ 2:length(order), k ∈ 𝒦
            p⁻, p = order[i-1], order[i]
            k < options.planes &&
                @constraint(m, 𝑢[p, k] ≤ sum(𝑢[p⁻, l] for l ∈ 1:k))
            k > 1 &&
                @constraint(m, 𝑢[p⁻, k] ≤ sum(𝑢[p, l] for l ∈ k:options.planes))
        end
    end
    # Breaking the symmetry between the planes in more dimensions, by labeling
    # them in the order of their first use, did not reduce solution times with
    # HiGHS in tests, and is not done.

    if !isnothing(start)
        _set_milp_start(m, start, options.metric; multiple)
    end

    set_optimizer(m, options.optimizer)

    # The big-M values are heuristic. If a big-M constraint is tight for a
    # plane that is not active, the big-M may cut off better solutions. Then
    # the big-M values are doubled and the problem is solved again, as long as
    # this improves the objective. Values at the limit Mᵐᵃˣ of the tightening
    # are valid, and not increased. With indicator constraints there are no
    # big-M values, and the problem is solved once.
    #
    # With more than two variables the values come from the start only, and
    # too small values do not always show as a tight constraint: the solver
    # can end in a solution where no big-M constraint is tight, that is still
    # not optimal. There the values are doubled until the objective no longer
    # improves, which takes at least one more solve.
    verify = D > 2
    indicator && (rounds = 0)
    t₀ = time()
    objᵖʳᵉᵛ = Inf
    status = MOI.OPTIMIZE_NOT_CALLED
    big_M_rounds = 0
    for iteration ∈ 0:rounds
        big_M_rounds = iteration
        set_time_limit_sec(m, max(options.maxtime - (time() - t₀), 0.1))
        optimize!(m)

        status = termination_status(m)
        if status ∉ (MOI.OPTIMAL, MOI.TIME_LIMIT)
            error("Optimization failed $status\n$(raw_status(m))")
        end
        if primal_status(m) != MOI.FEASIBLE_POINT
            error("No feasible solution found within the time limit")
        end
        if status == MOI.TIME_LIMIT
            @warn "MILP reached the time limit, the approximation may not be optimal" maxlog =
                1
            break
        end

        # Stop when the last increase of the big-M values did not improve the
        # objective (beyond the default relative MIP gap)
        obj = objective_value(m)
        iteration == 0 || obj < objᵖʳᵉᵛ - 1e-4 * abs(objᵖʳᵉᵛ) - 1e-9 || break
        objᵖʳᵉᵛ = obj

        if indicator
            # A reformulation of the indicator constraints with large big-M
            # values (by the solver or by MathOptInterface) can leave them
            # violated, within the integrality tolerance of the solver
            _indicators_hold(m) ||
                @warn "The indicator constraints in MILP are violated in the solution of the solver, the approximation may not be optimal. Consider formulation = :bigM or a solver with indicator constraints."
            break
        end
        if verify
            any(p -> Mᵖ[p] < Mᵐᵃˣ[p], 𝒫) || break
        else
            cut = filter(p -> Mᵖ[p] < Mᵐᵃˣ[p], _tight_big_M_points(m, x, Mᵖ))
            isempty(cut) && break
        end
        if iteration == rounds || time() - t₀ ≥ options.maxtime
            @warn "The big-M values in MILP may cut off the optimal solution"
            break
        end

        # Increase the big-M values for all points, since a cut off solution
        # usually needs larger values also in the points that are not (yet)
        # tight. Start from the current solution, which is kept first since it
        # is invalidated by modifying the model.
        solution = Dict(v => value(v) for v ∈ all_variables(m))
        for p ∈ 𝒫
            Mᵖ[p] = min(max(2 * Mᵖ[p], 1.0), Mᵐᵃˣ[p])
            for k ∈ 𝒦
                set_normalized_coefficient(bigM[p, k], 𝑢[p, k], Mᵖ[p])
                set_normalized_rhs(bigM[p, k], Mᵖ[p])
            end
        end
        for (v, val) ∈ solution
            set_start_value(v, val)
        end
    end

    # Not all solvers report the gap, e.g. when the problem is solved in presolve
    gap = try
        relative_gap(m)
    catch
        NaN
    end
    nodes = try
        Int(node_count(m))
    catch
        -1
    end
    details = (
        status = status,
        objective = objective_value(m),
        relative_gap = gap,
        nodes = nodes,
        big_M_rounds = big_M_rounds,
        solve_time = time() - t₀,
        tightened = isnothing(tight) ? :none : tighten,
        formulation = formulation,
    )
    return [value(a[j, k]) for j ∈ ℐₚ, k ∈ 𝒦], [value(b[k]) for k ∈ 𝒦], details
end

# Whether every point is on a plane it is assigned to, in the solution of the
# formulation with indicator constraints
function _indicators_hold(m; tol = 1e-5)
    𝑠, 𝑢 = value.(m[:𝑠]), value.(m[:𝑢])
    return all(
        any(𝑢[p, k] > 0.5 && 𝑠[p, k] ≤ tol for k ∈ axes(𝑢, 2)) for
        p ∈ axes(𝑢, 1)
    )
end

# Points where a big-M constraint is tight for a plane that is not active
function _tight_big_M_points(m, x, Mᵖ; tol = 1e-6)
    a, b, 𝑧̂, 𝑢 = value.(m[:a]), value.(m[:b]), value.(m[:𝑧̂]), value.(m[:𝑢])
    D, K = size(a)
    return [
        p for p ∈ eachindex(x) if any(
            𝑢[p, k] < 0.5 &&
            𝑧̂[p] - sum(a[j, k] * x[p][j] for j ∈ 1:D) - b[k] ≥ Mᵖ[p] - tol for
            k ∈ 1:K
        )
    ]
end

function _validate(options::MILP)
    options.tighten ∈ (:none, :bounds, :points) || throw(
        ArgumentError(
            "MILP requires tighten to be :none, :bounds or :points, got :$(options.tighten)",
        ),
    )
    options.formulation ∈ (:bigM, :indicator) || throw(
        ArgumentError(
            "MILP requires formulation to be :bigM or :indicator, got :$(options.formulation)",
        ),
    )
    options.planes ≥ 1 || throw(ArgumentError("MILP requires planes ≥ 1"))
    options.maxtime > 0 || throw(ArgumentError("MILP requires maxtime > 0"))
    return options
end

# Heuristic start for the MILP: the best of the heuristic fits, adjusted to
# satisfy options.strict. Returns the plane coefficients a and b, the values of
# the approximation ẑ, the active plane in each point, the distance gap from the
# approximation down to the lowest plane in each point, the deviations e = ẑ - z,
# and the bound r on the deviation from the data in each point for an optimal
# solution. In 1D the active plane is nondecreasing along x, as required by the
# symmetry breaking constraints of the MILP.
function _milp_start(
    input::FunctionEvaluations{D},
    options::MILP;
    tighten = false,
) where {D}
    x = input.points
    z = input.values

    starts = [
        _milp_start(input, options, planes) for
        planes ∈ _heuristic_fits(input, options)
    ]
    start = starts[argmin([s.obj for s ∈ starts])]
    if tighten
        # The well-behaved version of the start, with the same values in the
        # points, satisfies the constraints of the tightened formulation
        start =
            _milp_start(input, options, _well_behaved(input, options, start))
    end
    active = start.active

    if D == 1
        # The planes are sorted by slope, so the first maximal plane is
        # nondecreasing along x, except for rounding errors in ties
        order = sortperm(eachindex(x); by = p -> x[p][1])
        for (i, p) ∈ enumerate(order)
            i > 1 && (active[p] = max(active[p], active[order[i-1]]))
        end
    end

    e = start.ẑ .- z
    r = if options.metric == :l1
        sum(abs, e)
    elseif options.metric == :l2
        sqrt(sum(abs2, e))
    else
        maximum(abs, e)
    end
    # Small margin to keep the start feasible despite rounding
    r = r * (1 + 1e-6) + 1e-9 * (1 + maximum(abs, z))

    return (; start.a, start.b, start.ẑ, active, start.gap, e, r, start.below)
end

# The start from the given planes, adjusted to satisfy options.strict, with its
# objective value obj
function _milp_start(input::FunctionEvaluations{D}, options::MILP, planes) where {D}
    x = input.points
    z = input.values
    K = options.planes
    planes = copy(planes)
    if D == 1
        sort!(planes; by = p -> (p.α[1], -p.β))
    end
    # Fill up with copies of the last plane if the heuristic found fewer planes
    while length(planes) < K
        push!(planes, planes[end])
    end
    a = [planes[k].α[j] for j ∈ 1:D, k ∈ 1:K]
    b = [planes[k].β for k ∈ 1:K]

    planevalues() = [
        sum(a[j, k] * x[p][j] for j ∈ 1:D) + b[k] for p ∈ eachindex(x), k ∈ 1:K
    ]
    if options.strict == :outer
        b .-= max.(0, vec(maximum(planevalues() .- z; dims = 1)))
    elseif options.strict == :inner
        b .+= max(0, maximum(z .- vec(maximum(planevalues(); dims = 2))))
    end

    v = planevalues()
    ẑ = vec(maximum(v; dims = 2))
    active = [argmax(v[p, :]) for p ∈ eachindex(x)]
    gap = ẑ .- vec(minimum(v; dims = 2))
    below = ẑ .- v

    e = ẑ .- z
    obj = if options.metric == :l1
        sum(abs, e)
    elseif options.metric == :l2
        sum(abs2, e)
    else
        maximum(abs, e)
    end
    return (; a, b, ẑ, active, gap, obj, below)
end

# Heuristic fits used as candidates for the start of the MILP: a least squares
# Cluster fit, and in 1D a fit by Interpol in the metric of the MILP
function _heuristic_fits(input::FunctionEvaluations{D}, options::MILP) where {D}
    x = input.points
    z = input.values
    K = options.planes
    X = [p[i] for i ∈ 1:D, p ∈ x]
    cluster = Cluster(; planes = K, rng = Random.Xoshiro(42))
    fits = [_convex_linearization_mb(X, z, cluster).planes]
    if D == 1 && length(unique(p[1] for p ∈ x)) ≥ 2
        interpol = Interpol(;
            planes = K,
            metric = options.metric,
            optimizer = options.optimizer,
        )
        push!(fits, _convex_linearization_ipol([p[1] for p ∈ x], z, interpol).planes)
    end
    return fits
end

# With multiple = true, a point is assigned to all the planes that are maximal
# in the point, and otherwise to the active plane only
function _set_milp_start(m, start, metric; multiple = false)
    a, b, 𝑧̂, 𝑢 = m[:a], m[:b], m[:𝑧̂], m[:𝑢]
    for k ∈ axes(start.a, 2)
        for j ∈ axes(start.a, 1)
            set_start_value(a[j, k], start.a[j, k])
        end
        set_start_value(b[k], start.b[k])
    end
    for (p, ẑₚ) ∈ enumerate(start.ẑ)
        set_start_value(𝑧̂[p], ẑₚ)
        for k ∈ axes(start.a, 2)
            on =
                k == start.active[p] ||
                (multiple && ẑₚ - _plane_value(start, p, k) ≤ _MILP_ACTIVE_TOL)
            set_start_value(𝑢[p, k], on ? 1.0 : 0.0)
            # The distances down to the planes, with indicator constraints
            haskey(m, :𝑠) && set_start_value(
                m[:𝑠][p, k],
                on ? 0.0 : max(start.below[p, k], 0.0),
            )
        end
    end
    if metric == :max
        set_start_value(m[:𝑡], maximum(abs, start.e))
    elseif metric == :l1
        for (p, eₚ) ∈ enumerate(start.e)
            set_start_value(m[:𝑡][p], abs(eₚ))
        end
    end
    return
end

# The distance from the start down to plane k in point p
_plane_value(start, p, k) = start.ẑ[p] - start.below[p, k]

# A plane is taken to be active in a point when it is within this distance of
# the approximation (on normalized data)
const _MILP_ACTIVE_TOL = 1e-9

# Limit on the work (subsets times points) for the tightening of the MILP
const _MILP_TIGHTEN_WORK = 2e8

# Subsets of D + 1 points are taken to lie in a hyperplane, and are skipped,
# when the pivots of their (normalized) points are below this relative size
const _MILP_SUBSET_RTOL = 1e-9

# Tightening of the MILP following Ploussard, Li & Pavičević (2025),
# "Tightening the difference-of-convex formulation for the piecewise linear
# approximation in general dimensions", for the convex case: a difference of
# convex functions where the concave part is a single plane fixed to zero
# (their strategy 1).
#
# A solution is well-behaved if every plane is active in D + 1 affinely
# independent points. Every solution has a well-behaved version with the same
# values in the data points: for plane k, the planes that lie on or below the
# approximation in all points, and on it where plane k is active, form a
# polyhedron without lines when the points span all dimensions, and any vertex
# of it is such a plane. Hence there is an optimal solution that is
# well-behaved, where every point deviates at most start.r from the data, and
# then every plane interpolates D + 1 affinely independent points with values
# within the deviation bounds of the data. Enumerating the subsets s of D + 1
# such points gives
#
# - M: for each point, the distance from the highest possible value of the
#   approximation down to the lowest such plane (strategy 5, where the
#   distance is bounded between the highest and lowest plane instead)
# - aˡᵒ, aʰⁱ, bˡᵒ, bʰⁱ: bounds on the coefficients of the planes (strategy 6)
#
# The value in a point of the plane through a subset is linear in the values
# of the subset, with the barycentric coordinates λ of the point as weights,
# so its extremes over the deviations are found without enumerating the 2ᴰ⁺¹
# sign patterns. Returns nothing when the points do not span all dimensions
# or the enumeration is too much work.
function _milp_tightening(
    input::FunctionEvaluations{D},
    options::MILP,
    start;
    work = _MILP_TIGHTEN_WORK,
) where {D}
    x = input.points
    z = input.values
    N = length(x)
    N ≥ D + 1 || return nothing
    binomial(big(N), D + 1) * N ≤ work || return nothing

    # The deviations of an optimal solution from the data are in [eˡᵒ, eʰⁱ]
    eˡᵒ = options.strict == :inner ? 0.0 : -start.r
    eʰⁱ = options.strict == :outer ? 0.0 : start.r

    X = ones(N, D + 1)
    for n ∈ 1:N, j ∈ 1:D
        X[n, j] = x[n][j]
    end
    floor = fill(Inf, N)
    cˡᵒ = fill(Inf, D + 1)
    cʰⁱ = fill(-Inf, D + 1)
    A = Matrix{Float64}(undef, D + 1, D + 1)
    Λ = Matrix{Float64}(undef, N, D + 1)
    for s ∈ combinations(1:N, D + 1)
        _subset_bounds!(floor, cˡᵒ, cʰⁱ, A, Λ, X, z, s, eˡᵒ, eʰⁱ)
    end
    all(isfinite, floor) || return nothing

    # Margins for rounding
    margin(v) = 1e-6 * abs(v) + 1e-9
    M = [z[n] + eʰⁱ - floor[n] for n ∈ 1:N]
    M .+= margin.(M)
    cˡᵒ .-= margin.(cˡᵒ)
    cʰⁱ .+= margin.(cʰⁱ)
    return (; M, aˡᵒ = cˡᵒ[1:D], aʰⁱ = cʰⁱ[1:D], bˡᵒ = cˡᵒ[D+1], bʰⁱ = cʰⁱ[D+1])
end

# Update the bounds with the planes through the points s with values within
# [eˡᵒ, eʰⁱ] of the data: the lowest value in each point (floor) and the
# extremes of the coefficients (cˡᵒ and cʰⁱ, with the constant term last)
function _subset_bounds!(floor, cˡᵒ, cʰⁱ, A, Λ, X, z, s, eˡᵒ, eʰⁱ)
    n = length(s)
    for i ∈ 1:n, j ∈ 1:n
        A[i, j] = X[s[i], j]
    end
    F = lu!(A; check = false)
    issuccess(F) || return
    lo, hi = extrema(abs(A[i, i]) for i ∈ 1:n)
    lo > _MILP_SUBSET_RTOL * hi || return
    # The coefficients of the plane with values v in the points are B v
    B = inv(F)
    for r ∈ 1:n
        l = h = 0.0
        for i ∈ 1:n
            w = B[r, i]
            l += w * z[s[i]] + min(w * eˡᵒ, w * eʰⁱ)
            h += w * z[s[i]] + max(w * eˡᵒ, w * eʰⁱ)
        end
        cˡᵒ[r] = min(cˡᵒ[r], l)
        cʰⁱ[r] = max(cʰⁱ[r], h)
    end
    # Row p of Λ holds the barycentric coordinates of point p
    mul!(Λ, X, B)
    for p ∈ axes(Λ, 1)
        l = 0.0
        for i ∈ 1:n
            w = Λ[p, i]
            l += w * z[s[i]] + min(w * eˡᵒ, w * eʰⁱ)
        end
        floor[p] = min(floor[p], l)
    end
    return
end

# The planes of the well-behaved version of the start: each plane is replaced
# by a vertex of the polyhedron of planes that lie on or below the start in
# all points, and on it where the plane is active. The vertex is found by
# linear programming, pushing the plane up towards the start. A plane is kept
# if the linear program fails.
function _well_behaved(
    input::FunctionEvaluations{D},
    options::MILP,
    start,
) where {D}
    x = input.points
    N = length(x)
    K = size(start.a, 2)
    planes = Plane{D}[]
    for k ∈ 1:K
        m = Model(options.optimizer)
        set_silent(m)
        @variable(m, a[1:D])
        @variable(m, b)
        g = [sum(a[j] * x[p][j] for j ∈ 1:D) + b for p ∈ 1:N]
        for p ∈ 1:N
            if start.below[p, k] ≤ _MILP_ACTIVE_TOL
                @constraint(m, g[p] == start.ẑ[p] - start.below[p, k])
            else
                @constraint(m, g[p] ≤ start.ẑ[p])
            end
        end
        @objective(m, Max, sum(g))
        optimize!(m)
        if termination_status(m) == MOI.OPTIMAL &&
           primal_status(m) == MOI.FEASIBLE_POINT
            push!(planes, Plane(Tuple(value.(a)), value(b)))
        else
            push!(planes, Plane(Tuple(start.a[:, k]), start.b[k]))
        end
    end
    return planes
end

# Utility function to find the value of a hyperplane at the point x
function _plane_f(x, normal, d)
    return abs(normal[3]) > 1e-4 ?
           (-1 / normal[3]) * (normal[1] * x[1] + normal[2] * x[2] - d) : 0.0
end

function _sign(p1, p2, p3)
    return (p1[1] - p3[1]) * (p2[2] - p3[2]) - (p2[1] - p3[1]) * (p1[2] - p3[2])
end

# Returns true if the point pt is lying inside
# the triangle with vertices v1, v2 and v3
function _point_in_triangle(pt, v1, v2, v3)
    d1 = _sign(pt, v1, v2)
    d2 = _sign(pt, v2, v3)
    d3 = _sign(pt, v3, v1)

    has_neg = (d1 < 0) || (d2 < 0) || (d3 < 0)
    has_pos = (d1 > 0) || (d2 > 0) || (d3 > 0)

    return !(has_neg && has_pos)
end

# Measure on the elongation of the triangle defined
# by v2, v2 and v3
function _sliver_parameter(v1, v2, v3)
    area =
        0.5 * abs(
            v1[1] * (v2[2] - v3[2]) +
            v2[1] * (v3[2] - v1[2]) +
            v3[1] * (v1[2] - v2[2]),
        )
    perimeter = norm(v1 .- v2) + norm(v1 .- v3) + norm(v2 .- v3)
    return 2 * area / perimeter
end

_linear_big_M(input::FunctionEvaluations) = maximum(_linear_big_M_points(input))

# Big-M for each data point: the largest distance from the point down to the
# candidate planes
function _linear_big_M_points(input::FunctionEvaluations{D}) where {D}
    Mᵖ = if D == 1
        _linear_big_M_points_1d(input)
    elseif D == 2
        _linear_big_M_points_2d(input)
    else
        error("linear big M only supported for 1D and 2D")
    end

    # Increase slightly to avoid rounding errors
    return 1.1 .* Mᵖ
end

# For one dimensional problems the candidates are the lines through all
# segments not having another data point in the interior
function _linear_big_M_points_1d(input)
    x = [p[1] for p ∈ input.points]
    z = input.values
    N = length(x)
    Mᵖ = zeros(N)

    # Consider points that are closer than 1/100 of the average distance
    # to be so close that they are not considered as a segment
    δ = (maximum(x) - minimum(x)) / (100 * N)

    # With the points sorted, the segments from point i without a point in the
    # interior (more than δ from the end points) go to the points j with
    # x[i] + δ < x[j] ≤ x[j₀] + δ, where j₀ is the first point beyond x[i] + δ
    order = sortperm(x)
    xˢ = x[order]
    j₀ = 1
    for i ∈ 1:N
        while j₀ ≤ N && !(xˢ[j₀] > xˢ[i] + δ)
            j₀ += 1
        end
        j = j₀
        while j ≤ N && !(xˢ[j₀] < xˢ[j] - δ)
            if xˢ[j] - xˢ[i] > δ
                x1, z1 = xˢ[i], z[order[i]]
                x2, z2 = xˢ[j], z[order[j]]
                a = (z2 - z1) / (x2 - x1)
                b = z1 - a * x1
                for p ∈ 1:N
                    Mᵖ[p] = max(Mᵖ[p], z[p] - a * x[p] - b)
                end
            end
            j += 1
        end
    end
    return Mᵖ
end

# For two dimensions, the candidates are the planes through all triangles
# formed by three of the points, avoiding triangles that have data points in
# the interior or on the boundary, and those that are very elongated.
# The points are scaled to the unit square to make the elongation and vertical
# plane thresholds independent of the scale of the data. The scaling is affine,
# so the values of the planes at the points are unchanged. The elongation
# threshold of 0.025 on the unit square corresponds to 0.05 on [-1, 1]².
function _linear_big_M_points_2d(input)
    lo = [minimum(p[i] for p ∈ input.points) for i ∈ 1:2]
    hi = [maximum(p[i] for p ∈ input.points) for i ∈ 1:2]
    w = [hi[i] > lo[i] ? hi[i] - lo[i] : 1.0 for i ∈ 1:2]
    x = [((p[1] - lo[1]) / w[1], (p[2] - lo[2]) / w[2]) for p ∈ input.points]
    z = input.values
    N = length(x)
    Mᵖ = zeros(N)

    # Whether there is a point, other than the vertices, in the triangle
    function nonempty(v1, v2, v3)
        xᵐⁱⁿ, xᵐᵃˣ = extrema((v1[1], v2[1], v3[1]))
        yᵐⁱⁿ, yᵐᵃˣ = extrema((v1[2], v2[2], v3[2]))
        for pt ∈ x
            xᵐⁱⁿ ≤ pt[1] ≤ xᵐᵃˣ && yᵐⁱⁿ ≤ pt[2] ≤ yᵐᵃˣ || continue
            (pt == v1 || pt == v2 || pt == v3) && continue
            _point_in_triangle(pt, v1, v2, v3) && return true
        end
        return false
    end

    for i ∈ 1:N, j ∈ i+1:N, k ∈ j+1:N
        v1, v2, v3 = x[i], x[j], x[k]
        _sliver_parameter(v1, v2, v3) > 0.025 || continue
        nonempty(v1, v2, v3) && continue
        t1, t2, t3 = (v1..., z[i]), (v2..., z[j]), (v3..., z[k])
        normal = cross(collect(t1 .- t2), collect(t1 .- t3))
        d = dot(normal, collect(t1))
        for p ∈ 1:N
            Mᵖ[p] = max(Mᵖ[p], z[p] - _plane_f(x[p], normal, d))
        end
    end
    return Mᵖ
end
