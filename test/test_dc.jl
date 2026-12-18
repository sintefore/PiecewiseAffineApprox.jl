@testset "DC types" begin
    g = PWAFunc{Convex,1}([Plane((1,), 0), Plane((-1,), 0)])
    h = PWAFunc{Concave,1}([Plane((0.5,), -1.0)])
    f = DCFunc(g, h)
    @test f isa DCFunc{1,Float64}
    @test (@inferred evaluate(f, (2.0,))) == 2.0 + 0.0
    @test evaluate(f, (-2,)) == 2.0 + 2.0
    @test PWA._planes(f) == 3
    @test summary(f) == "DCFunc{1, Float64} with 2 convex and 1 concave planes"
    @test repr(MIME("text/plain"), f) ==
          "DCFunc{1, Float64} with 2 convex and 1 concave planes:\n" *
          " z = z₁ + z₂\n z₁ ≥ 1.0 x₁ + 0.0\n z₁ ≥ -1.0 x₁ + 0.0\n" *
          " z₂ ≤ -0.5 x₁ + 1.0\n"

    # An empty part is zero
    e = DCFunc(
        PWAFunc{Convex,2}(),
        PWAFunc{Concave,2}([Plane((1.0, 2.0), 1.0)]),
    )
    @test (@inferred evaluate(e, (1.0, 1.0))) == -4.0
    @test evaluate(DCFunc(PWAFunc{Convex,2}(), PWAFunc{Concave,2}()), (1, 1)) ==
          0

    @test_throws ArgumentError approx(
        FunctionEvaluations([(0.0,), (1.0,)], [0.0, 1.0]),
        Convex(),
        Alternating(convex = Cluster()),
    )

    # Alternating is printed in keyword form
    a = Alternating(
        convex = Interpol(planes = 3),
        concave = Interpol(planes = 2),
    )
    @test repr(a) ==
          "Alternating(convex = $(repr(Interpol(planes = 3))), " *
          "concave = $(repr(Interpol(planes = 2))), iterations = 5)"
    @test occursin(
        "optimizer = ",
        repr(Alternating(convex = Cluster(); optimizer)),
    )
end

@testset "DC serialization" begin
    f = DCFunc(
        PWAFunc{Convex,2}([Plane((1.0, 2.0), 1.0), Plane((-3.0, 1.0), -2.0)]),
        PWAFunc{Concave,2}([Plane((0.5, 0.5), 0.0)]),
    )
    tmp = mktempdir()
    fn = joinpath(tmp, "dc.json")
    JSON.json(fn, f)
    @test JSON.parsefile(fn, DCFunc) == f
    # A part without planes
    for (i, g) ∈ enumerate((
        DCFunc(PWAFunc{Convex,1}([Plane((1.0,), 0.0)]), PWAFunc{Concave,1}()),
        DCFunc(PWAFunc{Convex,1}(), PWAFunc{Concave,1}([Plane((1.0,), 0.0)])),
    ))
        fn = joinpath(tmp, "part$i.json")
        JSON.json(fn, g)
        @test JSON.parsefile(fn, DCFunc) == g
    end
end

@testset "DC decomposition" begin
    x = collect(range(-1, 1; length = 25))
    z = sin.(3x)
    f = FunctionEvaluations(tuple.(x), z)
    slopes(v) = diff(v) ./ diff(x)
    # Closed form in one dimension, also for unsorted points
    perm = shuffle(StableRNG(2), collect(eachindex(x)))
    for fe ∈ (f, FunctionEvaluations(tuple.(x[perm]), z[perm]))
        parts = dc_decomposition(fe)
        @test parts.convex.points === fe.points
        @test parts.convex.values .+ parts.concave.values ≈ fe.values
        o = sortperm(first.(fe.points))
        @test minimum(diff(slopes(parts.convex.values[o]))) ≥ -1e-12
        @test maximum(diff(slopes(parts.concave.values[o]))) ≤ 1e-12
        # The concave part has no affine component
        @test abs(sum(parts.concave.values)) ≤ 1e-12
        @test abs(sum(first.(fe.points) .* parts.concave.values)) ≤ 1e-12
    end
    # The linear program gives the same decomposition up to its affine part
    lp = invoke(
        dc_decomposition,
        Tuple{FunctionEvaluations{1},Any},
        f,
        optimizer,
    )
    parts = dc_decomposition(f)
    @test lp.convex.values .+ lp.concave.values ≈ z
    @test diff(slopes(lp.concave.values)) ≈ diff(slopes(parts.concave.values)) atol =
        1e-6

    # Convex data has no concave part
    parts = dc_decomposition(FunctionEvaluations(tuple.(x), x .^ 2))
    @test all(iszero, parts.concave.values)
    parts = dc_decomposition(FunctionEvaluations(tuple.(x), x .^ 2), optimizer)
    @test all(iszero, parts.concave.values)

    # Two dimensions: the parts can be interpolated by convex and concave
    # functions, i.e. enforce_curvature does not change them
    s(x) = x[1]^2 - x[2]^2
    f2 = PWA._sample_uniform(s, [(-1, 1), (-1, 1)], 8)
    for metric ∈ (:l1, :max)
        parts = dc_decomposition(f2, optimizer; metric)
        @test parts.convex.values .+ parts.concave.values ≈ f2.values
        @test enforce_curvature(parts.convex, Convex(), optimizer).values ≈
              parts.convex.values
        @test enforce_curvature(parts.concave, Concave(), optimizer).values ≈
              parts.concave.values
    end
    @test_throws ArgumentError dc_decomposition(f2)
    @test_throws ArgumentError dc_decomposition(f2, optimizer; metric = :none)
    # Repeated points with different values have no decomposition
    @test_throws ErrorException dc_decomposition(
        FunctionEvaluations([(0.0,), (0.0,), (1.0,)], [0.0, 1.0, 0.0]),
        optimizer,
    )
end

@testset "DC approximation" begin
    x = collect(range(-1, 1; length = 25))
    f = FunctionEvaluations(tuple.(x), sin.(3x))
    err(fe, pwa) = approximation_error(pwa, fe, :l1)
    for alg ∈ (
        Cluster(planes = 4, rng = StableRNG(1)),
        Interpol(planes = 4, optimizer = optimizer),
        Interpol(planes = 4),
        MILP(planes = 3, optimizer = optimizer),
    )
        dc = approx(f, DC(), alg)
        @test dc isa DCFunc{1,Float64}
        @test PWA._planes(dc.convex) ≤ alg.planes
        @test PWA._planes(dc.concave) ≤ alg.planes
        # Better than a convex and a concave approximation
        @test err(f, dc) <
              0.5 * min(
            err(f, approx(f, Convex(), alg)),
            err(f, approx(f, Concave(), alg)),
        )
    end
    # Different algorithms and numbers of planes for the two parts
    alg = Alternating(
        convex = Cluster(planes = 5, rng = StableRNG(1)),
        concave = Interpol(planes = 2),
    )
    dc = approx(f, DC(), alg)
    @test PWA._planes(dc.convex) == 5
    @test PWA._planes(dc.concave) == 2
    @test err(f, dc) < 0.2
    @test alg.iterations == 5
    @test Alternating(convex = Progressive(; optimizer)).iterations == 0

    # Algorithms requiring convex data are used on the decomposed parts
    dc = approx(f, DC(), Progressive(; optimizer, tolerance = 0.05))
    @test err(f, dc) ≤ 0.1
    dc = approx(f, DC(), FullOrder(; optimizer))
    @test err(f, dc) ≤ 1e-6

    # Sampling a function
    dc = approx(x -> sin(3x[1]), [(-1, 1)], DC(), Cluster(planes = 4))
    @test err(f, dc) < 0.1
    dc = approx(x -> sin(3x[1]), [(-1, 1)], DC(), alg)
    @test err(f, dc) < 0.2

    # Two dimensions
    s(x) = x[1]^2 - x[2]^2
    f2 = PWA._sample_uniform(s, [(-1, 1), (-1, 1)], 8)
    for alg ∈ (
        Cluster(planes = 3, rng = StableRNG(1)),
        Cluster(planes = 3, optimizer = optimizer, rng = StableRNG(1)),
    )
        dc = approx(f2, DC(), alg)
        @test err(f2, dc) < 0.25 * err(f2, approx(f2, Convex(), alg))
    end
end

@testset "DC in JuMP" begin
    x = collect(range(0, 2π; length = 40))
    f = FunctionEvaluations(tuple.(x), sin.(x))
    dc = approx(f, DC(), Interpol(planes = 3; optimizer))
    @test PWA._planes(dc.convex) == 3 && PWA._planes(dc.concave) == 3

    # The value of z at fixed points, in both directions of optimization
    function solve(dc, x̂, sense; kwargs...)
        m = Model(optimizer)
        @variable(m, 0 ≤ xv ≤ 2π)
        z = dc(xv; kwargs...)
        @constraint(m, xv == x̂)
        @objective(m, sense, z)
        optimize!(m)
        @test is_solved_and_feasible(m)
        return value(z)
    end
    for x̂ ∈ (0.3, 1.5, π, 4.4, 6.0)
        v = evaluate(dc, (x̂,))
        @test solve(dc, x̂, MOI.MIN_SENSE) ≈ v atol = 1e-6
        @test solve(dc, x̂, MOI.MAX_SENSE) ≈ v atol = 1e-6
        @test solve(dc, x̂, MOI.MIN_SENSE; direction = Epigraph()) ≈ v atol = 1e-6
        @test solve(dc, x̂, MOI.MAX_SENSE; direction = Hypograph()) ≈ v atol =
            1e-6
    end

    # Binary variables only for the parts that need them, with the
    # Ψ-formulation: one per plane
    nbin(; kwargs...) = begin
        m = Model()
        @variable(m, 0 ≤ xv ≤ 2π)
        dc(xv; formulation = PsiFormulation(), kwargs...)
        return count(is_binary, all_variables(m))
    end
    @test nbin() == 6
    @test nbin(direction = Epigraph()) == 3
    @test nbin(direction = Hypograph()) == 3
    @test nbin(selection = :indicator) == 6
    m = Model()
    @variable(m, xv)
    dc(xv; selection = :indicator, formulation = PsiFormulation())
    @test num_constraints(m, VariableRef, MOI.ZeroOne) == 6
    @test num_constraints(
        m,
        Vector{AffExpr},
        MOI.Indicator{MOI.ACTIVATE_ON_ONE,MOI.LessThan{Float64}},
    ) == 3

    # Bounds are required for big-M, from the variables, the keyword or the
    # domain of the function
    m = Model()
    @variable(m, xv)
    @test_throws ArgumentError (PWA._with_domain(dc, nothing))(xv)
    @test_throws ArgumentError dc(xv; bounds = [(0, Inf)])
    @test_throws ArgumentError dc(xv; bounds = [(0, 1), (0, 1)])
    @test_throws TypeError dc(xv; direction = :none)
    @test_throws ArgumentError dc(xv; formulation = LambdaFormulation(), bounds = [(0, 1)])
    @test_throws ArgumentError dc(xv; selection = :sos)
    @test_throws ArgumentError dc((xv, xv))
    # Expressions as inputs with explicit bounds, and a given z
    m = Model(optimizer)
    @variable(m, 0 ≤ t ≤ π)
    @variable(m, zv)
    z = dc(2t; z = zv, bounds = [(0, 2π)])
    @test z === zv
    @constraint(m, t == 0.75)
    @objective(m, Min, zv)
    optimize!(m)
    @test value(zv) ≈ evaluate(dc, (1.5,)) atol = 1e-6

    # Parts with a single plane or no planes need no binary variables
    g = PWAFunc{Convex,1}([Plane((1.0,), 0.0)])
    h = PWAFunc{Concave,1}([Plane((0.5,), -1.0), Plane((-1.0,), 0.0)])
    for dc₁ ∈ (
        DCFunc(g, h),
        DCFunc(PWAFunc{Convex,1}(), h),
        DCFunc(g, PWAFunc{Concave,1}()),
    )
        m = Model(optimizer)
        @variable(m, -2 ≤ xv ≤ 2)
        z = dc₁(xv; formulation = PsiFormulation())
        @test count(is_binary, all_variables(m)) ==
              (isempty(dc₁.concave.planes) ? 0 : 2)
        @constraint(m, xv == 0.5)
        @objective(m, Max, z)
        optimize!(m)
        @test value(z) ≈ evaluate(dc₁, (0.5,)) atol = 1e-6
    end

    # Two dimensions, with the fit from data added by calling it
    s(x) = x[1]^2 - x[2]^2
    f2 = PWA._sample_uniform(s, [(-1, 1), (-1, 1)], 8)
    m = Model(optimizer)
    @variable(m, -1 ≤ xv[1:2] ≤ 1)
    z = approx(f2, DC(), Cluster(planes = 3, rng = StableRNG(1)))(xv)
    dc2 = approx(f2, DC(), Cluster(planes = 3, rng = StableRNG(1)))
    for x̂ ∈ ((0.3, -0.7), (-0.9, 0.9), (0.0, 0.0))
        c = @constraint(m, xv .== collect(x̂))
        @objective(m, Min, z)
        optimize!(m)
        @test value(z) ≈ evaluate(dc2, x̂) atol = 1e-6
        delete.(m, c)
    end
end

@testset "DC strict" begin
    x = collect(range(-1, 1; length = 25))
    f = FunctionEvaluations(tuple.(x), sin.(3x))
    s(x) = sin(3x[1]) * cos(2x[2])
    f2 = PWA._sample_uniform(s, [(-1, 1), (-1, 1)], 10)
    gap(fe, pwa) = extrema(evaluate(pwa, p) - v for (p, v) ∈ fe)
    err(fe, pwa) = approximation_error(pwa, fe, :l1)

    # strict applies to the sum of the parts, below (:outer) or above (:inner)
    # the data, and is interchanged for the concave part
    @test PWA._dc_swap_strict(Cluster(strict = :outer)).strict == :inner
    @test PWA._dc_swap_strict(Cluster(strict = :inner)).strict == :outer
    @test PWA._dc_swap_strict(Cluster(strict = :none)).strict == :none
    @test PWA._dc_swap_strict(Interpol()) === Interpol()
    # The concave part has concave_planes planes
    @test PWA._dc_concave_algorithm(Cluster(planes = 5)).planes == 5
    @test PWA._dc_concave_algorithm(Cluster(planes = 5, concave_planes = 2)).planes ==
          2
    a = PWA._dc_concave_algorithm(
        MILP(planes = 5, concave_planes = 2, strict = :outer; optimizer),
    )
    @test a == MILP(planes = 2, concave_planes = 2, strict = :inner; optimizer)
    @test PWA._dc_concave_algorithm(FullOrder(; optimizer)) ===
          FullOrder(; optimizer)
    for alg ∈ (
        Cluster(planes = 5, concave_planes = 2, rng = StableRNG(1)),
        Interpol(planes = 5, concave_planes = 2),
        MILP(planes = 3, concave_planes = 2; optimizer),
    )
        dc = approx(f, DC(), alg)
        @test PWA._planes(dc.convex) <= alg.planes     # an upper bound for Cluster
        @test PWA._planes(dc.concave) <= 2
        @test err(f, dc) < 0.15
    end
    a = MILP(strict = :outer; optimizer, planes = 3)
    @test PWA._dc_swap_strict(a) == MILP(strict = :inner; optimizer, planes = 3)

    for (fe, alg) ∈ (
        (
            f,
            Cluster(trials = 4, planes = 4,
                metric = :l1,
                strict = :outer;
                optimizer,
                rng = StableRNG(1),
            ),
        ),
        (
            f,
            Cluster(trials = 4, planes = 4,
                metric = :l1,
                strict = :inner;
                optimizer,
                rng = StableRNG(1),
            ),
        ),
        (
            f,
            Cluster(trials = 4, planes = 4,
                metric = :max,
                strict = :outer;
                optimizer,
                rng = StableRNG(1),
            ),
        ),
        (
            f2,
            Cluster(trials = 4, planes = 4,
                metric = :l1,
                strict = :outer;
                optimizer,
                rng = StableRNG(1),
            ),
        ),
        (
            f2,
            Cluster(trials = 4, planes = 4,
                metric = :l1,
                strict = :inner;
                optimizer,
                rng = StableRNG(1),
            ),
        ),
        (f, MILP(planes = 2, strict = :outer; optimizer)),
        (f, MILP(planes = 2, strict = :inner; optimizer)),
        (f, Progressive(; optimizer, tolerance = 0.1, strict = :outer)),
        (f, Progressive(; optimizer, tolerance = 0.1, strict = :inner)),
    )
        dc = approx(fe, DC(), alg)
        lo, hi = gap(fe, dc)
        if alg.strict == :outer
            @test hi ≤ 1e-6
        else
            @test lo ≥ -1e-6
        end
        @test err(fe, dc) < 0.3
    end
    # Also with different algorithms for the parts
    alg = Alternating(
        convex = Cluster(trials = 4, planes = 4,
            metric = :l1,
            strict = :outer;
            optimizer,
            rng = StableRNG(1),
        ),
        concave = MILP(planes = 2, strict = :outer; optimizer),
    )
    dc = approx(f, DC(), alg)
    @test gap(f, dc)[2] ≤ 1e-6
    @test PWA._planes(dc.convex) == 4 && PWA._planes(dc.concave) == 2
end

@testset "DC 1D formulations" begin
    x = collect(range(0, 2π; length = 40))
    f = FunctionEvaluations(x, sin.(x))
    dc = approx(f, DC(), Interpol(planes = 3; optimizer))
    @test PWA._planes(dc.convex) == 3 && PWA._planes(dc.concave) == 3

    # The breakpoints over the bounds are the kinks of both parts
    xp, zp = PWA._dc_breakpoints(dc, [(0, 2π)])
    @test xp[1] == 0 && xp[end] ≈ 2π
    @test length(xp) == 6
    @test zp ≈ [evaluate(dc, (xᵢ,)) for xᵢ ∈ xp]
    slope = diff(zp) ./ diff(xp)
    @test length(PWA._dc_binary_kinks(slope, Graph())) == 4
    @test length(PWA._dc_binary_kinks(slope, Epigraph())) == 2
    @test length(PWA._dc_binary_kinks(slope, Hypograph())) == 2
    # Narrower bounds keep only the kinks inside
    xp₂, _ = PWA._dc_breakpoints(dc, [(1, 2)])
    @test xp₂[1] == 1 && xp₂[end] == 2 && length(xp₂) < length(xp)

    function solve(x̂, sense; kwargs...)
        m = Model(optimizer)
        @variable(m, 0 ≤ xv ≤ 2π)
        z = dc(xv; kwargs...)
        @constraint(m, xv == x̂)
        @objective(m, sense, z)
        optimize!(m)
        @test is_solved_and_feasible(m)
        return value(z)
    end
    nbin(; kwargs...) = begin
        m = Model()
        @variable(m, 0 ≤ xv ≤ 2π)
        dc(xv; kwargs...)
        return count(is_binary, all_variables(m))
    end
    for formulation ∈ (DeltaFormulation(), PhiFormulation())
        # Exact values in both directions of optimization
        for x̂ ∈ (0.0, 0.3, 1.5, π, 4.4, 6.0, 2π)
            v = evaluate(dc, (x̂,))
            @test solve(x̂, MOI.MIN_SENSE; formulation) ≈ v atol = 1e-6
            @test solve(x̂, MOI.MAX_SENSE; formulation) ≈ v atol = 1e-6
            @test solve(x̂, MOI.MIN_SENSE; formulation, direction = Epigraph()) ≈
                  v atol = 1e-6
            @test solve(x̂, MOI.MAX_SENSE; formulation, direction = Hypograph()) ≈
                  v atol = 1e-6
        end
        # Binary variables only at the kinks against the direction
        @test nbin(; formulation) == 4
        @test nbin(; formulation, direction = Epigraph()) == 2
        @test nbin(; formulation, direction = Hypograph()) == 2
        # Free optimization finds the minimum and maximum of the function
        m = Model(optimizer)
        @variable(m, 0 ≤ xv ≤ 2π)
        z = dc(xv; formulation, direction = Epigraph())
        @objective(m, Min, z)
        optimize!(m)
        @test value(z) ≈ minimum(zp) atol = 1e-6
        @objective(m, Max, z)
        @test_throws ArgumentError dc(xv; formulation = LambdaFormulation())
    end
    # The relaxation of the Δ-formulation never undercuts the function: a
    # cheap segment after a concave kink cannot be reached without filling the
    # earlier segments. With z only bounded below, every feasible z is at
    # least f(x).
    g = DCFunc(
        PWAFunc{Convex,1}([Plane((5.0,), 0.0), Plane((6.0,), -1.0)]),
        PWAFunc{Concave,1}([Plane((0.0,), 0.0), Plane((4.0,), -8.0)]),
    )
    xp, zp = PWA._dc_breakpoints(g, [(0, 4)])
    for formulation ∈ (DeltaFormulation(), PhiFormulation())
        m = Model(optimizer)
        @variable(m, 0 ≤ xv ≤ 4)
        z = g(xv; formulation, direction = Epigraph())
        for x̂ ∈ range(0, 4; length = 9)
            c = @constraint(m, xv == x̂)
            @objective(m, Min, z)
            optimize!(m)
            @test value(z) ≈ evaluate(g, (x̂,)) atol = 1e-6
            delete(m, c)
        end
    end
    # Two dimensions are not supported by the one-dimensional formulations
    s(x) = x[1]^2 - x[2]^2
    f2 = PWA._sample_uniform(s, [(-1, 1), (-1, 1)], 6)
    dc2 = approx(f2, DC(), Cluster(planes = 2, rng = StableRNG(1)))
    m = Model()
    @variable(m, -1 ≤ xv[1:2] ≤ 1)
    @test_throws ArgumentError dc2(xv; formulation = DeltaFormulation())
    @test_throws ArgumentError dc2(xv; formulation = PhiFormulation())
end

@testset "Domain and direction" begin
    x = collect(range(0, 2π; length = 40))
    f = FunctionEvaluations(x, sin.(x))
    quad = FunctionEvaluations(x, (x .- 3) .^ 2)

    # approx records the range of the data as the domain
    pwa = approx(quad, Convex(), Interpol(planes = 3))
    @test domain(pwa) == [(0.0, 2π)]
    @test domain(approx(x -> x[1]^2, [(-1, 2)], Convex(), Interpol(planes = 2))) == [(-1.0, 2.0)]
    @test domain(approx(FunctionEvaluations(x, -(x .- 3) .^ 2), Concave(), Interpol(planes = 3))) == [(0.0, 2π)]
    dc = approx(f, DC(), Interpol(planes = 3; optimizer))
    @test domain(dc) == [(0.0, 2π)]
    @test domain(dc.convex) == [(0.0, 2π)] && domain(dc.concave) == [(0.0, 2π)]
    s(x) = x[1]^2 - x[2]^2
    f2 = PWA._sample_uniform(s, [(-1, 1), (0, 2)], 5)
    @test domain(approx(f2, DC(), Cluster(planes = 2, rng = StableRNG(1)))) == [(-1.0, 1.0), (0.0, 2.0)]
    @test domain(approx(f2, Convex(), Select(Cluster(planes = 3, rng = StableRNG(1))))) == [(-1.0, 1.0), (0.0, 2.0)]
    # Manual functions have none, and it is part of equality and printing
    g = PWAFunc{Convex,1}([Plane((1.0,), 0.0)])
    @test domain(g) === nothing
    @test PWAFunc{Convex,1}([Plane((1.0,), 0.0)]; domain = [(0, 1)]) != g
    @test occursin(" on [0.0, 6.283]", summary(pwa))
    @test !occursin(" on ", summary(g))
    @test_throws ArgumentError PWAFunc{Convex,1}([Plane((1.0,), 0.0)]; domain = [(0, 1), (0, 1)])
    @test_throws ArgumentError PWAFunc{Convex,1}([Plane((1.0,), 0.0)]; domain = [(1, 0)])
    @test_throws ArgumentError DCFunc(g, PWAFunc{Concave,1}(); domain = [(0, Inf)])

    # Serialization keeps the domain, and files without one can be read
    tmp = mktempdir()
    for (i, (obj, T)) ∈ enumerate(((pwa, PWAFunc), (dc, DCFunc), (g, PWAFunc)))
        fn = joinpath(tmp, "b$(i).json")
        JSON.json(fn, obj)
        @test JSON.parsefile(fn, T) == obj
    end

    # The domain is the default bounds of the formulations that need bounds
    for formulation ∈ (LambdaFormulation(), DeltaFormulation(), PhiFormulation())
        m = Model(optimizer)
        @variable(m, xv)
        z = pwa(xv; formulation)
        @constraint(m, xv == 2.0)
        @objective(m, Min, z)
        optimize!(m)
        @test value(z) ≈ evaluate(pwa, (2.0,)) atol = 1e-6
        # Explicit bounds override the domain, and are required without one
        m = Model()
        @variable(m, xv)
        @test_throws ArgumentError g(xv; formulation)
        g(xv; formulation, bounds = [(0, 1)])
    end
    # ... and of the big-M selection of a difference of convex function
    m = Model(optimizer)
    @variable(m, xv)
    z = dc(xv)
    @constraint(m, xv == 1.5)
    @objective(m, Max, z)
    optimize!(m)
    @test value(z) ≈ evaluate(dc, (1.5,)) atol = 1e-6
    # The Ψ formulation adds no constraints unless bounds are given
    m = Model()
    @variable(m, xv)
    z = pwa(xv)
    @test num_constraints(m, AffExpr, MOI.LessThan{Float64}) == 0
    @test !has_lower_bound(z)

    # Directions for a convex function: the natural one needs no binaries,
    # the others make the function exact with binaries
    function solve(fn, x̂, sense; kwargs...)
        m = Model(optimizer)
        @variable(m, 0 ≤ xv ≤ 2π)
        z = fn(xv; kwargs...)
        @constraint(m, xv == x̂)
        @objective(m, sense, z)
        optimize!(m)
        @test is_solved_and_feasible(m)
        return value(z), count(is_binary, all_variables(m))
    end
    cc = approx(FunctionEvaluations(x, -(x .- 3) .^ 2), Concave(), Interpol(planes = 3))
    for x̂ ∈ (0.5, 3.0, 5.5)
        v = evaluate(pwa, (x̂,))
        z, nb = solve(pwa, x̂, MOI.MIN_SENSE)
        @test z ≈ v atol = 1e-6
        @test nb == 0
        z, nb = solve(pwa, x̂, MOI.MAX_SENSE; direction = Graph(), formulation = PsiFormulation())
        @test z ≈ v atol = 1e-6
        @test nb == 3
        z, nb = solve(pwa, x̂, MOI.MAX_SENSE; direction = Hypograph(), formulation = PsiFormulation())
        @test z ≈ v atol = 1e-6
        @test nb == 3
        # The default for one variable is the Δ-formulation, with a binary
        # variable per kink
        z, nb = solve(pwa, x̂, MOI.MAX_SENSE; direction = Graph())
        @test z ≈ v atol = 1e-6
        @test nb == 2
        z, nb = solve(pwa, x̂, MOI.MAX_SENSE; direction = Graph(), formulation = DeltaFormulation())
        @test z ≈ v atol = 1e-6
        @test nb == 2
        # Concave: the natural direction is the hypograph
        w = evaluate(cc, (x̂,))
        @test solve(cc, x̂, MOI.MAX_SENSE)[1] ≈ w atol = 1e-6
        @test solve(cc, x̂, MOI.MAX_SENSE)[2] == 0
        z, nb = solve(cc, x̂, MOI.MIN_SENSE; direction = Epigraph(), formulation = PsiFormulation())
        @test z ≈ w atol = 1e-6
        @test nb == 3
    end
    @test_throws TypeError pwa((@variable(Model(), 0 ≤ q ≤ 1)); direction = :graph)
end

@testset "A tolerance applies to the difference of convex approximation as a whole" begin
    maxerr(d, dc) = approximation_error(dc, d, :max)
    x = collect(range(-2, 2; length = 101))
    f1 = FunctionEvaluations(x, sin.(3 .* x) .+ x .^ 2)
    pts = [(a, b) for a ∈ range(-1, 1; length = 9) for b ∈ range(-1, 1; length = 9)]
    f2 = FunctionEvaluations(pts, [sin(2p[1]) * cos(2p[2]) for p ∈ pts])
    for (data, tol) ∈ ((f1, 0.1), (f1, 0.03), (f2, 0.04)), s ∈ (:outer, :none, :inner)
        a = Progressive(; optimizer, tolerance = tol, metric = :max, strict = s)
        r = fit(data, DC(), a)
        @test maxerr(data, r.func) ≤ tol * (1 + 1e-6)
        @test r.details.converged
        @test r.details.error ≈ maxerr(data, r.func)
        d = [evaluate(r.func, p) - z for (p, z) ∈ data]
        s == :outer && @test maximum(d) ≤ 1e-7
        s == :inner && @test minimum(d) ≥ -1e-7
    end
    # Above the data, the tolerance is a largest deviation whatever the metric
    # of the algorithm, which the part fitted below its data must then use too
    r = fit(f1, DC(), Progressive(; optimizer, tolerance = 0.05, strict = :inner))
    @test maxerr(f1, r.func) ≤ 0.05 * (1 + 1e-6)
    @test r.metric == :l1 && r.details.converged
    # Also in the mean absolute deviation
    a = Progressive(; optimizer, tolerance = 0.02, metric = :l1)
    r = fit(f1, DC(), a)
    @test approximation_error(r.func, f1, :l1) ≤ 0.02 * (1 + 1e-6)
    @test r.metric == :l1 && r.details.converged

    # Selection of the number of planes by tolerance
    s = Select(
        Cluster(planes = 12, rng = StableRNG(1));
        criterion = :tolerance,
        tolerance = 0.05,
        metric = :max,
    )
    @test PWA.tolerance(s) == 0.05 && PWA.tolerance_metric(s) == :max
    @test PWA.with(s; tolerance = 0.1).tolerance == 0.1
    r = fit(f1, DC(), s)
    @test maxerr(f1, r.func) ≤ 0.05 * (1 + 1e-6) && r.details.converged
    @test isnothing(PWA.tolerance(Cluster(planes = 3)))
    @test isnothing(PWA.tolerance(Select(Cluster(planes = 3))))
    i = Interpol(planes = 10, selection = :tolerance, tolerance = 0.05, metric = :max; optimizer)
    @test PWA.tolerance(i) == 0.05
    r = fit(f1, DC(), i)
    @test maxerr(f1, r.func) ≤ 0.05 * (1 + 1e-6)

    # A tolerance that cannot be met is reported for the whole
    a = Select(
        Cluster(planes = 2, rng = StableRNG(1));
        criterion = :tolerance,
        tolerance = 1e-4,
        metric = :max,
        unmet = :ignore,
    )
    r = fit(f1, DC(), a)
    @test !r.details.converged && r.details.error > 1e-4
    @test_throws ErrorException fit(f1, DC(), PWA.with(a; unmet = :error))

    # Different tolerances for the parts of an Alternating apply to each part
    a = Alternating(
        convex = Progressive(; optimizer, tolerance = 0.05, metric = :max),
        concave = Progressive(; optimizer, tolerance = 0.1, metric = :max),
    )
    r = fit(f1, DC(), a)
    @test maxerr(f1, r.func) ≤ 0.15 * (1 + 1e-6)
end

@testset "Difference of convex fits are independent of the units of the data" begin
    # The same data in other units: points a x + b, values 1000 z - 3
    function rescaled(f::FunctionEvaluations{D}) where {D}
        a, b = [10.0^(i - 2) for i ∈ 1:D], [5.0i for i ∈ 1:D]
        g = FunctionEvaluations(
            [Tuple(a .* p .+ b) for p ∈ f.points],
            1000 .* f.values .- 3,
        )
        return g, x -> Tuple(a .* x .+ b)
    end
    spread(f) = maximum(f.values) - minimum(f.values)
    r = StableRNG(1)
    x = collect(range(-3, 3; length = 60))
    f1 = FunctionEvaluations(x, sin.(x) .+ 0.02 .* randn(r, 60))
    pts = [(a, b) for a ∈ range(-1, 1; length = 9) for b ∈ range(-1, 1; length = 9)]
    f2 = FunctionEvaluations(pts, [sin(2p[1]) * cos(2p[2]) + p[1]^2 for p ∈ pts])

    # The decomposition is unique, also where it is found by a linear program
    for f ∈ (f1, f2)
        g, _ = rescaled(f)
        p, q = dc_decomposition(f, optimizer), dc_decomposition(g, optimizer)
        @test q.concave.values ./ 1000 ≈ p.concave.values atol = 1e-9 * spread(f)
    end

    # Fits to a tolerance: ties between planes at a point, and between equally
    # good planes, are not decided by rounding errors
    for (f, algs) ∈ (
        (f1, ((:none, :max), (:outer, :max), (:outer, :l1))),
        (f2, ((:outer, :l1),)),
    )
        g, to = rescaled(f)
        for (s, m) ∈ algs
            alg(tol) = Progressive(; optimizer, tolerance = tol, metric = m, strict = s)
            tol = 0.05 * spread(f)
            p, q = approx(f, DC(), alg(tol)), approx(g, DC(), alg(1000tol))
            @test PWA._planes(p) == PWA._planes(q)
            dev = maximum(
                abs(evaluate(p, x) - (evaluate(q, to(x)) + 3) / 1000) for
                x ∈ f.points
            )
            @test dev ≤ 1e-8 * spread(f)
        end
    end
end
