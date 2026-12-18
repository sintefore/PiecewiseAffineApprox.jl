# The interface between the approximation algorithms and the rest of the
# package. An algorithm is a subtype of ApproximationAlgorithm that implements _fit for
# convex data; everything else (concave and difference of convex functions,
# sampling of functions, validation) is built on the traits below, which have
# defaults reading the fields of the same name.

"""
    ApproximationAlgorithm

The abstract type of the algorithms for computing approximations, passed to
[`approx`](@ref). An algorithm is a struct with its options as fields, usually
defined with `@kwdef`.

A new algorithm implements [`_fit`](@ref), which approximates convex data by
a convex piecewise affine function. Concave data is approximated by negation,
and non-convex data as a difference of convex functions, see [`DC`](@ref), by
the package. The options of the algorithm are read by the trait functions
[`planes`](@ref), [`concave_planes`](@ref), [`metric`](@ref), [`strict`](@ref)
and [`optimizer`](@ref), which by default return the fields of the same name,
and changed with [`with`](@ref), which by default uses the keyword constructor.
The functions [`supported_dimensions`](@ref) and
[`requires_convex_data`](@ref) describe what the algorithm accepts.
"""
ApproximationAlgorithm

"""
    jump_model(optimizer)

The JuMP model in which the algorithms build their optimization problems, for
the `optimizer` in their options: `Model(optimizer)`. A method for another
optimizer type can return another kind of model, such as a `direct_model` with
a concretely typed backend, which a static (`juliac --trim=safe`) build of a
program using this package needs.
"""
jump_model(optimizer) = Model(optimizer)

"""
    _fit(a::ApproximationAlgorithm, data::FunctionEvaluations{D}) -> PWAFunc{Convex,D}

Approximate the `data` by a convex piecewise affine function. Implemented by
every algorithm. The data has at least one point and a number of variables
in [`supported_dimensions`](@ref) when called through [`approx`](@ref), and
the `metric` and `strict` options have been checked against
[`supported_metrics`](@ref) and [`supported_strict`](@ref). The algorithm
should validate its other options and throw an `ArgumentError` for
unsupported values.

The method may also return a tuple `(f, details)` with a named tuple of
diagnostics, which [`fit`](@ref) reports in the [`FitResult`](@ref).
"""
function _fit(a::ApproximationAlgorithm, ::FunctionEvaluations{D}) where {D}
    return throw(
        ArgumentError(
            "$(nameof(typeof(a))) does not implement _fit for functions of " *
            "$D variables, see the documentation of ApproximationAlgorithm",
        ),
    )
end

# The function and the diagnostics from the return value of _fit
_unwrap(f::AbstractPWAFunc) = (f, (;))
_unwrap(x::Tuple{AbstractPWAFunc,NamedTuple}) = x

"""
    FitResult

The result of [`fit`](@ref): the approximation `func`, its `error` from the
data in `metric` (see [`approximation_error`](@ref)), the `time` in seconds,
the `algorithm`, and `details`, a named tuple of diagnostics from the
algorithm, e.g. the errors of the trials of a [`Restart`](@ref), the scores
of a [`Select`](@ref) or the status of the [`MILP`](@ref) solve.
"""
struct FitResult{F<:AbstractPWAFunc,A<:ApproximationAlgorithm,N<:NamedTuple}
    func::F
    error::Float64
    metric::Symbol
    time::Float64
    algorithm::A
    details::N
end
function Base.show(io::IO, r::FitResult)
    print(io, "FitResult: ")
    summary(io, r.func)
    print(io, ", error = ", round(r.error; sigdigits = 4), " (", r.metric, ")")
    print(io, ", time = ", round(r.time; sigdigits = 3), " s")
    isempty(r.details) ||
        print(io, ", details: ", join(string.(keys(r.details)), ", "))
    return
end

# The metric of an algorithm for reporting errors: its own, or :l1
function _report_metric(a::ApproximationAlgorithm)
    m = metric(a)
    return isnothing(m) || m ∉ (:l1, :l2, :rms, :max) ? :l1 : m
end

# A FitResult from the fitted function and the diagnostics
function _result(data, a, func, details, time)
    m = _report_metric(a)
    return FitResult(
        func,
        approximation_error(func, data, m),
        m,
        time,
        a,
        details,
    )
end

# The field of the algorithm, or the default if it has no such field
function _option(a::ApproximationAlgorithm, name::Symbol, default)
    return hasfield(typeof(a), name) ? getfield(a, name) : default
end

"""
    planes(a::ApproximationAlgorithm)

The number of planes of the approximation computed by `a`, or `nothing` if
the algorithm determines it itself. Defaults to the field `planes`.
"""
planes(a::ApproximationAlgorithm) = _option(a, :planes, nothing)

"""
    concave_planes(a::ApproximationAlgorithm)

The number of planes of the concave part of a difference of convex
approximation computed by `a`, see [`DC`](@ref). Defaults to the field
`concave_planes`, and otherwise to [`planes`](@ref).
"""
function concave_planes(a::ApproximationAlgorithm)
    return _option(a, :concave_planes, planes(a))
end

"""
    metric(a::ApproximationAlgorithm)

The metric in which `a` measures the deviation from the data, `:l1`, `:l2`,
`:rms` or `:max`, or `nothing` if the algorithm has no such option. Defaults to
the field `metric`.
"""
metric(a::ApproximationAlgorithm) = _option(a, :metric, nothing)

"""
    strict(a::ApproximationAlgorithm)

Whether the approximation computed by `a` lies below the data (`:outer`),
above it (`:inner`) or neither (`:none`). Defaults to the field `strict`, and
to `:none` without one.
"""
strict(a::ApproximationAlgorithm) = _option(a, :strict, :none)

"""
    tolerance(a::ApproximationAlgorithm)

The error that `a` adds planes to reach, or `nothing` if the algorithm has a
fixed number of planes. Defaults to `nothing`; [`Progressive`](@ref) returns
its `tolerance`, and [`Select`](@ref) and [`Interpol`](@ref) theirs when the
planes are selected by tolerance. The error is measured by
[`tolerance_metric`](@ref). An algorithm with a tolerance has `tolerance` as an
option for [`with`](@ref).
"""
tolerance(::ApproximationAlgorithm) = nothing

"""
    tolerance_metric(a::ApproximationAlgorithm)

The metric in which the [`tolerance`](@ref) of `a` is measured. Defaults to
that used for reporting errors, the metric of the algorithm or `:l1`.
"""
tolerance_metric(a::ApproximationAlgorithm) = _report_metric(a)

"""
    optimizer(a::ApproximationAlgorithm)

The optimizer used by `a`, or `nothing`. Defaults to the field `optimizer`.
"""
optimizer(a::ApproximationAlgorithm) = _option(a, :optimizer, nothing)

"""
    with(a::ApproximationAlgorithm; options...)

A copy of `a` with the given options changed, e.g. `with(a; planes = 3)`.
Defaults to calling the keyword constructor of the type of `a` with its
fields, so algorithms defined with `@kwdef` need no method. Throws an
`ArgumentError` for an option the algorithm does not have.
"""
function with(a::A; options...) where {A<:ApproximationAlgorithm}
    for name ∈ keys(options)
        hasfield(A, name) ||
            throw(ArgumentError("$(nameof(A)) has no option $name"))
    end
    return _constructor(A)(; _fields(a)..., options...)
end

# The fields of an algorithm as a named tuple, and the constructor of its type
# without parameters. Both are known to the compiler, so that the type of the
# algorithm returned by `with` can be inferred: it is usually the type of `a`.
function _fields(a::A) where {A}
    return NamedTuple{fieldnames(A)}(ntuple(i -> getfield(a, i), Val(fieldcount(A))))
end
@generated _constructor(::Type{A}) where {A} = Base.typename(A).wrapper

"""
    supported_metrics(a::ApproximationAlgorithm)

The values of the `metric` option that `a` accepts, checked by [`approx`](@ref)
before the algorithm is called. Defaults to `(:l1, :l2, :rms, :max)`.
"""
supported_metrics(::ApproximationAlgorithm) = (:l1, :l2, :rms, :max)

"""
    supported_strict(a::ApproximationAlgorithm)

The values of the `strict` option that `a` accepts, checked by [`approx`](@ref)
before the algorithm is called. Defaults to `(:none, :inner, :outer)`.
"""
supported_strict(::ApproximationAlgorithm) = (:none, :inner, :outer)

# Check the metric and strict options of an algorithm, if it has them
function _validate_options(a::ApproximationAlgorithm)
    m = metric(a)
    isnothing(m) || _check_option(a, "metric", m, supported_metrics(a))
    _check_option(a, "strict", strict(a), supported_strict(a))
    return a
end

"""
    supported_dimensions(a::ApproximationAlgorithm)

The numbers of variables of the functions `a` can approximate. Defaults to
all, [`Interpol`](@ref) returns `1:1`.
"""
supported_dimensions(::ApproximationAlgorithm) = 1:typemax(Int)

"""
    requires_convex_data(a::ApproximationAlgorithm)

Whether `a` requires data that can be interpolated by a convex function, as
[`Progressive`](@ref) and [`FullOrder`](@ref) do. Such algorithms are not used
to refit the parts of a difference of convex approximation. Defaults to
`false`.
"""
requires_convex_data(::ApproximationAlgorithm) = false

# Throw an ArgumentError unless the option has one of the allowed values
function _check_option(a::ApproximationAlgorithm, name, value, allowed)
    value ∈ allowed && return value
    return throw(
        ArgumentError(
            "Unsupported $name = :$value for $(nameof(typeof(a))), use one of " *
            join(":" .* string.(allowed), ", "),
        ),
    )
end

"""
    approximation_error(f::AbstractPWAFunc, data::FunctionEvaluations, metric = :l1)
    approximation_error(f::AbstractPWAFunc, X::AbstractMatrix, z, metric = :l1)

The deviation of the approximation `f` from the `data` per point: the mean
absolute deviation (`:l1`), the root mean square deviation (`:l2` or `:rms`)
or the maximum absolute deviation (`:max`). The points can also be given as
the columns of the matrix `X` with the values `z`.
"""
function approximation_error(
    f::AbstractPWAFunc,
    data::FunctionEvaluations,
    metric = :l1,
)
    return _deviation_measure(
        [abs(evaluate(f, x) - z) for (x, z) ∈ data],
        metric,
    )
end
function approximation_error(
    f::AbstractPWAFunc,
    X::AbstractMatrix,
    z::AbstractVector,
    metric = :l1,
)
    size(X, 2) == length(z) || throw(
        ArgumentError(
            "X has $(size(X, 2)) points (columns), but there are $(length(z)) values",
        ),
    )
    return _deviation_measure(
        [abs(evaluate(f, x) - zᵢ) for (x, zᵢ) ∈ zip(eachcol(X), z)],
        metric,
    )
end
function _deviation_measure(r, metric)
    if metric == :l1
        return mean(r)
    elseif metric == :l2 || metric == :rms
        return sqrt(mean(abs2, r))
    elseif metric == :max
        return maximum(r)
    end
    return throw(
        ArgumentError(
            "Unsupported metric :$metric for the approximation error, use " *
            ":l1, :l2 or :max",
        ),
    )
end

"""
    Select(inner::ApproximationAlgorithm; criterion = :aic, tolerance = 0.0, folds = 5, metric)

Select the number of planes for the algorithm `inner`, which is fitted with
`1` to `planes(inner)` planes, by `criterion`:

- `:tolerance`: the fewest planes with an [`approximation_error`](@ref) of at
  most `tolerance` in `metric`. If `planes(inner)` planes do not reach it, the
  fit with the most planes is returned and `unmet` decides what else happens:
  `:warn` (default), `:error`, or `:ignore`; `converged` in the details of the
  [`FitResult`](@ref) is `false` in all cases.
- `:aic`, `:bic`: minimize the Akaike or Bayesian information criterion,
  assuming normally (`:l2`) or Laplace (`:l1`) distributed errors, with
  `D + 1` parameters per plane for functions of `D` variables.
- `:cv`: `folds`-fold cross validation, with the distinct points assigned to
  folds by interleaving them in sorted order (repeated measurements at a
  point are held out together), and the one standard error rule: the fewest
  planes with an error on the held-out points within one standard error of
  the minimum.

The `metric` defaults to that of `inner`, or `:l1`. The `selection` option of
[`Interpol`](@ref) is a shorthand for this wrapper. `Select` works with any
algorithm, e.g. `Select(Cluster(planes = 8))` or
`Select(MILP(planes = 6; optimizer); criterion = :tolerance, tolerance = 0.01)`.
A warning is given when the maximum number of planes is selected.
"""
@kwdef struct Select{A<:ApproximationAlgorithm} <: ApproximationAlgorithm
    inner::A
    criterion::Symbol = :aic
    tolerance::Float64 = 0.0
    folds::Int = 5
    metric::Symbol = something(PiecewiseAffineApprox.metric(inner), :l1)
    unmet::Symbol = :warn
end

# Report that a tolerance was not met, as the option `unmet` says; returns
# false for use as the `converged` flag of the details
function _unmet_tolerance(unmet::Symbol, message::AbstractString)
    if unmet == :error
        error(message)
    elseif unmet == :warn
        @warn message
    end
    return false
end
Select(inner::ApproximationAlgorithm; kwargs...) = Select(; inner, kwargs...)

planes(s::Select) = planes(s.inner)
tolerance(s::Select) = s.criterion == :tolerance ? s.tolerance : nothing
tolerance_metric(s::Select) = s.metric
concave_planes(s::Select) = concave_planes(s.inner)
strict(s::Select) = strict(s.inner)
optimizer(s::Select) = optimizer(s.inner)
supported_dimensions(s::Select) = supported_dimensions(s.inner)
requires_convex_data(s::Select) = requires_convex_data(s.inner)
function with(s::Select; options...)
    for name ∈ keys(options)
        hasfield(typeof(s.inner), name) ||
            hasfield(Select, name) ||
            throw(
                ArgumentError(
                    "Neither Select nor $(nameof(typeof(s.inner))) has an option $name",
                ),
            )
    end
    # The tolerance is that of the selection when the planes are selected by it
    toinner(k) =
        hasfield(typeof(s.inner), k) &&
        !(k == :tolerance && s.criterion == :tolerance)
    inner = (k => v for (k, v) ∈ options if toinner(k))
    outer = (k => v for (k, v) ∈ options if !toinner(k))
    s =
        isempty(inner) ? s :
        Select(; _fields(s)..., inner = with(s.inner; inner...))
    return isempty(outer) ? s : Select(; _fields(s)..., outer...)
end

function Base.show(io::IO, s::Select)
    print(io, "Select(", s.inner, "; criterion = :", s.criterion)
    s.criterion == :tolerance && print(io, ", tolerance = ", s.tolerance)
    s.criterion == :cv && print(io, ", folds = ", s.folds)
    return print(io, ", metric = :", s.metric, ")")
end

function _fit(s::Select, data::FunctionEvaluations{D}) where {D}
    _check_option(s, "criterion", s.criterion, (:tolerance, :aic, :bic, :cv))
    K = planes(s.inner)
    isnothing(K) && throw(
        ArgumentError(
            "Select requires an algorithm with a planes option, got " *
            "$(nameof(typeof(s.inner)))",
        ),
    )
    K ≥ 1 || throw(ArgumentError("Select requires planes ≥ 1"))
    s.criterion == :tolerance &&
        s.tolerance ≤ 0 &&
        throw(ArgumentError("criterion = :tolerance requires tolerance > 0"))
    s.criterion == :cv &&
        s.folds < 2 &&
        throw(ArgumentError("criterion = :cv requires folds ≥ 2"))
    _check_option(s, "unmet", s.unmet, (:warn, :error, :ignore))
    s.criterion ∈ (:aic, :bic) &&
        s.metric == :max &&
        throw(
            ArgumentError(
                "criterion = :$(s.criterion) requires metric :l1 or :l2",
            ),
        )
    N = length(data)
    fitp(p, d) = approx(d, Convex(), with(s.inner; planes = p))

    # The score of each number of planes, reported in the details
    scores = Float64[]
    converged = true
    k, fits = if s.criterion == :cv
        E = _cv_errors(s, data, K, fitp)
        F = size(E, 1)
        scores = vec(mean(E, dims = 1))
        se = vec(std(E, dims = 1)) ./ sqrt(F)
        kᵐⁱⁿ = argmin(scores)
        # (found at kᵐⁱⁿ at the latest; `something` makes k an Int)
        something(findfirst(≤(scores[kᵐⁱⁿ] + se[kᵐⁱⁿ]), scores), kᵐⁱⁿ),
        nothing
    else
        fits = [fitp(p, data) for p ∈ 1:K]
        e = [approximation_error(f, data, s.metric) for f ∈ fits]
        if s.criterion == :tolerance
            scores = e
            k = findfirst(≤(s.tolerance), e)
            if isnothing(k)
                converged = _unmet_tolerance(
                    s.unmet,
                    "Tolerance $(s.tolerance) not reached with $K planes " *
                    "(error $(minimum(e)))",
                )
                k = K
            end
            k, fits
        else
            # -2 log-likelihood for Gaussian (:l2) or Laplace (:l1) errors
            # from the mean deviation per point, with D + 1 parameters per
            # plane. Errors at the level of rounding errors are treated as
            # exact fits, so that these are compared equal.
            scale = max(maximum(abs, data.values), floatmin())
            e = max.(e, 1e-12 * scale)
            m2ll =
                s.metric == :max ? e :
                s.metric == :l1 ? 2N .* log.(2 .* e) .+ 2N :
                N .* log.(2π .* e .^ 2) .+ N
            nparams = [(D + 1) * _planes(f) for f ∈ fits]
            penalty = s.criterion == :aic ? 2.0 : log(N)
            scores = m2ll .+ penalty .* nparams
            argmin(scores), fits
        end
    end
    if s.criterion != :tolerance && k == K
        @warn "The maximum number of planes ($K) was selected by " *
              ":$(s.criterion), consider increasing planes"
    end
    @debug "Select chose $k planes by :$(s.criterion)"
    func = isnothing(fits) ? fitp(k, data) : fits[k]
    return func,
    (criterion = s.criterion, planes = k, scores = scores, converged = converged)
end

# Cross validation errors E[f, p] for fold f and p = 1, ..., K planes, with
# the distinct points assigned to the folds in an interleaved manner (sorted
# along the first coordinate, so that every fold covers the range of the
# data). Repeated measurements at a point are held out together.
function _cv_errors(s::Select, data::FunctionEvaluations, K, fit)
    N = length(data)
    distinct = sort!(unique(data.points))
    F = min(s.folds, length(distinct))
    F ≥ 2 || throw(ArgumentError("criterion = :cv requires folds ≥ 2"))
    group = Dict(p => mod(i - 1, F) + 1 for (i, p) ∈ enumerate(distinct))
    fold = [group[p] for p ∈ data.points]
    E = fill(Inf, F, K)
    for f ∈ 1:F
        train = findall(≠(f), fold)
        test = findall(==(f), fold)
        length(train) ≥ 2 ||
            throw(ArgumentError("Too few points for $F-fold cross validation"))
        dtrain = FunctionEvaluations(data.points[train], data.values[train])
        dtest = FunctionEvaluations(data.points[test], data.values[test])
        for p ∈ 1:K
            E[f, p] = approximation_error(fit(p, dtrain), dtest, s.metric)
        end
    end
    return E
end

"""
    Restart(inner::ApproximationAlgorithm; trials = 20, rng = Random.default_rng(), metric)

Run the randomized algorithm `inner` `trials` times from different random
starts, and return the best approximation as measured by `metric` (default:
that of `inner`, or `:l1`). The algorithm must have an `rng` option, which is
set to a seeded generator for each trial, with the seeds drawn from `rng` up
front, so that the result is reproducible and independent of the number of
threads. If julia is started with multiple threads, the trials run in
parallel; consider how many threads are beneficial, particularly with a
commercial solver whose license may restrict the number of simultaneous
instances. Errors in a trial are reported directly.

The `trials` option of [`Cluster`](@ref) is a shorthand for this wrapper.
"""
@kwdef struct Restart{A<:ApproximationAlgorithm,R<:AbstractRNG} <:
              ApproximationAlgorithm
    inner::A
    trials::Int = 20
    rng::R = Random.default_rng()
    metric::Symbol = something(PiecewiseAffineApprox.metric(inner), :l1)
end
Restart(inner::ApproximationAlgorithm; kwargs...) = Restart(; inner, kwargs...)

planes(r::Restart) = planes(r.inner)
concave_planes(r::Restart) = concave_planes(r.inner)
strict(r::Restart) = strict(r.inner)
optimizer(r::Restart) = optimizer(r.inner)
supported_dimensions(r::Restart) = supported_dimensions(r.inner)
requires_convex_data(r::Restart) = requires_convex_data(r.inner)
function with(r::Restart; options...)
    for name ∈ keys(options)
        hasfield(typeof(r.inner), name) ||
            hasfield(Restart, name) ||
            throw(
                ArgumentError(
                    "Neither Restart nor $(nameof(typeof(r.inner))) has an option $name",
                ),
            )
    end
    # Options of both go to the wrapper, as its rng and metric are the ones
    # that matter for the restarts
    inner = (
        k => v for (k, v) ∈ options if
        hasfield(typeof(r.inner), k) && !hasfield(Restart, k)
    )
    outer = (k => v for (k, v) ∈ options if hasfield(Restart, k))
    r =
        isempty(inner) ? r :
        Restart(; _fields(r)..., inner = with(r.inner; inner...))
    return isempty(outer) ? r : Restart(; _fields(r)..., outer...)
end

# An algorithm without the wrapper that its options can add (the selection of
# Interpol, the restarts of Cluster), for the candidates and trials of that
# wrapper. A type of its own, since for the algorithm itself, with the option
# in a field, the compiler cannot rule out that the fit of a candidate wraps
# again: the recursion would make the type of the fits unknown, and the fit
# not trim-safe. The algorithm implements `_fit` for `_Plain{A}`.
struct _Plain{A<:ApproximationAlgorithm} <: ApproximationAlgorithm
    a::A
end
planes(w::_Plain) = planes(w.a)
concave_planes(w::_Plain) = concave_planes(w.a)
metric(w::_Plain) = metric(w.a)
strict(w::_Plain) = strict(w.a)
optimizer(w::_Plain) = optimizer(w.a)
supported_metrics(w::_Plain) = supported_metrics(w.a)
supported_strict(w::_Plain) = supported_strict(w.a)
supported_dimensions(w::_Plain) = supported_dimensions(w.a)
requires_convex_data(w::_Plain) = requires_convex_data(w.a)
_has_rng(w::_Plain) = _has_rng(w.a)
with(w::_Plain; options...) = _Plain(with(w.a; options...))
Base.show(io::IO, w::_Plain) = show(io, w.a)

# The fits of the trials, as (func, details), for the given seeds. With one
# thread, the trials run one after the other. With more, the first trial runs
# in the current task and the others in tasks of their own; the results of
# the tasks have the type of the first, as the trials only differ in the seed
# of the generator. Without tasks, and with the type of the results known to
# the compiler, a static (`juliac --trim=safe`) program built without threads
# runs the same trials.
function _trials(inner::ApproximationAlgorithm, data, seeds)
    trial(i) = _unwrap(_fit(with(inner; rng = StableRNG(seeds[i])), data))
    if Threads.nthreads() == 1 || length(seeds) == 1
        return [trial(i) for i ∈ eachindex(seeds)]
    end
    tasks = [@spawn trial(i) for i ∈ 2:length(seeds)]
    first = trial(1)
    fits = [first]
    for task ∈ tasks
        f = try
            fetch(task)
        catch e
            # Report the error of the trial rather than the failure of the task
            e isa TaskFailedException ? throw(e.task.result) : rethrow()
        end
        push!(fits, f::typeof(first))
    end
    return fits
end

function Base.show(io::IO, r::Restart)
    return print(
        io,
        "Restart(",
        r.inner,
        "; trials = ",
        r.trials,
        ", metric = :",
        r.metric,
        ")",
    )
end

# Whether the algorithm has an rng option, through wrappers
_has_rng(a::ApproximationAlgorithm) = hasfield(typeof(a), :rng)
_has_rng(s::Select) = _has_rng(s.inner)

function _fit(r::Restart, data::FunctionEvaluations)
    r.trials ≥ 1 || throw(ArgumentError("Restart requires trials ≥ 1"))
    _has_rng(r.inner) || throw(
        ArgumentError(
            "Restart requires an algorithm with an rng option, got " *
            "$(nameof(typeof(r.inner)))",
        ),
    )
    # One seed per trial up front, so that the result does not depend on how
    # the trials are scheduled across threads
    seeds = rand(r.rng, UInt64, r.trials)
    fits = _trials(r.inner, data, seeds)
    errors = [approximation_error(f, data, r.metric) for (f, _) ∈ fits]
    best = argmin(errors)
    @debug "Restart: best of $(r.trials) trials has error $(errors[best]) ($(r.metric))"
    func, inner = fits[best]
    return func,
    (trials = r.trials, errors = errors, best = best, inner = inner)
end

# ---------------------------------------------------------------------------
# Normalization of the data, shared by the algorithms so that their
# tolerances and heuristics are independent of the scale and offset of the
# data: points x̃ = T (x - μ) and values z̃ = (z - ν) / s.

struct Normalization
    μ::Vector{Float64}
    T::Matrix{Float64}
    ν::Float64
    s::Float64
    # Half the range of the points in each coordinate (1 for a constant
    # coordinate), the scale of the coefficients of a plane
    σ::Vector{Float64}
end

"""
    _normalize(data::FunctionEvaluations; whiten = false, values = true, floor = 0.0)

The data normalized, and the [`Normalization`](@ref) to transform a fit back
with [`_denormalize`](@ref). Each coordinate of the points is shifted to its
mid-range and scaled to [-1, 1]; constant coordinates are only shifted. With
`whiten = true`, the points are instead centered at their mean, scaled by
their ranges, and rotated and scaled to unit covariance (ZCA whitening), which
makes a fit invariant to affine transformations of the points, as in Magnani
& Boyd (Sect. 1.3). With `values = true`, the values are
likewise shifted to their mid-range and scaled to [-1, 1]; constant values are
scaled by `floor` if positive, e.g. a tolerance, and otherwise not scaled.
"""
function _normalize(
    data::FunctionEvaluations{D};
    whiten = false,
    values = true,
    floor = 0.0,
) where {D}
    X = [p[i] for i ∈ 1:D, p ∈ data.points]
    lo, hi = vec(minimum(X, dims = 2)), vec(maximum(X, dims = 2))
    # Whitened points are centered at the mean, as the whitening makes them
    # have zero mean and unit covariance; otherwise at the mid-range
    μ = whiten ? vec(mean(X, dims = 2)) : (lo .+ hi) ./ 2
    σ = [h > l ? (h - l) / 2 : 1.0 for (l, h) ∈ zip(lo, hi)]
    if whiten
        # Scaled by the ranges before whitening, so that coordinates with a
        # small but genuine range are not treated as degenerate
        S = Diagonal([h > l ? 1 / (h - l) : 1.0 for (l, h) ∈ zip(lo, hi)])
        T = Matrix(_whitening(S * (X .- μ)) * S)
        X̃ = T * (X .- μ)
    else
        T = Matrix{Float64}(Diagonal(1 ./ σ))
        X̃ = (X .- μ) ./ σ
    end
    ν, s = 0.0, 1.0
    if values
        zlo, zhi = extrema(data.values)
        ν = (zlo + zhi) / 2
        s = zhi > zlo ? (zhi - zlo) / 2 : floor > 0 ? floor : 1.0
    end
    normalized =
        FunctionEvaluations(_points(X̃, Val(D)), (data.values .- ν) ./ s)
    return normalized, Normalization(μ, T, ν, s, σ)
end

# The columns of X as points (D-tuples). A function of its own, since a closure
# over X̃ in `_normalize`, which is assigned in two branches, would box it.
_points(X::AbstractMatrix, ::Val{D}) where {D} =
    [ntuple(i -> X[i, l], Val(D)) for l ∈ axes(X, 2)]

"""
    _clean_coefficients!(a, w, scale; rtol = 1e-12)

Set the coefficients `a` of a plane to zero where they are rounding noise:
where `|aⱼ| wⱼ`, the change of the plane over the width `wⱼ` of the domain in
coordinate `j`, is at most `rtol` times the largest of `scale` and these
changes. Fitted planes otherwise carry coefficients of the order of 1e-17
instead of zero, which have misled the presolve of a MIP solver into a wrong
optimum.
"""
function _clean_coefficients!(a::AbstractVector, w, scale; rtol = 1e-12)
    τ = rtol * max(scale, maximum(abs(a[j]) * w[j] for j ∈ eachindex(a); init = 0.0))
    for j ∈ eachindex(a)
        abs(a[j]) * w[j] ≤ τ && (a[j] = zero(a[j]))
    end
    return a
end

# The whitening transform W of the centered points X (columns), such that
# W X has identity covariance in the directions where the points vary.
# Directions with (near) zero variance are mapped to zero. The whitening is
# ZCA (W = Σ^(-1/2)), which is unique and leaves data that is only scaled
# along the axes in identical coordinates.
function _whitening(X)
    D, N = size(X)
    N < 2 && return Matrix{Float64}(I, D, D)
    λ, V = eigen(Symmetric(cov(X, dims = 2)))
    keep = λ .> 1e-10 * max(maximum(λ), 0)
    any(keep) || return Matrix{Float64}(I, D, D)
    Vᵣ = V[:, keep]
    return Vᵣ * Diagonal(1 ./ sqrt.(λ[keep])) * Vᵣ'
end

# The points of the normalized data as the columns of a matrix
function _matrix(data::FunctionEvaluations{D}) where {D}
    return [p[i] for i ∈ 1:D, p ∈ data.points]
end

"""
    _denormalize(pwa::PWAFunc{Convex}, n::Normalization)
    _denormalize(plane::Plane, n::Normalization)

A plane ã⋅x̃ + b̃ fitted to normalized points x̃ = T (x - μ) and values
z̃ = (z - ν) / s, in the original coordinates: a = s Tᵀã, b = ν + s (b̃ - ãᵀTμ).
"""
function _denormalize(p::Plane{D}, n::Normalization) where {D}
    ã = collect(p.α)
    a = n.s .* (n.T' * ã)
    b = n.ν + n.s * (p.β - dot(ã, n.T * n.μ))
    # Coefficients that change the plane by less than 1e-12 of the range of
    # the values over the data are rounding noise
    _clean_coefficients!(a, n.σ, n.s)
    return Plane{D}(ntuple(j -> a[j], Val(D)), b)
end
function _denormalize(pwa::PWAFunc{Convex,D}, n::Normalization) where {D}
    return PWAFunc{Convex,D}([_denormalize(p, n) for p ∈ pwa.planes])
end
