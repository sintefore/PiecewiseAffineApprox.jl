defaultmetric() = :l1
defaultplanes() = 4
defaulttimelimit() = 60

"""
    approx(input::FunctionEvaluations{D}, c::Curvature, a::ApproximationAlgorithm)

Return a `PWAFunc{Convex,D}` or `PWAFunc{Concave,D}` depending on `c`,
approximating the `input` points in `D` dimensions with the algorithm `a`, or
a [`DCFunc`](@ref) for `c = DC()`. Concave data is approximated by negating
the values, approximating with a convex function, and negating the result.
Use [`fit`](@ref) to also get the error, the time and the diagnostics of the
algorithm.
"""
function approx(input::FunctionEvaluations, c::Curvature, a::ApproximationAlgorithm)
    return fit(input, c, a).func
end

"""
    fit(input::FunctionEvaluations, c::Curvature, a::ApproximationAlgorithm)
    fit(f::Function, bbox::Vector{<:Tuple}, c::Curvature, a::ApproximationAlgorithm; nsamples)

As [`approx`](@ref), but returning a [`FitResult`](@ref) with the
approximation, its error from the data, the time taken and the diagnostics of
the algorithm.
"""
function fit(
    input::FunctionEvaluations{D},
    c::Convex,
    a::ApproximationAlgorithm,
) where {D}
    if D ∉ supported_dimensions(a)
        throw(
            ArgumentError(
                "$(nameof(typeof(a))) supports functions of " *
                "$(_dimensions_text(supported_dimensions(a))), got $D variables. " *
                "Use another algorithm, e.g. Cluster.",
            ),
        )
    end
    isempty(input.points) && throw(ArgumentError("The data has no points"))
    _validate_options(a)
    t = @elapsed func, details = _unwrap(_fit(a, input))
    func = _with_domain(func, _data_domain(input))
    return _result(input, a, func, details, t)
end

function fit(input::FunctionEvaluations, c::Concave, a::ApproximationAlgorithm)
    r = fit(FunctionEvaluations(input.points, -input.values), Convex(), a)
    # (the positional constructor: the keyword one gets a domain of a union
    # type, which is not trim-safe)
    func = _as_concave(r.func)
    return FitResult(func, r.error, r.metric, r.time, a, r.details)
end

# The range of the data in each variable, as the domain of the approximation
function _data_domain(input::FunctionEvaluations{D}) where {D}
    return [extrema(p[i] for p ∈ input.points) for i ∈ 1:D]
end

dims(pwa::PWAFunc{C,D}) where {C,D} = D

function _dimensions_text(r)
    return length(r) == 1 ? "$(first(r)) variable" :
           "$(first(r)) to $(last(r)) variables"
end

# Sample the function on a uniform grid within the given bounding box using nsamples in each dimension
function _sample_uniform(f::Function, bbox::Vector{<:Tuple}, nsamples)
    dims = length(bbox)
    if dims == 1
        it = LinRange(bbox[dims][1], bbox[dims][2], nsamples)
        x = Tuple.(collect(it))
    else
        it = Iterators.product(
            (LinRange(bbox[d][1], bbox[d][2], nsamples) for d ∈ 1:dims)...,
        )
        x = vec(collect(it))
    end
    y = _evaluate_points(f, x)
    return FunctionEvaluations(x, y)
end

# The values of f at the points, given as tuples: f is called with the tuple
# if it accepts one, and otherwise with the coordinates as separate arguments
function _evaluate_points(f::Function, x)
    isempty(x) && return Float64[]
    if applicable(f, first(x))
        return [f(xx) for xx ∈ x]
    end
    return [f(xx...) for xx ∈ x]
end

"""
    approx(f::Function, bbox::Vector{<:Tuple}, c::Curvature, a::ApproximationAlgorithm; nsamples)
    approx(f::Function, bbox::NTuple{D,Tuple{Real,Real}}, c::Curvature, a::ApproximationAlgorithm; nsamples)

Approximate the function using a uniform sampling over the bounding box `bbox`,
with one `(lower, upper)` tuple for each dimension. The box can also be a tuple
of these tuples, e.g. `((-1, 1), (0, 2))`, whose length gives the number of
variables to the compiler: the fit is then compiled with the call, as a static
(`juliac --trim=safe`) program requires. The function is called with
the point as a tuple, e.g. `x -> x[1]^2 + x[2]^2`, if it accepts one, and
otherwise with the coordinates as separate arguments, e.g. `sin` or
`(x, y) -> x^2 + y^2`.

Additional keyword arguments:
- `nsamples`: the number of points used in each dimension. The default depends
  on the algorithm and the number of dimensions D:
  - [`MILP`](@ref): about `3 * D * planes` points in total, i.e.
    `ceil((3 * D * planes)^(1 / D))` in each dimension, since the size of
    the optimization problem grows with the number of points,
  - [`Cluster`](@ref) and [`Interpol`](@ref): `3 * planes` in each dimension,
  - other algorithms: about 100 points in total.
- `everywhere`: with `true`, the `strict` option of the algorithm holds over
  the whole box and not only at the sampled points: with `:outer` the
  approximation of a convex function lies below the function everywhere, and
  with `:inner` above it (interchanged for concave functions). The function
  must be convex or concave as given by `c` on the box, which is not checked;
  `DC()` is not supported. The planes are shifted by the largest amount
  the approximation is on the wrong side. With `refinements > 0` (default 0),
  the approximation is first refitted up to that many times with the points
  where it is on the wrong side added to the data, which can give a smaller
  shift at the cost of the refits, and of more planes for an algorithm with a
  tolerance. The details
  of the [`FitResult`](@ref) then have `bounds`, the largest deviations from
  the function over the box (see [`error_bounds`](@ref), which also describes
  how the deviations are found and when they are exact), the largest `shift`
  and the number of `refinements`. With `strict = :none` only the `bounds` are
  added.
"""
function approx(
    f::Function,
    bbox::Vector{<:Tuple},
    c::Curvature,
    a::ApproximationAlgorithm;
    nsamples = _default_samples(a, length(bbox)),
    kwargs...,
)
    return fit(f, bbox, c, a; nsamples, kwargs...).func
end

function fit(
    f::Function,
    bbox::Vector{<:Tuple},
    c::Curvature,
    a::ApproximationAlgorithm;
    nsamples = _default_samples(a, length(bbox)),
    everywhere::Bool = false,
    refinements::Int = 0,
)
    nsamples ≥ 2 || throw(ArgumentError("nsamples must be at least 2"))
    # The number of variables of the samples is only known at runtime. The
    # fit is called with invokelatest, so that the compiler does not infer it
    # for the abstract type of the samples, which is costly and of no use, but
    # compiles it for the actual type when it is called.
    data = _sample_uniform(f, bbox, nsamples)
    everywhere || return Base.invokelatest(fit, data, c, a)
    return Base.invokelatest(_fit_everywhere, f, bbox, data, c, a, refinements)
end

# The box as a tuple: the number of variables is known to the compiler, so
# that the fit needs no invokelatest
function approx(
    f::Function,
    bbox::NTuple{D,Tuple{Real,Real}},
    c::Curvature,
    a::ApproximationAlgorithm;
    nsamples = _default_samples(a, D),
    kwargs...,
) where {D}
    return fit(f, bbox, c, a; nsamples, kwargs...).func
end

function fit(
    f::F,
    bbox::NTuple{D,Tuple{Real,Real}},
    c::Curvature,
    a::ApproximationAlgorithm;
    nsamples = _default_samples(a, D),
    everywhere::Bool = false,
    refinements::Int = 0,
) where {F<:Function,D}
    nsamples ≥ 2 || throw(ArgumentError("nsamples must be at least 2"))
    data = _sample_uniform(f, bbox, nsamples)
    everywhere || return fit(data, c, a)
    return _fit_everywhere(f, collect(bbox), data, c, a, refinements)
end

function _sample_uniform(
    f::F,
    bbox::NTuple{D,Tuple{Real,Real}},
    nsamples,
) where {F<:Function,D}
    ranges = map(b -> LinRange(b[1], b[2], nsamples), bbox)
    x = D == 1 ? Tuple.(collect(ranges[1])) :
        vec(collect(Iterators.product(ranges...)))
    return FunctionEvaluations(x, _evaluate_points(f, x))
end

# Default number of samples in each of D dimensions
function _default_samples(a::ApproximationAlgorithm, D)
    p = planes(a)
    return isnothing(p) ? max(3, round(Int, 100^(1 / D))) : 3p
end
_default_samples(a::MILP, D) = max(2, ceil(Int, (3 * D * a.planes)^(1 / D)))
