# Parameters as part of the model's interface.
#
# A rate constant, and any constant inside a rate law (a cap on a load, a Bd death
# threshold, the weight of a stage in a lumped event), is an expression in named
# parameters (`ParamExpr`): "the encounter rate of adults" is the parameter `γ_adult`,
# written once, and every transition that uses it refers to it by name. A block's
# parameters are the names in its expressions; composition identifies parameters of the
# same name across blocks, as it identifies species, and refuses two values for one name.
# Each parameter carries its current value, so a block evaluates as it stands; the
# composite is evaluated at other values by `with_parameters`, without rebuilding a
# block. Expressions are evaluated in the order they are written, so they give the same
# numbers, to the last bit, as the arithmetic they replace.

"""
    ParamExpr

An expression in named parameters: a constant, a parameter (`param(name, value)`, with
its current value), or `*`, `/`, `one_minus`, `neglog`, `pmax` and `relative` of
expressions. Constants fold as they combine.
"""
struct ParamExpr
    op::Symbol                 # :const, :param, :mul, :div, :one_minus, :neglog, :max, :rel
    value::Float64             # the constant, or the parameter's current value
    name::Symbol               # the parameter's name
    args::Vector{ParamExpr}
end
Base.:(==)(a::ParamExpr, b::ParamExpr) =
    a.op == b.op && isequal(a.value, b.value) && a.name == b.name && a.args == b.args
Base.hash(a::ParamExpr, h::UInt) = hash((a.op, a.value, a.name, a.args), h)

const _NONAME = Symbol("")
pconst(x::Real) = ParamExpr(:const, float(x), _NONAME, ParamExpr[])
ParamExpr(x::Real) = pconst(x)
_node(op, args...) = ParamExpr(op, NaN, _NONAME, collect(ParamExpr, args))
isconst(e::ParamExpr) = e.op == :const

"""    param(name, value) -> ParamExpr

The parameter `name`, whose current value is `value`."""
param(name, value::Real) = ParamExpr(:param, float(value), Symbol(name), ParamExpr[])

Base.:*(a::ParamExpr, b::ParamExpr) = isconst(a) && isconst(b) ? pconst(a.value * b.value) : _node(:mul, a, b)
Base.:/(a::ParamExpr, b::ParamExpr) = isconst(a) && isconst(b) ? pconst(a.value / b.value) : _node(:div, a, b)
Base.:*(a::Real, b::ParamExpr) = pconst(a) * b
Base.:*(a::ParamExpr, b::Real) = a * pconst(b)
Base.:/(a::ParamExpr, b::Real) = a / pconst(b)
Base.:/(a::Real, b::ParamExpr) = pconst(a) / b

"""1 − x."""
one_minus(a::ParamExpr) = isconst(a) ? pconst(1 - a.value) : _node(:one_minus, a)
"""−log x: the rate at which an event over one time unit happens with probability 1 − x."""
neglog(a::ParamExpr) = isconst(a) ? pconst(-log(a.value)) : _node(:neglog, a)
"""The largest of the expressions."""
pmax(as::AbstractVector{ParamExpr}) = all(isconst, as) ? pconst(maximum(a.value for a in as)) : _node(:max, as...)
"""a / k, or 1 when k is not positive: a weight relative to the largest rate `k`."""
relative(a::ParamExpr, k::ParamExpr) =
    isconst(a) && isconst(k) ? pconst(k.value > 0 ? a.value / k.value : 1.0) : _node(:rel, a, k)

"""
    pvalue(e, p = nothing) -> Float64

The value of `e`, with each parameter at `p[name]` if `p` has it, else at its current value.
"""
function pvalue(e::ParamExpr, p = nothing)
    op = e.op
    op == :const && return e.value
    op == :param && return p === nothing ? e.value : get(p, e.name, e.value)
    op == :mul && return pvalue(e.args[1], p) * pvalue(e.args[2], p)
    op == :div && return pvalue(e.args[1], p) / pvalue(e.args[2], p)
    op == :one_minus && return 1 - pvalue(e.args[1], p)
    op == :neglog && return -log(pvalue(e.args[1], p))
    op == :max && return maximum(pvalue(a, p) for a in e.args)
    op == :rel && (k = pvalue(e.args[2], p); return k > 0 ? pvalue(e.args[1], p) / k : 1.0)
    error("unknown parameter expression $op")
end

"""
    rebind(e, q, memo = IdDict()) -> ParamExpr

`e` with each parameter named in `q` set to its value there: the same expression, at new
current values. An expression shared by many transitions is rebound once (`memo`).
"""
function rebind(e::ParamExpr, q::AbstractDict, memo::IdDict = IdDict{ParamExpr,ParamExpr}())
    get!(memo, e) do
        e.op == :param && return haskey(q, e.name) ? param(e.name, q[e.name]) : e
        isempty(e.args) && return e
        args = [rebind(a, q, memo) for a in e.args]
        all(a === b for (a, b) in zip(args, e.args)) ? e : ParamExpr(e.op, e.value, e.name, args)
    end
end

"""The parameters of `e` with their current values."""
function parameter_values(e::ParamExpr, into = Dict{Symbol,Float64}())
    if e.op == :param
        if haskey(into, e.name) && !isequal(into[e.name], e.value)
            error("parameter $(e.name) has two values, $(into[e.name]) and $(e.value)")
        end
        into[e.name] = e.value
    end
    foreach(a -> parameter_values(a, into), e.args)
    return into
end

function Base.show(io::IO, e::ParamExpr)
    op = e.op
    if op == :const
        print(io, repr(e.value))
    elseif op == :param
        print(io, e.name)
    elseif op == :mul
        unit(a) = isconst(a) && a.value == 1          # a product with 1 prints as the other
        unit(e.args[1]) ? print(io, e.args[2]) : unit(e.args[2]) ? print(io, e.args[1]) :
                          print(io, e.args[1], "·", e.args[2])
    elseif op == :div
        print(io, e.args[1], "/", e.args[2].op in (:const, :param) ? "" : "(", e.args[2],
              e.args[2].op in (:const, :param) ? "" : ")")
    elseif op == :one_minus
        print(io, "(1 − ", e.args[1], ")")
    elseif op == :neglog
        print(io, "−log ", e.args[1].op in (:const, :param) ? "" : "", e.args[1])
    elseif op == :max
        print(io, "max(", join(string.(e.args), ", "), ")")
    else
        print(io, e.args[1], "/", e.args[2])
    end
end
