# Rate laws composed from factors.
#
# A rate law that is not mass action is an expression built from a few generic factors,
# combined with `*` and `+` the way blocks are combined with `oapply`:
#
#     tokens(s)          the count of species s
#     atleast(s, c)      1 if s ≥ c, else 0
#     below(s, c)        1 if s < c, else 0
#     saturating(s, h)   s / (s + h)
#     hill(s, c, n)      (s/c)ⁿ / (1 + (s/c)ⁿ)
#     logistic(s, K)     max(0, 1 − s/K)
#
# Every expression is kept as a weighted sum of products of factors (products of sums
# are expanded), and the transition fires at k × that sum. The Briggs model needs three
# (src/model.jl):
#
#     Bd death of a frog            tokens(X) * atleast(S, Smax)
#     load growth up to a cap       tokens(Z) * tokens(X) * below(S, Smax)
#     an event of a staged slot     tokens(Z) * (w₁ * tokens(X₁) * below(S, cap₁) + …)
#
# and other models write theirs with no change to the package, such as a load-dependent
# hazard tokens(A) * hill(S, Smax, h) or births tokens(N) * saturating(Q, h) * logistic(T, K).
#
# A factor law is stored in a `RateLaw` of kind `FACTORS`: the species it reads in
# `reads`, and the expression flattened into numbers in `consts`, so it travels through
# composition and caching as plain data. A law that is a plain product of the
# transition's inputs is stored as `MASS`, so it stays usable in exact phases. The
# factors are a fixed list, but of generic functions, not of any model's events: a new
# kind of model adds at most a factor.

# --- the expression algebra ---------------------------------------------------------

const F_TOKENS, F_ATLEAST, F_BELOW, F_SATURATING, F_HILL, F_LOGISTIC = 1, 2, 3, 4, 5, 6
const _NPARAMS = (0, 1, 1, 1, 2, 1)                  # constants each factor takes
const FACTOR_KINDS = Dict(
    F_TOKENS => "tokens(s) = s",
    F_ATLEAST => "atleast(s, c) = [s ≥ c]",
    F_BELOW => "below(s, c) = [s < c]",
    F_SATURATING => "saturating(s, h) = s/(s + h)",
    F_HILL => "hill(s, c, n) = (s/c)ⁿ/(1 + (s/c)ⁿ)",
    F_LOGISTIC => "logistic(s, K) = max(0, 1 − s/K)")

"""One factor of a rate: a function of one species' count (see `FACTOR_KINDS`), with
constants that may be parameter expressions."""
struct Factor
    op::Int
    species::Symbol
    params::Vector{ParamExpr}
end
Base.:(==)(a::Factor, b::Factor) = a.op == b.op && a.species == b.species && a.params == b.params
Base.hash(a::Factor, h::UInt) = hash((a.op, a.species, a.params), h)

"""A rate expression: Σ terms, each a weight (a parameter expression) times a product of
factors."""
struct RateExpr
    terms::Vector{Pair{ParamExpr,Vector{Factor}}}
end
Base.:(==)(a::RateExpr, b::RateExpr) = a.terms == b.terms

_p(x::Real) = pconst(float(x))
_p(x::ParamExpr) = x
RateExpr(f::Factor) = RateExpr([pconst(1.0) => [f]])
RateExpr(x::Union{Real,ParamExpr}) = RateExpr([_p(x) => Factor[]])

tokens(s) = RateExpr(Factor(F_TOKENS, Symbol(s), ParamExpr[]))
atleast(s, c) = RateExpr(Factor(F_ATLEAST, Symbol(s), [_p(c)]))
below(s, c) = (c = _p(c); isconst(c) && isinf(c.value) && c.value > 0 ? RateExpr(1.0) :
                          RateExpr(Factor(F_BELOW, Symbol(s), [c])))
saturating(s, h) = RateExpr(Factor(F_SATURATING, Symbol(s), [_p(h)]))
hill(s, c, n) = RateExpr(Factor(F_HILL, Symbol(s), [_p(c), _p(n)]))
logistic(s, K) = RateExpr(Factor(F_LOGISTIC, Symbol(s), [_p(K)]))

Base.:+(a::RateExpr, b::RateExpr) = RateExpr(vcat(a.terms, b.terms))
Base.:*(a::RateExpr, b::RateExpr) =
    RateExpr([wa * wb => vcat(fa, fb) for (wa, fa) in a.terms for (wb, fb) in b.terms])
Base.:*(x::Union{Real,ParamExpr}, a::RateExpr) = RateExpr(x) * a
Base.:*(a::RateExpr, x::Union{Real,ParamExpr}) = a * RateExpr(x)
Base.:+(x::Union{Real,ParamExpr}, a::RateExpr) = RateExpr(x) + a
Base.:+(a::RateExpr, x::Union{Real,ParamExpr}) = a + RateExpr(x)
Base.prod(fs::AbstractVector{RateExpr}) = isempty(fs) ? RateExpr(1.0) : reduce(*, fs)

"""The expression with every species `s` replaced by `f(s)`."""
substitute(e::RateExpr, f) = RateExpr([w => [Factor(x.op, f(x.species), x.params) for x in fs] for (w, fs) in e.terms])

const _FNAMES = Dict(F_TOKENS => "", F_ATLEAST => "atleast", F_BELOW => "below",
                     F_SATURATING => "saturating", F_HILL => "hill", F_LOGISTIC => "logistic")
_show(f::Factor) = f.op == F_TOKENS ? string(f.species) :
    string(_FNAMES[f.op], "(", join(vcat(string(f.species), [string(p) for p in f.params]), ", "), ")")
_one(w::ParamExpr) = isconst(w) && w.value == 1
function Base.show(io::IO, e::RateExpr)
    isempty(e.terms) && return print(io, "0")
    print(io, join([(_one(w) && !isempty(fs) ? "" : string(w) * (isempty(fs) ? "" : " × ")) *
                    join(_show.(fs), " × ") for (w, fs) in e.terms], " + "))
end

# --- storage in a RateLaw (kind FACTORS) ---------------------------------------------

# consts = [number of terms; for each term: weight, number of factors; for each factor:
# op, position of its species in reads, its constants]; the weights and constants that
# are parameter expressions are also listed by position (cexprs)
function _encode(e::RateExpr)
    reads = unique([f.species for (_, fs) in e.terms for f in fs])
    pos = Dict(s => i for (i, s) in enumerate(reads))
    c = Float64[length(e.terms)]
    cx = Pair{Int,ParamExpr}[]
    store!(x::ParamExpr) = (push!(c, pvalue(x)); isconst(x) || push!(cx, length(c) => x))
    for (w, fs) in e.terms
        store!(w)
        push!(c, length(fs))
        for f in fs
            push!(c, f.op, pos[f.species])
            foreach(store!, f.params)
        end
    end
    return reads, c, cx
end

"""The rate expression of `law`; `inputs`, the transition's input species, give the
product that a mass-action law stands for."""
function rate_expr(law::RateLaw, inputs = Symbol[])
    law.kind == MASS && return prod(RateExpr[tokens(s) for s in inputs])
    law.kind == FACTORS && return _decode(law.reads, law.consts, law.cexprs)
    error("unknown rate-law kind $(law.kind)")
end

function _decode(reads, c, cexprs = Pair{Int,ParamExpr}[])
    cx = Dict(cexprs)
    at(i) = get(cx, i, pconst(c[i]))
    terms = Pair{ParamExpr,Vector{Factor}}[]
    p = 2
    for _ in 1:Int(c[1])
        w, nf = at(p), Int(c[p+1]); p += 2
        fs = Factor[]
        for _ in 1:nf
            op = Int(c[p]); np = _NPARAMS[op]
            push!(fs, Factor(op, reads[Int(c[p+1])], [at(i) for i in p+2:p+1+np]))
            p += 2 + np
        end
        push!(terms, w => fs)
    end
    return RateExpr(terms)
end

_is_mass(e::RateExpr, ins) = length(e.terms) == 1 && _one(first(e.terms[1])) &&
    all(f -> f.op == F_TOKENS, last(e.terms[1])) && sort([f.species for f in last(e.terms[1])]) == sort(ins)

"""
    TransitionSpec(name, inputs, outputs, k, expr::RateExpr; type = :untyped, phase = :any)

A transition that fires at `k × expr` (`k` a number or a parameter expression). A plain
product of the inputs is stored as mass action.
"""
function TransitionSpec(name, ins, outs, k, e::RateExpr; type = :untyped, phase = :any)
    ins = collect(Symbol, ins)
    _is_mass(e, ins) && return TransitionSpec(name, ins, outs, k; type, phase)
    reads, c, cx = _encode(e)
    return TransitionSpec(name, ins, outs, k, FACTORS, reads, c; type, phase, cexprs = cx)
end

"""The rate expression of transition `t` (mass action as the product of its inputs)."""
rate_expr(t::TransitionSpec) = rate_expr(t.law, t.inputs)

# --- evaluation ---------------------------------------------------------------------

@inline function _factor(op, x, c, p)
    op == F_TOKENS && return x
    op == F_ATLEAST && return x >= c[p] ? 1.0 : 0.0
    op == F_BELOW && return x < c[p] ? 1.0 : 0.0
    op == F_SATURATING && return x / (x + c[p])
    op == F_HILL && (y = (x / c[p])^c[p+1]; return y / (1 + y))
    op == F_LOGISTIC && return max(0.0, 1 - x / c[p])
    error("unknown factor $op")
end

@inline _int(x) = unsafe_trunc(Int, x)    # the flattened integers are exact in Float64

# the expression's value at state u (reads resolved to species indices `rd`), without
# allocating: one pass over the flattened terms; a term stops at its first zero factor
@inline function _factor_rate(rd, c, u)
    total = 0.0
    p = 2
    @inbounds for _ in 1:_int(c[1])
        w, nf = c[p], _int(c[p+1])
        p += 2
        for _ in 1:nf
            op = _int(c[p])
            if w != 0
                w *= _factor(op, _pos(u[rd[_int(c[p+1])]]), c, p + 2)
            end
            p += 2 + _NPARAMS[op]
        end
        total += w
    end
    return total
end
