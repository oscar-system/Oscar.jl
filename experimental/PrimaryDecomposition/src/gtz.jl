# ---------------------------------------------------------------------------
# The algorithm of Gianni, Trager and Zacharias for primary decomposition and
# minimal associated primes, see `primdecGTZ` and `minAssGTZ` of Singular's
# `primdec.lib`. For a maximal independent set `U` of the ideal `I` and the
# lcm `h` of the leading coefficients of a Groebner basis with respect to a block
# ordering with the variables `U` last,
#   I = (I : h^oo) ∩ (I + <h^k>),
# where the first ideal is the contraction of a zero-dimensional ideal of
# `K(U)[x]`, which is decomposed by `_pd_zero_dimensional_decomposition`, and
# the second ideal is treated recursively.
# ---------------------------------------------------------------------------

# One step of the algorithm. Returns the pairs `(Q, P)` of primary components
# and associated primes of the part `I : h^oo`, as well as the list of ideals
# that are left to be decomposed. In the mode `:primary` this is `I + <f^k>`, in
# the other mode (for associated primes) it is `I + <g>` for the irreducible
# factors `g` of `f`.
function _pd_gtz_step(I::MPolyIdeal; mode::Symbol=:primary)
  unit = ideal(base_ring(I), [one(base_ring(I))])
  R = base_ring(I)
  n = ngens(R)
  T = typeof(I)
  d = dim(I)
  if d == 0
    primary = mode == :primary
    comps = primary ? nothing : _pd_try_zero_primes_triangular(I)
    comps === nothing && (comps = _pd_try_zero_decomposition_lex_zero(I; primary))
    comps === nothing && (comps = _pd_zero_dimensional_decomposition(I; primary))
    return comps, typeof(I)[]
  end
  if d == n
    # the zero ideal
    return Tuple{T,T}[(I, I)], T[]
  end
  U = _pd_independent_set(I)
  E = _pd_extension(R, U)
  primary = mode == :primary
  res = Tuple{T,T}[]
  lex_data = _pd_try_zero_decomposition_lex(E, I; primary)
  if lex_data === nothing
    J = _pd_extend_ideal(E, I)
    for (Q, P) in _pd_zero_dimensional_decomposition(J; primary)
      Pc = _pd_contract(E, gens(P))
      push!(res, (primary ? _pd_contract(E, gens(Q)) : Pc, Pc))
    end
    cs = _pd_lead_coeffs(I, U)
  else
    comps, cs = lex_data
    for (Q, P) in comps
      Pc = _pd_contract_lex(E, P)
      push!(res, (primary ? _pd_contract_lex(E, Q) : Pc, Pc))
    end
  end
  _, facs, f, k = _pd_split_by(I, cs; index=primary)
  if isempty(facs)
    rest = T[]
  elseif primary
    rest = [_pd_add(I, [f^k])]
  else
    # every prime containing `I` and `f` contains some irreducible factor of `f`
    rest = [_pd_add(I, [g]) for g in facs]
  end
  return res, rest
end

@doc raw"""
    primary_decomposition_gtz(I::MPolyIdeal) -> Vector{Tuple{MPolyIdeal, MPolyIdeal}}

Compute a primary decomposition of `I` with the algorithm of Gianni, Trager and
Zacharias. The result is a vector of pairs `(Q, P)` where `Q` is a primary
component and `P` its radical (the associated prime). The decomposition is
irredundant: no component can be removed without changing the intersection.
The base field of the polynomial ring has to be `QQ` or a finite field.

# Examples
```jldoctest
julia> R, (x, y, z) = polynomial_ring(QQ, [:x, :y, :z]);

julia> I = ideal(R, [x*y, x*z]);

julia> length(primary_decomposition_gtz(I))
2
```
"""
function primary_decomposition_gtz(I::MPolyIdeal)
  R = base_ring(I)
  T = typeof(I)
  I = _pd_clean(I)
  _pd_is_unit(I) && return Tuple{T,T}[]
  comps = _pd_radical_zero_decomposition(I)
  comps === nothing || return comps
  C = _PDComponents{T}()
  todo = [I]
  while !isempty(todo)
    cur = pop!(todo)
    _pd_covered!(C, cur) && continue
    comps, rest = _pd_gtz_step(cur; mode=:primary)
    for (Q, P) in comps
      _pd_push_component!(C, Q, P)
    end
    append!(todo, filter(!_pd_is_unit, rest))
  end
  return _pd_irredundant(C.comps)
end

# The primary decompositions collect their components together with the
# intersection `inter` of the first `n` of them, which is `nothing` for `n = 0`.
# Throughout, `I` is the intersection of the components found so far and of the
# ideals that are left to be decomposed, so an ideal or a component containing
# `inter` is redundant and is skipped, as with the ideal `ser` in `decomp` of
# `primdec.lib`. This avoids the decomposition of many embedded components.
mutable struct _PDComponents{T<:MPolyIdeal}
  comps::Vector{Tuple{T,T}}
  inter::Union{Nothing,T}
  n::Int
  _PDComponents{T}() where {T<:MPolyIdeal} = new{T}(Tuple{T,T}[], nothing, 0)
end

# Whether the ideal `J` that is left to be decomposed contains the intersection
# of all components found so far. The intersection is only updated here, as the
# components found in one step are often many zero-dimensional ones, whose
# intersection is expensive over `QQ` and not needed if nothing is left.
function _pd_covered!(C::_PDComponents, J::MPolyIdeal)
  if C.n < length(C.comps)
    Qs = [Q for (Q, _) in C.comps[C.n+1:end]]
    C.inter === nothing || pushfirst!(Qs, C.inter)
    C.inter = length(Qs) == 1 ? Qs[1] : intersect(Qs...)
    C.n = length(C.comps)
  end
  return C.inter !== nothing && is_subset(C.inter, J)
end

# Add the component `(Q, P)` unless it contains the intersection of the
# components known so far.
function _pd_push_component!(C::_PDComponents, Q::MPolyIdeal, P::MPolyIdeal)
  C.inter !== nothing && is_subset(C.inter, Q) && return C
  push!(C.comps, (Q, P))
  return C
end

# Remove duplicates and redundant primary components, and merge components
# belonging to the same prime.
function _pd_irredundant(L::Vector{Tuple{T,T}}) where {T<:MPolyIdeal}
  isempty(L) && return L
  # merge components with the same prime
  merged = Tuple{T,T}[]
  for (Q, P) in L
    idx = findfirst(((_, P2),) -> _pd_ideals_equal(P, P2), merged)
    if idx === nothing
      push!(merged, (Q, P))
    else
      merged[idx] = (intersect(merged[idx][1], Q), P)
    end
  end
  # A component `Q` with prime `P` is redundant if and only if the intersection of
  # the other components whose primes are contained in `P` lies in `Q`, since the
  # remaining components become the unit ideal when localizing at `P`. These primes
  # have a larger dimension, so the components are decided in the order of
  # decreasing dimension, and only the components that are kept are needed.
  keep = falses(length(merged))
  for i in sortperm([dim(P) for (_, P) in merged]; rev=true)
    Q, P = merged[i]
    below = [merged[j][1] for j in eachindex(merged) if keep[j] && is_subset(merged[j][2], P)]
    keep[i] = isempty(below) || !is_subset(length(below) == 1 ? below[1] : intersect(below...), Q)
  end
  return merged[keep]
end

@doc raw"""
    minimal_associated_primes_gtz(I::MPolyIdeal) -> Vector{MPolyIdeal}

Compute the minimal associated primes of `I` with the algorithm of Gianni,
Trager and Zacharias.

# Examples
```jldoctest
julia> R, (x, y, z) = polynomial_ring(QQ, [:x, :y, :z]);

julia> length(minimal_associated_primes_gtz(ideal(R, [x*y, x*z])))
2
```
"""
function minimal_associated_primes_gtz(I::MPolyIdeal)
  T = typeof(I)
  I = _pd_clean(I)
  _pd_is_unit(I) && return T[]
  primes = T[]
  todo = filter(!_pd_is_unit, _pd_factorizing_pieces(I))
  while !isempty(todo)
    cur = pop!(todo)
    # every prime containing `cur` contains a prime found so far that lies in
    # `cur`, so it is not a new minimal prime
    any(P -> is_subset(P, cur), primes) && continue
    comps, rest = _pd_gtz_step(cur; mode=:radical)
    for (_, P) in comps
      push!(primes, P)
    end
    append!(todo, filter(!_pd_is_unit, rest))
  end
  return _pd_minimal_elements(primes)
end

# The primary decomposition of `I` if `I` is zero-dimensional and recognized as a
# radical ideal by `_pd_is_reduced_by_linear_form`, otherwise `nothing`. Then the
# components are the minimal primes, which are much cheaper to compute, as the
# ideal can be split by `facstd`.
function _pd_radical_zero_decomposition(I::MPolyIdeal)
  dim(I) == 0 || return nothing
  _pd_is_reduced_by_linear_form(_pd_zero_data(I)) || return nothing
  return [(P, P) for P in minimal_associated_primes_gtz(I)]
end

# The ideals computed by Singular's factorizing Groebner basis algorithm `facstd`,
# whose zero sets cover the one of `I`, together with their standard bases. The
# minimal primes of `I` are the minimal ones among the minimal primes of these
# ideals, which are usually much smaller than `I`; see `minAssGTZ` of
# `primdec.lib`. In contrast to `primdec.lib`, zero-dimensional ideals are split
# as well, since their lexicographical bases are much cheaper for the pieces, e.g.
# for noon-5 over QQ. Over QQ, `facstd` can be expensive without splitting the
# ideal, e.g. for cyclic-6, so it is only used if it splits the ideal modulo a
# prime, which it does if it splits the ideal over QQ (for almost all primes).
function _pd_factorizing_pieces(I::MPolyIdeal)
  R = base_ring(I)
  _pd_singular_supported(coefficient_ring(R)) || return [I]
  o = degrevlex(R)
  coefficient_ring(R) isa QQField && dim(I) == 0 && !_pd_facstd_splits_mod_p(I) && return [I]
  return map(Singular.facstd(singular_generators(I, o))) do sid
    J = MPolyIdeal(R, sid)
    J.gb[o] = IdealGens(R, sid)
    return J
  end
end

# Whether `facstd` splits the reduction of the ideal `I` of `QQ[x]` modulo a large
# prime, which is `false` if the prime divides a denominator. The prime is the
# largest one below 2^29, the bound for prime fields in Singular.
function _pd_facstd_splits_mod_p(I::MPolyIdeal{QQMPolyRingElem})
  R = base_ring(I)
  Fp = Native.GF(536870909)
  Rp, _ = polynomial_ring(Fp, symbols(R); cached=false)
  gs = elem_type(Rp)[]
  for g in gens(I)
    any(c -> is_zero(Fp(denominator(c))), coefficients(g)) && return false
    push!(gs, map_coefficients(c -> Fp(numerator(c)) // Fp(denominator(c)), g; parent=Rp))
  end
  return length(Singular.facstd(singular_generators(ideal(Rp, gs), degrevlex(Rp)))) > 1
end
