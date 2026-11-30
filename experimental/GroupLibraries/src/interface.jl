################################################################################
#
#  Libraries of groups behind one interface
#
#    L = small_groups_library()      handle, a subtype of `GroupLibrary`
#    L[n, i]                         one group
#    S = find(L, filters...)         lazy selection, a `GroupLibrarySelection`
#    iterate(S), length(S), keys(S)  groups, their number, their ids
#
#  A selection is evaluated one value of the primary key (order, degree, ...)
#  at a time. A library implements the functions listed under "Protocol".
#
################################################################################

@doc raw"""
    GroupLibrary{T}

Abstract supertype of the handles for libraries of groups; `T` is the type of
the groups a handle returns.

A handle `L` is created by one of
[`small_groups_library`](@ref),
[`transitive_groups_library`](@ref),
[`primitive_groups_library`](@ref),
[`perfect_groups_library`](@ref),
[`groups_with_class_number_library`](@ref).
Each group in a library has an identifier. For the libraries above it is a
pair `(k, i)` where `k` is the value of the *primary key* of the library
(the order, the degree, ...) and `i` numbers the groups with that value.

- `L[k, i]` and `L[(k, i)]` return the group with identifier `(k, i)`.
- [`find(L::GroupLibrary, filters...)`](@ref) selects the groups with given
  properties.
- [`identify`](@ref) returns the identifier of a given group.
- [`has_groups`](@ref), [`has_number_of_groups`](@ref) and
  [`has_identification`](@ref) tell which part of a library is available.

# Examples
```jldoctest
julia> L = transitive_groups_library()
Library of transitive groups

julia> G = L[4, 3]
Permutation group of degree 4

julia> identify(L, G)
(4, 3)
```
"""
abstract type GroupLibrary{T} end

# The groups of `library` whose primary key lies in `keys` and which satisfy
# the filters `rest` and `checked`, each a pair `func => condition`.
# The library evaluates `rest`; `gaprest` is `rest` in the form GAP's
# selection functions expect. `checked` is evaluated on each group the
# library returns.
struct GroupLibrarySelection{L<:GroupLibrary,K<:IntegerUnion}
  library::L
  keys::Vector{K}
  rest::Tuple
  gaprest::Vector{Any}
  checked::Tuple
end

################################################################################
#
#  Protocol
#
################################################################################

# Required:
#   _name(L)::String           used for printing
#   _primary_key(L)            the function whose value is the primary key
#   _key_type(L)               type of the two entries of an identifier
#   _filter_attrs(L)           the filters the library evaluates, or `nothing`
#   _number(L, k)              number of groups with primary key `k`
#   getindex, identify, has_groups, has_number_of_groups, has_identification
#
# Optional, for a selection `S` and a value `k` of the primary key:
#   _pairs(S, k)               lazy iterator of `(id, group)`
#   _ids(S, k)                 lazy iterator of ids
#   _count(S, k)               number of groups
#   _first(S, k)               first group, or `nothing`

_is_primary_key(L::GroupLibrary, f) = f === _primary_key(L)

# `nothing` if `x` is neither a value of the primary key nor a vector of
# values; `<=(n)` and `<(n)` bound the positive integers
function _key_values(::GroupLibrary, x)
  (x isa Bool || x isa AbstractVector{Bool}) && return nothing
  x isa IntegerUnion && return [x]
  x isa AbstractVector{<:IntegerUnion} && return x
  x isa Base.Fix2{typeof(<=),<:IntegerUnion} && return 1:x.x
  x isa Base.Fix2{typeof(<),<:IntegerUnion} && return 1:(x.x - 1)
  return nothing
end

_wrap(::GroupLibrary{GAPGroup}, G::GapObj) = _oscar_group(G)
_wrap(::GroupLibrary{T}, G::GapObj) where {T} = T(_oscar_group(G))

function _translate(L::GroupLibrary, rest::Tuple)
  attrs = _filter_attrs(L)
  attrs === nothing && return Any[]
  return translate_group_library_args(rest; filter_attrs=attrs)
end

################################################################################
#
#  Filters
#
#  `find` turns each filter into a pair `func => condition`.
#
################################################################################

# the function that a keyword argument or a `Symbol` names
function _filter_key(L::GroupLibrary, name::Symbol)
  @req isdefined(Oscar, name) "there is no filter $name"
  f = getfield(Oscar, name)
  @req f isa Function "there is no filter $name"
  return f
end

# `in(list)` and `==(value)` are the explicit forms of a list and a value
_unwrap(c) = c
_unwrap(c::Base.Fix2{typeof(in),<:AbstractVector}) = c.x
_unwrap(c::Base.Fix2{typeof(==)}) = c.x isa AbstractVector ? c : c.x

_filter_pair(::GroupLibrary, f) = throw(ArgumentError("expected a function or a pair, got $f"))
_filter_pair(::GroupLibrary, f::Function) = f => true
_filter_pair(::GroupLibrary, f::ComposedFunction{typeof(!)}) = f.inner => false

function _filter_pair(L::GroupLibrary, (f, c)::Pair)
  f isa Symbol && (f = _filter_key(L, f))
  # `find(L; is_abelian)` passes the function as its own value
  c === f && return f => true
  return f => _unwrap(c)
end

# the positional filters of `find`, then its keyword arguments
function _filter_pairs(L::GroupLibrary, filters::Tuple, kwargs)
  return Pair[
    [_filter_pair(L, f) for f in filters]
    [_filter_pair(L, name => c) for (name, c) in kwargs]
  ]
end

# the filters the library evaluates, and those to check on each group
function _split_filters(L::GroupLibrary, filters)
  attrs = _filter_attrs(L)
  rest = Pair[]
  checked = Pair[]
  for (f, c) in filters
    if attrs === nothing || !haskey(attrs, f) || c isa Function
      push!(checked, f => c)
      continue
    end

    T = attrs[f][1]
    # `Bool <: Integer`, so `order => true` would pass as an order
    @req c isa T && (T === Bool || !(c isa Bool)) "bad argument $c for function $f"
    push!(rest, f => c)
  end
  return Tuple(rest), Tuple(checked)
end

# whether `G` satisfies all of `filters`
function _satisfies(G, filters)
  for (f, c) in filters
    v = f(G)
    if c isa Bool
      @req v isa Bool "$f returns $v, not `true` or `false`"
      v == c || return false
    elseif c isa Function
      c(v)::Bool || return false
    elseif c isa AbstractVector
      v in c || return false
    else
      v == c || return false
    end
  end
  return true
end

function _check_groups(L::GroupLibrary, k)
  @req has_groups(L, k) "$(_name(L)) with $(_primary_key(L)) $k are not available"
end

# all groups with primary key `k` are constructed and tested one by one
function _pairs_by_index(S::GroupLibrarySelection{L,K}, k) where {L,K}
  lib = S.library
  _check_groups(lib, k)
  candidates = (((k, K(i)), lib[k, i]) for i in 1:Int(_number(lib, k)))
  isempty(S.rest) && return candidates

  return Iterators.filter(p -> _satisfies(p[2], S.rest), candidates)
end

_pairs(S::GroupLibrarySelection, k) = _pairs_by_index(S, k)

function _ids(S::GroupLibrarySelection{L,K}, k) where {L,K}
  isempty(S.rest) || return (id for (id, _) in _pairs(S, k))

  # no group is needed to list all identifiers
  return ((k, K(i)) for i in 1:Int(_number(S.library, k)))
end

function _count(S::GroupLibrarySelection, k)
  isempty(S.rest) && return _number(S.library, k)
  return count(Returns(true), _ids(S, k))
end

function _first_by_iteration(S::GroupLibrarySelection, k)
  next = iterate(_pairs(S, k))
  return next === nothing ? nothing : next[1][2]
end

_first(S::GroupLibrarySelection, k) = _first_by_iteration(S, k)

# A GAP iterator as a Julia iterator. Each one here is created to be run
# through once, so it is consumed rather than copied first, as GAP.jl's own
# iteration does; `PrimitiveGroupsIterator` cannot be copied in PrimGrp 4.0.3.
struct _ConsumingGapIterator
  it::GapObj
end

Base.IteratorSize(::Type{_ConsumingGapIterator}) = Base.SizeUnknown()

function Base.iterate(x::_ConsumingGapIterator, _=nothing)
  GAPWrap.IsDoneIterator(x.it) && return nothing
  return GAPWrap.NextIterator(x.it), nothing
end

################################################################################
#
#  User interface
#
################################################################################

@doc raw"""
    find(L::GroupLibrary, filters...; kwargs...)

Return a lazy selection of the groups in `L` that satisfy all of `filters`
and `kwargs`.
A filter prescribes the value of a function `func` of the groups. It is
written `func => cond`, or `name = cond` as a keyword argument, where `name`
is the name of `func`. A function that returns `true` or `false` can also be
given as `func` or `!func`, which means `func => true` or `func => false`.
The condition `cond` is one of the following.

- A value: `func` must return it.
- A vector or range: `func` must return one of its elements.
- `in(list)` or `==(value)`: the same, written explicitly.
- Any other function: it must return `true` for the value of `func`,
  for example `>(4)` or `isodd`.

Any function of the groups can be a filter.
The documentation of each library lists the functions the library evaluates
itself; other filters, and conditions that are functions, are checked on
each group the library returns.
A keyword argument without value, as `is_abelian` in
`find(L; order = 16, is_abelian)`, means `is_abelian = true`.

The filters must restrict the primary key of `L` to finitely many values;
`<=(n)` and `<(n)` do so.
A leading integer or vector of integers abbreviates such a filter,
so `find(L, 16)` means `find(L, order => 16)` for a library whose primary
key is the order.

Creating the selection `S` computes nothing. Afterwards

- iterating `S` yields the groups, by increasing primary key and number;
  they are constructed one at a time,
- `collect(S)` returns them as a vector,
- `first(S)` returns the first group, `isempty(S)` tells whether there is one,
- `length(S)` returns the number of groups,
- `keys(S)` iterates over the identifiers of the groups,
- `pairs(S)` iterates over the pairs `identifier => group`.

`length` and `keys` construct groups only if the library cannot decide a
filter from precomputed data.

# Examples
```jldoctest
julia> L = small_groups_library();

julia> S = find(L, order => 16, !is_abelian)
Selection of small groups: order => 16, !is_abelian

julia> length(S)
9

julia> first(S)
Pc group of order 16

julia> collect(keys(S))
9-element Vector{Tuple{ZZRingElem, ZZRingElem}}:
 (16, 3)
 (16, 4)
 (16, 6)
 (16, 7)
 (16, 8)
 (16, 9)
 (16, 11)
 (16, 12)
 (16, 13)

julia> [describe(G) for G in find(L, 8)]
5-element Vector{String}:
 "C8"
 "C4 x C2"
 "D8"
 "Q8"
 "C2 x C2 x C2"

julia> length(find(L, order => 512, is_abelian))
30

julia> find(L; order = 16, is_abelian = false)
Selection of small groups: order => 16, !is_abelian

julia> count(L, 16, exponent => >(4))
6
```
"""
function find(L::GroupLibrary, filters...; kwargs...)
  key = _primary_key(L)
  K = _key_type(L)
  if !isempty(filters) && _key_values(L, filters[1]) !== nothing
    filters = (key => filters[1], Base.tail(filters)...)
  end

  keyvals = nothing
  keyconds = []
  rest = Pair[]
  for (f, c) in _filter_pairs(L, filters, kwargs)
    if !_is_primary_key(L, f)
      push!(rest, f => c)
      continue
    end

    vals = _key_values(L, c)
    if vals !== nothing
      keyvals = keyvals === nothing ? collect(vals) : intersect(keyvals, vals)
    else
      @req c isa Function "bad argument $c for function $key"
      push!(keyconds, c)
    end
  end
  @req keyvals !== nothing "must restrict $key to finitely many values"

  keyvals = sort!(unique!(K[k for k in keyvals if k >= 1]))
  filter!(k -> all(c -> c(k), keyconds), keyvals)
  rest, checked = _split_filters(L, rest)
  return GroupLibrarySelection(L, keyvals, rest, _translate(L, rest), checked)
end

@doc raw"""
    count(L::GroupLibrary, filters...; kwargs...)

Return the number of groups in `L` that satisfy all of `filters` and
`kwargs`, that is, `length(find(L, filters...; kwargs...))`;
see [`find(L::GroupLibrary, filters...)`](@ref).

# Examples
```jldoctest
julia> count(transitive_groups_library(), degree = 2:10, is_primitive)
48
```
"""
function Base.count(L::GroupLibrary, filters...; kwargs...)
  return length(find(L, filters...; kwargs...))
end

# more specific than `count(f, A::AbstractArray)`
Base.count(L::GroupLibrary, k::AbstractArray; kwargs...) = length(find(L, k; kwargs...))

@doc raw"""
    identify(L::GroupLibrary, G)

Return the identifier `(k, i)` of the group `G` in the library `L`,
that is, `L[k, i]` and `G` are equivalent in the sense of `L`
(isomorphic, or permutation isomorphic).
An exception is thrown if `G` does not belong to `L` or
if `has_identification(L, k)` is `false`,
where `k` is the value of the primary key of `L` for `G`.

# Examples
```jldoctest
julia> identify(small_groups_library(), symmetric_group(4))
(24, 12)

julia> identify(primitive_groups_library(), symmetric_group(4))
(4, 2)
```
"""
function identify end

@doc raw"""
    has_groups(L::GroupLibrary, k::IntegerUnion)

Return whether the groups in `L` with primary key `k` are available.

# Examples
```jldoctest
julia> has_groups(small_groups_library(), 768)
true

julia> has_groups(small_groups_library(), 1024)
false
```
"""
function has_groups end

@doc raw"""
    has_number_of_groups(L::GroupLibrary, k::IntegerUnion)

Return whether the number of groups in `L` with primary key `k` is available,
that is, whether `length(find(L, k))` works.

# Examples
```jldoctest
julia> has_number_of_groups(small_groups_library(), 1024)
true

julia> length(find(small_groups_library(), 1024))
49487367289
```
"""
function has_number_of_groups end

@doc raw"""
    has_identification(L::GroupLibrary, k::IntegerUnion)

Return whether [`identify`](@ref) is available for the groups in `L`
with primary key `k`.

# Examples
```jldoctest
julia> has_identification(small_groups_library(), 256)
true

julia> has_identification(small_groups_library(), 512)
false
```
"""
function has_identification end

function Base.getindex(L::GroupLibrary, id::Tuple{IntegerUnion,IntegerUnion})
  return L[id[1], id[2]]
end

Base.show(io::IO, L::GroupLibrary) = print(io, "Library of ", _name(L))

################################################################################
#
#  Selections
#
################################################################################

Base.IteratorSize(::Type{<:GroupLibrarySelection}) = Base.SizeUnknown()

function Base.eltype(::Type{<:GroupLibrarySelection{<:GroupLibrary{T}}}) where {T}
  return T
end

# the pairs `(id, group)` of `S`; the library evaluates the filters `S.rest`,
# here the groups it returns are checked against `S.checked`
function _selected(S::GroupLibrarySelection)
  ps = Iterators.flatten(_pairs(S, k) for k in S.keys)
  isempty(S.checked) && return ps
  return Iterators.filter(p -> _satisfies(p[2], S.checked), ps)
end

function Base.iterate(S::GroupLibrarySelection)
  groups = (G for (_, G) in _selected(S))
  return _advance(groups, iterate(groups))
end

function Base.iterate(S::GroupLibrarySelection, (groups, state))
  return _advance(groups, iterate(groups, state))
end

_advance(groups, next) = next === nothing ? nothing : (next[1], (groups, next[2]))

function Base.length(S::GroupLibrarySelection)
  isempty(S.checked) && return sum(k -> Int(_count(S, k)), S.keys; init=0)
  return count(Returns(true), _selected(S))
end

function Base.keys(S::GroupLibrarySelection)
  isempty(S.checked) && return Iterators.flatten(_ids(S, k) for k in S.keys)
  return (id for (id, _) in _selected(S))
end

# Base's fallback would run through the selection twice, once for the
# identifiers and once for the groups
Base.pairs(S::GroupLibrarySelection) = (id => G for (id, G) in _selected(S))

function Base.isempty(S::GroupLibrarySelection)
  isempty(S.checked) && return all(k -> _first(S, k) === nothing, S.keys)
  return isempty(_selected(S))
end

function Base.first(S::GroupLibrarySelection)
  if isempty(S.checked)
    for k in S.keys
      G = _first(S, k)
      G === nothing || return G
    end
  else
    next = iterate(_selected(S))
    next === nothing || return next[1][2]
  end
  throw(ArgumentError("collection must be non-empty"))
end

function _show_filter(io::IO, (f, c)::Pair)
  c === true && return print(io, f)
  c === false && return print(io, "!", f)
  print(io, f, " => ")
  _show_condition(io, c)
end

_show_condition(io::IO, c) = print(io, c)
_show_condition(io::IO, c::Base.Fix2) = print(io, c.f, "(", repr(c.x), ")")

function Base.show(io::IO, S::GroupLibrarySelection)
  lib = S.library
  print(io, "Selection of ", _name(lib), ": ", _primary_key(lib), " => ")
  print(io, length(S.keys) == 1 ? S.keys[1] : S.keys)
  for f in (S.rest..., S.checked...)
    print(io, ", ")
    _show_filter(io, f)
  end
end
