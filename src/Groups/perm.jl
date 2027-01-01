#
#
#

Base.isfinite(G::PermGroup) = true

==(x::PermGroup, y::PermGroup) = (x === y) || (x.deg == y.deg && GapObj(x) == GapObj(y))

==(x::PermGroupElem, y::PermGroupElem) = (x === y) || (degree(x) == degree(y) && GapObj(x) == GapObj(y))

function Base.hash(x::PermGroupElem, h::UInt)
  b = 0x9b3a9724eca6a9c5 % UInt
  h = hash(degree(x), h)
  return xor(hash(_gap_perm_hash(GapObj(x)), h), b)
end

Base.:<(x::PermGroupElem, y::PermGroupElem) = GapObj(x) < GapObj(y)

Base.isless(x::PermGroupElem, y::PermGroupElem) = x<y


################################################################################
#
#  Direct access to GAP's internal representation of permutations
#
#  A GAP permutation of degree `deg` is a bag that stores a pointer to its
#  cached inverse, followed by the images of `1:deg` as zero-based entries of
#  type `UInt16` (bag type `T_PERM2`) resp. `UInt32` (bag type `T_PERM4`):
#
#      +---------+----------+----------+-----+------------+
#      | inverse | 1^x - 1  | 2^x - 1  | ... | deg^x - 1  |
#      +---------+----------+----------+-----+------------+
#
#  Bypassing the GAP library here avoids converting Julia vectors to GAP lists
#  and back, which dominates the runtime of the operations below.
#
################################################################################

# Size of the leading pointer to the cached inverse.
const _GAP_PERM_INVERSE_SIZE = sizeof(Ptr{Cvoid})

# Largest degree GAP still stores as `T_PERM2` instead of `T_PERM4`.
const _GAP_PERM2_MAX_DEGREE = 2^16

# Largest degree representable at all, as `T_PERM4` uses `UInt32` entries.
const _GAP_PERM_MAX_DEGREE = 2^32

# Pointer to the image entries of the GAP permutation `x`; only valid as long
# as `x` is protected from garbage collection.
_gap_perm_images(::Type{T}, x::GapObj) where T = Ptr{T}(GAP.ADDR_OBJ(x) + _GAP_PERM_INVERSE_SIZE)

# Image of the point `n` under the GAP permutation `x`; points beyond the
# stored degree are fixed.
@inline function _gap_perm_image(x::GapObj, n::Int)
  GC.@preserve x begin
    addr, tnum, bagsize = GAP.ADDR_TNUM_SIZE_OBJ(x)
    images = addr + _GAP_PERM_INVERSE_SIZE
    nbytes = bagsize - _GAP_PERM_INVERSE_SIZE
    if tnum == GAP.T_PERM4
      n > nbytes ÷ sizeof(UInt32) && return n
      return Int(unsafe_load(Ptr{UInt32}(images), n)) + 1
    end
    n > nbytes ÷ sizeof(UInt16) && return n
    return Int(unsafe_load(Ptr{UInt16}(images), n)) + 1
  end
end

# Hash of the GAP permutation `x`, compatible with `==` for GAP permutations,
# which ignores trailing fixed points and whether `x` is a `T_PERM2` or a
# `T_PERM4`. To this end, a `T_PERM4` whose largest moved point is at most
# `_GAP_PERM2_MAX_DEGREE` is converted into a `T_PERM2` in place.
function _gap_perm_hash(x::GapObj)
  l = @ccall GAP.libgap.LargestMovedPointPerm(x::Any)::UInt
  if GAP.TNUM_OBJ(x) == GAP.T_PERM4
    if l > _GAP_PERM2_MAX_DEGREE
      return GC.@preserve x _gap_hashkey_mem(_gap_perm_images(UInt32, x), sizeof(UInt32) * l)
    end
    @ccall GAP.libgap.TrimPerm(x::Any, l::UInt)::Cvoid
  end
  return GC.@preserve x _gap_hashkey_mem(_gap_perm_images(UInt16, x), sizeof(UInt16) * l)
end

# GAP's hash function for the `nbytes` bytes at `ptr`.
_gap_hashkey_mem(ptr::Ptr, nbytes::UInt) = @ccall GAP.libgap.HASHKEY_MEM_NC(ptr::Ptr{Cvoid}, 0::UInt32, nbytes::Int)::Int

# Return the GAP permutation mapping `i` to `L[i]` for all `i` in `1:length(L)`.
# Throw an `ArgumentError` if `L` is not a permutation of `1:length(L)`.
function _make_gap_perm(L::AbstractVector{<:IntegerUnion})
  deg = length(L)
  @req deg <= _GAP_PERM_MAX_DEGREE "degree is $deg, must be at most $_GAP_PERM_MAX_DEGREE"
  deg <= _GAP_PERM2_MAX_DEGREE && return _make_gap_perm(UInt16, L)
  return _make_gap_perm(UInt32, L)
end

function _make_gap_perm(::Type{T}, L::AbstractVector{<:IntegerUnion}) where T <: Union{UInt16, UInt32}
  deg = length(L)
  x = if T === UInt16
    @ccall GAP.libgap.NEW_PERM2(deg::UInt)::GapObj
  else
    @ccall GAP.libgap.NEW_PERM4(deg::UInt)::GapObj
  end

  # Reject non-bijective input, just as GAP's `PermList` does; without this the
  # resulting bag would violate GAP's invariants and crash the GAP kernel.
  # A `Vector{Bool}` beats a `BitVector` here by a factor of three.
  seen = fill(false, deg)

  GC.@preserve x begin
    images = _gap_perm_images(T, x)
    for (i, v) in enumerate(L)
      @req 1 <= v <= deg "the list does not describe a permutation"
      k = Int(v)
      @req !(@inbounds seen[k]) "the list does not describe a permutation"
      @inbounds seen[k] = true
      unsafe_store!(images, T(k - 1), i)
    end
  end

  return x
end

@doc raw"""
    degree(G::PermGroup) -> Int

Return the degree of `G` as a permutation group, that is,
an integer `n` that is stored in `G`, with the following meaning.

- `G` embeds into `symmetric_group(n)`.
- Two permutation groups of different degrees are regarded as not equal,
  even if they contain the same permutations.
- Subgroups constructed with `derived_subgroup`, `sylow_subgroup`, etc.,
  get the same degree as the given group.
- The range `1:degree(G)` is used as the default set of points on which
  `G` and its element acts.
- One can use the syntax `G(H)` in order to get a group that consists of
  the same permutations as `H` but has the same degree as `G`,
  provided that the elements of `H` move only points up to `degree(G)`.

!!! note
    The degree of a group of permutations is not necessarily equal to the
    largest moved point of the group `G`. For example, the trivial subgroup of
    `symmetric_group(n)` has degree `n` even though it fixes `n`.

# Examples
```jldoctest
julia> s4 = symmetric_group(4);

julia> degree(s4)
4

julia> t4 = trivial_subgroup(symmetric_group(4))[1];

julia> degree(t4)
4

julia> t5 = trivial_subgroup(symmetric_group(5))[1];

julia> t4 == t5
false

julia> t4 == s4(t5)
true

julia> show(Vector(gen(symmetric_group(4), 2)))
[2, 1, 3, 4]
julia> show(Vector(gen(symmetric_group(5), 2)))
[2, 1, 3, 4, 5]
```
"""
degree(x::PermGroup) = x.deg

@doc raw"""
    degree(g::PermGroupElem) -> Int

Return the degree of the parent of `g`.
This value is always greater or equal `number_of_moved_points(g)`

"""
degree(g::PermGroupElem) = degree(parent(g))

# coerce a permutation group to a different degree
function (G::PermGroup)(H::PermGroup)
  dH = degree(H)
  dG = degree(G)
  if dH == dG
    return H
  elseif dH < dG || GAPWrap.LargestMovedPoint(GapObj(H)) <= dG
    return permutation_group(GapObj(H), dG)
  end
  throw(ArgumentError("H has degree $dH, cannot be coerced to degree $dG"))
end

@doc raw"""
    smallest_moved_point(x::PermGroupElem) -> Union{Int, PosInf}

Return the smallest positive integer which is not fixed by `x` if
such an integer exists, and `inf` if `x` is the identity.

    smallest_moved_point(G::PermGroup) -> Union{Int, PosInf}

Return the smallest positive integer which is not fixed by `G` if
such an integer exists, and `inf` if `G` is trivial.

# Examples
```jldoctest
julia> g = symmetric_group(4);  s = sylow_subgroup(g, 3)[1];

julia> smallest_moved_point(s)
1

julia> smallest_moved_point(gen(s, 1))
1

julia> smallest_moved_point(one(s))
infinity
```
"""
function smallest_moved_point(x::Union{PermGroupElem,PermGroup})
  pt = GAPWrap.SmallestMovedPoint(GapObj(x))
  pt isa Int && return pt
  return inf
end

@doc raw"""
    largest_moved_point(x::PermGroupElem) -> Int

Return the largest positive integer which is not fixed by `x` if
such an integer exists, and `0` if `x` is the identity.

    largest_moved_point(G::PermGroup) -> Int

Return the largest positive integer which is not fixed by `G` if
such an integer exists, and `0` if `G` is trivial.

# Examples
```jldoctest
julia> g = symmetric_group(4);  s = sylow_subgroup(g, 3)[1];

julia> largest_moved_point(s)
3

julia> largest_moved_point(gen(s, 1))
3

julia> largest_moved_point(one(s))
0
```
"""
largest_moved_point(x::Union{PermGroupElem,PermGroup}) = GAPWrap.LargestMovedPoint(GapObj(x))

@doc raw"""
    moved_points(x::PermGroupElem) -> Vector{Int}
    moved_points(G::PermGroup) -> Vector{Int}

Return the vector of those points in `1:degree(x)` or `1:degree(G)`,
respectively, that are not mapped to themselves under the action `^`.

# Examples
```jldoctest
julia> g = symmetric_group(4);  s = sylow_subgroup(g, 3)[1];

julia> length(moved_points(s))
3

julia> length(moved_points(gen(s, 1)))
3
```
"""
@gapattribute moved_points(x::Union{PermGroupElem,PermGroup}) = Vector{Int}(GAP.Globals.MovedPoints(GapObj(x)))

@doc """
    fixed_points(x::PermGroupElem) -> Vector{Int}
    fixed_points(G::PermGroup) -> Vector{Int}

Return the vector of points in `1:degree(x)` or `1:degree(G)` that are
fixed by all elements (for groups) or by `x` (for elements).

# Examples

```jldoctest
julia> g = symmetric_group(4)
Symmetric group of degree 4

julia> s = sylow_subgroup(g, 3)[1];

julia> fixed_points(s)
1-element Vector{Int64}:
 4

julia> fixed_points(one(s))
4-element Vector{Int64}:
 1
 2
 3
 4

julia> x = g([1,2,4,3])
(3,4)

julia> fixed_points(x)
2-element Vector{Int64}:
 1
 2
```
"""
function fixed_points(G::Union{PermGroup, PermGroupElem})
  points = 1:degree(G)
  return setdiff(points, moved_points(G))
end

@doc raw"""
    number_of_fixed_points(x::PermGroupElem) -> Int
    number_of_fixed_points(G::PermGroup) -> Int

Return the number of points in `1:degree(x)` or `1:degree(G)` that are
fixed by all elements (for groups) or by `x` (for elements).
  
# Examples
```jldoctest
julia> g = symmetric_group(4);  s = sylow_subgroup(g, 3)[1];

julia> number_of_fixed_points(s)
1

julia> number_of_fixed_points(one(s))
4
```
"""
number_of_fixed_points(x::Union{PermGroupElem, PermGroup}) = degree(x) - number_of_moved_points(x)

@doc raw"""
    number_of_moved_points(x::PermGroupElem) -> Int
    number_of_moved_points(G::PermGroup) -> Int

Return the number of those points in `1:degree(x)` or `1:degree(G)`,
respectively, that are moved (i.e., not fixed) under the action `^`.

# Examples
```jldoctest
julia> g = symmetric_group(4);  s = sylow_subgroup(g, 3)[1];

julia> number_of_moved_points(s)
3

julia> number_of_moved_points(gen(s, 1))
3
```
"""
@gapattribute number_of_moved_points(x::Union{PermGroupElem,PermGroup}) = GAP.Globals.NrMovedPoints(GapObj(x))::Int

@doc raw"""
    perm(L::AbstractVector{<:IntegerUnion})
    perm(n::Int, L::AbstractVector{<:IntegerUnion})

Return the permutation $x$ which maps every $i$ from `1` to `n` to `L`$[i]$.
If `n` is not given then `n = length(L)` is used.

The parent of $x$ is set to [`symmetric_group`](@ref)$(n)$.

An exception is thrown if `L` does not describe a valid permutation,
or if its length exceeds `n`.

# Examples
```jldoctest
julia> x = perm([2,4,6,1,3,5])
(1,2,4)(3,6,5)

julia> parent(x)
Symmetric group of degree 6
```
"""
function perm(L::AbstractVector{<:IntegerUnion})
  return perm(length(L), L)
end

function perm(n::Int, L::AbstractVector{<:IntegerUnion})
  @req length(L) <= n "input vector exceeds given degree $n"
  return PermGroupElem(_symmetric_group_cached(n), _make_gap_perm(L))
end

"""
    smaller_degree_permutation_representation(G::PermGroup) -> PermGroup, map
  
Return an isomorphic permutation group of smaller or equal degree
and the isomorphism from `G` to that group.

# Examples
```jldoctest
julia> g = symmetric_group(4);

julia> s, _ = sylow_subgroup(g, 3);

julia> rho = smaller_degree_permutation_representation(s)
(Permutation group of degree 3 and order 3, Hom: s -> permutation group)
```
"""
function smaller_degree_permutation_representation(G::PermGroup)
  mp = GAP.Globals.SmallerDegreePermutationRepresentation(GapObj(G))
  img = PermGroup(GAPWrap.Image(mp))
  return img, GAPGroupHomomorphism(G, img, mp)
end


@doc raw"""
    perm(G::PermGroup, L::AbstractVector{<:IntegerUnion})
    (G::PermGroup)(L::AbstractVector{<:IntegerUnion})

Return the permutation $x$ which maps every `i` from 1 to $n$` = length(L)`
to `L`$[i]$. The parent of $x$ is `G`.
An exception is thrown if $x$ is not contained in `G`
or `L` does not contain every integer from 1 to $n$ exactly once.

# Examples
```jldoctest
julia> perm(symmetric_group(6),[2,4,6,1,3,5])
(1,2,4)(3,6,5)
```

Equivalent permutations can be created using [`cperm`](@ref) and [`@perm`](@ref)
```jldoctest
julia> x = perm(symmetric_group(8),[2,3,1,5,4,7,8,6])
(1,2,3)(4,5)(6,7,8)

julia> y = cperm([1,2,3],[4,5],[6,7,8])
(1,2,3)(4,5)(6,7,8)

julia> x == y
true

julia> z = @perm (1,2,3)(4,5)(6,7,8)
(1,2,3)(4,5)(6,7,8)

julia> x == z
true
```
"""
function perm(g::PermGroup, L::AbstractVector{<:IntegerUnion})
   @req length(L) <= degree(g) "the element does not embed in the group"
   x = _make_gap_perm(L)
   @req x in GapObj(g) "the element does not embed in the group"
   return PermGroupElem(g, x)
end

(g::PermGroup)(L::AbstractVector{<:IntegerUnion}) = perm(g, L)

# cperm stands for "cycle permutation", but we can change name if we want
# takes as input a list of vectors (not necessarily disjoint)
@doc raw"""
    cperm(L::AbstractVector{<:T}...) where T <: IntegerUnion
    cperm(L::AbstractVector{<:AbstractVector{T}}) where T <: IntegerUnion
    cperm(G::PermGroup, L::AbstractVector{<:T}...)
    cperm(G::PermGroup, L::AbstractVector{<:AbstractVector{T}}) where T <: IntegerUnion

For given lists $[a_1, a_2, \ldots, a_n], [b_1, b_2, \ldots , b_m], \ldots$
of positive integers, return the
permutation $x = (a_1, a_2, \ldots, a_n) * (b_1, b_2, \ldots, b_m) * \ldots$.
Arrays of the form `[n, n+1, ..., n+k]` can be replaced by `n:n+k`.

The parent of $x$ is `G`. If `G` is not specified then the parent of $x$ is
set to [`symmetric_group`](@ref)$(n)$, where $n$ is the largest integer that
occurs in an entry of `L`.
However this incurs non-trivial overhead and so it is generally better
to provide `G` explicitly.

An exception is thrown if $x$ is not contained in `G`,
or one of the given vectors is empty or contains duplicates.

See also [`perm`](@ref) and [`@perm`](@ref) for other ways to create
permutations.

# Examples
```jldoctest
julia> cperm([1,2,3],4:7)
(1,2,3)(4,5,6,7)

julia> cperm([1,2],[2,3])  # cycles may overlap
(1,3,2)

julia> cperm()
()

julia> p = cperm([1,2,3],[7])
(1,2,3)

julia> degree(p)
7
```

Two permutations coincide if, and only if, they move the same points and their
parent groups have the same degree.
```jldoctest
julia> G = symmetric_group(5);

julia> A = alternating_group(5);

julia> x = cperm(G, [1,2,3]);

julia> y = cperm(A, [1,2,3]);

julia> z = cperm([1,2,3]); parent(z)
Symmetric group of degree 3

julia> x == y
true

julia> x == z
false
```
In the example above, `x` and `y` are equal because both act on a set of
cardinality `5`, while `x` and `z` are different because `x` belongs to
`Sym(5)` and `z` belongs to `Sym(3)`.

`cperm` can also handle cycles passed in inside of a vector
```jldoctest
julia> x = cperm([[1,2],[3,4]])
(1,2)(3,4)

julia> y = cperm([1,2],[3,4])
(1,2)(3,4)

julia> x == y
true
```
"""
cperm() = one(_symmetric_group_cached(1))

cperm(L::AbstractVector{T}, Ls::AbstractVector{T}...) where T <: IntegerUnion = _cperm((L,Ls...))

cperm(L::AbstractVector{<:AbstractVector{<:IntegerUnion}}) = _cperm(L)

cperm(g::PermGroup, L::AbstractVector{<: IntegerUnion}...) = _cperm(g, L)

cperm(g::PermGroup, L::AbstractVector{<:AbstractVector{<:IntegerUnion}}) = _cperm(g, L)

function _cperm(L)
  # L is something like a Vector{Vector{Int}}, describing a sequence of cycles
  # figure out the maximal entry occurring in there
  deg = mapreduce(maximum, max, L; init=1)
  return _cperm(_symmetric_group_cached(deg), L)
end

function _cperm(g::PermGroup, L)
  isempty(L) && return one(g)
  deg = degree(g)
  l = collect(1:deg)
  for y in L
    isempty(y) && continue
    prev = last(y)
    for i in y
      @req 1 <= prev <= deg "the element does not embed in the group"
      if l[prev] != prev
        # cycles are not disjoint, fall back to generic but slower code
        return _cperm_slow(g, L)
      end
      l[prev] = i
      prev = i
    end
  end
  return perm(g, l)
end

# fallback in case there are overlapping cycles -- we
# then resort to multiplication, which is slower but gets the job done
function _cperm_slow(g::PermGroup, L)
  h = _symmetric_group_cached(degree(g))
  x = prod(y -> cperm(h, y), L)
  @req x in g "the element does not embed in the group"
  return PermGroupElem(g, GapObj(x))
end

@doc raw"""
    Vector{T}(x::PermGroupElem, n::Int = x.parent.deg) where T <: IntegerUnion
    Vector(x::PermGroupElem, n::Int = x.parent.deg)

Return the list of length `n` that contains `x(i)` at position `i`. If not specified, `T` is set as `Int`.

# Examples
```jldoctest
julia> pi = cperm(1:3)
(1,2,3)
julia> Vector(pi)
3-element Vector{Int64}:
 2
 3
 1
julia> Vector(pi, 2)
2-element Vector{Int64}:
 2
 3
julia> Vector(pi, 4)
4-element Vector{Int64}:
 2
 3
 1
 4
julia> Vector{ZZRingElem}(pi, 2)
2-element Vector{ZZRingElem}:
 2
 3
```
"""
Base.Vector{T}(x::PermGroupElem, n::Int = x.parent.deg) where T <: IntegerUnion = T[x(i) for i in 1:n]
Base.Vector(x::PermGroupElem, n::Int = x.parent.deg) = Vector{Int}(x,n)

#evaluation function
(x::PermGroupElem)(n::IntegerUnion) = n^x

function ^(n::T, x::PermGroupElem) where T <: IntegerUnion
  fits(Int, n) && return T(Int(n)^x)
  @req n > 0 "permutations only act on positive integers"
  return n  # points beyond the degree are fixed
end

function ^(n::Int, x::PermGroupElem)
  @req n > 0 "permutations only act on positive integers"
  return _gap_perm_image(GapObj(x), n)
end


@doc raw"""
    sign(g::PermGroupElem) -> Int

Return the sign of the permutation `g`.

The sign of a permutation ``g`` is defined as ``(-1)^k`` where ``k`` is the number of
cycles of ``g`` of even length.

# Examples
```jldoctest
julia> sign(cperm(1:2))
-1

julia> sign(cperm(1:3))
1
```
"""
Base.sign(g::PermGroupElem) = GAPWrap.SignPerm(GapObj(g))

# TODO: document the following?
Base.sign(G::PermGroup) = GAPWrap.SignPermGroup(GapObj(G))


@doc raw"""
    isodd(g::PermGroupElem)

Return `true` if the permutation `g` is odd, `false` otherwise.

A permutation is odd if it has an odd number of cycles of even length.
Equivalently, a permutation is odd if it has sign ``-1``.

# Examples
```jldoctest
julia> isodd(cperm(1:2))
true

julia> isodd(cperm(1:3))
false

julia> isodd(cperm(1:2,3:4))
false
```
"""
Base.isodd(g::PermGroupElem) = sign(g) == -1

@doc raw"""
    iseven(g::PermGroupElem)

Return `true` if the permutation `g` is even, `false` otherwise.

A permutation is even if it has an even number of cycles of even length.
Equivalently, a permutation is even if it has sign ``+1``.

# Examples
```jldoctest
julia> iseven(cperm(1:2))
false

julia> iseven(cperm(1:3))
true

julia> iseven(cperm(1:2,3:4))
true
```
"""
Base.iseven(n::PermGroupElem) = !isodd(n)


# TODO: document the following?
Base.isodd(G::PermGroup) = sign(G) == -1
Base.iseven(n::PermGroup) = !isodd(n)

##
# cycle types and support
##

Base.iterate(C::CycleType) = iterate(C.s)
Base.iterate(C::CycleType, x) = iterate(C.s, x)
Base.length(C::CycleType) = length(C.s)
Base.eltype(C::CycleType) = Pair{Int, Int}
Base.getindex(C::CycleType, i::Int) = C.s[i]
Base.size(C::CycleType) = size(C.s)

function Base.hash(c::CycleType, h::UInt)
  return hash(c.s, h)
end

function Base.show(io::IO, C::CycleType)
  print(io, C.s)
end

function _push_cycle!(s::Vector{Pair{Int, Int}}, i::Int, j::Int = 1)
  # TODO: rewrite this to use searchsortedfirst instead of findfirst,
  # then avoid the sort! below
  f = findfirst(x->x[1] == i, s)
  if f === nothing
    push!(s, i=>j)
    sort!(s; by=first)
  else
    s[f] = s[f][1]=>s[f][2] + j
  end
end

function ^(c::CycleType, e::Int)
  t = Vector{Pair{Int, Int}}()
  for (i,j) in c.s
    g = gcd(i, e)
    _push_cycle!(t, divexact(i, g), g*j)
  end
  return CycleType(t; sorted=true)
end


@doc raw"""
    order(::Type{T} = ZZRingElem, c::CycleType) where T <: IntegerUnion

Return the order of the permutations with cycle structure `c`.

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> all(x -> order(cycle_structure(x)) == order(x), gens(g))
true
```
"""
order(::Type{T}, c::CycleType) where T = mapreduce(x->T(x[1]), lcm, c.s, init = T(1))
order(c::CycleType) = order(ZZRingElem, c)


@doc raw"""
    degree(c::CycleType) -> Int

Return the degree of the permutations with cycle structure `c`.

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> all(x -> degree(cycle_structure(x)) == degree(g), gens(g))
true
```
"""
degree(c::CycleType) = sum(x->x[1]*x[2], c.s; init = 0)


@doc raw"""
    sign(c::CycleType) -> Int

Return the sign of the permutations with cycle structure `c`.

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> all(x -> sign(cycle_structure(x)) == sign(x), gens(g))
true
```
"""
function Base.sign(c::CycleType)
    res = 1
    for (a, b) in c.s
      if iseven(a) && isodd(b)
        res = - res
      end
    end
    return res
end

@doc raw"""
    isodd(c::CycleType) -> Bool

Return whether the permutations with cycle structure `c` are odd.

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> all(x -> isodd(cycle_structure(x)) == isodd(x), gens(g))
true
```
"""
Base.isodd(c::CycleType) = sign(c) == -1


@doc raw"""
    iseven(c::CycleType) -> Bool

Return whether the permutations with cycle structure `c` are even.

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> all(x -> iseven(cycle_structure(x)) == iseven(x), gens(g))
true
```
"""
Base.iseven(c::CycleType) = !isodd(c)


@doc raw"""
    cycle_structure(g::PermGroupElem) -> CycleType

Return the cycle structure of the permutation `g` as a cycle type.
A cycle type behaves similar to a vector of pairs `k => n`
indicating that there are `n` cycles of length `k`.

# Examples
```jldoctest
julia> g = cperm(1:3, 4:5, 6:7, 8:10, 11:15)
(1,2,3)(4,5)(6,7)(8,9,10)(11,12,13,14,15)

julia> cycle_structure(g)
3-element Oscar.CycleType:
 2 => 2
 3 => 2
 5 => 1

julia> g = cperm()
()

julia> cycle_structure(g)
1-element Oscar.CycleType:
 1 => 1
```
"""
function cycle_structure(g::PermGroupElem)
    c = GAPWrap.CycleStructurePerm(GapObj(g))
    # TODO: use SortedDict from DataStructures.jl ?
    ct = Pair{Int, Int}[ i+1 => c[i] for i in 1:length(c) if GAPWrap.ISB_LIST(c, i) ]
    s = degree(CycleType(ct, sorted = true))
    if s < degree(g)
      @assert length(c) == 0 || ct[1][1] > 1
      insert!(ct, 1, 1=>degree(g)-s)
    end
    return CycleType(ct, sorted = true)
end

function cycle_structure(x::GroupConjClass{PermGroup, PermGroupElem})
  return cycle_structure(representative(x))
end


@doc raw"""
    cycle_structures(G::PermGroup) -> Set{CycleType}

Return the set of cycle structures of elements in `G`,
see [`cycle_structure`](@ref).

# Examples
```jldoctest
julia> g = symmetric_group(3);

julia> sort!(collect(cycle_structures(g)))
3-element Vector{Oscar.CycleType}:
 [1 => 1, 2 => 1]
 [1 => 3]
 [3 => 1]
```
"""
function cycle_structures(G::PermGroup)
  r = conjugacy_classes(G)
  return Set(cycle_structure(x) for x in r)
end

@doc raw"""
    cycles(g::PermGroupElem)

Return all cycles (including trivial ones) of the permutation `g` as
a sorted list of integer vectors.

# Examples
```jldoctest
julia> g = cperm(1:3, 6:7, 8:10, 11:15)
(1,2,3)(6,7)(8,9,10)(11,12,13,14,15)

julia> cycles(g)
6-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [4]
 [5]
 [6, 7]
 [8, 9, 10]
 [11, 12, 13, 14, 15]

julia> g = cperm()
()

julia> cycles(g)
1-element Vector{Vector{Int64}}:
 [1]
```
"""
function cycles(g::PermGroupElem)
  ccycles, cptrs = AbstractAlgebra.Generic.cycledec(Vector(g))

  cycles = Vector{Vector{Int}}(undef, length(cptrs) - 1)
  for i in 1:length(cptrs) - 1
    cycles[i] = ccycles[cptrs[i]:cptrs[i + 1] - 1]
  end
  return cycles
end

@doc raw"""
    cycle_length(g::PermGroupElem, i::IntegerUnion)

Return the length of the cycle of `i` under the action of the permutation `g`.

# Examples
```jldoctest
julia> g = cperm(1:3, 6:7, 8:10, 11:15)
(1,2,3)(6,7)(8,9,10)(11,12,13,14,15)

julia> cycle_length(g, 1)
3

julia> cycle_length(g, 4)
1
```
"""
function cycle_length(g::PermGroupElem, i::IntegerUnion)
  return GAPWrap.CYCLE_LENGTH_PERM_INT(GapObj(g), GapObj(i))
end

################################################################################
#
#   _perm_helper
#
# The following code implements a new way to input permutations in Julia. For example
# it is possible to create a permutation as follow
# pi = @perm (1,2,3)(4,5)(6,7,8)
# > (1,2,3)(4,5)(6,7,8)
# For this we use macros to modify the syntax tree of (1,2,3)(4,5)(6,7,8) such that
# Julia can deal with the expression.

function _perm_helper(ex::Expr)

    ex == :( () ) && return []
    ex isa Expr || error("Input is not a permutation expression")

    if ex.head == :tuple && any(x -> x isa Expr && x.head == :macrocall && x.args[1] == Symbol("@perm"), ex.args)
        error("""Encountered @perm macro inside of permutation expression.
                Either set explicit parentheses for each @perm call (e.g. `@perm((1,2)), @perm((3,4))`),
                or use the @perm variant that takes a list of permutations (e.g. `@perm n [(1,2), (3,4)]`).
                Please refer to the docstring of @perm for more information.""")
    end

    res = Expr[]
    while ex isa Expr && ex.head == :call
        push!(res, Expr(:vect, ex.args[2:end]...))
        ex = ex.args[1]
    end

    if !(ex isa Expr) || ex.head != :tuple
        error("Input is not a permutation.")
    end

    push!(res, Expr(:vect, ex.args...))

    # reverse `res` to match the original order; this ensures
    # the evaluation order is as the user expects
    reverse!(res)

    return res
end


################################################################################
#
#   @perm
#

@doc raw"""
    @perm expr
    @perm n expr
    @perm G expr

Input a permutation or a non-empty list of permutations in cycle notation.

Supports arbitrary expressions for generating the integer entries of the cycles.

`expr` may either be a single permutation, a non-empty list of permutations,
or a non-empty tuple of permutations. **Note:** `@perm ()` denotes the identity
permutation, NOT the empty tuple of permutations.

If a group `G` is provided, the permutations are created as elements of `G`. This will
raise an error if the permutations are not elements of `G`.

If an integer `n` is provided, the permutations are created as elements of the
symmetric group of degree `n`, i.e., `symmetric_group(n)`.

In the remaining case, the parent group is inferred to be the symmetric group
with a degree of the highest integer referenced in `expr`. This may result in
evaluating the expressions in the cycle entries multiple times, so it is
recommended to provide the parent group explicitly in cases of complex expressions.

The actual work is done by [`cperm`](@ref). Thus, for the time being,
cycles which are *not* disjoint actually are supported.

See also [`cperm`](@ref) and [`perm`](@ref) for other ways to create permutations.

# Examples
```jldoctest
julia> x = @perm (1,2,3)(4,5)(factorial(3),7,8)
(1,2,3)(4,5)(6,7,8)

julia> parent(x)
Symmetric group of degree 8

julia> x == @perm 8 (1,2,3)(4,5)(factorial(3),7,8)
true

julia> x == cperm([1,2,3],[4,5],[6,7,8])
true

julia> x == perm(symmetric_group(8),[2,3,1,5,4,7,8,6])
true
```

```jldoctest
julia> gens = @perm [
              (1,10)
              (2,11)
              (3,12)
              (4,13)
              (5,14)
              (6,8)
              (7,9)
              (1,2,3,4,5,6,7)(8,9,10,11,12,13,14)
              (1,2)(10,11)
             ]
9-element Vector{PermGroupElem}:
 (1,10)
 (2,11)
 (3,12)
 (4,13)
 (5,14)
 (6,8)
 (7,9)
 (1,2,3,4,5,6,7)(8,9,10,11,12,13,14)
 (1,2)(10,11)
 
julia> parent(gens[1])
Symmetric group of degree 14
```
"""
macro perm(expr)
  type, res = _perm_parse(expr)
  n = _perm_max_entry(type, res)
  return _perm_format(type, n, res)
end

macro perm(n_or_G, expr)
  type, res = _perm_parse(expr)
  return _perm_format(type, esc(n_or_G), res)
end

function _perm_parse(expr::Expr)
  # case: expr is a non-empty vector
  if expr.head == :vect || expr.head == :vcat
    @req length(expr.args) > 0 "empty vector not allowed"
    return Val(:vector), [esc(:([$(_perm_helper(arg)...)])) for arg in expr.args]
  end

  # case: expr is a non-empty tuple of permutations
  # to distinguish this from a single cycle (of arbitrary expressions), we walk through
  # the expression tree, and look for a place where a tuple is called.
  # This never happens inside a single cycle, so this is a safe way to distinguish.
  if expr.head == :tuple && length(expr.args) > 0 && expr.args[1] isa Expr
    ex = expr.args[1]
    while true
      if ex.head == :tuple
        return Val(:tuple), [esc(:([$(_perm_helper(arg)...)])) for arg in expr.args]
      end
      if ex.head == :call && ex.args[1] isa Expr
        ex = ex.args[1]
      else
        break
      end
    end
  end

  # otherwise, we have a single permutation
  return Val(:single), esc.(_perm_helper(expr))
end

function _perm_max_entry(::Val{:single}, res)
  return :(mapreduce(maximum, max, [$(res...)]; init=1))
end

function _perm_max_entry(::Union{Val{:vector}, Val{:tuple}}, res)
  return :(mapreduce(x -> mapreduce(maximum, max, x; init=1), max, [$(res...)]; init=1))
end

function _perm_format(::Val{:single}, n_or_G, res)
  return quote
    let n = $(n_or_G), G = n isa Int ? _symmetric_group_cached(n) : n
      cperm(G, $(res...))
    end
  end
end

function _perm_format(::Val{:vector}, n_or_G, res)
  return quote
    let n = $(n_or_G), G = n isa Int ? _symmetric_group_cached(n) : n
      [cperm(G, p...) for p in [$(res...)]]
    end
  end
end

function _perm_format(::Val{:tuple}, n_or_G, res)
  return quote
    let n = $(n_or_G), G = n isa Int ? _symmetric_group_cached(n) : n
      ((cperm(G, p...) for p in [$(res...)])...,)
    end
  end
end


@doc raw"""
    permutation_group(n::IntegerUnion, perms::AbstractVector{PermGroupElem})
    permutation_group(perms::AbstractVector{PermGroupElem})
    permutation_group(perms::PermGroupElem...)

Return the permutation group of degree `n` that is generated by the
permutations `perms`.

If `n` is not given, it is the maximum degree of the given permutations,
and `perms` must not be empty. The degree of a permutation is that of its
parent group, which may exceed its largest moved point.

# Examples
```jldoctest
julia> x = cperm([1,2,3], [4,5]);  y = cperm([1,4]);

julia> permutation_group(5, [x, y])
Permutation group of degree 5

julia> permutation_group(cperm(1:3), cperm(1:6))
Permutation group of degree 6
```
"""
function permutation_group(n::IntegerUnion, perms::AbstractVector{PermGroupElem})
  return sub(_symmetric_group_cached(Int(n)), perms)[1]
end

function permutation_group(perms::AbstractVector{PermGroupElem})
  @req !isempty(perms) "need at least one generator"
  return permutation_group(maximum(degree, perms), perms)
end

permutation_group(g::PermGroupElem, gs::PermGroupElem...) =
  permutation_group(PermGroupElem[g, gs...])

@doc raw"""
    @permutation_group(n, gens...)

Input the permutation group of degree `n` with generators `gens...`,
given by permutations in cycle notation.

# Examples
```jldoctest
julia> g = @permutation_group(7, (1,2), (1,2,3)(4,5))
Permutation group of degree 7

julia> degree(g)
7
```
"""
macro permutation_group(n, gens...)
    ores = Expr[]
    for ex in gens
        res = _perm_helper(ex)
        push!(ores, esc(:([$(res...)])))
    end

    return quote
       let g = _symmetric_group_cached($(esc(n)))
           sub(g, [cperm(g, pi...) for pi in [$(ores...)]], check = false)[1]
       end
    end
end

function print_perm(io::IO, perm::PermGroupElem, cycle_limit::Int = 100)
  dom = BitSet()
  l = largest_moved_point(perm)
  if l == 0
    print(io, "()")
    return
  end
  i = smallest_moved_point(perm)
  while length(dom) < cycle_limit && i < l
    p = i
    if p^perm != p && !(p in dom)
      c = false
      while !(p in dom)
        push!(dom, p)
        print(io, c ? "," : "(", p)
        p = p^perm
        c = true
      end
      print(io, ")")
    end
    i = i + 1
  end
  if i < l && any(j -> j^perm != j && !(j in dom), i:l)
    # if there are any cycles left, indicate that
    print(io, "(...)")
  end
  return nothing
end

function print_perm_with_limited_width(io::IO, perm::PermGroupElem, width::Int)
  dom = BitSet()
  l = largest_moved_point(perm)
  if l == 0
    print(io, "()")
    return
  end
  i = smallest_moved_point(perm)

  str_io = IOBuffer()
  str = nothing
  while i < l
    p = i
    if p^perm != p && !(p in dom)
      c = false
      while !(p in dom)
        push!(dom, p)
        print(str_io, c ? "," : "(", p)
        p = p^perm
        c = true
      end
      print(str_io, ")")
      str = String(take!(str_io))
      if length(str) <= width - 5
        # TODO: handle the case where width-5 < length(str) <= width and this
        # is the last cycle, so we don't need to abbreviate it
        print(io, str)
        width -= length(str)
        str = nothing
      else
        break
      end
    end
    i = i + 1
  end

  any_cycles_left = i < l && any(j -> j^perm != j && !(j in dom), i:l)
  if str !== nothing
    @assert length(str) >= width - 5
    if any_cycles_left
      width -= 5
    end
    # We would like to abbreviate the cycle printed in str by ending it with
    # ",...)" so a comma followed by 5 characters. We thus only keep width-4
    # characters, and then search for a comma.
    # This only makes sense if width >= 7 which is enough to print (1,...),
    # otherwise we drop this cycle entirely.
    pos = (width >= 7) ? findprev(',', str, width - 4) : nothing

    # If there is no comma within the first width character, e.g. if the
    # cycle has large entries such as "(12345,12346,..." and we cut off before
    # first comma, then don't print this cycle
    if pos == nothing
      any_cycles_left = true
    else
      print(io, str[1:pos], "...)")
    end
  end
  if any_cycles_left
    print(io, "(...)")
  end
  return nothing
end


function Base.show(io::IO, x::PermGroupElem)
  if get(io, :limit, false)::Bool
    screenheight, screenwidth = displaysize(io)::Tuple{Int,Int}
    screenwidth -= 3 # leave some space for indentation
    print_perm_with_limited_width(io, x, screenwidth)
  else
    print_perm(io, x)
  end
end
