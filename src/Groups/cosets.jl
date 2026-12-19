GAP.@install function GapObj(obj::GroupCoset)
  if !isassigned(obj.X)
    g = GapObj(representative(obj))
    if is_right(obj)
      obj.X[] = GAPWrap.RightCoset(GapObj(obj.H), g)
    else
      obj.X[] = GAPWrap.RightCoset(GAPWrap.ConjugateSubgroup(GapObj(obj.H), GAPWrap.Inverse(g)), g)
    end
  end
  return obj.X[]::GapObj
end

Base.hash(x::GroupCoset, h::UInt) = h # FIXME
Base.eltype(::Type{GroupCoset{TG, TH, S}}) where {TG, TH, S} = S

function ==(C1::GroupCoset, C2::GroupCoset)
  C1 === C2 && return true
  H = C1.H
  right = is_right(C1)
  (right == is_right(C2) && C1.G == C2.G && H == C2.H ) || return false
  if right
    # Hx == Hy if x/y in H
    return representative(C1) / representative(C2) in H
  else
    # xH == yH if x\y in H
    return representative(C1) \ representative(C2) in H
  end
end

function Base.show(io::IO, ::MIME"text/plain", x::GroupCoset)
  side = is_left(x) ? "Left" : "Right"
  io = pretty(io)
  println(io, "$side coset of ", Lowercase(), x.H)
  print(io, Indent())
  println(io, "with representative ", representative(x))
  print(io, "in ", Lowercase(), x.G)
  print(io, Dedent())
end

function Base.show(io::IO, x::GroupCoset)
  side = is_left(x) ? "Left" : "Right"
  if is_terse(io)
    print(io, "$side coset of a group")
  else
    print(io, "$side coset of ")
    io = pretty(io)
    print(terse(io), Lowercase(), x.H, " with representative ", representative(x))
  end
end


"""
    right_coset(H::Group, g::GAPGroupElem)
    *(H::Group, g::GAPGroupElem)
    right_coset(H::Union{FinGenAbGroup, FinGenAbGroupHom}, g::FinGenAbGroupElem)

Return the coset `Hg`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> g = perm(G,[3,4,1,5,2])
(1,3)(2,4,5)

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> right_coset(H, g)
Right coset of symmetric group of degree 3
  with representative (1,3)(2,4,5)
  in symmetric group of degree 5
```
"""
function right_coset(H::GAPGroup, g::GAPGroupElem)
   G = parent(g)
   @req GAPWrap.IsSubset(GapObj(G), GapObj(H)) "H is not a subgroup of parent(g)"
   return GroupCoset(G, H, g, :right)
end

"""
    left_coset(H::Group, g::GAPGroupElem)
    *(g::GAPGroupElem, H::Group)
    left_coset(H::Union{FinGenAbGroup, FinGenAbGroupHom}, g::FinGenAbGroupElem)

Return the coset `gH`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.
!!! note
    Since GAP supports right cosets only, the underlying GAP object of
    `left_coset(H,g)`, if assigned, is the right coset `H^(g^-1) * g`.

# Examples
```jldoctest
julia> g = perm([3,4,1,5,2])
(1,3)(2,4,5)

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> gH = left_coset(H, g)
Left coset of symmetric group of degree 3
  with representative (1,3)(2,4,5)
  in symmetric group of degree 5
```
"""
function left_coset(H::GAPGroup, g::GAPGroupElem)
   G = parent(g)
   @req GAPWrap.IsSubset(GapObj(G), GapObj(H)) "H is not a subgroup of parent(g)"
   return GroupCoset(G, H, g, :left)
end


"""
    is_left(c::GroupCoset)

Return whether the coset `c` is a left coset of its acting domain.
"""
is_left(c::GroupCoset) = c.side == :left

"""
    is_right(c::GroupCoset)

Return whether the coset `c` is a right coset of its acting domain.
"""
is_right(c::GroupCoset) = c.side == :right

Base.:*(H::GAPGroup, g::GAPGroupElem) = right_coset(H,g)
Base.:*(g::GAPGroupElem, H::GAPGroup) = left_coset(H,g)

function Base.:*(c::GroupCoset, y::GAPGroupElem)
   yy = c.G(y)
   if is_right(c)
      return right_coset(c.H, representative(c)*yy)
   else
      return left_coset(c.H^y, representative(c)*yy)
   end
end

function Base.:*(y::GAPGroupElem, c::GroupCoset)
   yy = c.G(y)
   if is_left(c)
      return left_coset(c.H, yy*representative(c))
   else
      return right_coset(c.H^(y^-1), yy*representative(c))
   end
end

function Base.:*(c::GroupCoset, d::GroupCoset)
   @req (is_right(c) && is_left(d)) "Wrong input"
   return double_coset(c.H, representative(c)*representative(d), d.H)
end


"""
    group(C::GroupCoset)

Return the group `G` that is the parent of all elements in `C`.
That is, `C` is a left or right coset of a subgroup of `G` in `G`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = sylow_subgroup(G, 2)[1]
Permutation group of degree 5 and order 8

julia> C = right_coset(H, gen(G, 1))
Right coset of permutation group of degree 5 and order 8
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> group(C) == G
true
```
"""
group(C::GroupCoset) = C.G


"""
    acting_group(C::GroupCoset)

Return the group `H` such that `C` is `Hx` (if `C` is a right coset)
or `xH` (if `C` is a left coset), for an element `x` in `C`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> C = right_coset(H, gen(G, 1))
Right coset of symmetric group of degree 3
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> acting_group(C) == H
true
```
"""
acting_group(C::GroupCoset) = C.H

"""
    representative(C::GroupCoset)

Return an element `x` in `group(C)` such that
`C` = `Hx` (if `C` is a right coset)
or `xH` (if `C` is a left coset).

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> g = perm(G,[3,4,1,5,2])
(1,3)(2,4,5)

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> Hg = right_coset(H, g)
Right coset of symmetric group of degree 3
  with representative (1,3)(2,4,5)
  in symmetric group of degree 5

julia> representative(Hg)
(1,3)(2,4,5)
```
"""
representative(C::GroupCoset) = C.repr


"""
    is_bicoset(C::GroupCoset)

Return whether `C` is simultaneously a right coset and a left coset
for the same subgroup `H`.
This is the case if and only if the coset representative normalizes
`acting_group(C)`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(4)
Symmetric group of degree 4

julia> g = perm(G,[3,4,1,5,2])
(1,3)(2,4,5)

julia> gH = left_coset(H, g)
Left coset of symmetric group of degree 4
  with representative (1,3)(2,4,5)
  in symmetric group of degree 5

julia> is_bicoset(gH)
false

julia> f = perm(G,[2,1,4,3,5])
(1,2)(3,4)

julia> fH = left_coset(H, f)
Left coset of symmetric group of degree 4
  with representative (1,2)(3,4)
  in symmetric group of degree 5

julia> is_bicoset(fH)
true
```
"""
is_bicoset(C::GroupCoset) = GAPWrap.IsBiCoset(GapObj(C))

"""
    right_cosets(G::GAPGroup, H::GAPGroup; check::Bool=true)
    right_cosets(G::FinGenAbGroup, H::Union{FinGenAbGroup, FinGenAbGroupHom}; check::Bool=true)

Return the G-set that describes the right cosets of `H` in `G`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

If `check == false`, do not check whether `H` is a subgroup of `G`.

Use [`right_transversal`](@ref) to compute the vector of coset representatives.

# Examples
```jldoctest
julia> G = symmetric_group(4)
Symmetric group of degree 4

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> rc = right_cosets(G, H)
Right cosets of
  symmetric group of degree 3 in
  symmetric group of degree 4

julia> collect(rc)
4-element Vector{GroupCoset{PermGroup, PermGroup, PermGroupElem}}:
 Right coset of H with representative ()
 Right coset of H with representative (1,4)
 Right coset of H with representative (1,4,2)
 Right coset of H with representative (1,4,3)

julia> A = abelian_group([2, 4]);

julia> B, emb = sub(A, [A[2]]);

julia> collect(right_cosets(A, B))
2-element Vector{GroupCoset{FinGenAbGroup, FinGenAbGroup, FinGenAbGroupElem}}:
 Right coset of B with representative [0, 0]
 Right coset of B with representative [1, 0]

julia> length(right_cosets(A, emb))
2
```
"""
function right_cosets(G::GAPGroup, H::GAPGroup; check::Bool=true)
  return GSetBySubgroupTransversal(G, H, :right, check = check)
end

"""
    left_cosets(G::GAPGroup, H::GAPGroup; check::Bool=true)
    left_cosets(G::FinGenAbGroup, H::Union{FinGenAbGroup, FinGenAbGroupHom}; check::Bool=true)

Return the G-set that describes the left cosets of `H` in `G`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

If `check == false`, do not check whether `H` is a subgroup of `G`.

Use [`left_transversal`](@ref) to compute the vector of coset representatives.

# Examples
```jldoctest
julia> G = symmetric_group(4)
Symmetric group of degree 4

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> left_cosets(G, H)
Left cosets of
  symmetric group of degree 3 in
  symmetric group of degree 4
```
"""
function left_cosets(G::GAPGroup, H::GAPGroup; check::Bool=true)
#T _check_compatible(G, H) ?
  return GSetBySubgroupTransversal(G, H, :left, check = check)
end

GAP.@install GapObj(T::SubgroupTransversal) = T.X

function Base.show(io::IO, ::MIME"text/plain", x::SubgroupTransversal)
  side = is_left(x) ? "Left" : "Right"
  println(io, "$side transversal of length $(length(ZZRingElem, x)) of")
  io = pretty(io)
  print(io, Indent())
  println(io, Lowercase(), x.H, " in")
  print(io, Lowercase(), x.G)
  print(io, Dedent())
end

function Base.show(io::IO, x::SubgroupTransversal)
  side = is_left(x) ? "Left" : "Right"
  if is_terse(io)
    print(io, "$side transversal of groups")
  else
    print(io, "$side transversal of ")
    io = pretty(io)
    print(terse(io), Lowercase(), x.H, " in ", Lowercase(), x.G)
  end
end

is_left(x::SubgroupTransversal) = x.side == :left

is_right(x::SubgroupTransversal) = x.side == :right

Base.hash(x::SubgroupTransversal, h::UInt) = h # FIXME

Base.length(T::SubgroupTransversal) = index(Int, T.G, T.H)

Base.length(::Type{I}, T::SubgroupTransversal) where I <: IntegerUnion = index(I, T.G, T.H)

function Base.getindex(T::SubgroupTransversal, i::IntegerUnion)
  res = group_element(T.G, GAPWrap.ELM_LIST(GapObj(T), GAP.Obj(i)))
#TODO: As soon as `GapObj(T)[i]` works for large `i`, simplify the above line
  if is_left(T)
    res = inv(res)
  end
  return res
end

# in order to make `T[end]` work
Base.size(T::SubgroupTransversal) = (index(Int, T.G, T.H),)
Base.lastindex(T::SubgroupTransversal) = length(T)

# in order to make `findfirst` and `findall` work
function Base.keys(T::SubgroupTransversal)
    return keys(1:length(T))
end

"""
    group(T::SubgroupTransversal)

Return the group `G` that contains all of the elements in `T`.
That is, `T` is a left or right transversal of a subgroup of `G`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = sylow_subgroup(G, 2)[1]
Permutation group of degree 5 and order 8

julia> T = right_transversal(G, H)
Right transversal of length 15 of
  permutation group of degree 5 and order 8 in
  symmetric group of degree 5

julia> group(T) == G
true
```
"""
group(T::SubgroupTransversal) = T.G

"""
    subgroup(T::SubgroupTransversal)

Return the group `H` such that `T` is a (left or right)
transversal of `H`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> T = right_transversal(G, H)
Right transversal of length 20 of
  symmetric group of degree 3 in
  symmetric group of degree 5

julia> subgroup(T) == H
true
```
"""
subgroup(T::SubgroupTransversal) = T.H

"""
    right_transversal(G::GAPGroup, H::GAPGroup; check::Bool=true)
    right_transversal(G::FinGenAbGroup, H::Union{FinGenAbGroup, FinGenAbGroupHom}; check::Bool=true)

Return a vector containing a complete set of representatives for
the right cosets of `H` in `G`.
For `G` of type `GAPGroup`,
this vector is not mutable, and it does not store its entries explicitly,
they are created anew with each access to the transversal.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

If `check == false`, do not check whether `H` is a subgroup of `G`.

Use [`right_cosets`](@ref) to compute the G-set of right cosets.

# Examples
```jldoctest
julia> G = symmetric_group(4)
Symmetric group of degree 4

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> T = right_transversal(G, H)
Right transversal of length 4 of
  symmetric group of degree 3 in
  symmetric group of degree 4

julia> collect(T)
4-element Vector{PermGroupElem}:
 ()
 (1,4)
 (1,4,2)
 (1,4,3)
```
"""
function right_transversal(G::T1, H::T2; check::Bool=true) where T1 <: GAPGroup where T2 <: GAPGroup
   if check
     @req GAPWrap.IsSubset(GapObj(G), GapObj(H)) "H is not a subgroup of G"
     _check_compatible(G, H)
   end
   return SubgroupTransversal{T1, T2, eltype(T1)}(G, H, :right,
              GAPWrap.RightTransversal(GapObj(G), GapObj(H)))
end

"""
    left_transversal(G::GAPGroup, H::GAPGroup; check::Bool=true)
    left_transversal(G::FinGenAbGroup, H::Union{FinGenAbGroup, FinGenAbGroupHom}; check::Bool=true)

Return a vector containing a complete set of representatives for
the left cosets for `H` in `G`.
For `G` of type `GAPGroup`,
this vector is not mutable, and it does not store its entries explicitly,
they are created anew with each access to the transversal.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

If `check == false`, do not check whether `H` is a subgroup of `G`.

Use [`left_cosets`](@ref) to compute the G-set of left cosets.

# Examples
```jldoctest
julia> G = symmetric_group(4)
Symmetric group of degree 4

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> T = left_transversal(G, H)
Left transversal of length 4 of
  symmetric group of degree 3 in
  symmetric group of degree 4

julia> collect(T)
4-element Vector{PermGroupElem}:
 ()
 (1,4)
 (1,2,4)
 (1,3,4)
```
"""
function left_transversal(G::T1, H::T2; check::Bool=true) where T1 <: GAPGroup where T2 <: GAPGroup
   if check
     @req GAPWrap.IsSubset(GapObj(G), GapObj(H)) "H is not a subgroup of G"
     _check_compatible(G, H)
   end
   return SubgroupTransversal{T1, T2, eltype(T1)}(G, H, :left,
              GAPWrap.RightTransversal(GapObj(G), GapObj(H)))
end

"""
    index_of_coset(::Type{I} = ZZRingElem, T::SubgroupTransversal, g::GroupElem) where I <: IntegerUnion

Return the position `i` in `T` such that
`g` is an element of `subgroup(T)*T[i]` if `T` is a right transversal and
`g` is an element of `T[i]*subgroup(T)` if `T` is a left transversal.

The returned value has type `I`.

`parent(g)` must be equal to `group(T)`.

# Examples
```jldoctest
julia> G = symmetric_group(4);

julia> H = symmetric_group(3);

julia> Tr = right_transversal(G, H);

julia> index_of_coset(Tr, G[1])
2

julia> Tl = left_transversal(G, H);

julia> index_of_coset(Tl, G[1])
4

julia> G[1] in right_coset(H, Tr[2])
true

julia> G[1] in left_coset(H, Tl[4])
true
```
"""
index_of_coset(T::SubgroupTransversal, g::GroupElem) = index_of_coset(ZZRingElem, T::SubgroupTransversal, g::GroupElem)

function index_of_coset(::Type{I}, T::SubgroupTransversal, g::GroupElem) where I <: IntegerUnion
   @req parent(g) === group(T) "parent(g) differs from group(T)"
   Gap_g = GapObj(g)
   if is_left(T)
     Gap_g = inv(Gap_g)
   end
   return I(GAPWrap.PositionCanonical(GapObj(T), Gap_g)::GapInt)
end

GAP.@install function GapObj(C::GroupDoubleCoset)
  if !isassigned(C.X)
    C.X[] = GAPWrap.DoubleCoset(GapObj(C.H), GapObj(representative(C)), GapObj(C.K))
  end
  return C.X[]::GapObj
end

Base.hash(x::GroupDoubleCoset, h::UInt) = h # FIXME
Base.eltype(::Type{GroupDoubleCoset{T,S}}) where {T,S} = S

function ==(x::GroupDoubleCoset, y::GroupDoubleCoset)
   # Avoid creating a GAP object if the result is "obvious"
   x === y && return true
   isassigned(x.size) && isassigned(y.size) && order(x) != order(y) && return false
   return GapObj(x) == GapObj(y)
end

function Base.show(io::IO, ::MIME"text/plain", x::GroupDoubleCoset)
  io = pretty(io)
  println(io, "Double coset of ", Lowercase(), x.H)
  print(io, Indent())
  println(io, "and ", Lowercase(), x.K)
  println(io, "with representative ", representative(x))
  print(io, "in ", Lowercase(), x.G)
  print(io, Dedent())
end

function Base.show(io::IO, x::GroupDoubleCoset)
  if is_terse(io)
    print(io, "Double coset of a group")
  else
    print(io, "Double coset of ")
    io = pretty(io)
    print(terse(io), Lowercase(), x.H,
      " and ", Lowercase(), x.K, " with representative ", representative(x))
  end
end


"""
    double_coset(H::Group, x::GAPGroupElem, K::Group)
    *(H::Group, x::GAPGroupElem, K::Group)
    double_coset(H::Union{FinGenAbGroup, FinGenAbGroupHom}, x::FinGenAbGroupElem, K::Union{FinGenAbGroup, FinGenAbGroupHom})

Return the double coset `HxK`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> g = perm(G,[3,4,5,1,2])
(1,3,5,2,4)

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> K = symmetric_group(2)
Symmetric group of degree 2

julia> double_coset(H,g,K)
Double coset of symmetric group of degree 3
  and symmetric group of degree 2
  with representative (1,3,5,2,4)
  in symmetric group of degree 5
```
"""
function double_coset(G::GAPGroup, g::GAPGroupElem, H::GAPGroup)
#T what if g is in some subgroup of a group of which G, H are also a subgroup?
   @req GAPWrap.IsSubset(GapObj(parent(g)), GapObj(G)) "G is not a subgroup of parent(g)"
   @req GAPWrap.IsSubset(GapObj(parent(g)), GapObj(H)) "H is not a subgroup of parent(g)"
   return GroupDoubleCoset(parent(g), G, H, g)
end

Base.:*(H::GAPGroup, g::GAPGroupElem, K::GAPGroup) = double_coset(H,g,K)

"""
    double_cosets(G::GAPGroup, H::GAPGroup, K::GAPGroup; check::Bool=true)
    double_cosets(G::FinGenAbGroup, H::Union{FinGenAbGroup, FinGenAbGroupHom}, K::Union{FinGenAbGroup, FinGenAbGroupHom}; check::Bool=true)

Return a vector of all the double cosets `HxK` for `x` in `G`.
If `check == false`, do not check whether `H` and `K` are subgroups of `G`.
See [`GroupCoset`](@ref) for subgroups of groups of type `FinGenAbGroup`.

# Examples
```jldoctest
julia> G = symmetric_group(4)
Symmetric group of degree 4

julia> H = symmetric_group(3)
Symmetric group of degree 3

julia> K = symmetric_group(2)
Symmetric group of degree 2

julia> double_cosets(G,H,K)
3-element Vector{GroupDoubleCoset{PermGroup, PermGroupElem}}:
 Double coset of H and K with representative ()
 Double coset of H and K with representative (1,4)
 Double coset of H and K with representative (1,4,3)
```
"""
function double_cosets(G::T, H::GAPGroup, K::GAPGroup; check::Bool=true) where T <: GAPGroup
   if check
      @assert is_subset(H, G) "H is not a subgroup of G"
      @assert is_subset(K, G) "K is not a subgroup of G"
   end
   dcs = GAPWrap.DoubleCosetRepsAndSizes(GapObj(G), GapObj(H), GapObj(K))
   res = Vector{GroupDoubleCoset{T, elem_type(T)}}(undef, length(dcs))
   for i in 1:length(res)
     g = group_element(G, dcs[i][1])
     C = GroupDoubleCoset(G, H, K, g)
     n = dcs[i][2]
     C.size[] = ZZRingElem(n)
     res[i] = C
   end
   return res
end

"""
    order(::Type{T} = ZZRingElem, C::Union{GroupCoset,GroupDoubleCoset})

Return the cardinality of the (double) coset `C`,
as an instance of the type `T`.
"""
order(C::Union{GroupCoset,GroupDoubleCoset}) = order(ZZRingElem, C)

function order(::Type{T}, C::GroupCoset) where T <: IntegerUnion
  return T(GAPWrap.Size(GapObj(C)))
end

function order(::Type{T}, C::GroupDoubleCoset) where T <: IntegerUnion
  if !isassigned(C.size)
    C.size[] = ZZRingElem(GAPWrap.Size(GapObj(C)))
  end
  return T(C.size[])::T
end


"""
    rand(rng::Random.AbstractRNG = Random.GLOBAL_RNG, C::Union{GroupCoset,GroupDoubleCoset})

Return a random element of the (double) coset `C`,
using the random number generator `rng`.
"""
Base.rand(C::Union{GroupCoset,GroupDoubleCoset}) = Base.rand(Random.GLOBAL_RNG, C)

function Base.rand(rng::Random.AbstractRNG, C::Union{GroupCoset,GroupDoubleCoset})
  s = GAPWrap.Random(GAP.wrap_rng(rng), GapObj(C))
  return group_element(C.G, s)
end


"""
    group(C::GroupDoubleCoset)

Return the group `G` that is the parent of all elements in `C`.
That is, `C` is a double coset of two subgroups of `G` in `G`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3); K = symmetric_group(2);

julia> HgK = double_coset(H, gen(G, 1), K)
Double coset of symmetric group of degree 3
  and symmetric group of degree 2
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> group(HgK) == G
true
```
"""
group(C::GroupDoubleCoset) = C.G

"""
    representative(C::GroupDoubleCoset)

Return an element `x` of the double coset `C` = `HxK`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3); K = symmetric_group(2);

julia> HgK = double_coset(H, gen(G, 1), K)
Double coset of symmetric group of degree 3
  and symmetric group of degree 2
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> representative(HgK)
(1,2,3,4,5)
```
"""
representative(C::GroupDoubleCoset) = C.repr

"""
    left_acting_group(C::GroupDoubleCoset)

Return `H` if `C` = `HxK`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3); K = symmetric_group(2);

julia> HgK = double_coset(H, gen(G, 1), K)
Double coset of symmetric group of degree 3
  and symmetric group of degree 2
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> left_acting_group(HgK) == H
true
```
"""
left_acting_group(C::GroupDoubleCoset) = C.H

"""
    right_acting_group(C::GroupDoubleCoset)

Return `K` if `C` = `HxK`.

# Examples
```jldoctest
julia> G = symmetric_group(5)
Symmetric group of degree 5

julia> H = symmetric_group(3); K = symmetric_group(2);

julia> HgK = double_coset(H, gen(G, 1), K)
Double coset of symmetric group of degree 3
  and symmetric group of degree 2
  with representative (1,2,3,4,5)
  in symmetric group of degree 5

julia> right_acting_group(HgK) == K
true
```
"""
right_acting_group(C::GroupDoubleCoset) = C.K


############################################################################
#
# iteration over cosets
#
function Base.in(g::GAPGroupElem, C::GroupCoset)
  if is_right(C)
    return g / representative(C) in acting_group(C)
  else
    return g \ representative(C) in acting_group(C)
  end
end

function Base.in(g::GAPGroupElem, C::GroupDoubleCoset)
  if !isassigned(C.right_coset_reps)
    C.right_coset_reps[] = _right_coset_reps(C)
  end
  canon = GAP.Globals.CanonicalRightCosetElement(GapObj(left_acting_group(C)), GapObj(g))
  return haskey(C.right_coset_reps[], group_element(group(C), canon))
end

"""
   _decompose(C::GroupDoubleCoset, x::GAPGroupElem)

Return `flag, u, v` such that `flag` is `true` if `x` is an element
of `C`, and `false` otherwise.

If `flag = true` then `x = u*g*v` holds where `g` is `representative(C)`,
`u` is an element of `left_acting_group(C)`,
and `v` is an element of `right_acting_group(C)`.

# Examples
```jldoctest
julia> G = symmetric_group(5);

julia> H = sylow_subgroup(G, 2)[1]; K = sylow_subgroup(G, 3)[1];

julia> x = gen(G, 1); C = double_coset(H, x, K);

julia> d = Oscar._decompose(C, x^3)
(true, (1,3)(2,4), (1,3,2))

julia> d[2] * x * d[3] == x^3
true

julia> Oscar._decompose(C, x^2)
(false, (), ())
```
"""
function _decompose(C::GroupDoubleCoset, x::GAPGroupElem)
  G = group(C)
  U = left_acting_group(C)
  rcr = _right_coset_reps(C)
  GAP_x = GapObj(x)
  GAP_y = GAP.Globals.CanonicalRightCosetElement(GapObj(U), GAP_x)
  y = group_element(G, GAP_y)
  haskey(rcr, y) || return false, one(U), one(right_acting_group(C))
  u, v = rcr[y]
  return true, group_element(U, GAP_x/GAP_y)*u, v
end

function _right_coset_reps(C)
  if !isassigned(C.right_coset_reps)
    C.right_coset_reps[] = _compute_right_coset_reps(C)
  end
  return C.right_coset_reps[]
end
# Compute the data for the (constructive) membership test.
function _compute_right_coset_reps(C::GroupDoubleCoset)
  # `C = UxV`
  G = group(C)
  U = left_acting_group(C)
  V = right_acting_group(C)
  Gx = representative(C)
  x = GapObj(Gx)
  GAP_U = GapObj(U)

  # `C` is a disjoint union of right cosets `Ur`
  # where each representative `r` is canonical and has the form `u_r*x*v_r`,
  # with `u_r` in `U` and `v_r` in `V`.
  # `data` stores `(u_r, v_r)` at the key `r`.
  y = GAP.Globals.CanonicalRightCosetElement(GAP_U, x)
  Gy = group_element(G, y)
  data = Dict{GAPGroupElem, Tuple{GAPGroupElem, GAPGroupElem}}(Gy => (group_element(U, y/x), one(V)))
  orb = IndexedSet([Gy])
  for Gr in orb
    r = GapObj(Gr)
    for v in gens(V)
      rv = r*GapObj(v)
      k = GAP.Globals.CanonicalRightCosetElement(GAP_U, rv)
      Gk = group_element(G, k)
      if !(Gk in orb)
        # `k = u*r*v` for some `u` in `U`
        # `r = u_r*x*v_r` means `u_k = u*u_r`, `v_k = v_r*v`.
        u_r, v_r = data[Gr]
        data[Gk] = (group_element(U, k/rv)*u_r, v_r*v)
        push!(orb, Gk)
      end
    end
  end
  return data
end

Base.IteratorSize(::Type{<:GroupCoset{TG, TH, S}}) where {TG, TH, S} = Base.IteratorSize(TH)

# need this function just for the iterator
Base.length(C::Union{GroupCoset,GroupDoubleCoset}) = order(Int, C)

function Base.iterate(C::GroupCoset)
  return iterate(C, iterate(acting_group(C)))
end

function Base.iterate(C::GroupCoset, state)
  state === nothing && return nothing
  G = group(C)
  if is_right(C)
    res = G(state[1]) * representative(C)
  else
    res = representative(C) * G(state[1])
  end
  return res, iterate(acting_group(C), state[2])
end

Base.IteratorSize(::Type{<:GroupDoubleCoset}) = Base.SizeUnknown()
Base.IteratorSize(::Type{GroupDoubleCoset{PermGroup, PermGroupElem}}) = Base.HasLength()

Base.iterate(G::GroupDoubleCoset) = iterate(G, GAPWrap.Iterator(GapObj(G)))

function Base.iterate(G::GroupDoubleCoset, state)
  GAPWrap.IsDoneIterator(state) && return nothing
  i = GAPWrap.NextIterator(state)::GapObj
  return group_element(G.G, i), state
end


################################################################################
#
#  Cosets in groups of type `FinGenAbGroup`
#
#  Each (double) coset stores the embedding of its acting subgroup into `G`,
#  see the docstring of `GroupCoset`.
#  Left and right cosets contain the same elements; they are distinguished
#  only for compatibility with `GAPGroup`.
#
################################################################################

const _FinGenAbSubgroup = Union{FinGenAbGroup, FinGenAbGroupHom}

# `is_subgroup` throws an `ErrorException` if Hecke's subgroup lattice knows
# no common overgroup of `H` and `G`.
function _embedding_into(H::FinGenAbGroup, G::FinGenAbGroup; check::Bool = true)
  @req Hecke.can_map_into_overstructure(Hecke.GroupLattice, H, G)[1] "no embedding of H into G is known, use a monomorphism into G instead of H"
  fl, emb = is_subgroup(H, G)
  @req fl "H is not a subgroup of G"
  return emb
end

function _embedding_into(m::FinGenAbGroupHom, G::FinGenAbGroup; check::Bool = true)
  @req codomain(m) === G "the codomain of the map is not G"
  check && @req is_injective(m) "the map is not injective"
  return m
end

_in_image(g::FinGenAbGroupElem, emb::FinGenAbGroupHom) = has_preimage_with_preimage(emb, g)[1]

function _same_image(f::FinGenAbGroupHom, g::FinGenAbGroupHom)
  codomain(f) === codomain(g) || return false
  return all(x -> _in_image(f(x), g), gens(domain(f))) &&
         all(x -> _in_image(g(x), f), gens(domain(g)))
end

# Return the embedding of the sum of the images of `f` and `g`.
function _sum_embedding(f::FinGenAbGroupHom, g::FinGenAbGroupHom)
  gensS = vcat(map(f, gens(domain(f))), map(g, gens(domain(g))))
  return sub(codomain(f), gensS, false)[2]
end

# Return a transversal of the image of `emb` in its codomain.
function _transversal(emb::FinGenAbGroupHom)
  Q, p = quo(codomain(emb), emb, false)
  @req is_finite(Q) "the subgroup has infinite index"
  return [preimage(p, q) for q in Q]
end

right_coset(H::_FinGenAbSubgroup, g::FinGenAbGroupElem) = GroupCoset(_embedding_into(H, parent(g)), g, :right)

left_coset(H::_FinGenAbSubgroup, g::FinGenAbGroupElem) = GroupCoset(_embedding_into(H, parent(g)), g, :left)

is_bicoset(C::GroupCoset{FinGenAbGroup}) = true

function ==(C1::GroupCoset{FinGenAbGroup}, C2::GroupCoset{FinGenAbGroup})
  C1 === C2 && return true
  (C1.side == C2.side && _same_image(C1.emb, C2.emb)) || return false
  return _in_image(representative(C1) - representative(C2), C1.emb)
end

Base.in(g::FinGenAbGroupElem, C::GroupCoset{FinGenAbGroup}) = _in_image(g - representative(C), C.emb)

order(::Type{T}, C::GroupCoset{FinGenAbGroup}) where T <: IntegerUnion = order(T, acting_group(C))

function Base.rand(rng::Random.AbstractRNG, C::GroupCoset{FinGenAbGroup})
  return representative(C) + C.emb(rand(rng, acting_group(C)))
end

Base.iterate(C::GroupCoset{FinGenAbGroup}) = _iterate_coset(C, iterate(domain(C.emb)))

Base.iterate(C::GroupCoset{FinGenAbGroup}, state) = _iterate_coset(C, iterate(domain(C.emb), state))

Base.iterate(C::GroupDoubleCoset{FinGenAbGroup}) = _iterate_coset(C, iterate(domain(C.emb)))

Base.iterate(C::GroupDoubleCoset{FinGenAbGroup}, state) = _iterate_coset(C, iterate(domain(C.emb), state))

function _iterate_coset(C::Union{GroupCoset{FinGenAbGroup}, GroupDoubleCoset{FinGenAbGroup}}, next)
  next === nothing && return nothing
  return representative(C) + C.emb(next[1]), next[2]
end

function right_cosets(G::FinGenAbGroup, H::_FinGenAbSubgroup; check::Bool = true)
  emb = _embedding_into(H, G; check)
  cosets = [GroupCoset(emb, t, :right) for t in _transversal(emb)]
  return GSetByElements(G, _act_on_right_coset, cosets; closed = true, check = false)
end

function left_cosets(G::FinGenAbGroup, H::_FinGenAbSubgroup; check::Bool = true)
  emb = _embedding_into(H, G; check)
  cosets = [GroupCoset(emb, t, :left) for t in _transversal(emb)]
  return GSetByElements(G, _act_on_left_coset, cosets; closed = true, check = false)
end

# additive analogues of `action_function(::GSetBySubgroupTransversal)`
_act_on_right_coset(C::GroupCoset{FinGenAbGroup}, g::FinGenAbGroupElem) = GroupCoset(C.emb, representative(C) + g, :right)

_act_on_left_coset(C::GroupCoset{FinGenAbGroup}, g::FinGenAbGroupElem) = GroupCoset(C.emb, representative(C) - g, :left)

right_transversal(G::FinGenAbGroup, H::_FinGenAbSubgroup; check::Bool = true) = _transversal(_embedding_into(H, G; check))

left_transversal(G::FinGenAbGroup, H::_FinGenAbSubgroup; check::Bool = true) = _transversal(_embedding_into(H, G; check))

function double_coset(H::_FinGenAbSubgroup, g::FinGenAbGroupElem, K::_FinGenAbSubgroup)
  G = parent(g)
  embH = _embedding_into(H, G)
  embK = _embedding_into(K, G)
  return GroupDoubleCoset(domain(embH), domain(embK), g, _sum_embedding(embH, embK))
end

function double_cosets(G::FinGenAbGroup, H::_FinGenAbSubgroup, K::_FinGenAbSubgroup; check::Bool = true)
  embH = _embedding_into(H, G; check)
  embK = _embedding_into(K, G; check)
  emb = _sum_embedding(embH, embK)
  return [GroupDoubleCoset(domain(embH), domain(embK), t, emb) for t in _transversal(emb)]
end

function ==(C1::GroupDoubleCoset{FinGenAbGroup}, C2::GroupDoubleCoset{FinGenAbGroup})
  C1 === C2 && return true
  _same_image(C1.emb, C2.emb) || return false
  return _in_image(representative(C1) - representative(C2), C1.emb)
end

Base.in(g::FinGenAbGroupElem, C::GroupDoubleCoset{FinGenAbGroup}) = _in_image(g - representative(C), C.emb)

order(::Type{T}, C::GroupDoubleCoset{FinGenAbGroup}) where T <: IntegerUnion = order(T, domain(C.emb))

function Base.rand(rng::Random.AbstractRNG, C::GroupDoubleCoset{FinGenAbGroup})
  return representative(C) + C.emb(rand(rng, domain(C.emb)))
end

Base.IteratorSize(::Type{<:GroupDoubleCoset{FinGenAbGroup}}) = Base.HasLength()
