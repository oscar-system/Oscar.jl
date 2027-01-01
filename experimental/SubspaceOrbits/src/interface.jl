################################################################################
#
#  Orbits of matrix groups on subspaces
#
################################################################################

# The data for computing the orbits of G on the k-subspaces of F_p^d.
#
# For 2k > d the computation runs on the dual side: U -> U^perp is a
# bijection between the orbits of G on k-subspaces and the orbits of the
# inverse transposed matrices on (d-k)-subspaces, and the cost of an image
# grows with the number of rows.  Since g -> transpose(inv(g)) is a group
# isomorphism, words in the acting matrices are words in the given ones.
struct SubspaceAction{GT<:MatGroup,K<:LabelAction}
  G::GT
  k::Int
  dual::Bool
  action::K
  # polycyclic generating sequence of a solvable normal subgroup N of G;
  # group elements are kept as GAP matrices, in which stabilizers are built
  pcgs::Vector{GapObj}
  relorders::Vector{Int}
  order_N::ZZRingElem
  # together with N these generate G; empty if GAP is not used, where the
  # action is that of the given generators
  extra::Vector{GapObj}
end

# The entries of a matrix over a prime field as integers in 0:p-1.  These
# matrices only serve to set up a label action and to convert results.
function int_matrix(M::MatElem)
  return Int[Int(_ffe_to_int(M[i, j])) for i in 1:nrows(M), j in 1:ncols(M)]
end

# The characteristic p of the field of G, which must be the prime field.
function field_prime(G::MatGroup)
  F = base_ring(G)
  p = characteristic(F)
  @req order(F) == p "the group must be defined over a prime field"
  @req p < PACKED_MAX_PRIME "the field must have fewer than $PACKED_MAX_PRIME elements"
  return Int(p)
end

# GAP computes with G via its action on vectors, which is feasible only up
# to about this number of vectors.
const MAX_VECTORS_FOR_GROUP_THEORY = 2^24

# The time GAP needs for the order and the solvable radical of G does not
# depend on the number of subspaces, and can be far longer than applying
# every generator to every subspace.  For lengths alone the radical is
# therefore determined only if it can save at least this many images.
const MIN_IMAGES_SAVED_BY_RADICAL = 2^27

# With `stabilizers = false` the group G is used through its generators
# only, unless its solvable radical can save `min_images_saved` images.
function SubspaceAction(G::MatGroup, k::Int; stabilizers::Bool,
                        min_images_saved::Int=MIN_IMAGES_SAVED_BY_RADICAL)
  p = field_prime(G)
  d = degree(G)
  dual = 2 * k > d
  C = LabelCodec(p, d, dual ? d - k : k)

  pcgs = GapObj[]
  relorders = Int[]
  order_N = ZZ(1)
  extra = GapObj[]
  given = [g for g in unique(gens(G)) if !is_one(g)]
  acting = [matrix(g) for g in given]
  few_vectors = ZZ(p)^d <= MAX_VECTORS_FOR_GROUP_THEORY
  if stabilizers
    # stabilizers need the order of G, and membership tests in G
    @req few_vectors "stabilizers need at most $MAX_VECTORS_FOR_GROUP_THEORY vectors in F^d"
  end

  # An image is the label of U * g for a subspace U and a matrix g.  The
  # orbits take one image per subspace and given generator; with the
  # solvable radical they take about one image per subspace.
  images_saved = (length(given) - 1) * C.D
  if few_vectors && (stabilizers || images_saved >= min_images_saved)
    # N is the largest solvable normal subgroup of G.  Its orbits are
    # computed along a polycyclic generating sequence g_1, ..., g_n: every
    # <g_i, ..., g_n> is normal in <g_{i-1}, ..., g_n>, with a quotient of
    # prime order relorders[i-1].
    N = is_solvable(G) ? G : solvable_radical(G)[1]
    gap_pcgs = GAPWrap.Pcgs(GapObj(N))
    pcgs = GapObj[gap_pcgs[i] for i in 1:length(gap_pcgs)]
    relorders = Vector{Int}(GAPWrap.RelativeOrders(gap_pcgs))
    order_N = order(N)

    # The elements of `extra` generate G together with N; they are applied
    # to whole orbits of N, so there should be few of them.
    if order_N == order(G)
      extra = GapObj[]
    elseif length(given) > 2
      extra = GapObj[GapObj(g) for g in small_generating_set(G)]
    else
      extra = GapObj[GapObj(g) for g in given]
    end
    acting = [matrix(MatGroupElem(G, g)) for g in vcat(pcgs, extra)]
  end

  if dual
    acting = [transpose(inv(g)) for g in acting]
  end
  action = LabelAction(C, Matrix{Int}[int_matrix(g) for g in acting])
  return SubspaceAction(G, k, dual, action, pcgs, relorders, order_N, extra)
end

# Return the k-dimensional subspace of V = F_p^d with label `lab`.  Labels
# belong to the action `A`: if that runs on the dual side, `lab` is the
# label of the orthogonal complement of the subspace.
function subspace(A::SubspaceAction, V::AbstractAlgebra.Generic.FreeModule, lab::Int)
  C = A.action.codec
  M = label_to_matrix(C, lab)
  if A.dual
    M = orthogonal_complement(M, C.p)
  end
  F = base_ring(V)
  return sub(V, [V([F(M[i, j]) for j in 1:ncols(M)]) for i in 1:nrows(M)])[1]
end

################################################################################
#
#  Stabilizers
#
################################################################################

# In the following, N is the solvable normal subgroup of A.G with the
# polycyclic generating sequence g_1, ..., g_n = A.pcgs, U_i is its subgroup
# <g_i, ..., g_n>, and h_1, ..., h_m = A.extra generate A.G together with N.
# The points are labels, pt is the first point `state.rep` of the orbit in
# `state`, and that orbit is the union of blocks, the N-orbits, numbered from
# 0 in the order in which they were found.  See the top of `orbits.jl`.

# Return the element u of U_{i+1} that maps pt to the point at 0-based
# position q of the U_{i+1}-orbit of pt; for i = 0 that is all of block 0.
function transversal_element(A::SubspaceAction, state::LabelOrbit, i::Int, q::Int)
  n = length(A.pcgs)
  exps = zeros(Int, n)
  len = prod(view(state.factors, (i + 1):n); init=1)
  for t in (i + 1):n
    len = div(len, state.factors[t])
    exps[t], q = divrem(q, len)
  end
  u = GAPWrap.One(GapObj(A.G))::GapObj
  for t in n:-1:(i + 1)
    exps[t] == 0 && continue
    u = u * A.pcgs[t]^exps[t]
  end
  return u
end

# Return generators of the stabilizer of pt in N.  If
# the blocks under U_{i+1} close up after f < (relative order of g_i) steps,
# then pt * g_i^f = pt * u for some u in U_{i+1}, and g_i^f * u^-1 together
# with the stabilizer in U_{i+1} generates the stabilizer in U_i.
function stabilizer_generators_pc(A::SubspaceAction, state::LabelOrbit)
  res = GapObj[]
  for i in 1:length(A.pcgs)
    q = state.closures[i]
    q < 0 && continue
    u = transversal_element(A, state, i, q)
    push!(res, A.pcgs[i]^state.factors[i] / u)
  end
  return res
end

# Return the product of the h_j on the path from block 0 to block c in the
# tree of the search over blocks; it maps block 0 to block c.
function block_element(A::SubspaceAction, state::LabelOrbit, c::Int)
  t = GAPWrap.One(GapObj(A.G))::GapObj
  while c > 0
    c, j = state.parents[c]
    t = A.extra[j] * t
  end
  return t
end

# Up to this number of edges all of them are enumerated in random order;
# above it edges are drawn at random with repetition.
const MAX_SHUFFLED_EDGES = 2^20

# Return the stabilizer of pt in A.G, which has order `target`, given its
# subgroup H, the stabilizer of pt in N.
#
# An edge (b, j) of the search over blocks maps pt, via the first point of
# block b, to position q of some block c; if that is not how block c was
# found, then t_b * h_j * t_c^-1 * u_q^-1 is a Schreier generator of the
# stabilizer, where t_b is `block_element` and u_q is `transversal_element`.
# The Schreier generators of all edges generate the stabilizer together
# with H; those of random edges are added to H until its order is `target`.
#
# With at most `max_shuffled_edges` edges, all of them are gone through in
# random order; with more, edges are drawn at random with repetition.
function extend_stabilizer(H::MatGroup, A::SubspaceAction, state::LabelOrbit,
                           target::ZZRingElem, max_shuffled_edges::Int)
  G = A.G
  K = A.action
  npc = length(A.pcgs)
  m = length(A.extra)
  len0 = state.block_length
  nblocks = div(state.length, len0)
  orbit = view(state.orbit, 1:state.npoints)
  nedges = nblocks * m
  is_tree_edge = falses(nedges)
  for (b, j) in state.parents
    is_tree_edge[b * m + j] = true
  end

  rng = Random.Xoshiro(state.rep)
  shuffled = nedges <= max_shuffled_edges ? Random.randperm(rng, nedges) : Int[]
  next = 0
  while order(H) != target
    next += 1
    e = isempty(shuffled) ? rand(rng, 1:nedges) : shuffled[next]
    is_tree_edge[e] && continue
    b, j = divrem(e - 1, m)
    j += 1

    # A linear search: an index would take as much memory as the orbit, and
    # few edges are needed, about 4 per orbit for the groups of #5993.
    y = image(K, npc + j, Int(orbit[b * len0 + 1])) % eltype(orbit)
    c, q = divrem(findfirst(==(y), orbit)::Int - 1, len0)
    s = block_element(A, state, b) * A.extra[j] /
        (transversal_element(A, state, 0, q) * block_element(A, state, c))
    MatGroupElem(G, s) in H && continue

    # unlike a new subgroup, the closure extends the stabilizer chain of H
    H = _as_subgroup_bare(G, GAPWrap.ClosureGroup(GapObj(H), s))
    @vprintln :SubspaceOrbits 2 "  $(ngens(H)) generators, index $(divexact(target, order(H)))"
  end
  return H
end

# Return the stabilizer of pt in A.G, for the orbit in `state` as left by
# `label_orbits` with `track = true`.  See `extend_stabilizer` for
# `max_shuffled_edges`.
function point_stabilizer(A::SubspaceAction, state::LabelOrbit;
                          max_shuffled_edges::Int=MAX_SHUFFLED_EDGES)
  G = A.G
  state.length == 1 && return G

  gens = stabilizer_generators_pc(A, state)
  H = sub(G, elem_type(G)[MatGroupElem(G, g) for g in gens]; check=false)[1]
  target = divexact(order(G), state.length)
  @vprintln :SubspaceOrbits 1 "orbit of label $(state.rep): length $(state.length), $(div(state.length, state.block_length)) blocks"
  if target != divexact(A.order_N, state.block_length)
    return extend_stabilizer(H, A, state, target, max_shuffled_edges)
  end

  # H is the whole stabilizer; this spares GAP computing its order
  set_order(H, target)
  return H
end

################################################################################
#
#  User interface
#
################################################################################

@doc raw"""
    subspace_orbit_representatives_and_lengths(G::MatGroup{<:FinFieldElem}, k::Int)

Return a vector of pairs `(U, n)` where `U` runs over representatives
of the orbits of `G` on the `k`-dimensional subspaces of `F^d`,
and `n` is the length of the orbit of `U`.
Here `G` is a subgroup of `general_linear_group(d, F)`, acting on row vectors
from the right.
The field `F` must be a prime field with fewer than $2^{16}$ elements,
and `F^d` must have at most $2^{36}$ subspaces of dimension `k`.

Each subspace is represented by a single integer during the computation,
see [OBr90](@cite).
The memory needed is one bit per `k`-dimensional subspace of `F^d`,
for the set of subspaces already found,
plus 4 or 8 bytes per subspace in the orbit being computed.

The group `G` is used through its generators only, unless it has many
generators and many subspaces to act on: then its order and its solvable
radical are computed, provided that `F^d` has at most $2^{24}$ vectors.

# Examples
```jldoctest
julia> G = orthogonal_group(1, 4, GF(3))
GO+(4,3)

julia> res = subspace_orbit_representatives_and_lengths(G, 1);

julia> print(sort([n for (U, n) in res]))
[12, 12, 16]
```
"""
function subspace_orbit_representatives_and_lengths(G::MatGroup{<:FinFieldElem}, k::Int)
  d = degree(G)
  @req 0 <= k <= d "k must be between 0 and the degree of the group"
  field_prime(G)
  V = vector_space(base_ring(G), d)
  k == 0 && return [(sub(V, elem_type(V)[])[1], 1)]
  k == d && return [(sub(V, gens(V))[1], 1)]

  A = SubspaceAction(G, k; stabilizers=false)
  labels = Tuple{Int,Int}[]
  label_orbits(A.action, A.relorders; track=false) do state
    push!(labels, (state.rep, state.length))
  end
  return [(subspace(A, V, lab), n) for (lab, n) in labels]
end

@doc raw"""
    subspace_orbit_representatives_and_stabilizers(G::MatGroup{<:FinFieldElem}, k::Int)

Return a vector of pairs `(U, S)` where `U` runs over representatives
of the orbits of `G` on the `k`-dimensional subspaces of `F^d`,
and `S` is the stabilizer of `U` in `G`.
Here `G` is a subgroup of `general_linear_group(d, F)`, acting on row vectors
from the right.
The field `F` must be a prime field with fewer than $2^{16}$ elements,
and `F^d` must have at most $2^{36}$ subspaces of dimension `k`
and, unless `k` is `0` or `d`, at most $2^{24}$ vectors.

The result is of the same form as that of
`orbit_representatives_and_stabilizers`, with possibly different
representatives.
See [`subspace_orbit_representatives_and_lengths`](@ref) for the method.
Unlike that function, this one always computes the order and the
solvable radical of `G`, which can take far longer than the orbits.

# Examples
```jldoctest
julia> G = orthogonal_group(1, 4, GF(3))
GO+(4,3)

julia> res = subspace_orbit_representatives_and_stabilizers(G, 1);

julia> print(sort([index(G, S) for (U, S) in res]))
ZZRingElem[12, 12, 16]
```
"""
function subspace_orbit_representatives_and_stabilizers(G::MatGroup{<:FinFieldElem}, k::Int)
  d = degree(G)
  @req 0 <= k <= d "k must be between 0 and the degree of the group"
  field_prime(G)
  V = vector_space(base_ring(G), d)
  k == 0 && return [(sub(V, elem_type(V)[])[1], G)]
  k == d && return [(sub(V, gens(V))[1], G)]

  A = SubspaceAction(G, k; stabilizers=true)
  res = Tuple{Int,typeof(G)}[]
  label_orbits(A.action, A.relorders; track=true) do state
    push!(res, (state.rep, point_stabilizer(A, state)))
  end
  return [(subspace(A, V, lab), S) for (lab, S) in res]
end
