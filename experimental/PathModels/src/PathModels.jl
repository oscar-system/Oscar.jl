module PathModels

using ..Oscar

import Oscar: weyl_group, root_system, rank, gen, reflection
import Oscar: positive_root, positive_coroot, number_of_positive_roots
import Oscar: coefficients, WeightLatticeElem, is_dominant

"""
    PathModel

LS path model of shape `λ`. The model itself iterates the LS paths.
Weyl group elements are stored by integer ids. The weight `λ * w` is cached
for every Weyl element.
"""
struct PathModel
  R::RootSystem
  λ::WeightLatticeElem
  W::WeylGroup
  rank::Int
  elems::Vector{WeylGroupElem}
  index::Dict{Vector{UInt8},Int}
  weights::Vector{Vector{Int}}          # fundamental-weight coordinates of λ * w
  minreps::Vector{Int}                  # ids of minimal-length representatives in W^λ
  ismin::BitVector
  dim::Int                              # number of LS paths, equal to dim V(λ)
  chain_data::Base.RefValue{Any}         # cached LSChainData, filled on first iteration
end

function PathModel(R::RootSystem, λ::WeightLatticeElem)
  @req root_system(λ) === R "weight and root system do not match"
  @req is_dominant(λ) "weight must be dominant"
  W = weyl_group(R)
  elems = collect(W)
  index = Dict{Vector{UInt8},Int}()
  sizehint!(index, length(elems))
  for (i, w) in enumerate(elems)
    index[collect(Oscar.word(w))] = i
  end
  rk = rank(R)
  weights = Vector{Vector{Int}}(undef, length(elems))
  λc = Int.(vec(collect(coefficients(λ))))
  for (i, w) in enumerate(elems)
    weights[i] = Int.(vec(collect(coefficients(λ * w))))
  end
  # Minimal-length representatives of W^λ: left multiplication by a
  # stabiliser simple reflection must not decrease the length.
  stab = [s for s in 1:rk if λc[s] == 0]
  ismin = trues(length(elems))
  for (i, w) in enumerate(elems)
    for s in stab
      if length(gen(W, s) * w) < length(w)
        ismin[i] = false
        break
      end
    end
  end
  minreps = findall(ismin)
  # LieAlgebras is loaded after this experimental package, so look the
  # dimension function up when a model is constructed.
  dim = Oscar.dim_of_simple_module(R, λ)
  return PathModel(R, λ, W, rk, elems, index, weights, minreps, ismin, dim, Ref{Any}(nothing))
end

PathModel(R::RootSystem, λ::Vector{<:Integer}) = PathModel(R, WeightLatticeElem(R, λ))

Base.IteratorSize(::Type{PathModel}) = Base.HasLength()
Base.length(P::PathModel) = P.dim
Base.eltype(::Type{PathModel}) = LSPath

function weyl_id(P::PathModel, w::WeylGroupElem)
  return P.index[collect(Oscar.word(w))]
end

"""
    LSPath

Piecewise-linear LS path. `lens[k]` is the parameter length of segment `k`,
and `wids[k]` is the Weyl-element id of that segment. Lengths sum to 1.
"""
struct LSPath
  parent::PathModel
  lens::Vector{Rational{Int}}
  wids::Vector{Int}
end

function Base.:(==)(p::LSPath, q::LSPath)
  return p.parent === q.parent && p.lens == q.lens && p.wids == q.wids
end

function Base.hash(p::LSPath, h::UInt)
  h = hash(p.lens, h)
  return hash(p.wids, h)
end

function _normalize!(lens::Vector{Rational{Int}}, wids::Vector{Int})
  k = 1
  while k < length(wids)
    if wids[k] == wids[k + 1]
      lens[k] += lens[k + 1]
      deleteat!(lens, k + 1)
      deleteat!(wids, k + 1)
    elseif iszero(lens[k])
      deleteat!(lens, k)
      deleteat!(wids, k)
    else
      k += 1
    end
  end
  if !isempty(lens) && iszero(lens[end])
    pop!(lens)
    pop!(wids)
  end
  return nothing
end

"""
Covering data for the Hasse diagram of W^λ.
`covers[u]` lists `(v, m)` where `v` is covered by `u` and
`m = |<λ * v, β^∨>|` is the bond of that cover, using the positive root
that realises the reflection.
"""
struct LSChainData
  model::PathModel
  covers::Vector{Vector{Tuple{Int,Int}}}
  local_of::Dict{Int,Int}
  weyl_of::Vector{Int}
  denom::Int
  admissible::Dict{Tuple{Int,Int},Vector{Int}}
end

function _coroot_pairing(P::PathModel, wid::Int, βidx::Int)
  μ = P.weights[wid]
  βv = positive_coroot(P.R, βidx)
  coeffs = vec(collect(coefficients(βv)))
  s = 0
  for i in 1:P.rank
    s += μ[i] * Int(coeffs[i])
  end
  return s
end

function _right_reflect_id(P::PathModel, wid::Int, βidx::Int)
  β = positive_root(P.R, βidx)
  s = reflection(β)
  # Covers are taken on the right, matching the right action of the Weyl group.
  w2 = P.elems[wid] * s
  return weyl_id(P, w2)
end

function build_chain_data(P::PathModel)
  n = length(P.minreps)
  local_of = Dict{Int,Int}()
  for (li, wid) in enumerate(P.minreps)
    local_of[wid] = li
  end
  npos = number_of_positive_roots(P.R)
  covers = [Tuple{Int,Int}[] for _ in 1:n]
  maxbond = 1
  for (li, wid) in enumerate(P.minreps)
    lw = length(P.elems[wid])
    for βidx in 1:npos
      vid = _right_reflect_id(P, wid, βidx)
      P.ismin[vid] || continue
      if length(P.elems[vid]) == lw - 1
        m = abs(_coroot_pairing(P, vid, βidx))
        m == 0 && continue
        lj = local_of[vid]
        push!(covers[li], (lj, m))
        maxbond = lcm(maxbond, m)
      end
    end
  end
  data = LSChainData(P, covers, local_of, copy(P.minreps), maxbond, Dict{Tuple{Int,Int},Vector{Int}}())
  _fill_admissible!(data)
  return data
end

function _fill_admissible!(data::LSChainData)
  n = length(data.weyl_of)
  D = data.denom
  reachable = [falses(n) for _ in 1:n]
  for u in 1:n
    for k in 1:(D - 1)
      fill!(reachable[u], false)
      stack = Int[u]
      seen = falses(n)
      seen[u] = true
      while !isempty(stack)
        x = pop!(stack)
        for (y, m) in data.covers[x]
          # (k/D) * pairing is integral iff D divides k*m.
          if !seen[y] && (k * m) % D == 0
            seen[y] = true
            reachable[u][y] = true
            push!(stack, y)
          end
        end
      end
      for v in 1:n
        if reachable[u][v]
          push!(get!(data.admissible, (u, v), Int[]), k)
        end
      end
    end
  end
  return data
end

function chain_path(P::PathModel, data::LSChainData, chain::Vector{Int}, breaks::Vector{Int})
  D = data.denom
  lens = Rational{Int}[]
  wids = Int[]
  prev = 0
  for t in 1:length(chain)
    num = t == length(chain) ? D : breaks[t]
    push!(lens, (num - prev) // D)
    push!(wids, data.weyl_of[chain[t]])
    prev = num
  end
  p = LSPath(P, lens, wids)
  _normalize!(p.lens, p.wids)
  return p
end

mutable struct LSChainState
  stack::Vector{Tuple{Vector{Int},Vector{Int},Int,Int}}
  emit_queue::Vector{LSPath}
end

function _chain_data(P::PathModel)
  if isnothing(P.chain_data[])
    P.chain_data[] = build_chain_data(P)
  end
  return P.chain_data[]::LSChainData
end

function Base.iterate(P::PathModel)
  data = _chain_data(P)
  q = LSPath[]
  for u in 1:length(data.weyl_of)
    push!(q, chain_path(P, data, Int[u], Int[]))
  end
  st = LSChainState(Tuple{Vector{Int},Vector{Int},Int,Int}[], q)
  for u in 1:length(data.weyl_of)
    push!(st.stack, (Int[u], Int[], 1, 1))
  end
  return iterate(P, st)
end

function _next_extension!(P::PathModel, st::LSChainState)
  data = _chain_data(P)
  n = length(data.weyl_of)
  while !isempty(st.stack)
    chain, breaks, vpos, kpos = st.stack[end]
    u = chain[end]
    prev = isempty(breaks) ? 0 : breaks[end]
    v = vpos
    while v <= n
      ks = get(data.admissible, (u, v), nothing)
      if !isnothing(ks)
        ki = (v == vpos) ? kpos : 1
        while ki <= length(ks)
          k = ks[ki]
          if k > prev
            newchain = copy(chain)
            push!(newchain, v)
            newbreaks = copy(breaks)
            push!(newbreaks, k)
            st.stack[end] = (chain, breaks, v, ki + 1)
            push!(st.stack, (newchain, newbreaks, 1, 1))
            push!(st.emit_queue, chain_path(data.model, data, newchain, newbreaks))
            return true
          end
          ki += 1
        end
      end
      v += 1
    end
    pop!(st.stack)
  end
  return false
end

function Base.iterate(P::PathModel, st::LSChainState)
  if !isempty(st.emit_queue)
    p = popfirst!(st.emit_queue)
    return p, st
  end
  while _next_extension!(P, st)
    if !isempty(st.emit_queue)
      p = popfirst!(st.emit_queue)
      return p, st
    end
  end
  return nothing
end

@doc raw"""
    path_model(R::RootSystem, wt) -> PathModel

Return the Lakshmibai--Seshadri path model of the dominant weight `wt`.

The model iterates its LS paths. Iteration enumerates Bruhat chains of
minimal-length representatives in `W^λ`, including chains that are not
maximal, and keeps those rational breakpoints that are admitted by the
bonds of the covers. `length` of the model is the dimension of the
irreducible module of highest weight `wt`.

# Examples
```jldoctest
julia> P = path_model(root_system(:A, 2), [1, 1]);

julia> length(P)
8

julia> length(collect(P))
8
```
"""
function path_model(R::RootSystem, wt::WeightLatticeElem)
  return PathModel(R, wt)
end

path_model(R::RootSystem, wt::Vector{<:Integer}) = PathModel(R, WeightLatticeElem(R, wt))

export PathModel, LSPath, path_model

end # module PathModels

using .PathModels

export PathModel, LSPath, path_model
