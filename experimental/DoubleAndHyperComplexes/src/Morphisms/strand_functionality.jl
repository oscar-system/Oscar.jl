function (fac::StrandChainFactory)(c::AbsHyperComplex, i::Tuple)
  M = fac.orig[i]
  @assert is_graded(M) "module must be graded"
  R = base_ring(M)
  kk = coefficient_ring(R)
  cod_dict = strand_mapping_dict(c, i)
  return FreeMod(kk, length(cod_dict))
end

function can_compute(fac::StrandChainFactory, c::AbsHyperComplex, i::Tuple)
  return can_compute_index(fac.orig, i)
end

# Get the dictionary which enumerates the terms for the basis.
function strand_mapping_dict(c::AbsHyperComplex, i::Tuple)
  fac = chain_factory(c)::StrandChainFactory
  return get!(fac.mapping_dicts, i) do
    Dict{Tuple{Vector{Int}, Int}, Int}(m=>k for (k, m) in enumerate(get_exponents(c, i)))
  end
end

function get_exponents(c::AbsHyperComplex, i::Tuple)
  fac = chain_factory(c)::StrandChainFactory
  M = fac.orig[i]
  return get!(fac.exponents, i) do
    collect(all_exponents(M, fac.d; check=fac.check))
  end
end

function (fac::StrandMorphismFactory)(c::AbsHyperComplex, p::Int, i::Tuple)
  I = collect(i)
  Next = I + (direction(c, p) == :chain ? -1 : 1)*[(k==p ? 1 : 0) for k in 1:dim(c)]
  next = Tuple(Next)
  orig_dom = fac.orig[i]
  orig_cod = fac.orig[next]
  dom = c[i]
  cod = c[next]

  orig_map = map(fac.orig, p, i)

  # Use a dictionary for fast mapping of the monomials to the 
  # generators of `cod`.
  cod_dict = chain_factory(c).mapping_dicts[next] #Dict{Tuple{Vector{Int}, Int}, elem_type(cod)}(m=>cod[k] for (k, m) in enumerate(all_exponents(orig_cod, fac.d; check=fac.check)))
  # Hashing of FreeModElem's can not be assumed to be non-trivial. Hence we use the exponents directly.
  img_gens_res = elem_type(cod)[]
  R = base_ring(orig_dom)
  kk = coefficient_ring(R)
  vv = gens(R)
  img_gens_res = Vector{elem_type(cod)}(undef, ngens(dom))
  for ((e, i), k) in chain_factory(c).mapping_dicts[i] # all_exponents(orig_dom, fac.d; check=fac.check) # iterate through the generators of `dom`
    # m = prod(x^k for (x, k) in zip(vv, e); init=one(R))*orig_dom[i] # replaced by the more efficient line below
    m = R([one(kk)], [e])*orig_dom[i]
    v = orig_map(m) # map the monomial
    # take preimage of the result using the previously built dictionary.
    # TODO: Iteration over the terms of v is VERY slow due to its suboptimal implementation.
    # We have to iterate manually. This saves us roughly 2/3 of the memory consumption and 
    # it also runs three times as fast. 
    w_coords = sparse_row(kk)
    for (i, b) in coordinates(v)
      for (c, n) in zip(AbstractAlgebra.coefficients(b), AbstractAlgebra.exponent_vectors(b))
        w_coords = Hecke.add_scaled_row!(coordinates(cod[cod_dict[(n, i)]]), w_coords, c)
      end
    end
    img_gens_res[k] = cod(w_coords)
  end
  return hom(dom, cod, img_gens_res)
end

function can_compute(fac::StrandMorphismFactory, c::AbsHyperComplex, p::Int, i::Tuple)
  return can_compute_map(fac.orig, p, i)
end

### User facing constructor
function strand(c::AbsHyperComplex{T}, d::Union{Int, FinGenAbGroupElem}; check::Bool=true) where {T<:OFPModule}
  result = StrandComplex(c, d; check)
  inc = StrandInclusionMorphism(result)
  result.inclusion_map = inc
  pr = StrandProjectionMorphism(result)
  result.projection_map = pr
  return result, inc
end


# allocation free getter and conversion in one go
function _getindex(::Type{Int}, b::FinGenAbGroupElem, i::Int)
  return unsafe_load(Nemo.mat_entry_ptr(b.coeff, 1, i))
end

# TODO: Code duplicated from `monomial_basis`. Clean this up!
function all_exponents(W::MPolyDecRing, d::FinGenAbGroupElem; check::Bool=true)
  if is_fine_graded(W) 
    n = ngens(parent(d))
    res = Int[_getindex(Int, d, i) for i in 1:n]
    any(<(0), res) && return Vector{Int}[]
    return [res]
  end

  D = W.D
  @check is_free(D) "Grading group must be free"
  h = hom(free_abelian_group(ngens(W)), D, W.d)
  fl, p = has_preimage_with_preimage(h, d)
  R = base_ring(W)
  B = Vector{Int}[]
  if fl
     k, im = kernel(h)
     #need the positive elements in there...
     #Ax = b, Cx >= 0
     C = identity_matrix(ZZ, ngens(W))
     A = reduce(vcat, [x.coeff for x = W.d])
     k = solve_mixed(SubObjectIterator{PointVector{ZZRingElem}}, 
                     transpose(A), transpose(d.coeff), C; check)
     sizehint!(B, length(k))
     for it in k
       push!(B, Int[it[j] for j in 1:length(it)])
     end
  end
  return B
end

