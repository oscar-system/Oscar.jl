########################################################################
# Let X×Y be a product of toric varieties with Cox rings S_X and S_Y, 
# respectively. For two complexes of graded modules P over S_X and 
# Q over S_Y this complex computes the exterior product P ⊠ Q over 
# the Cox ring of X×Y. 
# 
# A lot of these things have to be done manually at the moment, because 
# there are no data types for morphisms of graded rings which would 
# take care of accompanying maps for the gradings. The functionality 
# here is not supposed to be exported, but to be used internally for 
# Fourier-Mukai transformations and direct images.
########################################################################

### Production of the chains
struct BoxProductChainFactory{ChainType} <: HyperComplexChainFactory{ChainType}
  X::NormalToricVariety
  Y::NormalToricVariety
  XxY::NormalToricVariety
  inc_G1::FinGenAbGroupHom
  inc_G2::FinGenAbGroupHom
  pb1::MPolyAnyMap
  pb2::MPolyAnyMap
  P::AbsHyperComplex
  Q::AbsHyperComplex

  function BoxProductChainFactory(
      X::NormalToricVariety, Y::NormalToricVariety, 
      XxY::NormalToricVariety, 
      P::AbsHyperComplex, Q::AbsHyperComplex
    )
    SX = cox_ring(X)
    SY = cox_ring(Y)
    SXxY = cox_ring(XxY)
    GX = grading_group(SX)
    GY = grading_group(SY)
    GXxY = grading_group(SXxY)
    pb1 = hom(SX, SXxY, gens(SXxY)[1:ngens(SX)])
    pb2 = hom(SY, SXxY, gens(SXxY)[ngens(SX)+1:end])
    inc_G1 = hom(GX, GXxY, gens(GXxY)[1:ngens(GX)])
    inc_G2 = hom(GY, GXxY, gens(GXxY)[ngens(GX)+1:end])
    return new{FreeMod}(X, Y, XxY, inc_G1, inc_G2, pb1, pb2, P, Q)
  end
end

function (fac::BoxProductChainFactory)(self::AbsHyperComplex, i::Tuple)
  I = collect(i)
  d1 = dim(fac.P)
  d2 = dim(fac.Q)
  a = Tuple(I[1:d1])
  b = Tuple(I[d1+1:end])
  Pa = fac.P[a]::FreeMod
  Qb = fac.Q[b]::FreeMod
  SXxY = cox_ring(fac.XxY)
  GXxY = grading_group(SXxY)
  PPa = graded_free_module(SXxY, elem_type(GXxY)[fac.inc_G1(d) for d in degrees_of_generators(Pa)])
  QQb = graded_free_module(SXxY, elem_type(GXxY)[fac.inc_G2(d) for d in degrees_of_generators(Qb)])
  return tensor_product(PPa, QQb)
end

function can_compute(fac::BoxProductChainFactory, self::AbsHyperComplex, i::Tuple)
  I = collect(i)
  d1 = dim(fac.P)
  d2 = dim(fac.Q)
  a = Tuple(I[1:d1])
  b = Tuple(I[d1+1:end])
  return can_compute_index(fac.P, a) && can_compute_index(fac.Q, b)
end

### Production of the morphisms 
struct BoxProductMapFactory{MorphismType} <: HyperComplexMapFactory{MorphismType} end

function (::BoxProductMapFactory)(self::AbsHyperComplex, p::Int, i::Tuple)
  fac = chain_factory(self)
  I = collect(i)
  d1 = dim(fac.P)
  d2 = dim(fac.Q)
  dom = self[i]
  a = Tuple(I[1:d1])
  b = Tuple(I[d1+1:end])
  I[p] += direction(self, p) == :chain ? -1 : 1
  cod = self[Tuple(I)]
  m1 = p <= d1 ? map(fac.P, p, a) : identity_map(fac.P[a])
  m2 = p <= d1 ? identity_map(fac.Q[b]) : map(fac.Q, p-d1, b)
  SXxY = cox_ring(fac.XxY)
  res_mat = sparse_matrix(SXxY, 0, ngens(cod))
  img_gens = sizehint!(elem_type(cod)[], ngens(dom))
  A1 = sparse_matrix(m1)
  A2 = sparse_matrix(m2)
  for i in 1:ngens(domain(m1))
    r1 = A1[i]
    for j in 1:ngens(domain(m2))
      r2 = A2[j]
      push!(img_gens, cod(sparse_row(SXxY, [((i-1)*ngens(codomain(m2))+j, fac.pb1(c1)*fac.pb2(c2)) for (i, c1) in r1 for (j, c2) in r2])))
    end
  end
  return hom(dom, cod, img_gens)
end

function can_compute(::BoxProductMapFactory, self::AbsHyperComplex, p::Int, i::Tuple)
  fac = chain_factory(self)
  I = collect(i)
  d1 = dim(fac.P)
  d2 = dim(fac.Q)
  dom = self[i]
  a = Tuple(I[1:d1])
  b = Tuple(I[d1+1:end])
  I[p] += direction(self, p) == :chain ? -1 : 1
  cod = self[Tuple(I)]
  p <= d1 && return can_compute_map(fac.P, a, p)
  return can_compute_map(fac.Q, b, p-d1)
end

### The concrete struct
@attributes mutable struct BoxProductComplex{ChainType, MorphismType} <: AbsHyperComplex{ChainType, MorphismType} 
  internal_complex::HyperComplex{ChainType, MorphismType}

  function BoxProductComplex(
      X::NormalToricVariety, Y::NormalToricVariety, 
      P::AbsHyperComplex, Q::AbsHyperComplex; 
      product::NormalToricVariety=X*Y
    )
    chain_fac = BoxProductChainFactory(X, Y, product, P, Q)
    map_fac = BoxProductMapFactory{FreeModuleHom}()

    internal_complex = HyperComplex(dim(P) + dim(Q), chain_fac, map_fac, 
                                    vcat(Symbol[direction(P, i) for i in 1:dim(P)],
                                         Symbol[direction(Q, i) for i in 1:dim(Q)]
                                        );
                                    upper_bounds=vcat(
                                      Union{Nothing, Int}[has_upper_bound(P, i) ? 
                                        upper_bound(P, i) : nothing for i in 1:dim(P)],
                                      Union{Nothing, Int}[has_upper_bound(Q, i) ? 
                                        upper_bound(Q, i) : nothing for i in 1:dim(Q)],
                                     ),
                                    lower_bounds=vcat(
                                      Union{Nothing, Int}[has_lower_bound(P, i) ? 
                                        lower_bound(P, i) : nothing for i in 1:dim(P)],
                                      Union{Nothing, Int}[has_lower_bound(Q, i) ? 
                                        lower_bound(Q, i) : nothing for i in 1:dim(Q)],
                                     )
                                   )
    return new{FreeMod, FreeModuleHom}(internal_complex)
  end
end

### Implementing the AbsHyperComplex interface via `underlying_complex`
underlying_complex(c::BoxProductComplex) = c.internal_complex

# user facing functionality
function box_product(
    X::NormalToricVariety, Y::NormalToricVariety,
    P::AbsHyperComplex, Q::AbsHyperComplex;
    product::NormalToricVariety=X*Y
  )
  return BoxProductComplex(X, Y, Y, Q; product)
end

function pullback_first(
    X::NormalToricVariety, Y::NormalToricVariety, P::AbsHyperComplex;
    product::NormalToricVariety=X*Y
  )
  SY = cox_ring(Y)
  GY = grading_group(SY)
  Q = ZeroDimensionalComplex(graded_free_module(SY, [zero(GY)]))
  return BoxProductComplex(X, Y, P, Q; product)
end

function pullback_second(
    X::NormalToricVariety, Y::NormalToricVariety, Q::AbsHyperComplex;
    product::NormalToricVariety=X*Y
  )
  SX = cox_ring(X)
  GX = grading_group(SX)
  P = ZeroDimensionalComplex(graded_free_module(SX, [zero(GX)]))
  return BoxProductComplex(X, Y, P, Q; product)
end

function pullback_first(
    X::NormalToricVariety, Y::NormalToricVariety, M::OFPModule;
    product::NormalToricVariety=X*Y
  )
  SY = cox_ring(Y)
  GY = grading_group(SY)
  P, _ = free_resolution(SimpleFreeResolution, M)
  Q = ZeroDimensionalComplex(graded_free_module(SY, [zero(GY)]))
  return BoxProductComplex(X, Y, P, Q; product)
end

function pullback_second(
    X::NormalToricVariety, Y::NormalToricVariety, N::OFPModule;
    product::NormalToricVariety=X*Y
  )
  SX = cox_ring(X)
  GX = grading_group(SX)
  P = ZeroDimensionalComplex(graded_free_module(SX, [zero(GX)]))
  Q, _ = free_resolution(SimpleFreeResolution, N)
  return BoxProductComplex(X, Y, P, Q; product)
end
