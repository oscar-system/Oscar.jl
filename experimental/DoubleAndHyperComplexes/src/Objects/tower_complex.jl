########################################################################
# Convert a complex of free modules over the Cox ring of a product 
# X × Y of toric varieties into a complex of graded modules over 
# the Cox ring of X with the (ungraded) Cox ring of Y as its 
# coefficient ring. 
# 
# This is a technical crutch for computing direct images along the 
# projection to Y. For the output of the conversion here one can then 
# use the existing code on direct images and put the grading of the 
# Cox ring of Y back on a posteriori. At the moment there is no better 
# way around this, because the code for graded rings and modules can 
# not handle the case of graded coefficients. Given all the complica-
# tions this would entail, it seems unlikely that this will change. 
# 
# The code here shall never be user-facing. 
########################################################################

### Production of the chains
struct ToTowerChainFactory{ChainType} <: HyperComplexChainFactory{ChainType}
  orig::AbsHyperComplex # The complex over the cox ring of the product
  X::NormalToricVariety # The 'domain' variety
  Y::NormalToricVariety # The 'codomain' variety
  XxY::NormalToricVariety # The product
  class_group_splitting # Splits α ∈ Cl(X×Y) into (α₁, α₂) ∈ Cl(X) × Cl(Y)
  inc_SX::MPolyAnyMap
  inc_SY::MPolyAnyMap
  tower_ring_iso::MPolyAnyMap
end

function (fac::ToTowerChainFactory)(self::AbsHyperComplex, i::Tuple)
  F = fac.orig[i]::FreeMod
  @assert is_graded(F)
  SXY = codomain(fac.tower_ring_iso)
  GX = class_group(fac.X)
  result = graded_free_module(SXY, elem_type(GX)[a[1] for a in fac.class_group_splitting.(degrees_of_generators(F))])
  return result
end

function can_compute(fac::ToTowerChainFactory, self::AbsHyperComplex, i::Tuple)
  return can_compute_index(fac.orig, i)
end

### Production of the morphisms 
struct ToTowerMapFactory{MorphismType} <: HyperComplexMapFactory{MorphismType}
end

function (::ToTowerMapFactory)(self::AbsHyperComplex, p::Int, i::Tuple)
  fac = chain_factory(self)
  orig_map = map(fac.orig, p, i)
  dom = self[i]
  cod_ind = Int[j == p ? a + (direction(self, p) == :chain ? -1 : 1) : a for (j, a) in enumerate(i)]
  cod = self[Tuple(cod_ind)]
  img_gens = elem_type(cod)[is_zero(v) ? zero(cod) : cod(map_entries(fac.tower_ring_iso, coordinates(v))) for v in images_of_generators(orig_map)]
  result = hom(dom, cod, img_gens)
  return result
end

function can_compute(::ToTowerMapFactory, self::AbsHyperComplex, p::Int, i::Tuple)
  fac = chain_factory(self)
  return can_compute_map(fac.orig, p, i)
end

### The concrete struct
@attributes mutable struct ToTowerComplex{ChainType, MorphismType} <: AbsHyperComplex{ChainType, MorphismType} 
  internal_complex::HyperComplex{ChainType, MorphismType}

  function ToTowerComplex(
      orig::AbsHyperComplex, # The complex over the cox ring of the product
      X::NormalToricVariety, # The 'domain' variety
      Y::NormalToricVariety, # The 'codomain' variety
      XxY::NormalToricVariety # The product
    )
    SX = cox_ring(X)
    SY = cox_ring(Y)
    SXY = cox_ring(XxY)
    inc_SX = hom(SX, SXY, [gen(SXY, i) for i in 1:ngens(SX)])
    inc_SY = hom(SY, SXY, [gen(SXY, i+ngens(SX)) for i in 1:ngens(SY)])
    R = forget_grading(SY)
    S, to_S = change_base_ring(R, SX)
    tower_ring_iso = hom(SXY, S, to_S, vcat(gens(S), S.(gens(R))))
    GXY = class_group(XxY)
    GX = class_group(X)
    GY = class_group(Y)
    class_group_splitting = a->(sum(a[i]*GX[i] for i in 1:ngens(GX); init=zero(GX)), sum(a[i+ngens(GX)]*GY[i] for i in 1:ngens(GY); init=zero(GY)))

    chain_fac = ToTowerChainFactory{FreeMod{<:MPolyDecRingElem}}(
      orig::AbsHyperComplex,
      X::NormalToricVariety, 
      Y::NormalToricVariety, 
      XxY::NormalToricVariety,
      class_group_splitting,
      inc_SX::MPolyAnyMap,
      inc_SY::MPolyAnyMap,
      tower_ring_iso::MPolyAnyMap
     )

    map_fac = ToTowerMapFactory{FreeModuleHom}()

    internal_complex = HyperComplex(dim(orig), chain_fac, map_fac, 
                                    [direction(orig, i) for i in 1:dim(orig)];
                                    upper_bounds = Union{Nothing, Int}[has_upper_bound(orig, i) ? upper_bound(orig, i) : nothing for i in 1:dim(orig)],
                                    lower_bounds = Union{Nothing, Int}[has_lower_bound(orig, i) ? lower_bound(orig, i) : nothing for i in 1:dim(orig)]
                                   )
    return new{FreeMod{<:MPolyDecRingElem}, FreeModuleHom}(internal_complex)
  end
end

### Implementing the AbsHyperComplex interface via `underlying_complex`
underlying_complex(c::ToTowerComplex) = c.internal_complex


