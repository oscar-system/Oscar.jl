########################################################################
# Direct sums of complexes
#
# This realizes direct sums of complexes of Abelian groups in a lazy way. 
# The anticipated use case are strands of complexes 
# which are composed from monomial bases for the 'fine grading'. There 
# a single strand for a coarse degree `alpha` consists of a whole 
# bunch of direct sums of strands for the fine grading for fine degrees 
# `d` with coarse degree `alpha`. Such direct sums are huge and usually 
# not all terms in a complex are needed. Moreover, it is crucial that 
# the functoriality is accessible in an economic way. 
########################################################################

### Production of the chains
struct DirectSumChainFactory{ChainType} <: HyperComplexChainFactory{ChainType}
  summands::Vector{<:AbsHyperComplex}
  run_checks::Bool

  function DirectSumChainFactory{CT}(summands::Vector{<:AbsHyperComplex}; check::Bool=true) where {CT}
    return new{CT}(summands, check)
  end
end

function (fac::DirectSumChainFactory)(self::AbsHyperComplex, i::Tuple)
  ind = findfirst(can_compute_index(a, i) for a in fac.summands)
  isnothing(ind) && error("can not compute this index")
  sample = fac.summands[ind][i]
  res = _direct_sum_without_maps([can_compute_index(s, i) ? s[i] : _zero_object(sample) for s in fac.summands])
  return res
end

# It is important for performance to not compute the induced maps 
# when the direct sum is computed. Since implementations might still 
# differ depending on the input type, we provide the possibility to 
# catch such cases and overwrite the following internal method:
_direct_sum_without_maps(summands::Vector{T}) where T = error("this internal method needs to be overwritten for input of type $T; see source code for details")
_direct_sum_without_maps(summands::Vector{<:OFPModule}) = direct_sum(summands; task=:none)


function can_compute(fac::DirectSumChainFactory, self::AbsHyperComplex, i::Tuple)
  return any(can_compute_index(a, i) for a in fac.summands)
end

### Production of the morphisms 
struct DirectSumMapFactory{MorphismType} <: HyperComplexMapFactory{MorphismType} end

function (::DirectSumMapFactory)(self::AbsHyperComplex, p::Int, i::Tuple)
  fac = chain_factory(self)
  dom = self[i]
  I = collect(i)
  I[p] += direction(self, p) == :chain ? -1 : 1
  j = Tuple(I)
  cod = self[j]
  maps = OFPModuleHom{<:OFPModule, <:OFPModule, Nothing}[]
  for (k, s) in enumerate(fac.summands)
    if !can_compute_map(s, p, i)
      domk = domain(canonical_injection(dom, k))
      codk = domain(canonical_injection(cod, k))
      push!(maps, zero_map(domk, codk))
      continue
    end
    push!(maps, map(s, p, i))
  end
  return direct_sum(maps; domain=dom, codomain=cod, check=fac.run_checks)
end

# We need to be able to create dummy zero maps for those cases 
# where one of the summands does not have objects in the respective 
# homological degrees and hence can not produce maps themselves.
# Since there is no canonical way to do this, we request the user 
# to fill this gap here according to the type they wish to use.
function zero_map(domain, codomain)
  throw(NotImplementedError(:zero_map, domain, codomain))
end

# `DirectSumComplex` produces an entry at index `i` if and only if 
# there is at least one summand which can produce an entry at index `i`. 
# For all others a zero object needs to be created to fill the spots 
# in the structure of the direct sum. Since there is no standard way 
# to do this, the user must overwrite this function for their types. 
function _zero_object(sample)
  throw(NotImplementedError(:_zero_object, sample))
end

# For instance, for `OFPModule`s we do the following: 
function _zero_object(M::OFPModule)
  is_graded(M) && return graded_free_module(base_ring(M), grading_group(M)[])
  return FreeMod(base_ring(M), 0)
end

# see the file on tensor products for an implementation of `zero_map`.

function can_compute(::DirectSumMapFactory, self::AbsHyperComplex, p::Int, i::Tuple)
  return any(can_compute_map(a, p, i) for a in chain_factory(self).summands)
end

### The concrete struct
@doc raw"""
    DirectSumComplex{ChainType, MorphismType} <: AbsHyperComplex{ChainType, MorphismType} 
    
Direct sum of complexes of Abelian groups. 

!!! note 
    In order to use this with your favorite type of Abelian groups, you need to 
    overwrite some internal functions! See the source code for details. 
"""
@attributes mutable struct DirectSumComplex{ChainType, MorphismType} <: AbsHyperComplex{ChainType, MorphismType} 
  internal_complex::HyperComplex{ChainType, MorphismType}

  function DirectSumComplex{CT, MT}(
      summands::Vector;
      dim::Int=dim(first(summands)), # This needs to be manually assigned in case of empty `summands`!
      directions::Vector{Symbol}=Symbol[direction(first(summands), p) for p in 1:dim], # same here.
      check::Bool=true
    ) where {CT, MT}
    if !is_empty(summands)
      s = first(summands)::AbsHyperComplex
      @assert all(Oscar.dim(ss) == dim for ss in summands[2:end])
      @assert all(all(direction(ss, p) == directions[p] for p in 1:Oscar.dim(s)) for ss in summands[2:end])
    end
    chain_fac = DirectSumChainFactory{CT}(summands; check)
    map_fac = DirectSumMapFactory{MT}()

    internal_complex = HyperComplex(dim, chain_fac, map_fac, directions)
    return new{CT, MT}(internal_complex)
  end
end

### Implementing the AbsHyperComplex interface via `underlying_complex`
underlying_complex(c::DirectSumComplex) = c.internal_complex

# method for the user's convenience
function direct_sum(list::Vector{<:AbsHyperComplex}; check::Bool=true)
  error("no reasonable type for objects and morphisms could be inferred from the argument list; try making the type of the list more informative, or call the internal constructor directly")
end

function direct_sum(list::Vector{<:AbsHyperComplex{CT}}; check::Bool=true) where {CT<:OFPModule}
  return DirectSumComplex{CT, OFPModuleHom}(list; check)
end

