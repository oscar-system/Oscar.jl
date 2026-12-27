### Fourier Mukai transforms and graded direct images
# 
# For two schemes X and Y with X proper and an element 𝒟 ∈ Dᵇ(X×Y) 
# one has the transformation 
# 
#   Φ : Dᵇ(X) → Dᵇ(Y),  ℱ ↦ Rπ_* (p*ℱ ⊗ 𝒟 )
#
#        p        π
# with X ←  X × Y → Y the two projections. The Fourier-Mukai transformation
# is a special instance of this where X = Y and 𝒟 is the structure sheaf of 
# the diagonal X ↪ X × X. Another setting with applications is the following. 
# Let Z ⊂ X and W ⊂ Y be closed subvarieties (not necessarily toric) and 
# f : Z → W a proper morphism. Take 𝒟 to be the pushforward to X × Y of the 
# structure sheaf of the graph Γ ⊂ Z × W of f. Then for any coherent sheaf 
# ℱ on Z we have 
# 
#   ϕ(ι_* ℱ) = ι_* Rf_* ℱ 
# 
# where ι denotes the inclusions of Z and W, respectively. 
# 
#   On toric varieties we can model sheaves by graded modules. Every sheaf 
# is of the form ℱ = ̃M for some graded module M over the Cox ring S of X. 
# The code below modifies the `GenericDirectImageComplex` to implement a functor 
# ψ which makes the following diagram commute:
# 
#   Dᵇ(S_X-mod) ---ψ--> Dᵇ(S_Y-mod)
#        |                   |
#        |̃⋅                  |̃⋅
#        V                   V
#      Dᵇ(X)   --Rϕ_*-->   Dᵇ(Y)
#
# The technical workhorse for this is the `GradedDirectImageComplex` which 
# digests a complex of free graded S_{X×Y}-modules D on the product space 
# and computes a complex of graded S_Y-modules representing the direct image. 
# Other functionality (still to be added!) comprises computation of ideals 
# for the graph of toric morphisms and for morphisms of (toric and non-toric) 
# subvarieties and other instances which produce objects 𝒟 for specific purposes
# which are then wrapped up in convenient user facing functionality. 
# 
# In order to enhance the functionality from `GenericDirectImageComplex` to 
# handle the bigraded case, we proceed as follows. The previous functionality 
# could do computations over the "extended Cox ring" of the domain S ⊗ₖ R, 
# where S is the cox ring of a complete toric variety X and R the ring of some 
# affine codomain Spec(R) for the projection π : X × Spec(R) → Spec(R). 
# We use the infrastructure for graded rings and modules for this. Unfortunately, 
# however, this infrastructure can not really handle the case where the 
# coefficient ring R of a graded ring S_R = S ⊗ₖ R is again graded. But in the 
# application at hand, R would be the Cox ring S_Y of the codomain Y and it is 
# important to obtain a complex of graded modules over a graded ring in the end. 
#   To remedy for that, we first transform the bi-graded ring for the product 
# S_{X×Y} into a tower ring S_X ⊗ₖ R = R[x₀,…,xₘ] where R is S_Y, but with the 
# grading forgotten. The infrastructure for transferring whole bi-graded complexes
# like this is in `ToTowerComplex`. Then we proceed similar to how we do Groebner
# basis computations in graded rings: We provide homogeneous input and trust that 
# all arithmetic steps invoked in the algorithm preserve the homogeneity. 
# Then we take the output (the ungraded complex of R-modules for the direct image)
# and reconstruct its grading from the original information we have kept in store. 
# This is what's happening in the `GradedDirectImageComplex` below. 
#
# Acknowledgements
#
# Interest in this work grew out of participation at the Arbeitsgemeinschaft 
# "New Homological Methods in Toric Geometry" in Oberwolfach, 2026:
#
#   https://www.mfo.de/www/activity/2642
# 
# During the workshop, Jay Yang has demonstrated a work in progress on implementation
# of the Hanlon-Hicks-Lazarev Resolution in Macaulay2, with which one could already 
# compute the Fourier-Mukai transform taking values in the Bondal-Thomsen collection 
# for toric line bundles quite efficiently. However, at the time of the workshop, 
# the functorial aspects had not yet fully been worked out and computations could 
# not be done for arbitrary modules and complexes. It is of great interest to port 
# his implementation of the HHL Resolution from Macaulay2 to Oscar. 
#   Moreover, at the workshop in Oberwolfach Mahrud Sayrafi reported work in 
# progress on explicit computations of (higher) Ext modules in the derived category 
# on a complete toric variety X. In particular, his implementations aim at decomposing 
# a given element ℱ ∈ Dᵇ(X) in terms of a chosen collection, like for example the 
# Bondal Thomsen collection. It will be interesting to compare the different approaches
# in terms of speed and performance. 
struct GradedDirectImageChainFactory{ChainType} <: HyperComplexChainFactory{ChainType}
  wctx::WeymanCtx
  K::AbsHyperComplex
  ranges::Dict{Int, Vector{Vector{Tuple{UnitRange{Int64}, FinGenAbGroupElem}}}}
  X::NormalToricVariety
  Y::NormalToricVariety
  XxY::NormalToricVariety
  inc_SX::MPolyAnyMap
  inc_SY::MPolyAnyMap
  class_group_splitting
end


# The terms of the direct image complex are (higher) direct images of the 
# twisting sheaves. More precisely, if the complex of graded modules for 
# the input is of the form 
#
#     Kᵖ = ⨁ ᵢS(-αₚᵢ, -βₚᵢ), 
#
# then the direct image complex has terms 
# 
#     Cʳ = ⨁ ₚ₊ₛ₌ᵣ Rˢπ_* Kᵖ = ⨁ ₚ₊ₛ₌ᵣ ⨁ ᵢ(Rˢπ_* 𝒪(-αₚᵢ)) ⊗ S(-βₚᵢ)
#
# for the projection `π : X × Spec R → R`. 
#   The outer direct sum is for the "macro blocks", the inner one for the 
# "micro blocks". We keep track of the respective ranges, i.e. which range 
# of the indices is covered by which block, to enable fast mapping and 
# projection to the respective summands. 
function (fac::GradedDirectImageChainFactory{ChainType})(self::AbsHyperComplex, I::Tuple) where {T, ChainType <: FreeMod{T}}
  i = first(I)
  wctx = fac.wctx
  ctx = pushforward_ctx(wctx)
  d = relative_dimension(ctx)
  ranges = Vector{Vector{Tuple{UnitRange{Int64}, FinGenAbGroupElem}}}() # ranges also keep the information about degrees in the codomain
  k = 0
  graded_complex = fac.K
  macro_offset = 0
  macro_summands = ChainType[]
  SY = cox_ring(fac.Y)
  GY = grading_group(SY)
  while k <= d
    if !can_compute_index(graded_complex, k + i)
      summand = graded_free_module(SY, elem_type(GY)[]) # graded modules instead of ungraded ones!
      push!(macro_summands, summand)
      push!(ranges, Vector{Tuple{UnitRange{Int64}, FinGenAbGroupElem}}())
      k += 1
      continue
    end
    micro_offset = 0
    micro_ranges = Vector{Tuple{UnitRange{Int64}, FinGenAbGroupElem}}()
    micro_summands = ChainType[]
    for (l, g) in enumerate(gens(graded_complex[i + k]))
      dd = degree(g; check=false)
      alpha, beta = fac.class_group_splitting(dd)
      coh_mod = cohomology_model(ctx, -alpha)
      str = coh_mod[-k]
      push!(micro_summands, graded_free_module(SY, elem_type(GY)[beta for _ in 1:ngens(str)]))
      push!(micro_ranges, (macro_offset+micro_offset+1:macro_offset+micro_offset+ngens(str), beta))
      micro_offset += ngens(str)
    end
    macro_summand = is_empty(micro_summands) ? graded_free_module(SY, elem_type(GY)[]) : direct_sum(micro_summands)[1] # same here
    macro_offset += ngens(macro_summand)
    push!(macro_summands, macro_summand)
    push!(ranges, micro_ranges)
    k += 1
  end
  fac.ranges[i] = ranges
  return is_empty(macro_summands) ? graded_free_module(SY, elem_type(GY)[]) : direct_sum(macro_summands)[1] # and here
end

function can_compute(fac::GradedDirectImageChainFactory, self::AbsHyperComplex, i::Tuple)
  return true
end

### Production of the morphisms 
struct GradedDirectImageMapFactory{MorphismType} <: HyperComplexMapFactory{MorphismType} end

#   The real difficulty lies in computing the maps for the direct image. 
# The algorithm is described in our paper arXiv:2602.14657 and it proceeds 
# in a "sparse block format". To this end, we introduce data structures for 
# macro and micro blocks, which can then be assembled to sparse vectors of 
# blocks. This is not user facing and only used within this particular context. 
# Therefore, we do not care to adhere to the usual `parent`-convention in 
# Oscar. However, there are `parent`-like objects which let every block 
# know about its context and its position within the Cech double complex 
# underlying Weyman's construction. 
#
#   Everything happens in the following Cech double complex
#                   φ          φ
#    … → ̌Cᵖ⁺¹(Kⁿ⁺¹) → ̌Cᵖ⁺¹(Kⁿ) → ̌Cᵖ⁺¹(Kⁿ⁻¹) → …
#            ↑∂     φ    ↑∂     φ    ↑
#    … →  ̌Cᵖ(Kⁿ⁺¹)  →  ̌Cᵖ(Kⁿ)  →  ̌Cᵖ(Kⁿ⁻¹)  → …
#            ↑∂     φ    ↑∂     φ    ↑
#    … → ̌Cᵖ⁻¹(Kⁿ⁺¹) → ̌Cᵖ⁻¹(Kⁿ) → ̌Cᵖ⁻¹(Kⁿ⁻¹) → …
#            ↑           ↑           ↑
# The Cech terms are infinitely generated modules over the ring `S_R` and 
# hence modeled as a direct limit of finitely generated modules over this 
# ring. The index set for these direct limit is some form of `ℕᵏ`, somehow 
# tied to the exponent vectors for the denominators in the Cech complex. 
#   Moreover, every strand of a Cech term comes with a structure of a 
# double direct sum, i.e. with an outer and an inner block structure. 
# We wish to keep the index in the direct limit individual to the summands. 
# Hence, every macro block knows its position in the above double complex
# and every micro block knows its macro block and its index in the direct 
# limit. 
function (::GradedDirectImageMapFactory)(self::AbsHyperComplex, p::Int, I::Tuple)
  i = first(I)
  _sign = is_even(i) ? -1 : 1
  @vprint :DirectImages 2 "computing outgoing map from $i\n"
  # fill the cache
  dom = self[i]
  cod = self[i-1]
  (is_zero(dom) || is_zero(cod)) && return hom(dom, cod, elem_type(cod)[zero(cod) for _ in 1:ngens(dom)])
  fac = chain_factory(self)
  wctx = fac.wctx
  img_gens_blocks = Vector{Vector{MacroVec}}() # A dense vector of macro blocks for 
                                               # the resulting map. These blocks might
                                               # be empty, so that the data structure stays 
                                               # effectively sparse. The macro block with 
                                               # the `R⁰π_*`-terms is the first one and it 
                                               # ends with the `Rᵈπ_*`-terms for `d = dim X`.
  ni = -i
  ranges = fac.ranges[i]
  img_gens = elem_type(cod)[]
  running_ind = 0
  gc = fac.K
  Y = fac.Y
  SY = cox_ring(Y)
  rel_d = relative_dimension(pushforward_ctx(wctx))
  # Iterating through the outer direct sum
  for (k, macro_range) in enumerate(ranges)
    p0 = ni - k + 1
    q0 = k - 1
    if !can_compute_index(gc, -p0)
      # Domain is zero for this macro block. 
      # This means no generators and hence no images 
      # of generators to be added. We can just skip it.
      continue
    end
    pr_k = canonical_projection(dom, k)
    inj_k = canonical_injection(dom, k)
    block_k = codomain(pr_k)
    mac_mod = get_macro_block!(wctx, p0, q0, :cohomology)
    # Iterate through the inner direct sum
    for (j, (micro_range, beta)) in enumerate(macro_range)
      pr_j = canonical_projection(block_k, j)
      inj_j = canonical_injection(block_k, j)
      # Iterate over the generators of the micro block
      for (l, g) in enumerate(gens(domain(inj_j)))
        running_ind += 1
        v = MacroVec(MicroVec(mac_mod, j, l); check=false) # the generator to be mapped
        w = apply_weyman_differential(v) # all the heavy lifting is done here
        result = zero(cod)
        if is_empty(w) # `w` is a `Vector` of `MacroVec`s
          push!(img_gens, result)
          continue
        end
        p_cod, q_cod = index(first(w)) # every `MacroVec` knows its cohomological 
                                       # position in the Cech double complex
        for (kk, mac_vec) in enumerate(w)
          inj_kk = canonical_injection(cod, kk + q_cod)
          cod_kk = domain(inj_kk)
          for (jj, mic_vec) in micro_vectors(mac_vec)
            inj_jj = canonical_injection(cod_kk, jj)
            # We need to implicitly convert into the graded module
            result += inj_kk(inj_jj(domain(inj_jj)(map_entries(SY, coordinates(mic_vec.c)))))
          end
        end
        push!(img_gens, result)
      end
    end
  end
  return hom(dom, cod, img_gens; check=false)
end

function can_compute(fac::GradedDirectImageMapFactory, self::AbsHyperComplex, p::Int, i::Tuple)
  return true
end

### The concrete struct
@attributes mutable struct GradedDirectImageComplex{ChainType, MorphismType} <: AbsHyperComplex{ChainType, MorphismType} 
  K::AbsHyperComplex
  internal_complex::HyperComplex{ChainType, MorphismType}

  function GradedDirectImageComplex(
      X::NormalToricVariety, 
      Y::NormalToricVariety,
      XxY::NormalToricVariety, 
      K::AbsHyperComplex;
      pfctx::ToricCtxWithParams=begin
        inner_ctx = local_cohomology_context_object(X)::EMSToricCtx
        SY = cox_ring(Y)
        R = forget_grading(SY)
        S, transfer = change_base_ring(R, cox_ring(X))
        ToricCtxWithParams(inner_ctx, transfer)
      end
    )
    SX = cox_ring(X)
    SY = cox_ring(Y)
    SXY = cox_ring(XxY)
    @assert ngens(SXY) == ngens(SX) + ngens(SY)
    inc_SX = hom(SX, SXY, [gen(SXY, i) for i in 1:ngens(SX)])
    inc_SY = hom(SY, SXY, [gen(SXY, i+ngens(SX)) for i in 1:ngens(SY)])
    R = forget_grading(SY)
    S, to_S = change_base_ring(R, SX)
    tower_ring_iso = hom(SXY, S, to_S, vcat(gens(S), S.(gens(R))))
    GXY = class_group(XxY)
    GX = class_group(X)
    GY = class_group(Y)
    class_group_splitting = a->(sum(a[i]*GX[i] for i in 1:ngens(GX); init=zero(GX)), sum(a[i+ngens(GX)]*GY[i] for i in 1:ngens(GY); init=zero(GY)))
    ranges = Dict{Int, Vector{Vector{UnitRange{Int64}}}}()
    T = elem_type(SY)
    wctx = WeymanCtx(pfctx, ToTowerComplex(ReflectedComplex(K), X, Y, XxY))
    cfac = GradedDirectImageChainFactory{FreeMod{T}}(wctx, K, ranges, X, Y, XxY, inc_SX, inc_SY, class_group_splitting)
    map_fac = GradedDirectImageMapFactory{FreeModuleHom{FreeMod{T}, FreeMod{T}, Nothing}}()

    internal_complex = HyperComplex(1, cfac, map_fac, [:chain];
                                    upper_bounds=Union{Nothing, Int}[has_upper_bound(K, 1) ? upper_bound(K, 1) : nothing], 
                                    lower_bounds=Union{Nothing, Int}[has_lower_bound(K, 1) ? lower_bound(K, 1) - dim(X) : nothing]
                                   )
    return new{FreeMod{T}, FreeModuleHom{FreeMod{T}, FreeMod{T}, Nothing}}(K, internal_complex)
  end
end

### Implementing the AbsHyperComplex interface via `underlying_complex`
underlying_complex(c::GradedDirectImageComplex) = c.internal_complex

### Resolutions of graphs of morphisms
@attr NormalToricVariety function _graph_ambient_space(f::ToricMorphism)
  return domain(f)*codomain(f)
end

function graph_resolution(f::ToricMorphism; product::NormalToricVariety=_graph_ambient_space(f))
  if has_attribute(f, :_graph_ambient_space) && get_attribute(f, :_graph_ambient_space) === product
    has_attribute(f, :graph_resolution) && return get_attribute(f, :graph_resolution)::AbsHyperComplex
  end
  X = domain(f)
  Y = codomain(f)
  SX = cox_ring(X)
  SY = cox_ring(Y)
  GX = grading_group(SX)
  GY = grading_group(SY)
  XY = product
  SXY = cox_ring(XY)
  GXY = grading_group(SXY)
  A = matrix(lattice_homomorphism(f))
  SXL, _ = localization(SX, powers_of_element(prod(gens(SX))))
  SYL, _ = localization(SY, powers_of_element(prod(gens(SY))))
  WX = matrix(map_from_character_lattice_to_torusinvariant_weil_divisor_group(X))
  WY = matrix(map_from_character_lattice_to_torusinvariant_weil_divisor_group(Y))
  y_homs = [prod(y^WY[i, k] for (k, y) in enumerate(gens(SYL)); init=one(SYL)) for i in 1:nrows(WY)]
  B = transpose(A)*WX
  pb_x_homs = [prod(x^B[i, k] for (k, x) in enumerate(gens(SXL)); init=one(SXL)) for i in 1:nrows(B)]
  x = gens(SXY)[1:ngens(SX)]
  y = gens(SXY)[ngens(SX)+1:end]
  g = elem_type(SXY)[]
  for (a, b) in zip(y_homs, pb_x_homs)
    eynum = only(AbstractAlgebra.exponent_vectors(numerator(a)))
    eyden = only(AbstractAlgebra.exponent_vectors(denominator(a)))
    ynum = prod(yy^e for (yy, e) in zip(y, eynum); init=one(SXY))
    yden = prod(yy^e for (yy, e) in zip(y, eyden); init=one(SXY))
    exnum = only(AbstractAlgebra.exponent_vectors(numerator(b)))
    exden = only(AbstractAlgebra.exponent_vectors(denominator(b)))
    xnum = prod(xx^e for (xx, e) in zip(x, exnum); init=one(SXY))
    xden = prod(xx^e for (xx, e) in zip(x, exden); init=one(SXY))
    push!(g, ynum*xden - yden*xnum)
    @assert is_homogeneous(last(g))
  end
  raw = ideal(SXY, g)
  I = saturation(raw, ideal(prod(gens(SXY))))
  result, _ = free_resolution(SimpleFreeResolution, quotient_ring_as_module(I))
  if !has_attribute(f, :graph_resolution)
    if has_attribute(f, :_graph_ambient_space) && get_attribute(f, :_graph_ambient_space) === product
      # compatible case; set the attribute
      set_attribute!(f, :graph_resolution=>result)
    elseif !has_attribute(f, :_graph_ambient_space)
      set_attribute!(f, :_graph_ambient_space=>product)
    end
    set_attribute!(f, :graph_resolution=>result)
  end
  return result
end

function _cotangent_module(X::NormalToricVariety)
  S = cox_ring(X)
  deg = map_from_torusinvariant_weil_divisor_group_to_class_group(X)
  M = matrix(deg)
  F = graded_free_module(S, [degree(x) for x in gens(S)])
  G = grading_group(S)
  C = graded_free_module(S, [zero(G) for _ in 1:rank(G)])
  return kernel(hom(F, C, [x*sum(M[i, j]*C[j] for j in 1:ncols(M); init=zero(C)) for (i, x) in enumerate(gens(S))]))[1]
end

@attr NormalToricVariety function _self_product(X::NormalToricVariety)
  return X*X
end

function _resolution_of_diagonal(
    X::NormalToricVariety;
    product::NormalToricVariety=_self_product(X)
  )
  if has_attribute(X, :_resolution_of_diagonal)
    if has_attribute(X, :_self_product) && get_attribute(X, :_self_product) === product
      return get_attribute(X, :_resolution_of_diagonal)::AbsHyperComplex
    end
  end
  L = lattice_of_one_parameter_subgroups(X)
  id = toric_morphism(X, identity_map(L), X)
  res = graph_resolution(id; product)
  result = simplify(res)
  if !has_attribute(X, :_resolution_of_diagonal)
    if has_attribute(X, :_self_product) && get_attribute(X, :_self_product) === product
      set_attribute!(X, :_resolution_of_diagonal=>result)
    elseif !has_attribute(X, :_self_product)
      set_attribute!(X, :_self_product=>product)
      set_attribute!(X, :_resolution_of_diagonal=>result)
    end
  end
  return result
end

@attr ToricCtxWithParams function _fmt_ctx(X::NormalToricVariety)
  inner_ctx = local_cohomology_context_object(X)::EMSToricCtx
  SY = cox_ring(X)
  R = forget_grading(SY)
  S, transfer = change_base_ring(R, cox_ring(X))
  ToricCtxWithParams(inner_ctx, transfer)
end

@doc raw"""
    fourier_mukai_transform(X::NormalToricVariety, P::AbsHyperComplex;
                            product::NormalToricVariety, kernel::AbsHyperComplex
                           )

For a complete toric variety `X` and a complex of graded modules `P` over the Cox 
ring of `X` this interprets `P` as a representative of a complex of coherent sheaves 
``𝒫 •`` on `X` and computes its Fourier-Mukai transform with `kernel` on the 
`product` ``X × Y``. The output is a complex of graded modules over the Cox 
ring of `Y` which represents the Fourier Mukai transform of ``𝒫 •``.

The default values for `product` and `kernel` are ``X × X`` and a minimal free 
resolution of the structure sheaf of the diagonal ``Δ ⊂ X × X``.
The upshot of this process is that the resolution of ``𝒪_Δ`` is fixed and independent
of `P`. The output is a complex `Q` of modules over the Cox ring, whose associated 
complex of sheaves ``𝒬 •`` is quasi-isomorphic to ``𝒫 •``, while `Q` is built only 
from terms in the resolution of ``𝒪_Δ``. If ``X`` is smooth and the resolution by 
Hanlon-Hicks-Lazarev is used, this means `Q` is built exclusively from elements in 
the Bondal-Thomsen collection of `X`. 
"""
function fourier_mukai_transform(
    X::NormalToricVariety, P::AbsHyperComplex;
    product::NormalToricVariety=_self_product(X),
    kernel::AbsHyperComplex=_resolution_of_diagonal(X), 
    pushforward_ctx::ToricCtxWithParams=_fmt_ctx(X)
  )
  @assert is_complete(X) "only implemented for complete varieties"
  pb_P = pullback_first(X, X, P; product)
  Q = total_complex(tensor_product([pb_P, kernel]))
  simplify(GradedDirectImageComplex(X, X, product, Q; pfctx=pushforward_ctx))
end

function fourier_mukai_transform(
    X::NormalToricVariety, M::OFPModule;
    product::NormalToricVariety=_self_product(X), 
    kernel::AbsHyperComplex=_resolution_of_diagonal(X),
    pushforward_ctx::ToricCtxWithParams=_fmt_ctx(X)
  )
  @req cox_ring(X) === base_ring(M) "incompatible rings"
  res, _ = free_resolution(SimpleFreeResolution, M)
  return fourier_mukai_transform(X, simplify(res); product, kernel, pushforward_ctx)
end

function _derived_pushforward_ctx(f::ToricMorphism; product::NormalToricVariety=_graph_ambient_space(f))
  if has_attribute(f, :_derived_pushforward_ctx)
    if has_attribute(f, :_graph_ambient_space) && get_attribute(f, :_graph_ambient_space) === product
      return get_attribute(f, :_derived_pushforward_ctx)
    end
  end
  X = domain(f)
  Y = codomain(f)
  inner_ctx = local_cohomology_context_object(X)::EMSToricCtx
  SY = cox_ring(Y)
  R = forget_grading(SY)
  S, transfer = change_base_ring(R, cox_ring(X))
  ctx = ToricCtxWithParams(inner_ctx, transfer)
  if !has_attribute(f, :_derived_pushforward_ctx)
    # only set the attribute if already cached data is compatible
    if has_attribute(f, :_graph_ambient_space) && get_attribute(f, :_graph_ambient_space) === product
      set_attribute!(f, :_derived_pushforward_ctx=>ctx)
    elseif !has_attribute(f, :_graph_ambient_space)
      set_attribute!(f, :_graph_ambient_space=>product)
      set_attribute!(f, :_derived_pushforward_ctx=>ctx)
    end
  end
  return ctx
end

@doc raw"""
    direct_image(f::ToricMorphism, P::AbsHyperComplex)

For a `ToricMorphism` `f` with a complete toric variety `X` as its domain 
and a complex `P` of graded modules over the Cox ring of `X`, this interprets 
`P` as a representative of a complex of coherent sheaves ``𝒫 •`` on `X` and computes 
a complex of graded modules `Q` over the Cox ring of the codomain `Y` which 
represents the direct image ``Rf_* 𝒫 •`` on `Y`.
"""
function direct_image(f::ToricMorphism, P::AbsHyperComplex)
  X = domain(f)
  @assert is_complete(X) "only implemented for complete varieties"
  Y = codomain(f)
  XxY = _graph_ambient_space(f)
  res = graph_resolution(f; product=XxY)
  pb_P = pullback_first(X, Y, P; product=XxY)
  Q = total_complex(tensor_product([pb_P, simplify(res)]))
  simplify(GradedDirectImageComplex(X, Y, XxY, Q; pfctx=_derived_pushforward_ctx(f)))
end

function direct_image(f::ToricMorphism, M::OFPModule)
  res, _ = free_resolution(SimpleFreeResolution, M)
  return direct_image(f, simplify(res))
end

