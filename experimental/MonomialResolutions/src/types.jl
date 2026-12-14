# Bit-vector based encoding for elements of free modules 
# over the polynomial ring 𝕜[x₁, …, xₙ] over a field 𝕜 with n ≤ 63 
# variables and where every component is a monomial of the form 
# 
#   c⋅xᵃ with aᵢ∈ {0, 1}
# 
# i.e. we have homogeneous elements with respect to the fine grading.
mutable struct BinVec{CT}
  parent::Field
  pos::Vector{UInt}
  exponents::Vector{UInt}
  coeffs::Dict{UInt, CT}             
  # entries are (i, e, c) with i the position in the module
  # and e the bit-vector with the first bit encoding a sign ±1 
  # and the remainder the exponent vector a as above. The third 
  # element c is optionally stored in the `coeffs` dictionary. 
  # In 99.99% of the cases we expect the coefficient of the 
  # monomial to be ±1, so that assigning `c` is not necessary. 
  # In particular, the field `coeffs` is left unassigned on purpose
  # from the constructor. 
  #
  # Example for the encoding of sign and exponent vector: 
  #
  #          -x₁x₃ ⋅e₁ + x₂⋅e₅ is encoded as [(1, 1 + 2 + 8), (5, 0 + 4)]. 
  #                                            |  |   |   |    |  |   |
  #   position first term ---------------------+  |   |   |    |  |   | 
  #   sign first term ----------------------------+   |   |    |  |   |
  #   non-zero exponents first term ------------------+---+    |  |   |
  #   position second term ------------------------------------+  |   |
  #   sign second term -------------------------------------------+   |
  #   non-zero exponents second term ---------------------------------+
  function BinVec(parent::Field)
    CT = elem_type(parent)
    return new{CT}(parent)
  end

  function BinVec(parent::Field, pos::UInt, mon::UInt)
    CT = elem_type(parent)
    return new{CT}(parent, [pos], [mon])
  end
  
  function BinVec(parent::Field, pos::UInt, mon::UInt, coeff)
    CT = elem_type(parent)
    if is_one(coeff)
      return new{CT}(parent, [pos], [mon])
    elseif coeff == -1
      return new{CT}(parent, [pos], [xor(mon, UInt(1))])
    end
    return new{CT}(parent, [pos], [mon], Dict{UInt, CT}(pos=>coeff))
  end
  
  function BinVec(parent::Field, pos::UInt, mon::UInt, ::Nothing)
    CT = elem_type(parent)
    return new{CT}(parent, [pos], [mon])
  end
end

@doc raw"""
    SquarefreeMonomialResolution{T, CT}

A data structure for resolutions of squarefree monomial ideals `I`
in a polynomial ring `R` over a field 𝕜.

This is an internal structure which does not behave like a classical 
mathematical resolution. This is intentional since its use case is 
for resolutions whose expansion as a free resolution of `I` over `R` 
would blow up in memory consumption. For the squarefree case we can 
use encoding of exponent vectors as binary vectors, which allows for 
very memory efficient computation, but at the expense of not providing 
a mathematical look and feel. 
"""
mutable struct SquarefreeMonomialResolution{T, CT}
  I::MPolyIdeal{T}
  g::Vector{BinVec{CT}}
  res::Vector{Vector{BinVec{CT}}}
  degs::Vector{Vector{UInt}}
  deg_buckets::Dict{Int, Dict}
  graded_parts::Dict{UInt, Dict}
  betti_numbers::Dict{Tuple{Int, UInt}, Int}

  function SquarefreeMonomialResolution(I::MPolyIdeal{T}) where {T}
    kk = coefficient_ring(base_ring(I))
    return new{T, elem_type(kk)}(I)
  end
end

