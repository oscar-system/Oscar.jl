function domain(hom::PBWAlgebraHom)
  return hom.domain
end

function codomain(hom::PBWAlgebraHom)
  return hom.codomain
end

function image!(
  z::PBWAlgebraElem{S}, hom::PBWAlgebraHom{T,S}, x::PBWAlgebraElem{T}
) where {T,S}
  z = zero!(z)
  n = ngens(hom.domain)
  length(x) == 0 && return z

  maxe = zeros(Int, n)
  for i in 1:length(x)
    for j in 1:n
      maxe[j] = max(maxe[j], exponent(x, i, j))
    end
  end

  powers = Vector{Vector{PBWAlgebraElem{S}}}(undef, n)
  for j in 1:n
    pj = Vector{PBWAlgebraElem{S}}(undef, maxe[j] + 1)
    pj[1] = one(hom.codomain)
    if maxe[j] >= 1
      pj[2] = hom.img[j]
      for e in 2:maxe[j]
        pj[e + 1] = mul!(zero(hom.codomain), pj[e], hom.img[j])
      end
    end
    powers[j] = pj
  end

  t1 = one(hom.codomain)
  t2 = zero(hom.codomain)
  cf = zero(coefficient_ring(parent(x)))
  for i in 1:length(x)
    t1 = one!(t1)
    for j in 1:n
      e = exponent(x, i, j)
      if e != 0
        t2 = mul!(t2, t1, powers[j][e + 1])
        t1 = swap!(t1, t2)
      end
    end

    cf = image!(cf, hom.field_automorphism, coeff(x, i))
    z = addmul!(z, t1, cf)
  end

  return z
end

function image(hom::PBWAlgebraHom{T,S}, x::PBWAlgebraElem{T}) where {T,S}
  @req parent(x) === hom.domain "parent mismatch"
  return image!(zero(hom.codomain), hom, x)
end

function (hom::PBWAlgebraHom{T})(x::PBWAlgebraElem{T}) where {T}
  return image(hom, x)
end
