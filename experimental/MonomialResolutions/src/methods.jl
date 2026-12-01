# getters 
coeff_parent(bv::BinVec{CT}) where {CT} = bv.parent::parent_type(CT)

### Constructors
function BinVec(pos::UInt, mon::UInt, coeff::CT) where {CT <: FieldElem}
  return BinVec{CT}(parent(coeff), Union{Tuple{UInt, UInt, CT}, Tuple{UInt, UInt, Nothing}}[(pos, mon << 1, coeff)])
end
  
function BinVec(pos::UInt, mon::UInt, ::Nothing)
  error("could not infer coefficient type")
end

function BinVec(parent::Field, exp::UInt)
  return BinVec(parent, UInt(1), exp)
end

function BinVec(exp::UInt, coeff::FieldElem)
  return BinVec(parent(coeff), UInt(1), exp, coeff)
end
  
function BinVec(parent::Field, list::Vector{<:Tuple}; sort::Bool=true)
  result = BinVec(parent)
  sizehint!(result.pos, length(list))
  sizehint!(result.exponents, length(list))
  if sort
    list = sort!(list; by=first)
  end
  if any(!isnothing(c) for (_, _, c) in list)
    result.coeffs = Dict{UInt, elem_type(parent)}()
  end
  for (i, e, c) in list
    push!(result.pos, i)
    push!(result.exponents, e)
    isnothing(c) && continue
    result.coeffs[i] = c
  end
  return result
end

function BinVec(v::FreeModElem{T}) where {CT, T<:MPolyRingElem{CT}}
  kk = coefficient_ring(base_ring(parent(v)))
  res = BinVec(kk)
  res.pos = sizehint!(UInt[], length(coordinates(v)))
  res.exponents = sizehint!(UInt[], length(coordinates(v)))
  for (i, c) in coordinates(v)
    e = _encode_binary_vector(only(AbstractAlgebra.exponent_vectors(c))) << 1
    cc = only(AbstractAlgebra.coefficients(c))
    if isone(cc)
      push!(res.pos, i)
      push!(res.exponents, e)
    elseif cc == -1
      push!(res.pos, i)
      push!(res.exponents, xor(e, ~UInt(1)))
    else
      push!(res.pos, i)
      push!(res.exponents, e)
      if !isdefined(res, :coeffs)
        res.coeffs = Dict{UInt, elem_type(kk)}()
      end
      res.coeffs[i] = cc
    end
  end
  return res
end

# Turn an exponent vector `exp` and a sign `coeff` into 
# a pair `UInt, coeff` to be used in `BinVec`s. 
function _encode_binary_vector(exp::Vector{Int})
  @assert length(exp) <= 63 "rings with more than 63 variables are not supported"
  mon = sum(UInt(1) << (p-1) for (p, a) in enumerate(exp) if is_one(a); init=UInt(0))
  return mon
end

# Constructor from squarefree monomials
function BinVec(mon::MPolyRingElem{CT}) where {CT}
  return BinVec(coefficient_ring(parent(mon)), UInt(1), 
                _encode_binary_vector(only(AbstractAlgebra.exponent_vectors(mon))) << 1, 
                only(AbstractAlgebra.coefficients(mon))
               )
end

function Base.show(io::IO, bv::BinVec)
  if is_zero(bv)
    print(io, 0)
    return
  end
  print(io, join([_binary_vector_to_str(mon, c)*"*e_$p" for (p, mon, c) in bv], " + "))
end

function _binary_vector_to_str(mon::UInt, ::Nothing)
  res_str = (is_zero(mon%2) ? "" : "-") * "[" 
  for k in 1:63
    1 << k > mon && break
    res_str = res_str * (is_zero((mon >> k)%2) ? "0" : "1")
  end
  return res_str * "]"
end

function _binary_vector_to_str(mon::UInt, c)
  if !is_zero(mon%2)
    c *= -1
  end
  res_str = "$c * [" 
  for k in 1:63
    1 << k > mon && break
    res_str = res_str * (is_zero((mon >> k)%2) ? "0" : "1")
  end
  return res_str * "]"
end


### arithmetic
function deepcopy_internal(a::BinVec{CT}, d::IdDict) where {CT}
  res = BinVec(coeff_parent(a))
  !isdefined(a, :pos) && return res
  res.pos = copy(a.pos)
  res.exponents = copy(a.exponents)
  !isdefined(a, :coeffs) && return res
  res.coeffs = deepcopy_internal(a.coeffs, d)
  return res
end

# deepcopy is expensive because of the IdDict. 
# Since there are no parent-like fields here, 
# we provide the cheaper copy.
function copy(a::BinVec{CT}) where {CT}
  res = BinVec(coeff_parent(a))
  !isdefined(a, :pos) && return res
  res.pos = copy(a.pos)
  res.exponents = copy(a.exponents)
  !isdefined(a, :coeffs) && error("copy constructor called on element with non-trivial coefficients")
end

# internal method which only invokes `deepcopy` if absolutely necessary
function _copy(a::BinVec{CT}) where {CT}
  res = BinVec(coeff_parent(a))
  !isdefined(a, :pos) && return res
  res.pos = copy(a.pos)
  res.exponents = copy(a.exponents)
  !isdefined(a, :coeffs) && return res
  res.coeffs = deepcopy(a.coeffs)
  return res
end

function +(a::BinVec{CT}, b::BinVec{CT}) where {CT}
  return addmul!(_copy(a), b, UInt(0), nothing)
end

function -(a::BinVec{CT}, b::BinVec{CT}) where {CT}
  return addmul!(_copy(a), b, UInt(1), nothing)
end

function addmul!(a::BinVec{CT}, b::BinVec{CT}, ex::UInt, ::Nothing) where {CT}
  result = BinVec(coeff_parent(a))
  result.pos = sizehint!(UInt[], length(a)+length(b))
  result.exponents = sizehint!(UInt[], length(a)+length(b))
  i = 1
  j = 1
  while !(i>length(a) || j>length(b))
    (p, mi, ci), _ = iterate(a, i - 1)
    (q, mj, cj), _ = iterate(b, j - 1)
    if p < q
      push!(result.pos, p)
      push!(result.exponents, mi)
      if !isnothing(ci)
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[p] = ci
      end
      i += 1
      continue
    elseif q < p
      @assert mj & ex < 2 "multiplication leads to square"
      mm = xor(mj, ex)
      # xor takes care of the sign too, except for the case of +1 and +1
      if is_zero(mj%2) && is_zero(ex%2)
        mm &= ~UInt(1)
      end
      push!(result.pos, q)
      push!(result.exponents, mm)
      if !isnothing(cj)
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = cj
      end
      j += 1
      continue
    end
    # p == q
    @assert mj & ex < 2 "multiplication leads to square"
    mj_ex = xor(mj, ex) 
    if is_zero(mj%2) && is_zero(ex%2)
      mj_ex &= ~UInt(1)
    end
    tst = xor(mi, mj_ex)
    @assert tst < 2 "more than one monomial is not allowed per component"
    # opposite signs with trivial coefficients cancel:
    if isnothing(ci) && isnothing(cj) && is_one((mi%2 + mj_ex%2)%2)
      i += 1
      j += 1
      continue
    end
    new_coeff = __linear_combination(Val{mi%2}, ci, Val{mj_ex%2}, cj, nothing)
    if is_zero(new_coeff)
      # do nothing
    elseif is_one(new_coeff)
      push!(result.pos, q)
      push!(result.exponents, mi & ~UInt(1))
    elseif new_coeff == -1
      push!(result.pos, q)
      push!(result.exponents, (mi & ~UInt(1)) + UInt(1))
    else
      push!(result.pos, q)
      push!(result.exponents, mi & ~UInt(1))
      if !isdefined(result, :coeffs)
        result.coeffs = Dict{UInt, CT}()
      end
      result.coeffs[q] = coeff_parent(a)(new_coeff)
    end
    i += 1
    j += 1
  end
  if i <= length(a)
    append!(result.pos, a.pos[i:end])
    append!(result.exponents, a.exponents[i:end])
    if isdefined(a, :coeffs)
      for q in a.pos[i:end]
        cc = get(a.coeffs, q, nothing)
        isnothing(cc) && continue
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = cc
      end
    end
  end
  if j <= length(b)
    append!(result.pos, b.pos[j:end])
    exps = b.exponents[j:end]
    exps = UInt[xor(e, ex) & ~UInt(1) + (e%2 + ex%2)%2 for e in exps]
    append!(result.exponents, exps)
    if isdefined(b, :coeffs)
      for q in b.pos[i:end]
        cc = get(b.coeffs, q, nothing)
        isnothing(cc) && continue
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = cc
      end
    end
  end
  return result
end

function addmul!(a::BinVec{CT}, b::BinVec{CT}, ex::UInt, c::CT) where {CT}
  isone(c) && return addmul!(a, b, ex, nothing)
  c == -1 && return addmul!(a, b, xor(ex, UInt(1)), nothing)

  result = BinVec(coeff_parent(a))
  result.pos = sizehint!(UInt[], length(a)+length(b))
  result.exponents = sizehint!(UInt[], length(a)+length(b))
  i = 1
  j = 1
  while !(i>length(a) || j>length(b))
    (p, mi, ci), _ = iterate(a, i - 1)
    (q, mj, cj), _ = iterate(b, j - 1)
    if p < q
      push!(result.pos, p)
      push!(result.exponents, mi)
      if !isnothing(ci)
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[p] = ci
      end
      i += 1
      continue
    elseif q < p
      @assert mj & ex < 2 "multiplication leads to square"
      mm = xor(mj, ex)
      # xor takes care of the sign too, except for the case of +1 and +1
      if is_zero(mj%2) && is_zero(ex%2)
        mm &= ~UInt(1)
      end
      push!(result.pos, q)
      push!(result.exponents, mm)
      ccj = _mul(c, cj)
      if !isnothing(ccj)
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = ccj
      end
      j += 1
      continue
    end
    # p == q
    @assert mj & ex < 2 "multiplication leads to square"
    mj_ex = xor(mj, ex) 
    ccj = _mul(c, cj)
    if is_zero(mj%2) && is_zero(ex%2)
      mj_ex &= ~UInt(1)
    end
    tst = xor(mi, mj_ex)
    @assert tst < 2 "more than one monomial is not allowed per component"
    # opposite signs with trivial coefficients cancel:
    if isnothing(ci) && isnothing(ccj) && is_one((mi%2 + mj_ex%2)%2)
      i += 1
      j += 1
      continue
    end
    new_coeff = __linear_combination(Val{mi%2}, ci, Val{mj_ex%2}, cj, c)
    if is_zero(new_coeff)
      # do nothing
    elseif is_one(new_coeff)
      push!(result.pos, q)
      push!(result.exponents, mi & ~UInt(1))
    elseif new_coeff == -1
      push!(result.pos, q)
      push!(result.exponents, (mi & ~UInt(1)) + UInt(1))
    else
      push!(result.pos, q)
      push!(result.exponents, mi & ~UInt(1))
      if !isdefined(result, :coeffs)
        result.coeffs = Dict{UInt, CT}()
      end
      result.coeffs[q] = coeff_parent(a)(new_coeff)
    end
    i += 1
    j += 1
  end
  if i <= length(a)
    append!(result.pos, a.pos[i:end])
    append!(result.exponents, a.exponents[i:end])
    if isdefined(a, :coeffs)
      for q in a.pos[i:end]
        cc = get(a.coeffs, q, nothing)
        isnothing(cc) && continue
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = cc
      end
    end
  end
  if j <= length(b)
    append!(result.pos, b.pos[j:end])
    exps = b.exponents[j:end]
    exps = UInt[xor(e, ex) & ~UInt(1) + (e%2 + ex%2)%2 for e in exps]
    append!(result.exponents, exps)
    if isdefined(b, :coeffs)
      for q in b.pos[i:end]
        cc = _mul(get(b.coeffs, q, nothing), c)
        isnothing(cc) && continue
        if !isdefined(result, :coeffs)
          result.coeffs = Dict{UInt, CT}()
        end
        result.coeffs[q] = cc
      end
    end
  end
  return result
  result = BinVec(coeff_parent(a))
  sizehint!(result.entries, length(a)+length(b))
  i = 1
  j = 1
  while !(i>length(a) || j>length(b))
    p, mi, ci = a.entries[i]
    q, mj, cj = b.entries[j]
    if p < q
      push!(result.entries, (p, mi, ci))
      i += 1
      continue
    elseif q < p
      @assert mj & ex < 2 "multiplication leads to square"
      if isnothing(c) || is_one(c)
        push!(result.entries, (q, (xor(mj, ex) & ~UInt(1)) + (mj + ex)%2, cj))
      elseif c == -1
        push!(result.entries, (q, (xor(mj, ex) & ~UInt(1)) + (mj + ex + UInt(1))%2, cj))
      else
        push!(result.entries, (q, (xor(mj, ex) & ~UInt(1)) + (mj + ex)%2, _mul(c, cj)))
      end
      j += 1
      continue
    end
    # p == q
    @assert mj & ex < 2 "multiplication leads to square"
    mj_ex = (xor(mj, ex) & ~UInt(1)) + (mj + ex)%2
    tst = xor(mi, mj_ex)
    @assert tst < 2 "more than one monomial is not allowed per component"
    new_coeff = __linear_combination(Val{mi%2}, ci, Val{mj_ex%2}, cj, c)
    if is_zero(new_coeff)
      # do nothing
    elseif is_one(new_coeff)
      push!(result.entries, (q, mi & ~UInt(1), nothing))
    elseif new_coeff == -1
      push!(result.entries, (q, (mi & ~UInt(1)) + UInt(1), nothing))
    else
      push!(result.entries, (q, mi & ~UInt(1), coeff_parent(a)(new_coeff)))
    end
    i += 1
    j += 1
  end
  while i <= length(a)
    push!(result.entries, a.entries[i])
    i += 1
  end
  while j <= length(b)
    p, e, cc = b.entries[j]
    @assert e & ex < 2 "multiplication leads to square"
    e_ex = (xor(e, ex) & ~UInt(1)) + (e + ex)%2
    if isnothing(c) || is_one(c)
      push!(result.entries, (p, e_ex, cc))
    elseif c == -1
      push!(result.entries, (p, e_ex & ~UInt(1) + (e_ex + UInt(1))%2, cc))
    else
      push!(result.entries, (p, e_ex, _mul(cc, c)))
    end
    j += 1
  end
  return result
end

# A lookup table for computing the linear combination for same exponent vector case in addmul!
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(0)}}, c2, c) = c1 + c*c2
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(0)}}, c2, c) = c*c2 - c1
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(1)}}, c2, c) = c1 - c*c2
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(1)}}, c2, c) = -(c1 + c*c2)
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(0)}}, c2, ::Nothing) = c1 + c2
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(0)}}, c2, ::Nothing) = c2 - c1
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(1)}}, c2, ::Nothing) = c1 - c2
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(1)}}, c2, ::Nothing) = -(c1 + c2)
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, c2, c) = 1 + c*c2
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, c2, c) = c*c2 - 1
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, c2, c) = 1 - c*c2
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, c2, c) = -(1 + c*c2)
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(0)}}, ::Nothing, c) = c1 + c
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(0)}}, ::Nothing, c) = c - c1
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(1)}}, ::Nothing, c) = c1 - c
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(1)}}, ::Nothing, c) = -(c1 + c)
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing, c) = 1 + c
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing, c) = c - 1
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing, c) = 1 - c
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing, c) = -(1 + c)
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, c2, ::Nothing) = 1 + c2
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, c2, ::Nothing) = c2 - 1
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, c2, ::Nothing) = 1 - c2
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, c2, ::Nothing) = -(1 + c2)
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(0)}}, ::Nothing, ::Nothing) = c1 + 1
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(0)}}, ::Nothing, ::Nothing) = 1 - c1
__linear_combination(::Type{Val{UInt(0)}}, c1, ::Type{Val{UInt(1)}}, ::Nothing, ::Nothing) = c1 - 1
__linear_combination(::Type{Val{UInt(1)}}, c1, ::Type{Val{UInt(1)}}, ::Nothing, ::Nothing) = -(c1 + 1)
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing, ::Nothing) = 2
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing, ::Nothing) = 0
__linear_combination(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing, ::Nothing) = 0
__linear_combination(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing, ::Nothing) = -2

# internal multiplication with `nothing` standing for 1
_mul(::Nothing, ::Nothing) = nothing
_mul(c, ::Nothing) = c
_mul(::Nothing, c) = c
_mul(a, b) = a*b

function Base.:(==)(a::BinVec, b::BinVec)
  length(a) != length(b) && return false
  for (aa, bb) in zip(a, b)
    p, m, c = aa
    q, n, d = bb
    p == q || return false
    xor(m, n) < 2 || return false
    _cmp_coeff(Val{m%2}, c, Val{n%2}, d) || return false
  end
  return true
end

_cmp_coeff(::Type{Val{UInt(0)}}, c, ::Type{Val{UInt(0)}}, d) = c == d
_cmp_coeff(::Type{Val{UInt(1)}}, c, ::Type{Val{UInt(0)}}, d) = is_zero(c + d)
_cmp_coeff(::Type{Val{UInt(0)}}, c, ::Type{Val{UInt(1)}}, d) = is_zero(c + d)
_cmp_coeff(::Type{Val{UInt(1)}}, c, ::Type{Val{UInt(1)}}, d) = c == d
_cmp_coeff(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, d) = is_one(d)
_cmp_coeff(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, d) = d == -1
_cmp_coeff(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, d) = d == -1
_cmp_coeff(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, d) = is_one(d)
_cmp_coeff(::Type{Val{UInt(0)}}, c, ::Type{Val{UInt(0)}}, ::Nothing) = is_one(c)
_cmp_coeff(::Type{Val{UInt(1)}}, c, ::Type{Val{UInt(0)}}, ::Nothing) = c == -1
_cmp_coeff(::Type{Val{UInt(0)}}, c, ::Type{Val{UInt(1)}}, ::Nothing) = c == -1
_cmp_coeff(::Type{Val{UInt(1)}}, c, ::Type{Val{UInt(1)}}, ::Nothing) = is_one(c)
_cmp_coeff(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing) = true
_cmp_coeff(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(0)}}, ::Nothing) = false
_cmp_coeff(::Type{Val{UInt(0)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing) = false
_cmp_coeff(::Type{Val{UInt(1)}}, ::Nothing, ::Type{Val{UInt(1)}}, ::Nothing) = true


function hash(a::BinVec, u::UInt)
  for (p, q, c) in a
    u = hash(_hash_helper(p, q, c), u)
  end
  return u
end

# We need to bring the combination of the sign in `e` and the coefficient 
# into a standard form. 
_hash_helper(p::UInt, e::UInt, ::Nothing) = (p, e)
_hash_helper(p::UInt, e::UInt, c) = (p, ~UInt(1) & e, (-1)^(e%2)*c)

# Usual multiplication uses coercion. Only unsigned integers are treated as 
# signed exponent vectors. 
function _mul!(e::UInt, a::BinVec)
  for (k, (p, mon, c)) in enumerate(a)
    @assert is_zero((mon & e) >> 1) "result of multiplication would have a square"
    a.exponents[k] = (xor(mon, e) & ~UInt(1)) + (mon%2 + e%2)%2
  end
  return a
end

function _mul!(c, a::BinVec)
  return _mul!(coeff_parent(a)(c), a)
end

# `nothing` is treated as one (as usual)
function _mul!(::Nothing, a::BinVec)
  return a
end

function _mul!(c::FieldElem, a::BinVec)
  @assert parent(c) === coeff_parent(a) "wrong parent"
  is_one(c) && return a
  c == -1 && return _mul!(UInt(1), a)
  for (k, (p, e, d)) in enumerate(a)
    nc = _mul(c, d)
    if isnothing(nc)
      isnothing(d) && continue # nothing left to do
      if isdefined(a, :coeffs)
        delete!(a.coeffs, p)
      end
    elseif is_one(nc)
      isnothing(d) && continue # nothing left to do
      if isdefined(a, :coeffs)
        delete!(a.coeffs, p)
      end
    elseif nc == -1
      a.exponents[k] = xor(e, ~UInt(1))
      if isdefined(a, :coeffs)
        delete!(a.coeffs, p)
      end
    end
    a.exponents[k] = e
    if !isdefined(a, :coeffs)
      a.coeffs = Dict{UInt, typeof(c)}()
    end
    a.coeffs[p] = nc
  end
  return a
end

function *(e, a::BinVec)
  return _mul!(e, _copy(a))
end

function *(e::UInt, a::BinVec)
  return _mul!(e, _copy(a))
end

function -(a::BinVec)
  return _mul!(UInt(1), _copy(a))
end

lead(a::BinVec) = first(iterate(a, nothing))
is_zero(a::BinVec) = !isdefined(a, :pos) || is_empty(a.pos)

# Some useful functionality which implicitly treats a UInt as a
# monomial in our sense. 
_binary_vector_lcm(a::UInt, b::UInt) = (a | b) & ~UInt(1) #((a >> 1) | (b >> 1)) << 1 

function _binary_vector_divides(a::UInt, b::UInt)
  # a: 1100
  # b: 1010
  # c: 0010
  (~a & b > 1) && return false, xor(a, b)
  return true, xor(a, b) & ~UInt(1) + (a%2 + b%2)%2
end

function _binary_vector_div(a::UInt, b::UInt)
  @assert (~a & b < 2) "division error"
  return xor(a, b) & ~UInt(1) + (a%2 + b%2)%2
end

# compute a Groebner basis from the given set of generators
# in place. The result is not yet reduced. 
# This is a straightforward, naive Buchberger implementation.
# The monomial ordering is hardcoded with position over term 
# and lexicographic order on the terms. Since everything is 
# monomial in the terms, the latter order does not really matter
# in practice, anyway.
function groebner_basis!(gens::Vector{BinVec{CT}}) where {CT}
  gens = interreduce!(gens)
  pairs_todo = [(i, j) for i in 1:length(gens)-1 for j in i+1:length(gens)]
  # two variables for debugging
  counter = 0
  nonzero_reductions = 0
  while !isempty(pairs_todo)
    counter += 1
    i, j = pop!(pairs_todo)
    u = gens[i]
    v = gens[j]
    isone(length(u)) && isone(length(v)) && continue # no tails to produce something new
    p, m1, c1 = lead(u)
    q, m2, c2 = lead(v)
    p != q && continue # no cancellation possible
    l = _binary_vector_lcm(m1, m2)
    n1 = _binary_vector_div(l, m1)
    n2 = _binary_vector_div(l, m2)
    g = _mul!(c2, n1*u)
    g = addmul!(g, v, xor(n2, UInt(1)), c1) #addmul!(g, xor(n2, UInt(1)) * v, c1)
    g = reduce!(g, gens)
    is_zero(g) && continue
    n = length(gens)
    qq, _, _ = lead(g)
    nonzero_reductions += 1
    append!(pairs_todo, [(i, n+1) for (i, g) in enumerate(gens) if first(lead(g)) == qq])
    push!(gens, g)
  end
  #@show counter, nonzero_reductions
  return gens
end

# Reduce an element `a` via `gens`. 
function reduce!(a::BinVec{CT}, gens::Vector{BinVec{CT}}) where {CT}
  is_zero(a) && return a
  reduction_happened = true
  while reduction_happened
    reduction_happened = false
    for b in gens
      reduction_happened, a = reduce_with_report!(a, b)
      is_zero(a) && return a
      reduction_happened && break
    end
  end
  return a
end

# Reduce all terms in `a` by `b`.
function reduce_with_report!(a::BinVec, b::BinVec)
  #@show "reducing by $b"
  is_zero(b) && return false, a
  is_zero(a) && return false, a
  p, mon, cb = lead(b)
  # find the index in `a` which has `p`
  down = 1
  up = length(a)
  q, _, _ = last(a)
  q < p && return false, a # p is out of bounds for `a`, no cancellation possible
  if p == q # we hit the spot directly
    down = up
  end
  q, _, _ = first(a.entries)
  q > p && return false, a # again: out of bounds
  if p == q 
    up = down
  end
  while up != down
    middle = down + div(up - down, 2) + 1
    q, _, _ = a.entries[middle]
    if q == p
      up = down = middle
    elseif q < p
      down = middle
    else # q > p
      up = middle - 1
    end
  end
  q, e, ca = a.entries[up]
  q != p && return false, a # no overlap and hence no cancellation
  #@show "reducing component $p"
  #@show digits(e; base=2)
  #@show digits(mon; base=2)
  success, fac = _binary_vector_divides(e, mon)
  #@show success
  #@show digits(fac; base=2)
  !success && return false, a
  #@show a
  #@show xor(fac, UInt(1))*(_div(ca, cb)*b)
  a = addmul!(a, b, xor(fac, UInt(1)), _div(ca, cb)) # addmul!(a, xor(fac, UInt(1))*b, _div(ca, cb))
  return true, a
end

function reduce!(a::BinVec, b::BinVec)
  #@show "reducing by $b"
  is_zero(b) && return a
  is_zero(a) && return a
  p, mon, cb = lead(b)
  # find the index in `a` which has `p`
  down = 1
  up = length(a)
  q, _, _ = last(a.entries)
  q < p && return a # p is out of bounds for `a`, no cancellation possible
  if p == q # we hit the spot directly
    down = up
  end
  q, _, _ = first(a.entries)
  q > p && return a # again: out of bounds
  if p == q 
    up = down
  end
  while up != down
    middle = down + div(up - down, 2) + 1
    q, _, _ = a.entries[middle]
    if q == p
      up = down = middle
    elseif q < p
      down = middle
    else # q > p
      up = middle - 1
    end
  end
  q, e, ca = a.entries[up]
  q != p && return a # no overlap and hence no cancellation
  #@show "reducing component $p"
  #@show digits(e; base=2)
  #@show digits(mon; base=2)
  success, fac = _binary_vector_divides(e, mon)
  #@show success
  #@show digits(fac; base=2)
  !success && return a
  #@show a
  #@show xor(fac, UInt(1))*(_div(ca, cb)*b)
  a = addmul!(a, b, xor(fac, UInt(1)), _div(ca, cb)) # addmul!(a, xor(fac, UInt(1))*b, _div(ca, cb))
  return a
end

_div(::Nothing, ::Nothing) = nothing
_div(a, ::Nothing) = a
_div(::Nothing, b) = b
_div(a, b) = divexact(a, b)

# Compute an interreduced generating set.
# Caution! This is not really the case here, because the 
# new element is first used to reduce the old ones. This 
# could re-introduce terms in the old ones, which should 
# have been cancelled. However, for some reason, changing 
# the order of the reduction, as would be desirable, 
# leaves the scope of the available arithmetic here by 
# introducing monomials with quadratic terms.
function interreduce!(gens::Vector{BinVec{CT}}; pull_factors::Bool=false) where {CT}
  result = sizehint!(Vector{BinVec{CT}}(), size(gens))
  for (k, v) in enumerate(gens)
    #@show "reducing $k-th generator $v by $(sum(!is_zero(x) for x in result; init=0)) elements"
    v = reduce!(v, result)
    #@show "done with reduction of $k-th generator"
    is_zero(v) && continue
    if pull_factors
      v = pull_factors!(v)
    end
    for (ind, g) in enumerate(result)
      #@show "reducing $ind-th element of result $g"
      result[ind] = reduce!(g, v)
    end
    #result = filter!(!is_zero, result) # turns out to be better postponed until the end, because it triggers massive reallocations.
    push!(result, v)
  end
  pull_factors && return filter!(!is_zero, pull_factors!.(result))
  return filter!(!is_zero, result)
end

function pull_factors!(v::BinVec{CT}) where {CT}
  #@show "before: $v"
  ee = ~UInt(0)
  for (_, e, _) in v.entries
    ee &= e
  end
  ee < 2 && return v
  ee = ~ee & ~UInt(1) + UInt(1)
  for (k, (i, e, c)) in enumerate(v.entries)
    v.entries[k] = (i, e & ee, c)
  end
  #@show "after: $v"
  return v
end

# Experimental version of interreduction by bisection which is still buggy.
function interreduce!(gens::Vector{BinVec}, lower::Int, upper::Int)
  upper == lower && return is_zero(gens[upper]) ? Int[] : [upper]
  mid = div(upper + lower, 2)
  a = interreduce!(gens, lower, mid)
  b = interreduce!(gens, mid+1, upper)
  result = sizehint!(Int[], length(a) + length(b))
  a_sub = sizehint!(Int[], length(a))
  #ga = gens[a]
  #gb = gens[b]
  for i in a
    f = gens[i]
    for j in b
      f = reduce!(f, gens[j])
      is_zero(f) && break
    end
    #f = reduce!(gens[i], gb)
    is_zero(f) && continue
    gens[i] = f
    push!(result, i)
    push!(a_sub, i)
  end
  for j in b
    f = gens[j]
    for i in a_sub # we need to compare only against non-zero elements 
      f = reduce!(f, gens[i])
      is_zero(f) && break
    end
    #f = reduce!(gens[j], ga)
    is_zero(f) && continue
    gens[j] = f
    push!(result, j)
  end
  return result
end

# Compute a generating set for the syzygies of a given vector.
# This is a straightforward implementation of the iteration step 
# in the Schreyer resolution. In particular, it is assumed that 
# the input is a Groebner basis!
function _syzygies(gens::Vector{BinVec{CT}}) where {CT}
  result = BinVec{CT}[]
  #@assert all(isone(length(g)) for g in gens)
  for (i, v) in enumerate(gens)
    p, m, cv = lead(v)
    for j in i+1:length(gens)
      w = gens[j]
      q, n, d = lead(w)
      q > p && break
      # compute the s-polynomial and initialize the syzygy
      l = _binary_vector_lcm(m, n)
      s = _binary_vector_div(l, m)
      t = _binary_vector_div(l, n)
      rem = _mul!(d, s*v)
      t = xor(t, UInt(1)) # xor takes care of sign change
      rem = addmul!(rem, w, t, cv) # isnothing(cv) ? addmul!(rem, w, t) : addmul!(rem, _mul(t, w), cv)
      new_syz = BinVec(coeff_parent(v), [(UInt(i), s, d), (UInt(j), t, cv)])
      # tail reduction
      for k in j+1:length(gens)
        is_zero(rem) && break
        pp, mm, cc = lead(rem)
        w = gens[k]
        q, n, d = lead(w)
        q != pp && continue # nothing to cancel here
        success, c = _binary_vector_divides(mm, n)
        !success && continue
        c = xor(c, UInt(1)) # change sign of c
        red_coeff = _div(cc, d)
        rem = addmul!(rem, w, c, red_coeff)
        push!(new_syz.entries, (UInt(k), c, red_coeff))
      end
      @assert is_zero(rem) "remainder is not zero"
      push!(result, new_syz)
    end
  end
  # code for checking that we have indeed created a syzygy (for debugging)
# for s in result
#   tst = BinVec(coeff_parent(s))
#   for (p, a, c) in s.entries
#     tst = addmul!(tst, a*gens[p], c)
#   end
#   @assert is_zero(tst)
# end
  return result
end

# Conversion of `BinVec`s into elements of free modules
function (F::FreeMod)(a::BinVec)
  R = base_ring(F)
  kk = coefficient_ring(R)
  n = ngens(R)
  entries = sizehint!(Tuple{Int, elem_type(R)}[], length(a.entries))
  for (i, e, c) in a.entries
    # Allocating everything at once in the beginning is cheaper...
    d = [0 for _ in 1:n]
    for (k, c) in enumerate(digits(e >> 1; base=2))
      d[k] = c
    end
    # ...than this:
    #d = digits(e >> 1; base=2)
    #append!(d, [0 for _ in (length(d)+1):n])
    cc = isnothing(c) ? one(kk) : c::elem_type(kk)
    push!(entries, (i, R([is_zero(e%2) ? cc : -cc], [d])))
  end
  return F(sparse_row(R, entries))
end

function (R::MPolyRing)(a::BinVec)
  kk = coefficient_ring(R)
  n = ngens(R)
  p, e, c = only(a.entries)
  ee = digits(e >> 1; base=2)
  append!(ee, [0 for _ in length(ee)+1:n])
  cc = isnothing(c) ? one(kk) : c::elem_type(kk)
  return R([is_zero(e%2) ? cc : -cc], [ee])
end

# helper function to compare `BinVec`s with the implicit monomial 
# order via their leading terms.
function _lt(a::BinVec, b::BinVec)
  p, e, _ = lead(a)
  q, f, _ = lead(b)
  p < q && return false
  p > q && return true
  return e >> 1 < f >> 1
end

function _lt_rev_pos(a::BinVec, b::BinVec)
  p, e, _ = lead(a)
  q, f, _ = lead(b)
  p > q && return false
  p < q && return true
  return e >> 1 < f >> 1
end

# Compute a free resolution of the submodule generated by `g`.
# This is an implementation of a Schreyer resolution and we 
# assume `g` to be a Groebner basis. 
function resolution!(g::Vector{BinVec{CT}}; 
    is_minimal::Bool=false, is_sorted::Bool=false, is_normalized::Bool=false,
    upper_bound::Union{AbstractAlgebra.PosInf, Int}=AbstractAlgebra.PosInf()
  ) where {CT}
  #@show "resolution! 1"
  if !is_normalized
    g = normalize!(g)
  end
  #@show "resolution! 2"
  if !is_minimal
    g = interreduce!(g)
  end
  #@show "resolution! 3"
  #@show [first(lead(v)) for v in g]
  if !is_sorted
    g = sort!(g; lt=_lt_rev_pos)
  end
  #@show [first(lead(v)) for v in g]
  result = Vector{BinVec{CT}}[g]
  is_empty(g) && return result
  kk = coeff_parent(first(g))
  # outer loop iterating over the homological index of the resolution
  while !isempty(last(result)) && length(result) <= upper_bound
    #@show length(result)
    vd = last(result)
    #@show length(vd)
    # We create a dictionary which records at which indices 
    # the position of the leading term jumps. 
    # The elements come in ordered. This allows more speedy 
    # tail reductions later on.
    lookup = Dict{Int, Int}()
    q = 0
    for (k, v) in enumerate(vd)
      p, _, c = lead(v)
      isnothing(c) || error("non-trivial coefficient in leading term detected")
      p == q && continue
      @assert p > q
      lookup[p] = k
      q = p
    end
    # Allocate a variable for the result of the iteration step.
    next = BinVec{CT}[]
    # The outer iteration over the pairs is by blocks of elements 
    # with leading term in one particular position. 
    p = UInt(0)
    init = 0 # records the necessary offset
    while init < length(vd)
      p, e, _ = lead(vd[init+1])
      # We record the leading terms and compute a small Groebner 
      # basis for the syzygies of this monomial ideal. 
      leads = [e]
      # we ignore non-trivial coefficients for leading ideals
      lleads = [BinVec(kk, p, e)]
      for i in (init+2):length(vd)
        q, e, _ = lead(vd[i])
        q > p && break
        push!(leads, e)
        push!(lleads, BinVec(kk, q, e))
      end
      #min_pairs = minimal_pairs(lleads) # TODO: This step can be improved!
      min_pairs = minimal_pairs(leads) # Experimental version which still gives unreasonably big results
      # Now we go through all the found minimal syzygies and 
      # expand the full tails, to arrive at a Schreyer resolution step. 
      for (i, j, ee) in min_pairs
        a = vd[init+i]
        b = vd[init+j]
        pp, e, _ = lead(a)
        qq, f, _ = lead(b)
        @assert pp == qq
        # form the s-polynomial
        s = _binary_vector_div(ee, e)
        t = _binary_vector_div(ee, f)
        t = xor(t, UInt(1)) # put a negative sign on t
        rem = addmul!(s*a, b, t, nothing) #addmul!(s*a, b, t)
        @assert is_zero(rem) || first(lead(rem)) > pp
        new_syz = BinVec(kk, [(UInt(i+init), s, nothing), (UInt(j+init), t, nothing)])
        sizehint!(new_syz.entries, length(rem)+2)
        # tail reduction
        old_lead = (UInt(0), UInt(0))
        while !is_zero(rem)
          pp, mm, cc = lead(rem)
          (pp, mm) == old_lead && error("no cancellation happened")
          ind = lookup[pp] # This is where we benefit from the lookup table!
          isnothing(ind) && error("non-trivial term in remainder, but nothing to cancel it")
          for k in ind:length(vd)
            w = vd[k]
            q, nn, dd = lead(w)
            q > pp && break # nothing to cancel here
            success, c = _binary_vector_divides(mm, nn)
            !success && continue
            c = xor(c, 1) # change sign of c
            ee = _div(cc, dd)
            rem = addmul!(rem, w, c, ee) #addmul!(rem, w, c)
            push!(new_syz.entries, (UInt(k), c, ee))
            break
          end
          old_lead = (pp, mm)
        end
        @assert is_zero(rem) "remainder is not zero"
        push!(next, new_syz)
      end
      init += length(leads)
    end
    #@show [Int(first(lead(v))) for v in next]
    # sorting gives speedup and leads to fewer syzygies
    next = sort!(next; lt=_lt_rev_pos)
    #@show [Int(first(lead(v))) for v in next]
    push!(result, next)
  end
  return result
end

function _parallel_syz(g::Vector{BinVec})
  chunks_starts = Int[]
  q = 0
  lookup_dict = Dict{Int, Int}()
  for (k, v) in enumerate(g)
    p, _ = lead(v)
    p == q && continue
    @assert p > q "module elements come in in the wrong order"
    push!(chunks_starts, k)
    lookup_dict[p] = k
    q = p
  end
  chunk_syzs = Vector{BinVec}[]
# for ind in chunks_starts
#   chunk_syz = _expand_leading_syzygies(g; lookup_dict, start=ind)
#   push!(chunk_syzs, chunk_syz)
# end
# helper(x) = _expand_leading_syzygies(g, x; lookup_dict)
# d = div(length(chunks_starts), 5)
# sections = [chunks_starts[k*d+1:(k+1)*d] for k in 0:4]
# push!(sections, chunks_starts[(5*d+1):end])
# chunk_syzs = map(helper, sections)
  helper(x) = _expand_leading_syzygies(g; lookup_dict, start=x)
  chunk_syzs = map(helper, chunks_starts)

  result = BinVec[]
  offset = 0
# for (k, chunk) in enumerate(chunks)
#   @show k
#   for v in chunk
#     @show v
#   end
# end
# @show length.(chunks)
  #@show length(chunk_syzs)
  for (k, chunk) in enumerate(chunk_syzs)
    append!(result, chunk) #shift!(chunk, UInt(length(g) - length(chunks[k]))))
  end
  return result
end

function shift!(a::BinVec, offset::UInt)
  for (k, (p, m)) in enumerate(a.entries)
    a.entries[k] = (p+offset, m)
  end
  return a
end

function shift!(g::Vector{BinVec}, offset::UInt)
  for (k, v) in enumerate(g)
    shift!(v, offset)
  end
  return g
end

function _lookup_dict(g::Vector{BinVec})
  lookup = Dict{Int, Int}()
  q = 0
  for (k, v) in enumerate(g)
    p, _ = lead(v)
    p == q && continue
    @assert p > q "module elements come in in the wrong order"
    lookup[p] = k
    q = p
  end
  return lookup
end

function _expand_leading_syzygies(
    g::Vector{BinVec}, start_vals::Vector{Int};
    lookup_dict::Dict{Int, Int}=_lookup_dict,
  )
  return reduce(vcat, [_expand_leading_syzygies(g; lookup_dict, start=x) for x in start_vals])
end

function _expand_leading_syzygies(
    g::Vector{BinVec}; 
    lookup_dict::Dict{Int, Int}=_lookup_dict,
    start::Int=1
  )
  offset = start - 1
  is_empty(g) && return BinVec[]

  v = g[start]
  p, e = lead(v)
  leads = BinVec[]
  for i in start:length(g)
    v = g[i]
    q, m = lead(v)
    q > p && break
    push!(leads, BinVec([(UInt(1), m)]))
  end
  fin = length(leads) - 1
  min_pairs = minimal_pairs(leads)
  result = BinVec[]
  for (i, j, ee) in min_pairs
    a = g[i+offset]
    b = g[j+offset]
    pp, e = lead(a)
    qq, f = lead(b)
    @assert pp == qq
    # form the s-polynomial
    s = _binary_vector_div(ee, e)
    t = _binary_vector_div(ee, f)
    t = xor(t, 1) # put a negative sign on t
    rem = addmul!(s*a, b, t)
    @assert is_zero(rem) || first(lead(rem)) > pp
    new_syz = BinVec([(UInt(i+offset), s), (UInt(j+offset), t)])
    sizehint!(new_syz.entries, length(rem))
    # tail reduction
    old_lead = (UInt(0), UInt(0))
    while !is_zero(rem)
      pp, mm = lead(rem)
      (pp, mm) == old_lead && error("no cancellation happened")
      ind = lookup_dict[pp] # This is where we benefit from the lookup table!
      isnothing(ind) && error("non-trivial term in remainder, but nothing to cancel it")
      for k in ind:length(g)
        w = g[k]
        q, nn = lead(w)
        q > pp && break # nothing to cancel here
        success, c = _binary_vector_divides(mm, nn)
        !success && continue
        c = xor(c, 1) # change sign of c
        rem = addmul!(rem, w, c)
        push!(new_syz.entries, (UInt(k), c))
        break
      end
      old_lead = (pp, mm)
    end
    @assert is_zero(rem) "remainder is not zero"
    push!(result, new_syz)
  end
  return sort!(result; lt=_lt_rev_pos)
end

# Compute a list of pairs `(i, j)` of indices which 
# give a small Groebner basis for the syzygies. 
function minimal_pairs(v::Vector{BinVec{CT}}) where {CT}
  s = interreduce!(_syzygies(v); pull_factors=true)
  #@show check_syzygies(s, v)
  #@show s
  result = sizehint!(Tuple{Int, Int, UInt}[], div(length(v)^2, 2))
  for (ind, ss) in enumerate(s)
    #@show ind, ss
    @assert length(ss.entries) == 2
    (i, a, ca), (j, b, cb) = ss.entries
    #@show digits(a; base=2)
    #@show digits(b; base=2)
    @assert isnothing(ca) && isnothing(cb)
    _, e, ci = lead(v[i])
    _, f, cj = lead(v[j])
    #@show digits(e; base=2)
    #@show digits(f; base=2)
    @assert isnothing(ci) && isnothing(cj)
    ee = _binary_vector_lcm(e, f)
    #@show digits(ee; base=2)
    success, q = _binary_vector_divides(ee, a)
    @assert success && xor(e, q) < 2 "lcm error"
    success, q = _binary_vector_divides(ee, b)
    @assert success && xor(f, q) < 2 "lcm error"
    push!(result, (i, j, ee))
  end
  return result
end

# Interpret the entries in `g` as exponent vectors of squarefree 
# monomials in binary encoding and produce a list of minimal 
# generators for the syzygy module. 
# 
# We use the following Lemma. Suppose g = ⟨f₁,…,fᵣ⟩ and 
# sᵢⱼ = xᵅ⋅eᵢ- xᵝ⋅eⱼ is the syzygy for lcm(fᵢ, fⱼ) with i < j. 
# Then sᵢⱼ is a minimal generator of the syzygy module if and 
# only if for every i < k, k != j we have that xᵅ is not divisible 
# by xᵞ, the monomial in the leading term of sᵢₖ. 
#
# proof: The elements sᵢⱼ generate the syzygy module and the set 
# of minimal generators is unique. 
function minimal_pairs(gg::Vector{UInt})
  n = length(gg)
  g = UInt[x & ~UInt(1) for x in gg] # Discard the sign bits
  #lcms = UInt[a|b for a in g, b in g]
  #alphas = UInt[xor(lcms[k, i], g[i]) for k in 1:n, i in 1:n]
  result = sizehint!(Tuple{Int, Int, UInt}[], div(n^2, 2))
  # we iterate over all the pairs and gather the minimal ones
  buckets = Dict{UInt, Vector{Int}}()
  for i in 1:(n-1)
    # we consider syzygy pairs with `i` as its first index
    mon = g[i]
    # compute the monomial xᵅ for the pair sᵢⱼ = xᵅ⋅eᵢ - xᵝ⋅eⱼ for j > i
    alphas = UInt[xor(mon|g[j], mon) for j in (i+1):n]
    # Now we try to find out which one of these pairs is redundant. 
    # For instance, if sᵢⱼ = xᵅ⋅eᵢ - xᵝ⋅eⱼ and sᵢₖ = xᵞ⋅eᵢ - xᵟ⋅eₖ with 
    # xᵞ⋅xᵋ = xᵅ, then sᵢⱼ = xᵋ⋅sᵢₖ + λ ⋅sⱼₖ for some λ. This is because 
    # the difference sᵢⱼ - xᵋ⋅sᵢₖ is a syzygy of fⱼ and fₖ and thus must 
    # be divisible by sⱼₖ. In such a case we may therefore discard sᵢⱼ
    # since it can be reconstructed as a linear combination of other 
    # syzygies. 
    #   If xᵋ is not a unit, then this is not mutual and the partial 
    # ordering by divisibility takes care that we do not delete too much. 
    # All syzygies sᵢⱼ, whose leading monomial xᵅ is not divisible by the 
    # leading monomial of any other syzygy sᵢₖ, will survive this process. 
    #   Problems may arise from syzygies with the same leading monomial. 
    # In such case they can be used to cancel each other with the above 
    # argument and we have to make sure we do not cancel too much. To this 
    # end we first compare only syzygies whose leading monomials are not 
    # conjugate. From the remaining ones we select just one from every 
    # group with the same leading monomial. 
    unique_alphas = sizehint!(UInt[], n)
    empty!(buckets)
    for j in 1:n-i
      alpha = alphas[j]
      bucket = get!(buckets, alpha) do
        Int[]
      end
      # push the first occurence of `alpha` into an extra list which stays ordered in that way
      is_empty(bucket) && push!(unique_alphas, alpha)
      push!(bucket, j+i)
    end
    for (k, alpha) in enumerate(unique_alphas)
      !(alpha in keys(buckets)) && continue
      #@show k, digits(alpha; base=2), buckets[alpha]
      for (l, beta) in enumerate(unique_alphas)
        l == k && continue
        !(beta in keys(buckets)) && continue
        #@show l, digits(beta; base=2), buckets[beta]
        alpha == beta && error("double key found")
        success, q = _binary_vector_divides(alpha, beta)
        #@show success
        if success 
          delete!(buckets, alpha)
          break;
        end
      end
    end
    for (alpha, alpha_inds) in buckets
      #@show Int(alpha), alpha_inds
      j = minimum(alpha_inds)
      push!(result, (i, j, gg[i]|gg[j]))
    end
  end
  return result

  lcms = Union{UInt, Nothing}[a | b for a in g, b in g]
  buckets = sizehint!(Vector{Tuple{UInt, UInt, Int}}[], n) # raw syzygies to be reduced
  # we apply the chain criterion: If (i, j) produces an lcm which is divisible by k, 
  # then (i, k) and (j, k) can be used instead of (i, j)
  for i in 1:(n-1)
    m = g[i]
    for j in (i+1):n
      n = g[j]
      e = m | n
      any(first(_binary_vector_divides(e, g[k])) for k in (i+1):(j-1)) && continue
      cof_m = xor(m, e) # cofactors; come with a minus sign!
      cof_n = xor(n, e)
      push!(buckets[i], (xor(cof_m, UInt(1)), cof_n, j))
    end
  end
  for i in 1:n
    bucket = buckets[i]
    new_bucket = sizehint!(Tuple{UInt, UInt, Int}[], length(bucket))
    for (k, (cm, cn, j)) in enumerate(bucket)
      for (l, (d, e, p)) in enumerate(new_bucket)
        success, q = _binary_vector_divides(cm, d)
        if success
        end
      end
      ind = findfirst(first(_binary_vector_divides(cm, d)) for (d, _, _) in new_bucket)
    end
  end

#     cancel = false
#     for s in 1:(i-1)
#       for t in (s+1):n
#         f = lcms[s, t]
#         isnothing(f) && continue
#         if first(_binary_vector_divides(f, e))
#           lcms[i, j] = nothing
#           cancel = true
#           break
#         elseif first(_binary_vector_divides(e, f))
#           lcms[s, t] = nothing
#         end
#       end
#       cancel && break
#     end
#   end
# end
  result = Tuple{Int, Int, UInt}[]
  for i in 1:(n-1)
    append!(result, [(i, j+i, e) for (j, e) in enumerate(lcms[i, (i+1):end]) if !isnothing(e)])
  end
  return result
end

# Convert a list of lists of generators of submodules into an 
# honest complex over a given polynomial ring in Oscar.
function _to_resolution(phis::Vector{Vector{BinVec}}, R::MPolyRing)
  F = FreeMod(R, 1)
  maps = FreeModuleHom[]
  for phi in phis
    m = length(phi)
    G = FreeMod(R, m)
    push!(maps, hom(G, F, F.(phi)))
    F = G
  end
  return SimpleComplexWrapper(ComplexOfMorphisms(reverse(maps); check=false))
end

function degrees_of_generators(res::SquarefreeMonomialResolution, i::Int)
  @assert i >= -1 "index out of bounds"
  if !isdefined(res, :degs)
    res.degs = Vector{UInt}[[UInt(0)]]
  end
  length(res.degs) > i+1 && return res.degs[i+2]
  length(res.degs) <= i && degrees_of_generators(res, i-1) # fill the cache
  prev_degs = last(res.degs)
  bvs = images_of_generators(res, i)
  degs = sizehint!(UInt[], length(bvs))
  for v in bvs
    p, e = lead(v)
    push!(degs, prev_degs[p] | (e >> 1))
  end
  push!(res.degs, degs)
  return degs
end

function images_of_generators(res::SquarefreeMonomialResolution{T, CT}, i::Int) where {T, CT}
  @assert i >= 0 "index out of bounds"
  if !isdefined(res, :res)
    res.res = Vector{BinVec{CT}}[interreduce!(BinVec.(gens(res.I)))]
  end
  length(res.res) > i && return res.res[i+1]
  length(res.res) < i && images_of_generators(res, i-1) # fill the cache
  bvs = last(res.res)
  r = resolution!(bvs; is_sorted=true, is_minimal=true, is_normalized=true, upper_bound=1)
  push!(res.res, last(r))
  return last(res.res)
end

function graded_part(res::SquarefreeMonomialResolution, p::Int, i::Int)
  return graded_part(res, UInt(p), i)
end

function graded_part(res::SquarefreeMonomialResolution, d::Vector{Int}, i::Int)
  @assert all(0<=k<=1 for k in d) && length(d) == ngens(base_ring(res.I))
  return graded_part(res, sum(1 << (k-1) for k in d; init=0), i)
end

function graded_part(res::SquarefreeMonomialResolution, p::UInt, i::Int)
  @assert i >= 0 "index out of bounds"
  if !isdefined(res, :graded_parts)
    res.graded_parts = Dict{Int, Dict}()
  end
  part_dict = get!(res.graded_parts, p) do
    Dict{Int, MatrixElem}()
  end
  return get!(part_dict, i) do
    #dom_degs = degrees_of_generators(res, i)
    #cod_degs = degrees_of_generators(res, i-1)
    dom_inds = get(deg_buckets(res, i), p) do
      Int[]
    end #findall(==(p), dom_degs)
    cod_inds = get(deg_buckets(res, i-1), p) do
      Int[]
    end #findall(==(p), cod_degs)
    kk = coefficient_ring(res)
    m = length(dom_inds)
    n = length(cod_inds)
    result = zero(matrix_space(kk, m, n))
    img_gens = images_of_generators(res, i)
    for i in 1:m
      v = img_gens[dom_inds[i]]
      for j in 1:n
        q = cod_inds[j]
        ind = findfirst(p == q for (p, _) in v.entries)
        isnothing(ind) && continue
        _, e, c = v.entries[ind]
        if isnothing(c)
          result[i, j] = is_one(e%2) ? -one(kk) : one(kk)
        else
          result[i, j] = is_one(e%2) ? -c : c
        end
      end
    end
    result
  end
end

function betti_number(res::SquarefreeMonomialResolution, i::Int, d::Vector{Int})
  @assert all(0<=k<=1 for k in d) && length(d) == ngens(base_ring(res.I))
  return betti_number(res, i, sum(1 << (k-1) for k in d; init=0))
end

function betti_number(res::SquarefreeMonomialResolution, i::Int, p::Int)
  return betti_number(res, i, UInt(p))
end

function betti_number(res::SquarefreeMonomialResolution, i::Int, p::UInt)
  if !isdefined(res, :betti_numbers)
    res.betti_numbers = Dict{Tuple{Int, UInt}, Int}()
  end
  return get!(res.betti_numbers, (i, p)) do
    in_mat = graded_part(res, p, i+1)
    out_mat = i >= 0 ? graded_part(res, p, i) : zero(matrix_space(base_ring(in_mat), ncols(in_mat), 0))
    @assert ncols(in_mat) == nrows(out_mat)
    ncols(in_mat) - rank(in_mat) - rank(out_mat)
  end
end

function betti_numbers(res::SquarefreeMonomialResolution, i::Int)
  return Dict{UInt, Int}(p=>betti_number(res, i, p) for p in degrees_of_generators(res, i))
end

function deg_buckets(res::SquarefreeMonomialResolution, i::Int)
  if !isdefined(res, :deg_buckets)
    res.deg_buckets = Dict{Int, Dict}()
  end
  return get!(res.deg_buckets, i) do
    buckets = Dict{UInt, Vector{Int}}()
    for (k, e) in enumerate(degrees_of_generators(res, i))
      lst = get!(buckets, e) do
        Int[]
      end
      push!(lst, k)
    end
    buckets
  end
end

@attr MPolyIdeal function alexander_dual_of_irrelevant_ideal(X::NormalToricVariety)
  I = irrelevant_ideal(X)
  S = cox_ring(X)
  return ideal([f for f in gens(quotient(ideal([x^2 for x in gens(S)]), I)) if is_squarefree(f)])
end

@attr SquarefreeMonomialResolution function resolution_of_alexander_dual_of_irrelevant_ideal(X::NormalToricVariety)
  return SquarefreeMonomialResolution(alexander_dual_of_irrelevant_ideal(X))
end

@doc raw"""
    cohomology_support_set(X::NormalToricVariety, i::Int)

Compute the "support set" in cohomological degree `i` for `X` in the 
sense of [EisenbudMustataStillman2000](@cite), Corollary 1.2 (c). 

For an integer `i` this returns a list of unsigned integers `p`, so that 
`p`, read as a bit vector, indicates that there is non-trivial cohomology 
supported in the orthant with signature `p`.
"""
function cohomology_support_set(X::NormalToricVariety, i::Int)
  @assert is_complete(X) "variety needs to be complete"
  supp_dict = get_attribute!(X, :cohomology_support_dict) do
    # This implements Corollary 1.2 (c) from Eisenbud, Mustata, Stillman: Cohomology On Toric Varieties and Local Cohomology With Monomial Supports
    dict = Dict{Int, Vector{UInt}}()
    # there is no need to cache the whole resolution, once the support sets have been computed
    res = SquarefreeMonomialResolution(alexander_dual_of_irrelevant_ideal(X))
    result = UInt[]
    for j in 1:ngens(cox_ring(X))
      for (p, r) in betti_numbers(res, j-1)
        is_zero(r) && continue
        l = sum(digits(p; base=2); init=0)
        ii = l - j
        lst = get!(dict, ii) do
          UInt[]
        end
        push!(lst, p)
      end
    end
    # extra care must be taken for degree zero because of the difference of local cohomology and sheaf cohomology
    push!(get!(dict, 0, Int[]), UInt(0))
    dict
  end
  return get!(supp_dict, i) do
    UInt[]
  end
end

function normalize!(g::Vector{BinVec{CT}}) where {CT}
  for (k, v) in enumerate(g)
    p, e, c = lead(v)
    isnothing(c) && continue
    g[k] = _mul!(inv(c), v)
  end
  return g
end

coefficient_ring(res::SquarefreeMonomialResolution) = coefficient_ring(base_ring(res.I))

function check_syzygies(s::Vector{BinVec{CT}}, g::Vector{BinVec{CT}}) where {CT}
  for (k, syz) in enumerate(s)
    #@show k, syz
    res = BinVec(coeff_parent(syz))
    for (i, e, c) in syz.entries
      #@show g[i]
      res = addmul!(res, g[i], e, c)
    end
    is_zero(res) || error("$k-th element is not a syzygy")
  end
  return true
end

function Base.iterate(bv::BinVec, state::Nothing=nothing)
  if !isdefined(bv, :pos) || is_empty(bv.pos)
    return nothing
  end
  if !isdefined(bv, :coeffs)
    return (first(bv.pos), first(bv.exponents), nothing), 1
  end
  k = first(bv.pos)
  return (k, first(bv.exponents), get(bv.coeffs, k, nothing)), 1
end

function Base.iterate(bv::BinVec, state::Int)
  ind = state + 1
  if !isdefined(bv, :pos) || is_empty(bv.pos) || length(bv.pos) < ind
    return nothing
  end
  if !isdefined(bv, :coeffs)
    return (bv.pos[ind], bv.exponents[ind], nothing), ind
  end
  k = bv.pos[ind]
  return (k, bv.exponents[ind], get(bv.coeffs, k, nothing)), ind
end

function length(a::BinVec)
  !isdefined(a, :pos) && return 0
  return length(a.pos)
end

function Base.first(a::BinVec)
  return first(iterate(a, nothing))
end

function Base.last(a::BinVec)
  if !isdefined(a, :pos) || is_empty(a.pos)
    return nothing
  end
  !isdefined(a, :coeffs) && return last(a.pos), last(a.exponents), nothing
  p = last(a.pos)
  return p, last(a.exponents), get(a.coeffs, p, nothing)
end

function Base.only(a::BinVec)
  !isdefined(a, :pos) && error("element does not have one single entry")
  p = only(a.pos)
  !isdefined(a, :coeffs) && return p, only(a.exponents), nothing
  return p, only(a.exponents), get(a.coeffs, p, nothing)
end

