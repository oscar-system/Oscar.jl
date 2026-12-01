@testset "Squarefree monomial resolutions" begin
  R, (x, y) = QQ[:x, :y]
  f = x*y

  u = Oscar.BinVec(f)
  p, e, c = only(u)
  @test isnothing(c)
  @test p == 1
  @test e == 6
  @test "$(u)" == "[11]*e_1"

  v = Oscar.BinVec(-f)
  p, e, c = only(v)
  @test isnothing(c)
  @test p == 1
  @test e == 7
  @test "$(v)" == "-[11]*e_1"

  w = Oscar.BinVec(5*f)
  p, e, c = only(w)
  @test c == 5
  @test p == 1
  @test e == 6
  @test "$(w)" == "5 * [11]*e_1"

  uv = u + v
  @test is_zero(uv)

  uu = u + u
  p, e, c = only(uu)
  @test p == 1
  @test e == 6
  @test c == 2

  nw = -w
  p, e, c = only(nw)
  @test p == 1
  @test e == 7
  @test c == 5

  @test is_zero((-w) + w)
  @test is_zero(w - u - u - u - u - u)
  a = (-2)*w
  p, e, c = only(a)
  @test e == 6
  b = 10*v
  p, e, c = only(b)
  @test e == 7
  @test a == b
  @test hash(a, UInt(0)) == hash(b, UInt(0))
  @test (-2)*w == 10*v

  F = FreeMod(R, 3)
  u = x*F[1] + F[2]
  v = x*F[1] + y*F[2]
  w = x*F[1] + x*y*F[3]
  vv = Oscar.BinVec(v)
  ww = Oscar.BinVec(w)
  uu = Oscar.BinVec(u)
  @test all(isnothing(cc) for (_, _, cc) in uu)
  @test all(isnothing(cc) for (_, _, cc) in vv)
  @test all(isnothing(cc) for (_, _, cc) in ww)
  ww2 = Oscar.BinVec(2*w)
  @test all(cc == 2 for (_, _, cc) in ww2)

  @test "$(vv - ww)" == "[01]*e_2 + -[11]*e_3" 
  @test "$(5*uu)" ==  "5 * [1]*e_1 + 5 * []*e_2"

  g = Oscar.BinVec.([x, y, x*y])
  @test length(Oscar.interreduce!(g)) == 2
  gb = Oscar.groebner_basis!(g)
  s1 = Oscar._syzygies(gb)
  s2 = Oscar._syzygies(s1)
  @test is_empty(s2)  
end

@testset "more resolutions" begin
  n = 12
  sample = [UInt(rand(1:2^(n-1))) for _ in 1:2^(n-4)]
  bv = interreduce!([Oscar.BinVec(QQ, e) for e in sample])
  res = Oscar.resolution!(bv)
  R, x = polynomial_ring(QQ, n)
  for (k, g) in enumerate(res)
    k == length(res) && break
    F = is_one(k) ? FreeMod(R, 1) : FreeMod(R, length(res[k-1]))
    G = FreeMod(R, length(g))
    v = F.(g)
    phi = hom(G, F, v)
    K, _ = kernel(phi)
    sv = ambient_representatives_generators(K)
    I = sub_object(G, sv)
    J = sub_object(G, G.(res[k+1]))
    @test I == J
  end
end

@testset "toric cohomology support sets" begin
  X = projective_space(NormalToricVariety, 2)
  @test [!is_empty(Oscar.cohomology_support_set(X, j)) for j in 0:2] == [1, 0, 1]
  X = X*X
  @test [!is_empty(Oscar.cohomology_support_set(X, j)) for j in 0:4] == [1, 0, 1, 0, 1]
  X = hirzebruch_surface(NormalToricVariety, 3)
  @test length.([Oscar.cohomology_support_set(X, j) for j in 0:2]) == [1, 2, 1]
end

@testset "squarefree monomial resolutions and Betti numbers" begin
  # choose a number of variables
  n = 7
  # generate a list of exponent vectors for squarefree monomials
  sample = [UInt(rand(1:2^(n-1))) for _ in 1:2^(n-2)]
  # convert the list of exponent vectors to a list of monomials with 
  # (very dense) binary encoding 
  bv = [Oscar.BinVec(QQ, x) for x in sample]
  # minimize the generating set
  bv = interreduce!(bv)
  # recreate the ideal in an honest polynomial ring
  R, x = polynomial_ring(GF(3), n)
  f = R.(bv)
  # Create the "resolution" of the ideal. Note that this does not 
  # behave like a classical resolution object! In particular, it 
  # is not a chain complex over `R`. This would defeat the purpose 
  # since we introduce this data structure to be able to handle cases 
  # which would blow up in memory if one tried to do computations 
  # naively with generic data structures. The object `res` nevertheless 
  # contains all data for many queries of interest. 
  res = Oscar.SquarefreeMonomialResolution(ideal(f))
  # Compute the list of all possibly non-zero Betti numbers in a given 
  # homological degree (note that `res` is not necessarily minimal, 
  # so even though degrees appear among the generators, cancellation 
  # is still possible.
  betti_numbers(res, 1)
  # we can ask for a Betti number in a specific homological degree 
  # and for a specific degree in the grading. The third argument is 
  # treated as a bit vector for the grading group. 
  betti_number(res, 1, 7)
  # exponent vectors can also be used as input, even though this is 
  # not the intended use
  e = [rand(0:1) for _ in 1:n]
  betti_number(res, 1, e)
  # We can ask for representing matrices of the monomial maps in a 
  # specific homological index and degree
  Oscar.graded_part(res, 25, 2)
  Oscar.graded_part(res, e, 2)
  # or get a list of degrees of the generators
  Oscar.degrees_of_generators(res, 2)
end

