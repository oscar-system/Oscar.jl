@testset "fp group elements letters" begin
  F = @free_group(:F1, :F2)
  x = F1^5 * F2^-3
  l_1 = [1, 1, 1, 1, 1, -2, -2, -2]
  
  # test trivial cases
  @test letters(one(F)) == []
  @test F(Vector{Int}()) == one(F)
  
  # test general letters usage
  @test letters(x) == l_1
  @test F(l_1) == x

  # test for generator number check
  l_2 = [l_1 ; [3, 4]]
  @test_throws ArgumentError F(l_2)

  G, epi = quo(F, [F1^10, F2^10])
  
  # test trivial cases for quotient
  @test letters(one(G)) == []
  @test G(Vector{Int}()) == one(G)

  # test general letters usage for quotient
  @test G(letters(epi(x))) == G(l_1)
  @test G(l_1) == epi(x)
end

@testset "fp group elements syllables" begin
  F = @free_group(:F1, :F2)
  x = F1^5 * F2^-3
  s_1 = [1 => 5, 2 => -3]
  
  # test trivial cases
  @test syllables(one(F)) == []
  @test F(Vector{Pair{Int, Int}}()) == one(F)

  # check general syllable usage
  @test syllables(x) == s_1
  @test F(s_1) == x

  # test for generator number check
  s_2 = [s_1 ; [3 => 1, 4 => 2]]
  @test_throws ArgumentError F(s_2)

  G, epi = quo(F, [F1^10, F2^10])
  
  # test trivial cases for quotient
  @test syllables(one(G)) == []
  @test G(Vector{Pair{Int, Int}}()) == one(G)

  # check general syllable usage for quotient
  @test G(syllables(epi(x))) == G(s_1)
  @test G(s_1) == epi(x)

  # syllables with large exponents
  F = free_group(2, eltype = :syllable )
  x = F[1]
  n = ZZ(2)^65
  w = x^n
#  show(w)   # currently runs into a GAP error
  @test syllables(w) == [1 => n]
end

@testset "@fp_group" begin
  # generators and relations are entered in one go; the generators of the
  # resulting group are assigned to Julia variables
  G = @fp_group(a, b | a^2, b^2, (a*b)^3)
  @test G isa FPGroup
  @test describe(G) == "S3"
  @test gens(G) == [a, b]

  # relators, relations, `1` as identity, chained relations, commutators
  G = @fp_group(a, b, c |
          a^2,
          b^2 = c,
          a*b*c = 1,
          a^b = b^c = 1,
          [a, b],
          [a, b, c])
  @test gens(G) == [a, b, c]
  x, y, z = gens(free_group(G))
  @test relators(G) == [x^2, y^2*z^-1, x*y*z, y^-1*x*y*z^-1*y^-1*z, z^-1*y*z,
                        x^-1*y^-1*x*y, y^-1*x^-1*y*x*z^-1*x^-1*y^-1*x*y*z]

  # nested commutators inside larger words
  G = @fp_group(a, x, y, z |
          [x, [z, x]^2, y]^3*a^x,
          [[a, x], [y, z]],
          (a*[x, y])^-2 = [a, x^-1]^(y*z))
  A, X, Y, Z = gens(free_group(G))
  @test relators(G) == [comm(comm(X, comm(Z, X)^2), Y)^3*A^X,
                        comm(comm(A, X), comm(Y, Z)),
                        (A*comm(X, Y))^-2*inv(comm(A, X^-1)^(Y*Z))]

  # a relation directly after `|`, a single generator, quoted names,
  # and variables from the surrounding scope
  n = 5
  G = @fp_group(:r | r^n = 1)
  @test order(G) == 5
  G = @fp_group(r, s | r^4 = s^2 = (r*s)^2 = 1)
  @test order(G) == 8

  # `==` may replace `=`, also in chains and directly after `|`
  rels = map(letters, relators(G))
  G = @fp_group(r, s | r^4 == s^2 == (r*s)^2 == 1)
  @test map(letters, relators(G)) == rels
  G = @fp_group(r, s | r^4 == s^2 = (r*s)^2 == 1)
  @test map(letters, relators(G)) == rels
  G = @fp_group(r, s | r^4 == 1, s^2 == 1, (r*s)^2 == 1)
  @test order(G) == 8

  # relations that evaluate to something other than a word
  @test_throws ArgumentError @fp_group(a, b | a^2 = 2)
  @test_throws ArgumentError @fp_group(a, b | a^2 = n)
  @test_throws ArgumentError @fp_group(a, b | a^sum([1, 2]))

  # malformed input is rejected when the macro is expanded
  for ex in [:(@fp_group(a, b)),
             :(@fp_group(a, b | a^2 | b^2)),
             :(@fp_group(a, b | a^2, b | b^2)),
             :(@fp_group(a^2, b | b^2)),
             :(@fp_group(a, a | a^2)),
             :(@fp_group(a, b | (a == b)^2)),
             :(@fp_group(a, b | a == b < a)),
             :(@fp_group(a, b | [a])),
             :(@fp_group(a, b | [a b])),
             :(@fp_group(a, b | a^2; b^2)),
             :(@fp_group(a, b | (a = b)^2)),
             :(@fp_group(a, b | a^(a | b)))]
    @test_throws ArgumentError macroexpand(@__MODULE__, ex; recursive = false)
  end
end
