using Random

@testset "Experimental.gmodule" begin
  function testrels(G::Oscar.GAPGroup)
    ggens = gens(G)
    rels = relations(G)
    return all(p -> map_word(p[1], ggens) == map_word(p[2], ggens), rels)
  end

  G = dihedral_group(8)
  @test testrels(G)             # full pc group
  @test testrels(center(G)[1])  # subgroup of full pc group
  F = FPGroup(G)
  @test testrels(F)             # full f.p. group
  @test testrels(center(F)[1])  # subgroup of full f.p. group
  @test testrels(free_group(2)) # free group (empty relations)
  @test testrels(PermGroup(G))  # nothing of the above
end


@testset "Experimental.gmodule: pc group of FinGenAbGroup" begin
  M = abelian_group([2 6 9; 1 5 3; 1 1 0])
  G1, _ = Oscar.GrpCoh.pc_group_with_isomorphism(M)
  G2 = codomain(isomorphism(PcGroup, M))
  @test describe(G1) == describe(G2)
end


@testset "Experimental.gmodule" begin
  G = small_group(1, 1)
  z = Oscar.RepPc.reps(QQ, pc_group(G))
  _, mp = Oscar.GrpCoh.fp_group_with_isomorphism(z[1])
  @test is_bijective(mp)

  G = small_group(7*3, 1)
  z = Oscar.RepPc.reps(abelian_closure(QQ)[1], pc_group(G))
  @test length(z) == 5

  z = irreducible_modules(G)
  @test length(z) == 5

  z = irreducible_modules(ZZ, G)
  @test length(z) == 3

  l = irreducible_modules(AbsSimpleNumField, small_group(48, 17), minimal_degree = true)
  ds = degree.(base_ring.(l))
  @test length(l) == 12
  @test count(isequal(1), ds) == 8
  @test count(isequal(2), ds) == 4

  l = irreducible_modules(AbsSimpleNumField, small_group(48, 29), minimal_degree = true)
  ds = degree.(base_ring.(l))
  @test length(l) == 8
  @test count(isequal(1), ds) == 6
  @test count(isequal(2), ds) == 2

  G = pc_group(SL(2, 3))
  @test length(Oscar.RepPc.reps(abelian_closure(QQ)[1], G)) == 7
  @test length(Oscar.RepPc.reps(GF(7, 6), G)) == 7
  @test length(Oscar.RepPc.reps(GF(2, 6), G)) == 3

  G = SL(2,3)
  F = GF(3,2)
  L = [
          matrix(F, [0 0 1; 1 0 0; 0 1 0]),
          matrix(F, [2 0 0; 0 1 0; 0 0 2]),
      ]
  m = free_module(F, 3)
  M = GModule(m, G, [hom(m, m, a) for a in L])

  E = GF(3,6)
  phi = embed(F, E)
  LE = [map_entries(phi, x) for x in L]
  mE = free_module(E, 3)

  @test extension_of_scalars(M, phi) == GModule(mE, G, [hom(mE, mE, a) for a in LE])

  G = pc_group(symmetric_group(3))
  z = irreducible_modules(ZZ, G)
  @test length(Oscar.GModuleFromGap.invariant_lattice_classes(z[3])) == 2

  G = codomain(isomorphism(FPGroup, G, on_gens=true))
  q, mq = maximal_abelian_quotient(PcGroup, G)
  # Check that the representative lift recovers the whole group S3.
  lifts = Oscar.RepPc.brueckner(mq)
  @test length(lifts) == 1
  f = only(lifts)
  @test domain(f) === G
  @test is_bijective(f)
  @test is_isomorphic(codomain(f), symmetric_group(3))
end

@testset "Experimental.gmodule: solvable quotient" begin
  # `sq` has to reach the maximal solvable quotient: the whole abelianization
  # first and then every further layer, and it must not report one where there
  # is none
  F = free_group(2)
  G33, _ = quo(F, [F[1]^3, F[2]^3, comm(F[1], F[2])])
  C63, _ = quo(F, [F[1]^7, F[2]^9, comm(F[1], F[2])])
  Z2, _ = quo(F, [comm(F[1], F[2])])
  G27 = codomain(isomorphism(FPGroup, small_group(27, 3)))
  S3 = codomain(isomorphism(FPGroup, pc_group(symmetric_group(3)), on_gens = true))
  @test order(codomain(Oscar.RepPc.sq(Oscar.RepPc.solvable_quotient(G33)))) == 9
  # C7 x C9: GAP's abelianization is not on a canonical pcgs here
  @test order(codomain(Oscar.RepPc.sq(Oscar.RepPc.solvable_quotient(C63)))) == 63
  Q = codomain(Oscar.RepPc.sq(Oscar.RepPc.solvable_quotient(G27)))
  @test order(Q) == 27
  @test abelian_invariants(Q) == ZZRingElem[3, 3]
  # an infinite abelianization admits no maximal finite solvable quotient and no
  # finite set of usable primes, but bounded steps still work
  @test_throws ArgumentError Oscar.RepPc.sq(Oscar.RepPc.solvable_quotient(Z2))
  @test_throws ArgumentError Oscar.RepPc.brueckner(Oscar.RepPc.solvable_quotient(Z2))
  @test length(Oscar.RepPc.brueckner(Oscar.RepPc.solvable_quotient(Z2); primes = [2])) == 1
  @test length(Oscar.RepPc.brueckner(Oscar.RepPc.solvable_quotient(F); primes = [2])) == 1
  # the exact prime set refines Brueckner's estimate from 1.3.1
  _, mq = maximal_abelian_quotient(PcGroup, S3)
  @test Oscar.RepPc.find_primes(mq; easy = true) == ZZRingElem[3]
  @test issubset(Oscar.RepPc.find_primes(mq; easy = true), Oscar.RepPc.find_primes(mq))
end

@testset "Experimental.gmodule natural G-modules" begin
  # for permutation groups
  G = symmetric_group(3)
  M = natural_gmodule(G, GF(2))
  cf = composition_factors_with_multiplicity(M)
  @test sort([dim(x[1]) for x in cf]) == [1, 2]

  # for matrix groups
  G = SL(2, 3)
  M = natural_gmodule(G)
  cf = composition_factors_with_multiplicity(M)
  @test length(cf) == 1 && cf[1][2] == 1
end

@testset "Experimental.gmodule regular G-modules" begin
  # for permutation groups
  G = symmetric_group(3)
  R = GF(2)
  M, f, g = regular_gmodule(G, R)
  cf = composition_factors_with_multiplicity(M)
  @test sort([dim(x[1]) for x in cf]) == [1, 2]
  @test [x[2] for x in cf] == [2, 2]
  N = natural_gmodule(G, R)
  F = f(N)
  V = M.M
  @test all(i -> F(gen(V, Int(g(gen(G, i))))).matrix == matrix(N.ac[i]), 1:ngens(G))

  @test map(g, collect(G)) == 1:order(G)
  @test [preimage(g, i) for i in 1:order(G)] == collect(G)

  # for pc groups
  G = dihedral_group(8)
  M, f, g = regular_gmodule(G, GF(3))
  cf = composition_factors_with_multiplicity(M)
  @test sort([dim(x[1]) for x in cf]) == [1, 1, 1, 1, 2]
  @test all(x -> dim(x[1]) == x[2], cf)
  @test map(g, collect(G)) == 1:order(G)
  @test [preimage(g, i) for i in 1:order(G)] == collect(G)
end

@testset "Experimental.gmodule extension for matrix group" begin
  G = SL(2,3)
  F = GF(3)
  m = free_module(F, 2)
  M = GModule(m, G, [hom(m, m, matrix(a)) for a in gens(G)])
  H2 = Oscar.GrpCoh.cohomology_group(M, 2)
  x = collect(H2[1])[1]
  c = H2[2](x)
  e = extension(FPGroup, c)
  GG = e[1]
  @test order(GG) == 216
  @test GG isa FPGroup
end

@testset "Experimental.gmodule SL(2,5)" begin
  G = SL(2, 5)
  T = character_table(G)
  R = gmodule(T[end])
  S = gmodule(CyclotomicField, R)
  @test schur_index(T[end]) == 2
  S = gmodule_minimal_field(S)
  @test degree(base_ring(S)) == 2
end

# `MultGrp` takes its generators from `data`, except for K^* and I_K, which
# have none; `is_consistent` must cope with both
@testset "Experimental.gmodule MultGrp" begin
  A = abelian_group(PermGroup, [3, 4])
  MA = Oscar.GrpCoh.MultGrp(A)
  @test is_finitely_generated(MA)
  @test has_gens(MA)
  @test gens(MA) == [MA(x) for x in gens(A)]

  K, a = cyclotomic_field(5)
  M = Oscar.GrpCoh.MultGrp(K)
  @test !is_finitely_generated(M)
  @test !has_gens(M)
  @test_throws AbstractAlgebra.NotImplementedError gens(M)

  G, mG = automorphism_group(PermGroup, K)
  D = gmodule(G, [hom(M, M, mG(g)) for g in gens(G)])
  @test Oscar.GrpCoh.is_consistent(D)

  MI = Oscar.GrpCoh.MultGrp(Hecke.FracIdealSet(maximal_order(K)))
  @test Oscar.GrpCoh.is_consistent(gmodule(G, [hom(MI, MI, mG(g)) for g in gens(G)]))
end

@testset "Experimental.gmodule GModule" begin
  k = quadratic_field(10)[1]
  h = hilbert_class_field(k) 
  M = gmodule(h)
  hash(M)

  c, mc = cohomology_group(M, 0)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 0, Tate = true)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 1)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 2)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  M = gmodule(GF(2), M)
  hash(M)
   c, mc = cohomology_group(M, 0)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 0, Tate = true)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 1)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  c, mc = cohomology_group(M, 2)
  @test order(c) == 2
  @test preimage(mc, mc(c[1])) == c[1]

  X = cyclic_group(4)
  M, _ = sub(X, [X[1]^2])
  C, c = extension_with_abelian_kernel(X, M)
  @test is_isomorphic(extension(FPGroup, c)[1], X)
end

# the `H_one_maps` assertion, which only runs at `:GroupCohomology` level 1;
# `finally` restores the level even if the test throws
@testset "Experimental.gmodule H^1 with assertions" begin
  M = gmodule(hilbert_class_field(quadratic_field(10)[1]))
  l = get_assertion_level(:GroupCohomology)
  set_assertion_level(:GroupCohomology, 1)
  try
    @test order(cohomology_group(M, 1)[1]) == 2
  finally
    set_assertion_level(:GroupCohomology, l)
  end
end

@testset "Experimental.gmodule induced action" begin
  G = symmetric_group(3)
  U, mU = sub(G, [cperm(G, [1, 2])])
  A = abelian_group([0])
  iC, _ = Oscar.GrpCoh.induce(trivial_gmodule(U, A), mU,
                              trivial_gmodule(G, A), hom(A, A, [A[1]]))
  @test all(i -> action(iC, gen(G, i), gens(iC.M)) == map(action(iC)[i], gens(iC.M)),
            1:ngens(G))
  @test is_zero(action(iC, gen(G, 1), zero(iC.M)))
end

@testset "Experimental Schur" begin
  G = alternating_group(4)
  Z = free_abelian_group(1)
  M = trivial_gmodule(G, Z)
  a, b = Oscar.GrpCoh.H_two_maps(M)
  Z2 = torsion_subgroup(cokernel(b)[1])[1]
  @test order(Z2) == 2

  M = trivial_gmodule(G, Z2)
  h, mh = cohomology_group(M, 2)
  @test Set(is_stem_extension(Oscar.GrpExt(mh(x))) for x = h) == Set([0,1]) 
  @test Set(is_stem_extension(extension(mh(x))) for x = h) == Set([0,1])


end
@testset "Experimental LocalH2" begin
  Qx, x = QQ[:x]
  k, a = number_field(x^6+108, cached = false)

  G, mG = automorphism_group(k)
  for g = G
    for h = G
      @test mG(g) * mG(h) == mG(g*h)
    end
  end

  l2 = prime_decomposition(maximal_order(k), 2)
  k2, _ = Hecke.completion(k, l2[1][1], 120)
  z = Hecke.local_fundamental_class_serre(k2, absolute_base_field(k2))
  C, mG, mU = Oscar.GrpCoh.gmodule(k2, absolute_base_field(k2))
  G = domain(mG)

  pe = gen(k2)
  for g = G
    for h = G
      mu = (mG(g) * mG(h))(pe) - mG(g*h)(pe)
      @test mG(g) * mG(h) == mG(g*h)
    end
  end

  q = Oscar.GrpCoh.cohomology_group(C, 2)
  @test order(q[1]) == 6 && is_cyclic(q[1])

  c = Oscar.GrpCoh.CoChain{2,elem_type(C.G),elem_type(C.M)}(C,
     Dict{NTuple{2, elem_type(C.G)}, elem_type(C.M)}(
       ((g), (h)) => preimage(mU, z(mG(g), mG(h))) for g = G for h = G))

  @test Oscar.GrpCoh.istwo_cocycle(c)

  @test order(preimage(q[2], c)) == 6
end

@testset "GlobalFundClass" begin
  k, a = quadratic_field(-101)
  H = hilbert_class_field(k)
  G, _ = galois_group(H, QQ)
  @test describe(G) == "D28"

  r = ray_class_field(49*maximal_order(k), n_quo = 7)
  G, _ = galois_group(r, QQ)
  @test describe(G) == "C7 x D14"

  lp = collect(keys(factor(7*maximal_order(k))))
  s = ray_class_field(lp[1])
  G, _ = galois_group(s, QQ)
  @test describe(G) == "C6 x D42"

  @test degree(normal_closure(s)) == 126
end

@testset "BrauerGroup" begin
  G = transitive_group(24, 201)
  T = character_table(G)
  R = gmodule(T[9])
  S = gmodule(CyclotomicField, R)

  @test schur_index(T[9]) == 2

  B, mB = relative_brauer_group(base_ring(S), character_field(S))
  b = B(S)

  C = grunwald_wang(Dict(2*ZZ => 2), Dict(complex_embeddings(QQ)[1] => 2))
  @test degree(C) == 2
  K, m1, m2 = compositum(base_ring(S), absolute_simple_field(number_field(C))[1])

  SS = Oscar.GModuleFromGap.gmodule_over(m2, gmodule(K, S))

  @test degree(base_ring(SS)) == 2
end

@testset "Various" begin
  @test length(all_extensions(abelian_group(2), cyclic_group(PermGroup, 2))) == 2
  @test length(all_extensions(abelian_group([6, 6]), cyclic_group(6))) == 32

  k, a = cyclotomic_field(5)
  zk = maximal_order(k)

  U, mU = Oscar.GaloisCohomology_Mod.units_mod_ideal(5*zk)
  A, mA = automorphism_group(PermGroup, k)

  C = gmodule(A, mU)
  U, mU = unit_group_fac_elem(zk)
  C = gmodule(A, mU)
  C = C ⊗ C
  @test elementary_divisors(C.M) == ZZRingElem[10, 10, 10, 0]

  C = C ⊕ C

  D, _ = Oscar.GModuleFromGap.ghom(C, C)
  @test dim(D) == 4

  C = gmodule(GF(5), C)
  i = indecomposition(C)
  @test length(i) == 8

  G = dihedral_group(8)
  z = irreducible_modules(G)
  @test dim((z[1] ⊕ z[2]) ⊗ z[3]) == 2

  k, a = quadratic_field(3)
  r, mr = ray_class_group(7*5*maximal_order(k), n_quo = 2)
  z = gmodule(automorphism_group(PermGroup, k)[1], mr)
end

@testset "H^3" begin
  # This is C = pi_2(X_P) for the standard presentation of Q_8
  # We know that H^3(G, C) = Z/|G|Z
  genss = [@perm((1,2,6,3)(4,8,5,7)), @perm((1,4,6,5)(2,7,3,8))];
  G, = sub(symmetric_group(8), genss);
  @test small_group_identification(G) == (8, 4)
  mats = [[0, -1, 0, 0, 0, 0, 1, 0, -1, 1, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 1, 0, 0, 0, 0, -1, 1, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 1, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1, -1, 1, 0, -1, 0, 0, 0, -1, 0, 1, -1, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1]];
  F = free_abelian_group(7);
  M1, M2 = matrix(ZZ, 7, 7, mats[1]), matrix(ZZ, 7, 7, mats[2]);
  C = gmodule(G, [hom(F, F, M1), hom(F, F, M2)]);
  q = cohomology_group(C, 3)[1]
  @test order(q) == 8
  @test is_cyclic(q)
  C = gmodule(GF(5), C)
  i = indecomposition(C)
  @test length(i) == 5

  C, _ = Oscar.GModuleFromGap.ghom(C, C)
  @test dim(C) == 49
end

@testset "_irred_abelian" begin
  G = abelian_group(PcGroup, [3, 3, 5])
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(2))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 1, 2 => 4, 4 => 9))
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(2, 2))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 9, 2 => 18))
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(2, 4))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 45))
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(3))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 1, 4 => 1))
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(3, 2))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 1, 2 => 2))
  reps = Oscar.GModuleFromGap._irred_abelian(G, GF(3, 4))
  @test multiset(map(dim, reps)) == multiset(Dict(1 => 5))
end

@testset "Experimental.gmodule misc" begin
  # code paths that used undefined names
  @test_throws ErrorException irreducible_modules(symmetric_group(3); algo=:foo)

  G = pc_group(symmetric_group(3))
  M = only(filter(m -> dim(m) == 2, Oscar.RepPc.reps(GF(2, 2), G)))
  N = Oscar.GModuleFromGap.descent_to(M, embed(GF(2), GF(2, 2)))
  @test dim(N) == 2
  @test base_ring(N) == GF(2)

  A = abelian_group([2, 2])
  C = gmodule(G, [hom(A, A, [A[2], A[1]]), hom(A, A, [A[2], A[1]+A[2]])])
  q, mq = hom(C, C)
  @test order(q) == 2

  k, _ = quadratic_field(-5)
  r = ray_class_field(3*maximal_order(k), n_quo = 2)
  Gk, _ = automorphism_group(PermGroup, k)
  @test gmodule(Gk, r) isa GModule
end

@testset "Experimental.gmodule FreeRes" begin
  k, a= wildanger_field(3, 13)
  k = normal_closure(k)
  k = k[1]
  I = idele_class_gmodule(k)
  G = group(I.data[1])
  ZG = group_algebra(ZZ, G)
  fr = Oscar.GrpCoh.free_res(ZG; side = :right)
  h = hom(fr, I.data[1])
  @test is_isomorphic(abelian_group([6]), quo(kernel(map(h, 2))[1], image(map(h, 1))[1])[1])
  @test is_isomorphic(abelian_group([1]), quo(kernel(map(h, 1))[1], image(map(h, 0))[1])[1])

  lp = prime_decomposition(maximal_order(k), 13)
  c,  mc = completion(k, lp[1][1])
  #to increase precision
  #from M (minimal to compute cohomology) to N (large enough
  # for Shafarevich and conductor p^3)

  M = gmodule(c, absolute_base_field(c)) #min prec, cheap for H2
  #M[1] : module, M[2] : map for automorphism group, M[3] : map for units
  N = gmodule(c, absolute_base_field(c); conductor = 3) # large enough
  h = FinGenAbGroupHom(N[3]*pseudo_inv(M[3])) # the projection N ->> M
  #constructed N -> c -> M
  zg = Oscar.GrpCoh.free_res(group_algebra(ZZ, group(M[1])); side = :right)
  hN = hom(zg, N[1]) #hom(ZG, N)
  hM = hom(zg, M[1]) #hom(ZG, M)
  hNM = Oscar.GrpCoh.change_module(hN, hM, h) #map between the complexes

  k = kernel(hom(N[1], M[1], h)) # the kernel of N ->> M
  hk = hom(zg, k[1]) # ... and the hom(ZG, k) complex

  hkN = Oscar.GrpCoh.change_module(hk, hN, k[2].module_map) #k->N map
  hM[3] #to make sure complex is long enough
  h2 = quo(kernel(map(hM, 2))[1], image(map(hM, 1))[1]) #H^2(G, M)

  g = [preimage(h2[2], x) for x = gens(h2[1])]
  g = g[findfirst(!iszero, g)] #this is in the kernel
  #so we coerce it into the full module
  #then pull it back to N (where it is not a cycle, but only a chain)
  z1 = preimage(hNM[2], hM[2](g))
  z2 = map(hN, 2)(z1) #the differential to map into C^3(N)
  z2 = preimage(hkN[3], z2) #should actually in C^3(k)
  z2 = preimage(map(hk, 2), z2) #and in the image of C^2(k)
  z2 = hkN[2](z2) #back into C^2(N)
  z = z1 - z2    #this is now a cycle!
  @test iszero(map(hN, 2)(z))
  @test hNM[2](z) == hM[2](g)
end

@testset "Valuations over a ramified local base" begin
  # Normalized valuations need the absolute ramification index in both fast paths.
  Q3 = padic_field(3; precision = 30)
  Q3x, x = polynomial_ring(Q3, "x")
  k, a = eisenstein_extension(x^2 - 3)
  K, b = unramified_extension(k, 2)
  M, mG, mM = gmodule(K, k)
  @test valuation(uniformizer(K)) == 1//2
  @test all(preimage(mM, mM(u)) == u for u = gens(M.M))
  M, mG, mM = gmodule(K, k; conductor = 1)
  @test ngens(M.M) == 2
  @test all(preimage(mM, mM(u)) == u for u = gens(M.M))
end

@testset "Galois group with a ramified ray modulus" begin
  # Compare with the automorphisms of the explicit defining field.
  K, _ = quadratic_field(-39)
  A = ray_class_field(3*maximal_order(K))
  G, _ = galois_group(A, QQ)
  N = number_field(AbsSimpleNumField, A)
  H, _ = automorphism_group(PermGroup, N)
  @test is_isomorphic(G, H)
end

@testset "Precision of the local unit quotient" begin
  # At the prime above 2, the retry must recover the unit at level 79.
  Oscar.randseed!(1)
  K, a = quadratic_field(-17; cached = false)
  P = only(prime_decomposition(maximal_order(K), 2))[1]
  I = idele_class_gmodule(K)
  Kp = first(completion(I, P))
  @test_throws Oscar.LowPrecisionError gmodule(Kp, absolute_base_field(Kp); conductor = 40)

  J = Oscar.GaloisCohomology_Mod.change_precision(I, [(2, 40)])
  _, mLv, _, m = completion(J, P)
  u = 1 + ZZ(2)^39 * (1 + a)
  @test !iszero(preimage(m, mLv(u)))
end

@testset "Dyadic ray class field of absolute degree 16" begin
  # The dyadic quotient must be refined before computing the group extension.
  K, _ = quadratic_field(-6; cached = false)
  I = idele_class_gmodule(K)
  Random.seed!(1)
  I = Oscar.GaloisCohomology_Mod.change_precision(I, [(2, 0)]; extra = -1)
  @test conductor(I)[2] < 6

  P = only(prime_decomposition(maximal_order(K), 2))[1]
  A = ray_class_field(P^6)
  R = codomain(A.quotientmap)
  T = abelian_group([8])
  q = hom(R, T, [zero(T), T[1]])
  B = ray_class_field(A.rayclassgroupmap, A.quotientmap*q)
  @test is_normal(B) && degree(B, QQ) == 16
  G, _ = galois_group(B, QQ; idele_parent = I)
  H, _ = automorphism_group(PermGroup, number_field(AbsSimpleNumField, B))
  @test is_isomorphic(G, H)
end

@testset "Automorphism group of a group as a field" begin
  # The field method must not catch a group argument.
  err = @test_throws MethodError automorphism_group(PermGroup, symmetric_group(4))
  @test err.value.f === automorphism_group
end
