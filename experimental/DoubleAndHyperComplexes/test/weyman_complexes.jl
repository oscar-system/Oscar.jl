@testset "weyman complexes" begin
  IP = projective_space(NormalToricVariety, 2)
  S = cox_ring(IP)
  R, (t,) = polynomial_ring(QQ, [:t])
  SR, to_SR = change_base_ring(R, S)
  K = Oscar.HomogKoszulComplex(SR, [t*x^3 for x in gens(SR)])
  for inner_ctx in [Oscar.EMSToricCtx(IP), Oscar.ToricCtx(IP)]
    outer_ctx = Oscar.ToricCtxWithParams(inner_ctx, to_SR);
    dir = Oscar.DirectImageComplex(outer_ctx, K);
    # Test the one connecting homomorphism
    @test !is_zero(matrix(map(dir, 1))[:, 1])

    # For t == 1 we get the zero object in the derived category
    sp1 = hom(R, QQ, [one(QQ)])
    dir1, _ = change_base_ring(sp1, dir)
    sdir1 = simplify(dir1)
    @test all(is_zero, [ngens(sdir1[k]) for k in 3:-1:-2])

    # For t == 0 everything is degenerate with zero maps
    sp0 = hom(R, QQ, [zero(QQ)])
    dir0, _ = change_base_ring(sp0, dir)
    sdir0 = simplify(dir0)
    @test [ngens(sdir0[k]) for k in 3:-1:-2] == [0, 0, 28, 31, 3, 0]
  end
end

@testset "Structure sheaf of a curve in a toric 4-fold" begin
  # This example was provided by Mike Stillman and Elijah Sheridan
  # Create a toric 4-fold from the Kreuzer-Skarke list 
  all_rays = [
              [-1, -1, 0, 0], 
              [-1, -1, 0, 1], 
              [-1, -1, 2, 0], 
              [-1, 0, 0, 0], 
              [1, -1, -1, 1], 
              [1, 2, -1, -1], 
              [-1, -1, 1, 0]]
  max_cones = [[0, 1, 3, 4], [0, 1, 3, 6], [0, 1, 4, 6], [0, 3, 4, 5], [0, 3, 5, 6], [0, 4, 5, 6], [1, 2, 3, 5], [1, 2, 3, 6], [1, 2, 4, 5], [1, 2, 4, 6], [1, 3, 4, 5], [2, 3, 5, 6], [2, 4, 5, 6]]
  # numeration was ported from M2, hence we need an offset
  max_cones2 = [a.+=1 for a in max_cones]
  inc_mat = incidence_matrix(max_cones2)
  X = normal_toric_variety(inc_mat, all_rays; non_redundant=true)

  # Create four polynomials cutting out a bunch of points as a plausibility check.
  S = cox_ring(X)
  G = grading_group(S)
  f1 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, 2*G[2]))
  f2 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, 2*degree(S[5])))
  f3 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, degree(S[1])))
  f4 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, 2*degree(S[4])))

  # Create the associated Koszul complex
  K = Oscar.HomogKoszulComplex(S, [f1, f2, f3, f4])

  # the following three lines will not work in the main Oscar branch, yet! 
  for ctx in [Oscar.EMSToricCtx(X)] #, Oscar.ToricCtxWithParams(Oscar.ToricCtx(X), hom(S, S, identity_map(QQ), gens(S)))]
    dir_im = Oscar.DirectImageComplex(ctx, K);
    # prune the direct image complex
    dir_simp = simplify(dir_im);
    # get a list of generators in the respective degrees; 
    # unfortunately H^i is in degree -i.
    @test [ngens(dir_simp[i]) for i in 2:-1:-2] == [0, 0, 8, 0, 0] 


    # another example
    f1 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, degree(S[1])))

    f2 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, degree(prod(gens(S)))))

    tdc = toric_divisor_class(X, [-2, 1, 2])

    f3 = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, divisor_class(tdc)))

    K = Oscar.HomogKoszulComplex(S, [f1, f2, f3]);

    # Do the direct image. 
    dir_im = Oscar.DirectImageComplex(ctx, K);
    dir_simp = simplify(dir_im)

    # The direct image of the structure sheaf of the curve.
    @test [ngens(dir_simp[i]) for i in 2:-1:-2] == [0, 0, 1, 3, 0]
  end
end
