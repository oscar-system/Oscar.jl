@testset "weyman complexes" begin
  IP = projective_space(NormalToricVariety, 3)
  S = cox_ring(IP)
  R, (t,) = polynomial_ring(QQ, [:t])
  SR, to_SR = change_base_ring(R, S)
  K = Oscar.HomogKoszulComplex(SR, [t*x^4 for x in gens(SR)])
  inner_ctx = Oscar.EMSToricCtx(IP);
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
  @test [ngens(sdir1[k]) for k in 3:-1:-2] == [0, 0, 455, 661, 210, 4]
end

