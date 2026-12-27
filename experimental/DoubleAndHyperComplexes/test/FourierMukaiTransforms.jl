@testset "Direct images along toric morphisms and Fourier-Mukai transformations" begin
  # This test file stems from the article 
  #
  #     "Computing A-resultants via direct images" 
  #
  # by Friedemann Groh and Matthias Zach (arXiv:2602.14657v2), where it 
  # illustrates Example 3.7. 

  # Create the toric variety from entry number 901 from the Kreuzer-Skarke list (hep-th/9805190)
  C = [1 0 0 0 -2 -2; 0 1 -1 1 -1 1; 0 0 0 2 -2 0]
  X = normal_toric_variety(convex_hull(transpose(C)))

  # Create the birational model of a Calabi-Yau hypersurface
  alpha = -divisor_class(canonical_bundle(X))
  S = cox_ring(X)
  g = sum(rand(1:10)*prod(x^e for (x, e) in zip(gens(S), m);) for m in Oscar.all_exponents(S, alpha))

  # Koszul resolution for the structure sheaf
  K = Oscar.HomogKoszulComplex(S, [g])

  # Create a context object for the following computations
  ctx = Oscar.local_cohomology_context_object(X);

  # Compute the cohomology of the structure sheaf 
  dir = Oscar.DirectImageComplex(ctx, K);
  @test [ngens(dir[i]) for i in 0:-1:-3] == [1, 0, 1, 0]

  # Compute the Fourier-Mukai transform along the diagonal
  fmt = Oscar.fourier_mukai_transform(X, K);

  # The output is representing the same complex of sheaves, but 
  # using other building blocks which have little cohomology. 
  # We compare:
  sheaf_cohomology(toric_line_bundle(toric_divisor_class(X, alpha)); algorithm=:local)

  # Now the cohomology of the building blocks of `fmt`
  for i in 0:2
    for beta in unique(degrees_of_generators(fmt[i]))
      coh = Oscar.cohomology_model(ctx, -beta)
      # print the degree and the Betti numbers for this toric divisor class
      betti_numbers = [ngens(coh[-i]) for i in 0:3]
      if is_zero(beta)
        @test betti_numbers == [1, 0, 0, 0]
      else
        @test is_zero(betti_numbers)
      end
    end
  end

  # We verify that the cohomologies are the same. 
  dir_fmt = Oscar.DirectImageComplex(ctx, fmt);
  @test [ngens(dir_fmt[i]) for i in 0:-1:-3] == [1, 0, 1, 0]


  # We compute the direct image of the structure sheaf along the 
  # toric Frobenius for different powers

  function toric_frobenius(X::NormalToricVariety, n::Int)
    L = lattice_of_one_parameter_subgroups(X)
    id = identity_map(L)
    f = toric_morphism(X, n*id, X)
    return f
  end

  # Prepare a graded module representing the structure sheaf
  S = cox_ring(X)
  G = grading_group(S)
  S1 = graded_free_module(S, [zero(G)])

  # Computations for exponent 2
  frob2 = toric_frobenius(X, 2)
  frob2_OX = Oscar.direct_image(frob2, S1); # suppress printing to postpone computations
  [unique(degrees_of_generators(frob2_OX[i])) for i in 2:-1:-1]

  # On a smooth variety this is a method to get elements in the Bondal-Thomsen 
  # collection. Let us check the cohomology of the toric divisors which appear
  for i in 2:-1:-1
    for beta in unique(degrees_of_generators(frob2_OX[i]))
      coh = Oscar.cohomology_model(ctx, -beta)
      # print the degree and the Betti numbers for this toric divisor class
      betti_numbers = [ngens(coh[-i]) for i in 0:3]
      if is_zero(beta)
        @test betti_numbers == [1, 0, 0, 0]
      else
        @test is_zero(betti_numbers)
      end
    end
  end
end

