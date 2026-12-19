using HomotopyContinuation

@testset "Extensions" begin
  @testset "HomotopyContinuation" begin
    Qxy, (x, y) = QQ[:x, :y]
    I = ideal([x^2 - x * y + y^3, y^2 - x - 4//5])
    # commented out until we have a correct dim_numerical
    #@test iszero(dim_numerical(I))
    result = Oscar.solve_numerical(I)
    @test [r.multiplicity for r in result.path_results] == [1, 1, 1, 1]

    J = ideal([x^2 - x * y + y^3])
    ws = witness_set(J)
    @test length(ws.R) == 3
  end

  @testset "HomotopyContinuation over QQBar" begin
    K = algebraic_closure(QQ)
    i = sqrt(K(-1))
    Kxy, (x, y) = K[:x, :y]
    result = Oscar.solve_numerical(ideal([x^2 + 1, y - i * x]))
    sols = HomotopyContinuation.solutions(result)
    @test length(sols) == 2
    @test all(s -> isapprox(s[2], im * s[1]; atol=1e-8), sols)

    # rational coefficients over QQBar behave as over QQ
    Qxy, (u, v) = QQ[:x, :y]
    I = ideal([u^2 - u * v + v^3, v^2 - u - 4//5])
    IK = ideal([x^2 - x * y + y^3, y^2 - x - 4//5])
    @test HomotopyContinuation.nsolutions(Oscar.solve_numerical(IK)) ==
          HomotopyContinuation.nsolutions(Oscar.solve_numerical(I))
  end

  @testset "Parametric systems" begin
    @var u v x y
    A, (a, b) = polynomial_ring(QQ, [:u, :v])
    R, (s, t) = polynomial_ring(A, [:x, :y])
    @test System(ideal([s^2 - a, t - b])) == System([x^2 - u, y - v]; variables=[x, y], parameters=[u, v])

    K, (a, b) = rational_function_field(QQ, [:u, :v])
    R, (s, t) = polynomial_ring(K, [:x, :y])
    F = System(ideal([s - inv(a - b), t - b]))
    @test F == System([x - 1/(u - v), y - v]; variables=[x, y], parameters=[u, v])

    result = HomotopyContinuation.solve(F; target_parameters=[1.25, 1.0], show_progress=false)
    @test HomotopyContinuation.solutions(result) ≈ [[4.0, 1.0]]

    # Overlapping variables and parameters
    K, (u, _) = rational_function_field(QQ, [:u, :v])
    R, (x,) = polynomial_ring(K, [:u])
    I = ideal([x - u])
    @test_throws ArgumentError System(I; parameters=[HomotopyContinuation.Variable(:v)])
  end

  # here for future test
  # @testset "" begin
  #   R, a = polynomial_ring(QQ, :a => (1:2, 1:2))
  #   I = ideal(vec(a[:,1]*transpose(a[:,2])-Array(R[1//2 1; 0 1//2])))
  #   Oscar.dim(I)
  #   dim_numerical(I)
  # end
end
