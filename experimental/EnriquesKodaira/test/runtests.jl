using Test
using Oscar.IntersectionTheory

  @testset "enriques_kodaira" begin

  X = quintic_elliptic_scroll()
    L = enriques_kodaira(X)
    @test L.kodaira_dim  == -Inf
  end
end