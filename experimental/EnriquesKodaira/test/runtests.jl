using Test
using Oscar.EnriquesKodaira

@testset "EnriquesKodaira" begin
  @testset "enriques_kodaira" begin
    X = quintic_elliptic_scroll()
    L = enriques_kodaira(X)
    @test L.kodaira_dim  == -Inf
  end
end