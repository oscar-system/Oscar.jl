# Test that the credited algorithms record their hits in @collect_credits.
@testset "Credits" begin
  @test isempty(@collect_credits 1 + 1)

  F3 = GF(3)
  N1 = matrix(F3, 3, 3, [0, 1, 0, 2, 0, 0, 0, 0, 2])
  N2 = matrix(F3, 3, 3, [2, 0, 0, 0, 2, 0, 0, 0, 2])
  RG = invariant_ring(N1, N2)
  cred = @collect_credits primary_invariants(RG)
  @test only(keys(cred)) == Oscar.OscarCredits[:Kem99]
  @test Oscar.OscarCredits[:Kem99].doi == "10.1006/jsco.1998.0247"
  @test Oscar.OscarCredits[:Kem99].name == "Kemper: An algorithm to calculate optimal homogeneous systems of parameters"
  @test isempty(@collect_credits primary_invariants(RG))   # cached

  cred = @collect_credits begin
    collect(partitions(7, 3))
    collect(partitions(100, 7, [1, 2, 5, 10, 20, 50], [2, 2, 2, 2, 2, 2]))
  end
  @test only(keys(cred)) == Oscar.OscarCredits[:RJ76]
  @test length(cred[Oscar.OscarCredits[:RJ76]]) == 2

  # every `@credit OscarCredits[...]` in src/ and experimental/ uses a key that has a DOI
  used = Symbol[]
  for dir in ("src", "experimental"), (root, _, files) in walkdir(joinpath(pkgdir(Oscar), dir)), f in files
    endswith(f, ".jl") || continue
    for m in eachmatch(r"@credit\s+OscarCredits\[(?::(\w+)|Symbol\(\"([^\"]+)\"\))\]", read(joinpath(root, f), String))
      push!(used, Symbol(something(m[1], m[2])))
    end
  end
  @test !isempty(used)
  @test issubset(used, keys(Oscar.OscarCredits))
end
