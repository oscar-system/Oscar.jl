@testset "loading" begin
  @testset "Test Default Finite Field" begin
    a = load(joinpath(@__DIR__, "finite-field-default.mrdi"))
    @test a isa FqFieldElem
  end

  @testset "loading file format paper example" begin
    F = GF(7, 2)
    o = gen(F)
    Fyz, (y, z) = F[:x, :y]
    load(joinpath(@__DIR__,"polynomial-example.mrdi");)
    loaded = load(joinpath(@__DIR__,"polynomial-example.mrdi"); params=Fyz)
    @test loaded == 2*y^3*z^4 + 5*o*y + (o + 3)*z^2 + 1
  end

  @testset "loading Vector{LinearProgram}" begin
    c = cube(3)
    LP0 = linear_program(c, [2,2,-3])
    LP1 = linear_program(c, [2,2,4])
    v = [LP0, LP1]
    loaded = load(joinpath(@__DIR__,"vlp.mrdi"))
    @test length(v) == length(loaded)
    @test feasible_region(loaded[1]) == feasible_region(loaded[2])
    @test feasible_region(loaded[1]) == feasible_region(LP0)
    @test objective_function(loaded[1]) == objective_function(v[1])
    @test objective_function(loaded[2]) == objective_function(v[2])
    @test optimal_value(loaded[1]) == optimal_value(v[1])
    @test optimal_value(loaded[2]) == optimal_value(v[2])
  end
end

@testset "check invalidation" begin
  @test validate(mrdi_schema, Dict("_ns" => Dict("Oscar" => ["https://github.com/oscar-system/Oscar.jl","1.8.0"]),
                                     "_type" => Dict("name" => "Vector", "params" => "Base.Int"),
                                     "data" => [Dict("_type" => "ZZRingElem", "data" => "3")])) !== nothing
end

@testset "saving and loading Gzip'ed filed" begin
  @testset "loading file format paper example (Gzip'ed)" begin
    F = GF(7, 2)
    o = gen(F)
    Fyz, (y, z) = F[:x, :y]
    load(joinpath(@__DIR__,"polynomial-example.mrdi.gz"))
    loaded = load(joinpath(@__DIR__,"polynomial-example.mrdi.gz"); params=Fyz)
    @test loaded == 2*y^3*z^4 + 5*o*y + (o + 3)*z^2 + 1
  end

  @testset "saving and loading Gzip'ed file" begin
    R, x = polynomial_ring(QQ, :x)
    f = x^3 + 2x + 1
    g = x^2 + 3
    mktempdir() do path
      filename = joinpath(path, "poly.mrdi.gz")
      save(filename, [f,g]; compression=:gzip)
      loaded = load(filename)
      @test loaded == [f,g]
      Oscar.reset_global_serializer_state()
      loaded = load(filename; params=R)
      @test loaded == [f,g]
    end
  end
end

# files written by other systems may only use the mrdi namespace
@testset "mrdi namespace only" begin
  str = """
  {
    "_ns": {"mrdi": ["https://www.mardi4nfdi.de/mrdi", "1.0.0"]},
    "_type": {"name": "Polynomial", "params": "a1b2c3d4-0000-4000-8000-000000000001"},
    "data": [[[2, 0], "1//2"], [[0, 1], "-3"]],
    "_refs": {
      "a1b2c3d4-0000-4000-8000-000000000001": {
        "_type": {"name": "PolynomialRing", "params": {"_type": "Rationals"}},
        "data": {"symbols": ["x", "y"]}
      }
    }
  }
  """
  p = load(IOBuffer(str))
  x, y = gens(parent(p))
  @test p == QQ(1, 2) * x^2 - 3 * y
  Oscar.reset_global_serializer_state()
end

# types of unknown namespaces load as dicts, and instances of other systems are ignored
@testset "foreign namespaces and instances" begin
  header = """"_ns": {"mrdi": ["https://www.mardi4nfdi.de/mrdi", "1.0.0"], "Sage": ["https://www.sagemath.org", "10.5"]}"""
  v = load(IOBuffer("""{$header,
    "_type": {"name": "HomogeneousList", "params": {"name": "int", "_ns": "Sage"}}, "data": [1, 2]}"""))
  @test v == [Dict{String, Any}("_type" => Dict{String, Any}("name" => "int", "_ns" => "Sage"), "data" => 1),
              Dict{String, Any}("_type" => Dict{String, Any}("name" => "int", "_ns" => "Sage"), "data" => 2)]

  d = load(IOBuffer("""{$header,
    "_type": {"name": "Matrix", "_ns": "Sage", "params": "a1b2c3d4-0000-4000-8000-000000000002"}, "data": [["1"]],
    "_refs": {"a1b2c3d4-0000-4000-8000-000000000002": {"_type": "Rationals"}}}"""))
  @test d isa Dict{String, Any}
  @test d["data"] == [["1"]]
  @test haskey(d["_refs"], "a1b2c3d4-0000-4000-8000-000000000002")

  a = load(IOBuffer("""{$header,
    "_type": {"name": "FiniteFieldElement", "params": {"_type": {"name": "FiniteField", "_instance": {"Sage": "FiniteField_prime_modn"}}, "data": 7}},
    "data": 3}"""))
  @test a == GF(7)(3)
  b = load(IOBuffer("""{$header,
    "_type": {"name": "FiniteField", "_instance": {"Oscar": "fpField", "Sage": "FiniteField_prime_modn"}}, "data": 7}"""))
  @test b isa fpField
  c = load(IOBuffer("""{$header, "_type": {"name": "FiniteField", "_instance": "FldFin"}, "data": 7}"""))
  @test c isa FqField

  @test_logs (:warn, r"neither the Oscar nor the mrdi namespace") load(IOBuffer(
    """{"_ns": {"Sage": ["https://www.sagemath.org", "10.5"]}, "_type": "int", "data": 5}"""))
  Oscar.reset_global_serializer_state()
end

@testset "pretty printing" begin
  mktempdir() do path
    filename = joinpath(path, "pretty.mrdi")
    save(filename, [[1, 2], [3, 4], [5, 6]]; pretty_print=true)
    str = read(filename, String)
    version_info = Oscar.Serialization.get_oscar_serialization_version()[:Oscar][2]
    cmp_str = """
{
  "_ns":{
    "Oscar":[
      "https://github.com/oscar-system/Oscar.jl",
      "$version_info"
    ],
    "mrdi":[
      "https://www.mardi4nfdi.de/mrdi",
      "1.0.0"
    ]
  },
  "_type":{
    "name":"HomogeneousList",
    "params":{
      "name":"HomogeneousList",
      "params":{
        "name":"Base.Int",
        "_ns":"Oscar"
      }
    }
  },
  "data":[
    [
      1,
      2
    ],
    [
      3,
      4
    ],
    [
      5,
      6
    ]
  ]
}"""
    @test str == cmp_str
  end

  @testset "MultiFileRefSerializer" begin
    mktempdir() do path
      Qx, x = QQ[:x]
      F, a = number_field(x^2 + 1)
      R, (y, z) = F[:y, :z]
      p = a * y - z

      test_save_load_roundtrip(path, p; serializer=Oscar.Serialization.MultiFileRefSerializer(), params=R) do loaded
        @test loaded == p
      end

      prefix_path = joinpath(path, "original")
      files = readdir(path)
      @test "original.mrdi" in files
      @test count(f -> startswith(f, "original_") && endswith(f, ".mrdi"), files) == 3

      # compression: main and ref files should be gzip compressed
      save(prefix_path, p; serializer=Oscar.Serialization.MultiFileRefSerializer(), compression=:gzip)
      gz_files = filter(f -> startswith(f, "original") && (endswith(f, ".mrdi") || endswith(f, ".mrdi.gz")), readdir(path))
      @test "original.mrdi.gz" in gz_files
      Oscar.Serialization.reset_global_serializer_state()
      loaded = load(prefix_path; serializer=Oscar.Serialization.MultiFileRefSerializer(), params=R)
      @test loaded == p
    end
  end
end
