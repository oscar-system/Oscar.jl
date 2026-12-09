@testset "Serialization.Containers" begin
  mktempdir() do path
    @testset "Empty Containers" begin
      v = Int[]
      test_save_load_roundtrip(path, v) do loaded
        v == loaded
      end

      t = Tuple{Vector{Int}, Vector{Int}}([v, [0]])
      test_save_load_roundtrip(path, t) do loaded
        @test t == loaded
      end

      et = Tuple{}([])
      test_save_load_roundtrip(path, et) do loaded
        @test et == loaded
      end

      nt = (a = v, b = t)
      test_save_load_roundtrip(path, nt) do loaded
        @test nt == loaded
      end
    end

    @testset "ids in containers" begin
      R, x = QQ[:x]
      test_save_load_roundtrip(path, (x^2, x + 1, R)) do loaded
        @test loaded[3] == R
        @test parent(loaded[1]) == parent(loaded[2]) == loaded[3]
      end
    end

    @testset "Vector{LinearProgram}" begin
      c = cube(3)
      LP0 = linear_program(c, [2,2,-3])
      LP1 = linear_program(c, [2,2,4])
      v = LinearProgram{QQFieldElem}[LP0, LP1]
      test_save_load_roundtrip(path, v) do loaded
        @test length(v) == length(loaded)
        @test feasible_region(loaded[1]) == feasible_region(loaded[2])
        @test feasible_region(loaded[1]) == feasible_region(LP0)
        @test objective_function(loaded[1]) == objective_function(v[1])
        @test objective_function(loaded[2]) == objective_function(v[2])
        @test optimal_value(loaded[1]) == optimal_value(v[1])
        @test optimal_value(loaded[2]) == optimal_value(v[2])
      end
    end

    @testset "Vector{FpFieldElem}" begin
      F = FpField(ZZRingElem(77777732222322222232222222223))
      one = F(1)
      minusone = F(-1)
      v = [one, minusone]
      test_save_load_roundtrip(path, v) do loaded
        @test v == loaded
      end
      test_save_load_roundtrip(path, v; params=F) do loaded
        @test v == loaded
      end

      # tests loading into other types
      filename = joinpath(path, "original.json")
      save(filename, v;)
      loaded = load(filename; params=GF(ZZRingElem(77777732222322222232222222223)),
                    type=Vector{FqFieldElem})
      @test loaded isa Vector{FqFieldElem}
    end

    @testset "Vector{fpFieldElem}" begin
      F = fpField(UInt(7))
      one = F(1)
      minusone = F(-1)
      v = [one, minusone]
      test_save_load_roundtrip(path, v) do loaded
        @test v == loaded
      end
      test_save_load_roundtrip(path, v; params=F) do loaded
        @test v == loaded
      end
      # tests loading into other types
      filename = joinpath(path, "original.json")
      save(filename, v;)
      loaded = load(filename; params=GF(ZZRingElem(77777732222322222232222222223)),
                    type=Vector{FqFieldElem})
      @test loaded isa Vector{FqFieldElem}
    end

    @testset "Tuple" begin
      c = cube(3)
      LP0 = linear_program(c, [2,2,-3])
      v = (c, LP0)
      test_save_load_roundtrip(path, v) do loaded
        @test length(v) == length(loaded)
        @test loaded[1] isa Polyhedron
        @test loaded[2] isa LinearProgram
        @test loaded isa Tuple
      end
    end

    @testset "Testing (de)serialization of Vector{$(T)}" for T in
      (
        UInt, UInt128, UInt16, UInt32, UInt64, UInt8,
        Int, Int128, Int16, Int32, Int64, Int8,
        Float16, Float32, Float64
      )
      original = [T(1), T(2)]
      test_save_load_roundtrip(path, original) do loaded
        @test loaded isa Vector{T}
        @test original == loaded
      end
    end

    @testset "Testing (de)serialization of nested Vectors with empty entries" begin
      original = [[[[3],Int[]]]]
      test_save_load_roundtrip(path, original) do loaded
        @test original[1][1][1][1] == 3
        @test isempty(original[1][1][2])
      end

    end

    @testset "Testing (de)serialization of Matrix{$(T)}" for T in
      (
        UInt, UInt128, UInt16, UInt32, UInt64, UInt8,
        Int, Int128, Int16, Int32, Int64, Int8,
        Float16, Float32, Float64
      )
      original = [T(1) T(2); T(3) T(4)]
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "Testing (de)serialization of Multidimensional Arrays" begin
      original = [1; 2;; 3; 4;; 5; 6;;;
                  7; 8;; 9; 10;; 11; 12]
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
      F, a = quadratic_field(5)
      Fxy, (x, y) = F[:x, :y]
      original = Array{MPolyRingElem, 4}(
        reshape(reduce(hcat, [x .* Fxy.(original), a .* Fxy.(original)]), 2, 3, 2, 2)
      )
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "(de)serialization NamedTuple{$(S), $(T)}" for (S, T) in
      (
        (UInt, UInt128), (UInt16, UInt32), (UInt64, UInt8),
        (Int, Int128), (Int16, Int32), (Int64, Int8),
        (Float16, Float32)
      )
      original = (first = S(30), second = T(3.0))
      test_save_load_roundtrip(path, original) do loaded
        @test loaded isa NamedTuple{(:first, :second), Tuple{S, T}}
        @test original == loaded
      end
    end

    @testset "(de)serialization Dict{$S, Any}" for (S, keys) in
      (
        (String, ["a", "b"]), (Int, [1, 2]), (Symbol, [:a, :b])
      )
      Qx, x = QQ[:x]
      p = x^2 + 1
      original = Dict{S, Any}(keys[1] => cube(2), keys[2] => p)
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "(de)serialization of keyed entries in NamedTuple and Dict{Symbol, Any}" begin
      # a key called name, singleton values, and independence of JSON key order
      for original in (Dict{Symbol, Any}(:name => 1, :x => "a"),
                       Dict{Symbol, Any}(:a => ZZ, :b => 1),
                       (zeta = 1, alpha = "x", mu = QQ(1//2), beta = ZZ(5), nu = ZZ))
        test_save_load_roundtrip(path, original) do loaded
          @test original == loaded
        end
        filename = joinpath(path, "keyed_entries.mrdi")
        save(filename, original)
        d = JSON.parsefile(filename; dicttype=Dict{String, Any})
        write(filename, JSON.json(d))
        @test load(filename) == original
      end
    end

    @testset "(de)serialization Dict{Vector, T}" for V in (
      1, [matrix(ZZ, [1 2; 3 4]), matrix(ZZ, [6 5; 3 4])]
      )
      original = Dict([1, 2] => V)
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "(de)serialization Dict{Symbol, T}" begin
      Qx, x = QQ[:x]
      for (T, values) in ((Int, [1, 2]), (QQPolyRingElem, [x^2, x - 1]))
        original = Dict{Symbol, T}(:a => values[1], :b => values[2])
        test_save_load_roundtrip(path, original) do loaded
          @test original == loaded
        end
      end

      original = Dict{Symbol, Int}()
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end
    @testset "(de)serialization Dict{Tuple, T}" begin
      # Dict with non-string keys is stored as an array of pairs
      original = Dict((1, 2) => 3)
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "nested Vector keeps concrete element type" begin
      # loaded element type comes from the entries, not the abstract file type
      R, (x, y) = polynomial_ring(QQ, [:x, :y])
      original = [[x, y], [x*y]]
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "Vector with null entries" begin
      # entries are stored as JSON null and load as nothing
      original = [nothing, nothing]
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end
    end

    @testset "load Dict{Tuple, T} without params" begin
      # a round trip carries key and value params, so this method is only reached directly
      io = IOBuffer()
      save(io, Dict((1, 2) => 3))
      d = JSON.lazy(String(take!(io)))
      s = Oscar.Serialization.DeserializerState(Oscar.Serialization.JSONSerializer(), d[:data], nothing,
                                                Dict{Oscar.Serialization.UUID, JSON.LazyValues}(), false)
      @test Oscar.Serialization.load_object(s, Oscar.Serialization.TypeAndParams(Dict{Tuple{Int, Int}, Int}, nothing)) == Dict((1, 2) => 3)
    end

    @testset "load_array_node skips null entries" begin
      # the callback must not run on a null entry
      s = Oscar.Serialization.DeserializerState(Oscar.Serialization.JSONSerializer(),
                                                JSON.lazy("[null]"), nothing,
                                                Dict{Oscar.Serialization.UUID, JSON.LazyValues}(), false)
      @test Oscar.Serialization.load_array_node(_ -> Oscar.Serialization.load_ref(s), s) == [nothing]
    end

    @testset "Testing (de)serialization of Set" begin
      original = Set{Set{Int}}([Set{Int}([1, 2])])
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end

      Qx, x = QQ[:x]
      p = x^2 + 1
      q = x
      original = Set{PolyRingElem}([p, q])
      test_save_load_roundtrip(path, original) do loaded
        @test original == loaded
      end

      test_save_load_roundtrip(path, original; params=Qx) do loaded
        @test original == loaded
      end
    end
  end
end
