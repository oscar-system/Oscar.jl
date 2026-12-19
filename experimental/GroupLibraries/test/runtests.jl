# For each library, the groups, identifiers and number of groups of a
# selection must agree with each other and with the classic `all_*` function.
function _test_group_library_selection(L, classic, filters)
  S = find(L, filters...)
  ids = collect(keys(S))
  groups = collect(S)

  @test groups isa Vector{eltype(S)}
  @test length(S) == length(ids) == length(groups)
  @test issorted(ids)
  @test [identify(L, G) for G in groups] == ids
  @test [identify(L, G) for G in S] == ids
  @test sort!([identify(L, G) for G in classic(filters...)]) == ids
  @test all(id -> identify(L, L[id]) == id, ids)

  ps = collect(pairs(S))
  @test first.(ps) == ids
  @test all(p -> identify(L, p[2]) == p[1], ps)

  @test isempty(S) == isempty(ids)
  if isempty(ids)
    @test_throws ArgumentError first(S)
  else
    @test identify(L, first(S)) == first(ids)
  end
end

@testset "Group library interface" begin
  @testset "small groups" begin
    L = small_groups_library()
    @testset for filters in [
      (8,),
      (order => 16, !is_abelian),
      (16, exponent => [2, 4]),
      (16, exponent => 5),
      (order => [6, 8, 12], is_abelian),
      (60, is_simple),
      (1:30, number_of_conjugacy_classes => 5),
    ]
      _test_group_library_selection(L, all_small_groups, filters)
    end

    @test describe(L[8, 3]) == "D8"
    @test describe(L[(8, 3)]) == "D8"
    @test identify(L, symmetric_group(4)) == (24, 12)
    @test length(find(L, [8, 16], order => 16:32)) == 14
    @test isempty(find(L, -3:0))

    # counted from the library's tables, there are too many groups to list
    @test length(find(L, order => 512, !is_abelian)) == 10494183
    @test length(find(L, order => 512, is_abelian)) == 30
    @test identify(L, first(find(L, order => 512, !is_abelian))) == (512, 2)
    @test [identify(L, G) for G in Iterators.take(find(L, 512), 3)] ==
      [(512, 1), (512, 2), (512, 3)]

    # the number of groups of order 1024 is known, the groups are not
    @test has_number_of_groups(L, 1024)
    @test !has_groups(L, 1024)
    S = find(L, 1024)
    @test length(S) == 49487367289
    @test_throws ArgumentError first(S)
    @test_throws ArgumentError collect(S)
    @test_throws ArgumentError length(find(L, 1024, is_abelian))

    P = small_groups_library(PermGroup)
    @test P[8, 3] isa PermGroup
    @test collect(find(P, 6)) isa Vector{PermGroup}
    @test first(find(P, 6, !is_abelian)) isa PermGroup

    @test_throws ArgumentError find(L)
    @test_throws ArgumentError find(L, is_abelian)
    @test_throws ArgumentError collect(find(L, 8, gens))
    @test_throws ArgumentError find(L, 8, 5)
    @test_throws ArgumentError L[1, 2]
  end

  @testset "transitive groups" begin
    L = transitive_groups_library()
    @testset for filters in [
      (4,),
      (1,),
      (1, !is_abelian),
      (degree => 1:5, is_abelian),
      (degree => 6, order => 1:12),
      (6, is_primitive),
      (number_of_moved_points => 3:2:9, is_cyclic),
      (8, transitivity => 2),
    ]
      _test_group_library_selection(L, all_transitive_groups, filters)
    end

    @test L[5, 4] == alternating_group(5)
    @test identify(L, symmetric_group(1)) == (1, 1)
    @test length(find(L, 30)) == 5712
    @test collect(keys(find(L, degree => 1:2, is_abelian))) == [(1, 1), (2, 1)]

    @test !has_groups(L, 64)
    S = find(L, 64, is_abelian)
    @test_throws ArgumentError first(S)
    @test_throws ArgumentError length(S)
    @test_throws ArgumentError find(L, is_abelian)
  end

  @testset "primitive groups" begin
    L = primitive_groups_library()
    @testset for filters in [
      (5,),
      (1,),
      (3:2:9, is_abelian),
      (degree => 10, !is_solvable, order => 1:1000),
      (8, transitivity => 3),
      (degree => 2:12, is_cyclic),
    ]
      _test_group_library_selection(L, all_primitive_groups, filters)
    end

    @test order(L[10, 1]) == 60
    @test identify(L, symmetric_group(4)) == (4, 2)
    @test length(find(L, 50)) == 9
  end

  @testset "perfect groups" begin
    L = perfect_groups_library()
    @testset for filters in [
      (order => 1:200,),
      (1:200, !is_simple),
      (1:400, number_of_conjugacy_classes => 5:8),
      (order => 1:5:200, order => 25:60),
      (7200,),
      (17,),
    ]
      _test_group_library_selection(L, all_perfect_groups, filters)
    end

    @test L[120, 1] isa PermGroup
    F = perfect_groups_library(FPGroup)
    @test F[120, 1] isa FPGroup
    @test collect(find(F, 60:120)) isa Vector{FPGroup}
    @test_throws MethodError perfect_groups_library(PcGroup)
    @test_throws ArgumentError find(L, 60, 5)
  end

  @testset "groups with given class number" begin
    L = groups_with_class_number_library()
    @testset for filters in [
      (4,),
      (6, order => 1:20),
      (8, is_abelian),
      (1:3, !is_abelian),
      (number_of_conjugacy_classes => 5, is_simple),
    ]
      _test_group_library_selection(L, all_groups_with_class_number, filters)
    end

    @test number_of_conjugacy_classes(L[5, 6]) == 5
    @test length(find(L, 14)) == number_of_groups_with_class_number(14)
    P = groups_with_class_number_library(PermGroup)
    @test collect(find(P, 3)) isa Vector{PermGroup}
    @test first(find(P, 3, !is_abelian)) isa PermGroup
  end

  # Keyword arguments, `in`, `==` and conditions that are functions select
  # the same groups as pairs, lists and checking each group.
  @testset "forms of filters" begin
    L = small_groups_library()
    ids(S) = collect(keys(S))
    @test ids(find(L; order=16, is_abelian=false)) == ids(find(L, 16, !is_abelian))
    @test ids(find(L, :order => 16, :is_abelian => false)) == ids(find(L, 16, !is_abelian))
    @test ids(find(L; order=16, is_abelian)) == ids(find(L, 16, is_abelian))
    @test ids(find(L; order=in(1:10), exponent=(==)(2))) == ids(find(L, 1:10, exponent => 2))
    @test ids(find(L, order => <=(10), order => isodd)) == ids(find(L, [1, 3, 5, 7, 9]))
    @test string(find(L, 16, exponent => >(4), !is_abelian)) ==
      "Selection of small groups: order => 16, !is_abelian, exponent => >(4)"

    S = find(L, 16, exponent => >(4))
    @test ids(S) == [id for id in ids(find(L, 16)) if exponent(L[id]) > 4]
    @test length(S) == count(L, 16, exponent => >(4)) == 6
    @test count(L, [8, 16]) == count(L, 8) + count(L, 16)

    T = transitive_groups_library()
    p(G) = is_cyclic(center(G)[1])
    @test ids(find(T, 4, p)) == [id for id in ids(find(T, 4)) if p(T[id])]
    @test ids(find(T, 4, !p)) == [(4, 2)]
    P = perfect_groups_library()
    @test ids(find(P; order=1:200, is_simple=false)) == [(1, 1), (120, 1)]

    @test_throws ArgumentError find(L; order=isodd)
    @test_throws ArgumentError find(L, 16; no_such_filter=1)
    @test_throws ArgumentError find(L, 16, exponent => "4")
    @test_throws ArgumentError find(L, 16, order)
  end

  # The identifiers and the number of groups of a selection must agree with
  # `all_atlas_group_infos` and `number_of_atlas_groups`.
  @testset "Atlas groups" begin
    L = atlas_groups_library()
    P = atlas_groups_library(PermGroup)
    M = atlas_groups_library(MatGroup)
    @testset for (name, filters) in [
      ("A5", ()),
      ("A5", (degree => [5, 6],)),
      ("A5", (dim => [2, 3], characteristic => 2)),
      ("A5", (character => character_table("A5", 2)[2],)),
      ("A5", (is_primitive, transitivity => 2:3)),
      ("A5", (rank_action => 2, !is_transitive)),
      ("2.A5", (!is_primitive,)),
      ("M11xA6.2^2", (!is_transitive,)),
    ]
      S = find(L, name, filters...)
      infos = all_atlas_group_infos(name, filters...)
      @test collect(keys(S)) == infos
      @test length(S) == length(infos)
      @test isempty(S) == isempty(infos)
      perms = filter(x -> haskey(x, :degree), infos)
      @test collect(keys(find(P, name, filters...))) == perms
      @test collect(keys(find(M, name, filters...))) == setdiff(infos, perms)
    end

    @testset for name in ["A5", "2.A5", "B", "M"]
      @test length(find(L, name)) == number_of_atlas_groups(name)
      @test length(find(P, name)) == number_of_atlas_groups(PermGroup, name)
      @test length(find(M, name)) == number_of_atlas_groups(MatGroup, name)
      @test has_number_of_groups(L, name)
      @test has_groups(P, name) == !isempty(find(P, name))
    end
    @test length(collect(keys(find(P, "2.A5")))) ==
      number_of_atlas_groups(PermGroup, "2.A5")

    S = find(L, "A5", degree => 5)
    G = first(S)
    @test G isa PermGroup
    @test (degree(G), order(G)) == (5, 60)
    @test collect(S) == [G]
    @test L[only(keys(S))] == G
    @test eltype(S) == Union{PermGroup,MatGroup}

    groups = collect(find(P, "A5"))
    @test groups isa Vector{PermGroup}
    @test degree.(groups) == [5, 6, 10]

    ps = collect(pairs(find(P, "A5")))
    @test first.(ps) == collect(keys(find(P, "A5")))
    @test last.(ps) == groups
    @test all(p -> degree(p[2]) == p[1][:degree], ps)

    info = only(keys(find(L, "A5", dim => 4, characteristic => 3)))
    @test M[info] isa MatGroup
    @test_throws ArgumentError P[info]
    R = GF(2, 2)
    @test base_ring(first(find(M, "A5", base_ring => R))) == R

    # names are made canonical and sorted
    @test length(find(L, ["L2(4)", "A5"])) == number_of_atlas_groups("A5")
    @test collect(keys(find(L, ["M11", "A5"], degree => 1:11))) == vcat(
      all_atlas_group_infos("A5", degree => 1:11),
      all_atlas_group_infos("M11", degree => 1:11),
    )
    @test length(find(L, :name => ["A5", "M11"], :name => "A5", degree => 5)) == 1

    @test has_groups(L, "B") && has_groups(M, "B") && !has_groups(P, "B")
    @test !has_groups(L, "M")
    @test !has_groups(L, "no group") && !has_number_of_groups(L, "no group")
    @test isempty(find(L, "no group"))
    @test length(find(L, "no group")) == 0
    @test !has_identification(L, "A5")
    @test_throws ArgumentError identify(L, G)

    @test_throws ArgumentError find(L)
    @test_throws ArgumentError find(L, degree => 5)
    @test collect(keys(find(L; name="A5", degree=5))) == all_atlas_group_infos("A5", degree => 5)
    @test count(L, "A5", degree => 5, order => 60) == 1
    @test_throws ArgumentError find(L, "A5", 5)
    @test_throws ArgumentError find(L, :name => 5)
    @test_throws ArgumentError first(find(L, "M"))
    @test_throws MethodError atlas_groups_library(PcGroup)
  end

  # The names and the number of tables of a selection must agree with
  # `all_character_table_names`, and finding them must construct no table.
  @testset "character tables" begin
    L = character_table_library()
    cache = Oscar.character_tables_by_id
    @testset for (filters, ordered_by) in [
      ((), nothing),
      ((is_sporadic_simple, !is_duplicate_table), order),
      ((number_of_conjugacy_classes => 5,), nothing),
      ((order => 1:100, !is_abelian, is_atlas_character_table => false),
        number_of_conjugacy_classes),
      ((is_simple, !is_abelian, order => 1:59), nothing),
    ]
      S = find(L, filters...; ordered_by)
      names = all_character_table_names(filters...; ordered_by)
      ncached = length(cache)
      @test collect(keys(S)) == names
      @test length(S) == length(names)
      @test isempty(S) == isempty(names)
      @test length(cache) == ncached
    end

    S = find(L, is_sporadic_simple, !is_duplicate_table; ordered_by=order)
    names = collect(keys(S))
    tables = collect(S)
    @test eltype(S) == Oscar.GAPGroupCharacterTable
    @test tables isa Vector{Oscar.GAPGroupCharacterTable}
    @test length(tables) == 26
    @test identifier.(tables) == names
    @test issorted(order.(tables))
    @test first(S) === tables[1] === character_table("M11")
    @test [identify(L, tbl) for tbl in S] == names

    ps = collect(pairs(S))
    @test first.(ps) == names
    @test all(p -> p[2] === L[p[1]], ps)

    # every admissible name is accepted, the identifier is the first one
    @test L["L2(4)"] === L["a5"] === character_table("A5")
    @test identify(L, L["L2(4)"]) == "A5"
    @test haskey(L, "L2(4)") && !haskey(L, "J5")
    @test_throws ArgumentError L["J5"]
    @test_throws ArgumentError identify(L, character_table(symmetric_group(3)))
    @test_throws ArgumentError identify(L, mod(L["A5"], 2))

    @test_throws ArgumentError first(find(L, is_simple, !is_abelian, order => 1:59))
    @test_throws ArgumentError find(L, 60)
    S = find(L; is_sporadic_simple=true, is_duplicate_table=false, ordered_by=order)
    @test collect(keys(S)) == names
    S = find(L, number_of_conjugacy_classes => 5, !is_duplicate_table; order=isodd)
    @test collect(keys(S)) == ["7:3"]

    @test_throws MethodError first(find(L, degree => 3))
    @test_throws ArgumentError find(L, order)
    @test_throws ArgumentError find(L; ordered_by=degree)
    @test_throws ArgumentError find(small_groups_library(), 8; ordered_by=order)
  end

  # every library describes itself, the groups with a given key and single
  # groups, and cites entries of Oscar's bibliography
  @testset "information about the data" begin
    bib = Oscar._bibliography()
    @testset for (L, k, id) in [
      (small_groups_library(), 96, (96, 3)),
      (small_groups_library(), 512, (512, 7)),
      (transitive_groups_library(), 12, (12, 5)),
      (primitive_groups_library(), 10, (10, 1)),
      (perfect_groups_library(), 7200, (7200, 2)),
      (groups_with_class_number_library(), 6, (6, 2)),
    ]
      for I in (information(L), information(L, k), information(L, id))
        @test !isempty(references(I))
        @test all(key -> haskey(bib, key), references(I))
        @test startswith(sprint(show, MIME"text/plain"(), I), sprint(show, I))
      end
      attrs = Oscar._filter_attrs(L)
      attrs === nothing || @test issubset(precomputed_filters(information(L, k)), keys(attrs))
    end

    overview(I) = sprint(show, MIME"text/plain"(), I)
    I = information(transitive_groups_library(), 12)
    @test precomputed_filters(I) == [order, transitivity, is_primitive]
    @test occursin("301 groups", overview(I))
    @test occursin("not available", overview(information(transitive_groups_library(), 64)))
    @test occursin("which are not available", overview(information(small_groups_library(), 1024)))
    @test_throws ArgumentError information(perfect_groups_library(), (60, 2))
    @test_throws ArgumentError information(small_groups_library(), (8, 6))

    # the book [HP89] omits some orders below 10^6 and is incomplete for others
    P = perfect_groups_library()
    @test references(information(P, 7200)) == ["PerfGrp", "HP89"]
    @test references(information(P, 61440)) == ["PerfGrp", "Hul22"]
    @test references(information(P, 962280)) == ["PerfGrp", "Hul22"]
    @test references(information(P, 86016)) == ["PerfGrp", "HP89", "Hul22"]
    @test references(information(P, 243000)) == ["PerfGrp", "HP89", "Hul22"]
    @test references(information(P, 1008000)) == ["PerfGrp", "Hul22"]

    # the publications for the single keys are those for the whole library
    T = transitive_groups_library()
    C = groups_with_class_number_library()
    for (L, refs, ks) in [
      (T, Oscar._transitive_groups_references, 1:48),
      (C, Oscar._groups_with_class_number_references, 1:14),
    ]
      @test issubset(reduce(vcat, refs.(ks)), references(information(L)))
    end

    # the identifiers of the same group in the other libraries
    @test occursin("small group (24, 12)", overview(information(C, identify(C, symmetric_group(4)))))

    # with a SmallGrp that describes how the groups of an order are arranged
    if Oscar._small_groups_record(512) !== nothing
      I = information(small_groups_library(), 512)
      @test precomputed_filters(I) == [is_abelian, is_nilpotent, is_supersolvable, is_solvable]
      @test occursin("rank 2 and p-class 3", overview(I))
      @test "EO99" in references(I)
      @test occursin("in the range 2 - 10", overview(information(small_groups_library(), (512, 7))))
    end
  end

  # only the GAP package SOTGrps provides the groups of order 2662
  @testset "small groups from SOTGrps" begin
    L = small_groups_library()
    @test has_groups(L, 2662)
    S = find(L, 2662)
    @test length(S) == length(collect(keys(S))) == number_of_small_groups(2662)
    @test order(first(S)) == 2662
    @test identify(L, L[2662, 3]) == (2662, 3)
    @test length(find(L, 2662, is_abelian)) == 3
  end
end
