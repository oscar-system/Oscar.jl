@testset "constructors for polycyclic groups" begin
  # Given a GAP group, `PcGroup` just wraps the given full pc group
  # or signals an error.
  G = small_group(12, 2)
  PCG = PcGroup(GapObj(G))
  @test PCG isa PcGroup
  @test GapObj(PCG) === GapObj(G)

  G = derived_subgroup(G)[1]
  @test_throws AssertionError PcGroup(GapObj(G))

  G = symmetric_group(4)
  @test_throws AssertionError PcGroup(GapObj(G))

  # Given a GAP group `G`, `pc_group` may create a new full pc group
  # if `G` is a proper subgroup or if its generators are not the defining ones.
  G = small_group(12, 2)
  PCG = pc_group(GapObj(G))
  @test PCG isa PcGroup
  @test GapObj(PCG) === GapObj(G)

  G = derived_subgroup(G)[1]
  PCG = pc_group(GapObj(G))
  @test PCG isa PcGroup
  @test GapObj(PCG) !== GapObj(G)

  G = symmetric_group(4)
  @test_throws ArgumentError pc_group(GapObj(G)) isa PcGroup

  G = small_group(24, 12)
  H = sylow_subgroup(G, 2)[1]
  F, mp = full_group(H)
  @test F == G
  @test F !== small_group(24, 12)
  @test domain(mp) == H && codomain(mp) == G
  @test full_group(G)[1] == G
end

@testset "create polycyclic groups from collectors" begin

  # finite polycyclic groups
  c = collector(2, Int);
  set_relative_order!(c, 1, 2)
  set_relative_order!(c, 2, 3)
  set_power!(c, 1, [2 => 1])
  gg = pc_group(c)
  @test describe(gg) == "C6"

  c = collector(2, Int);
  set_relative_orders!(c, [2, 3])
  set_conjugate!(c, 2, 1, [2 => 2])
  gg = pc_group(c)
  @test describe(gg) == "S3"

  c = collector(2, Int);
  set_relative_orders!(c, [2, 3])
  set_commutator!(c, 2, 1, Pair{Int, Int}[])
  gg = pc_group(c)
  @test describe(gg) == "C6"

  c = collector(2, Int);
  set_relative_orders!(c, [2, 3])
  set_commutator!(c, 2, 1, [2 => 1])
  gg = pc_group(c)
  @test describe(gg) == "S3"

  c = collector(4, Int);
  set_relative_orders!(c, [3, 3, 3, 3])
  gg = pc_group(c)
  @test describe(gg) == "C3 x C3 x C3 x C3"

  # infinite polycyclic groups
  c = collector(2);
  set_relative_orders!(c, ZZRingElem[2, 0])
  set_conjugate!(c, 2, 1, [2 => ZZRingElem(-1)])
  gg = pc_group(c)
  @test describe(gg) == "an infinite group"

  # collectors created by hand are independent of collectors stored in groups
  x = GapObj(one(gg))
  cgg = GAP.getbangproperty(x, :collector)
  @test GAP.Globals.IsMutable(cgg)
  @test cgg !== c.X

  # limitations
  c = collector(2, Int);
  @test_throws ArgumentError set_relative_orders!(c, [3, 4])
  set_relative_order!(c, 1, 4)
  @test_throws ArgumentError set_relative_order!(c, 2, 3)
end

@testset "deepcopy collectors" begin
  # a copy of a collector is independent of the original,
  # also when the GAP collector has already been created
  for create_gap_collector in [false, true]
    # finite case: `c.X` is a GAP single collector
    c = collector(2, Int)
    set_relative_orders!(c, [2, 3])
    set_conjugate!(c, 2, 1, [2 => 2])
    create_gap_collector && pc_group(c)

    cc = deepcopy(c)
    @test get_relative_orders(cc) == get_relative_orders(c)
    @test get_conjugate(cc, 2, 1) == get_conjugate(c, 2, 1)
    @test !isdefined(c, :X) || cc.X !== c.X

    set_conjugate!(cc, 2, 1, [2 => 1])
    set_power!(cc, 1, [2 => 1])
    @test get_conjugate(c, 2, 1) == [2 => 2]
    @test get_power(c, 1) == Pair{Int, Int}[]
    @test describe(pc_group(c)) == "S3"
    @test describe(pc_group(cc)) == "C6"

    # infinite case: `c.X` is a collector from the left
    c = collector(2, Int)
    set_relative_orders!(c, [2, 0])
    set_conjugate!(c, 2, 1, [2 => -1])
    create_gap_collector && pc_group(c)

    cc = deepcopy(c)
    @test !isdefined(c, :X) || cc.X !== c.X

    set_relative_orders!(cc, [3, 0])
    @test get_relative_orders(c) == [2, 0]
    @test describe(pc_group(c)) == "an infinite group"
  end
end

@testset "create letters from polycyclic group elements" begin

  # finite polycyclic groups
  G = small_group(6, 1)
  @test letters(G[1]^5*G[2]^-4) == [1, 2, 2]
  @test letters(G[1]^5*G[2]^4) == [1, 2] # all positive exp
  @test letters(G[1]^-5*G[2]^-7) == [1, 2, 2] # all negative exp
  @test letters(G[1]^2*G[2]^3) == [] # both identity elements

  # finite polycyclic subgroups
  G = pc_group(symmetric_group(4))
  H = derived_subgroup(G)[1]
  @test letters(H[1]^2) == [2, 2]
  @test letters(H[1]^2*H[2]^3*H[3]^3) == [2, 2, 3, 4] # all positive exp
  @test letters(H[1]^-2*H[2]^-3*H[3]^-3) == [2, 3, 4] # all negative exp
  @test letters(H[1]^3*H[2]^4*H[3]^2) == [] # all identity elements

  # infinite polycyclic groups
  G = abelian_group(PcGroup, [5, 0])
  @test letters(G[1]^3) == [1, 1, 1]
  @test letters(G[1]^4*G[2]^3) == [1, 1, 1, 1, 2, 2, 2] # all positive exp
  @test letters(G[1]^-2*G[2]^-5) == [1, 1, 1, -2, -2, -2, -2, -2] # all negative exp
  @test letters(G[1]^5*G[2]^-3) == [-2, -2, -2] # one identity element
end

@testset "create polycyclic group element from syllables" begin
  # finite polycyclic groups
  G = small_group(6, 1)

  x = G[1]^5*G[2]^-4
  sylls = syllables(x)
  @test sylls == [1 => ZZ(1), 2 => ZZ(2)] # check general usage
  @test G(sylls) == x # check if equivalent

  sylls = [1 => ZZ(1), 2 => ZZ(2), 1 => ZZ(3)]
  @test_throws ArgumentError G(sylls) # repeating generators

  sylls = [2 => ZZ(1), 1 => ZZ(2)]
  @test_throws ArgumentError G(sylls) # not in ascending order

  sylls = [2 => ZZ(1), 1 => ZZ(2), 1 => ZZ(3)]
  @test_throws ArgumentError G(sylls) # both conditions

  # infinite polycyclic groups
  G = abelian_group(PcGroup, [5, 0])

  x = G[1]^3*G[2]^-5
  sylls = syllables(x)
  @test sylls == [1 => ZZ(3), 2 => ZZ(-5)] # check general usage
  @test G(sylls) == x # check if equivalent
end

@testset "relative orders in polycyclic groups" begin
  # `relative_orders(G)` agrees with `relative_order` on the defining generators
  # and with the collector, for finite and infinite groups
  c = collector(3)
  set_relative_orders!(c, ZZRingElem[0, 6, 0])
  for G in [small_group(24, 12), abelian_group(PcGroup, [5, 0]), pc_group(c)]
    @test relative_orders(G) == relative_order.(gens(G))
    @test relative_orders(Int, G) isa Vector{Int}
    @test relative_order(one(G)) == 1
  end
  @test relative_orders(small_group(24, 12)) == get_relative_orders(collector(small_group(24, 12)))
  @test relative_orders(pc_group(c)) == get_relative_orders(c)

  G = pc_group(c)
  @test relative_order(G[2]^2) == 3
  @test relative_order(G[2]^3 * G[3]) == 2
  @test relative_order(G[1]^2 * G[2]) == 0
end

@testset "create collectors from polycyclic groups" begin
  for i in rand(1:number_of_small_groups(96), 10)
    g = small_group(96, i)
    c = collector(Int64, g)
    gc = pc_group(c)
    f = hom(g, gc, gens(gc))
    @test is_bijective(f)
  end
end

@testset "hashing polycyclic group elements" begin
  # coverage instrumentation makes calls into GAP allocate
  hash_allocations(x) = @allocated hash(x)
  skip_allocations = Base.JLOptions().code_coverage != 0

  # finite polycyclic groups
  G = small_group(6, 1)
  a = G[1]^5 * G[2]^-4
  a_bar = G[1]^-5 * G[2]^-7
  b = G[1]^2 * G[2]^3

  @test hash(b) == hash(one(G))
  @test hash(a) == hash(a_bar)

  # finite polycyclic subgroups
  G = pc_group(symmetric_group(4))
  H = derived_subgroup(G)[1]
  a = H[1]^2 * H[2]^3 * H[3]^3
  a_bar = H[1]^5 * H[2]^5 * H[3]^5
  b = H[1]^3 * H[2]^4 * H[3]^2

  @test hash(b) == hash(one(G))
  @test hash(a) == hash(a_bar)
  @test hash(G(a)) == hash(a)

  # GAP stores these elements with 8, 16 resp. 32 bits per syllable
  for G in [small_group(1536, 100),
            abelian_group(PcGroup, fill(2, 300)),
            cyclic_group(PcGroup, 65537)]
    x = rand(G)
    y = rand(G)
    @test hash(x * y) == hash(inv(inv(y) * inv(x)))
    @test hash(x * y) != hash(x * y * G[1])
    hash_allocations(x)
    @test hash_allocations(x) == 0 skip = skip_allocations
  end

  # infinite polycyclic groups
  G = abelian_group(PcGroup, [5, 0])
  a = G[1]^3
  a_bar = G[1]^8

  @test hash(G[1]^0) == hash(one(G))
  @test hash(a) == hash(a_bar)

  # exponents beyond immediate integers, of both signs
  G = abelian_group(PcGroup, [0, 0])
  e = ZZ(2)^100
  for a in [G[1]^e * G[2]^-e, G[1]^-e * G[2]^e]
    @test hash(a) == hash(a^2 * inv(a))
    @test hash(a) != hash(a * G[1])
  end
  @test hash(G[1]^e) != hash(G[1]^-e)
  x = G[1]
  hash_allocations(x)
  @test hash_allocations(x) == 0 skip = skip_allocations

  # lists not in plain representation are hashed like plain lists
  h = Oscar._hash_gap_int_list(GAP.evalstr("[1, 2, 3]"), UInt(0))
  @test Oscar._hash_gap_int_list(GAP.evalstr("[1..3]"), UInt(0)) == h

  # case for finite and infinite pcgroups
  G = abelian_group(PcGroup, [2, 0])
  H = pc_group(symmetric_group(4))
  a = G[1]^3
  b = H[1]^3
  @test syllables(a) == syllables(b)
end

@testset "pcgroup code and reconstruction" begin
  groups = [
      cyclic_group(6),
      cyclic_group(12),
      dihedral_group(10),
      small_group(PcGroup, 12, 2)
  ]

  for G in groups
      code = encode(G)
      H = pc_group(order(G), code)
      @test hom(G, H, gens(H)) isa Map
      @test order(G) == order(H)
      @test encode(H) == code
  end
end
