@testset "Oscar-GAP relationship for finite fields" begin
   F = GF(29, 1)
   z = F(2)
   G = GL(3,F)
   #@test isdefined(G,:X)
   @test GapObj(G) isa GapObj
   @test isdefined(G, :ring_iso)
   @test G.ring_iso(z) isa GAP.FFE
   Z = G.ring_iso(z)
   @test Z in codomain(G.ring_iso)
   @test preimage(G.ring_iso, Z)==z
   @test domain(G.ring_iso) == F
   @test GAP.Globals.IsField(codomain(G.ring_iso))
   @test GAP.Globals.Size(codomain(G.ring_iso))==29
   @test GAP.Globals.IsZero(14*Z+1)
   @test iszero(preimage(G.ring_iso, GAP.Globals.Zero(codomain(G.ring_iso))))
   @test GAP.Globals.IsOne(G.ring_iso(one(F)))
   @test isone(preimage(G.ring_iso, GAPWrap.One(codomain(G.ring_iso))))
   
   xo = matrix(F,3,3,[1,z,0,0,1,2*z+1,0,0,z+2])
#   xg = Vector{GapObj}(undef, 3)
#   for i in 1:3
#      xg[i] = GapObj([preimage(G.ring_iso, xo[i,j]) for j in 1:3])
#   end
#   xg=GAP.Obj(xg)

   xg = GapObj([[G.ring_iso(xo[i,j]) for j in 1:3] for i in 1:3]; recursive = true)
   @test map_entries(G.ring_iso, xo) == xg
   @test Oscar.preimage_matrix(G.ring_iso, xg) == xo
   @test Oscar.preimage_matrix(G.ring_iso, GAPWrap.One(GAP.Globals.GL(3, codomain(G.ring_iso)))) == matrix(one(G))
   @test GAP.Globals.Order(map_entries(G.ring_iso, diagonal_matrix([z,z,one(F)]))) == 28

   T,t = polynomial_ring(GF(3) ,:t)
   F,z = finite_field(t^2+1,"z")
   G = GL(3,F)
   #@test isdefined(G,:X)
   @test GapObj(G) isa GapObj
   @test isdefined(G, :ring_iso)
   @test G.ring_iso(z) isa GAP.FFE
   Z = G.ring_iso(z)
   @testset for a in F, b in F
      @test G.ring_iso(a*b)==G.ring_iso(a)*G.ring_iso(b)
      @test G.ring_iso(a-b)==G.ring_iso(a)-G.ring_iso(b)
   end
   @test Z in codomain(G.ring_iso)
   @test preimage(G.ring_iso, Z)==z
   @test preimage(G.ring_iso, G.ring_iso(F(2)))==F(2)
   @test domain(G.ring_iso) == F
   @test GAP.Globals.IsField(codomain(G.ring_iso))
   @test GAP.Globals.Size(codomain(G.ring_iso))==9
   @test iszero(preimage(G.ring_iso, GAP.Globals.Zero(codomain(G.ring_iso))))
   @test GAP.Globals.IsZero(Z^2+1)
   @test GAP.Globals.IsOne(G.ring_iso(one(F)))
   @test isone(preimage(G.ring_iso, GAPWrap.One(codomain(G.ring_iso))))
   
   xo = matrix(F,3,3,[1,z,0,0,1,2*z+1,0,0,z+2])
   xg = Vector{GapObj}(undef, 3)
   for i in 1:3
      xg[i] = GAP.Obj([G.ring_iso(xo[i,j]) for j in 1:3])
   end
   xg=GAP.Obj(xg)
   @test map_entries(G.ring_iso, xo) == xg
   @test Oscar.preimage_matrix(G.ring_iso, xg) == xo
   @test Oscar.preimage_matrix(G.ring_iso, GAPWrap.One(GAP.Globals.GL(3, codomain(G.ring_iso)))) == matrix(one(G))
   @test GAP.Globals.Order(map_entries(G.ring_iso, diagonal_matrix([z,z,one(F)])))==4
end

@testset "Oscar-GAP relationship for cyclotomic fields" begin
   fields = Any[cyclotomic_field(n) for n in [1, 3, 4, 5, 8, 15, 45]]
   push!(fields, (QQ, QQ(1)))
   F, z = abelian_closure(QQ)
   push!(fields, (F, z(5)))

   @testset for (F, z) in fields
      f = Oscar.iso_oscar_gap(F)
      g = elm -> map_entries(f, elm)
      G = matrix_group(matrix(F, [0 z 0; 0 0 1; 1 0 0]), matrix(F, [0 1 0; 1 0 0; 0 0 1]))
      for a in map(matrix, gens(G)), b in map(matrix, gens(G))
         @test g(a * b) == g(a) * g(b)
         @test g(a - b) == g(a) - g(b)
      end
      #@test isdefined(G, :X)
      @test GapObj(G) isa GapObj
      @test isdefined(G, :ring_iso)
      @test G.ring_iso(z) isa GAP.Obj
      Z = G.ring_iso(z)
      @test Z in codomain(G.ring_iso)
      @test preimage(G.ring_iso, Z) == z
      @test domain(G.ring_iso) == F
      @test GAP.Globals.IsField(codomain(G.ring_iso))
      @test iszero(preimage(G.ring_iso, GAP.Globals.Zero(codomain(G.ring_iso))))
      @test GAP.Globals.IsOne(G.ring_iso(one(F)))
      @test isone(preimage(G.ring_iso, GAPWrap.One(codomain(G.ring_iso))))

      xo = matrix(F, 3, 3, [0, 1, 0, 0, 1, z, 0, 0, z])
      xg = GapObj([[G.ring_iso(xo[i, j]) for j in 1:3] for i in 1:3]; recursive = true)
      @test map_entries(G.ring_iso, xo) == xg
      @test Oscar.preimage_matrix(G.ring_iso, xg) == xo
      @test Oscar.preimage_matrix(G.ring_iso, GAP.Globals.IdentityMat(3)) == matrix(one(G))
      if F isa AbsSimpleNumField
         flag, n = Hecke.is_cyclotomic_type(F)
         @test GAP.Globals.Order(map_entries(G.ring_iso, diagonal_matrix([z, z, one(F)]))) == n
      end
   end
end

@testset "faithful reduction from char. zero to finite fields" begin

   M = matrix(QQ, [ 2 0; 0 2 ])
   G = matrix_group([M])
   @test !has_is_finite(G)
   @test_throws InfiniteOrderError Oscar.isomorphic_group_over_finite_field(G)
   @test has_is_finite(G)

   K, a = cyclotomic_field(5, "a")
   L, b = cyclotomic_field(3, "b")

   inputs = [
     #[ matrix(ZZ, [ 0 1 0; -1 0 0; 0 0 -1 ]) ],
     [ matrix(QQ, [ 0 1 0; -1 0 0; 0 0 -1 ]) ],
     [ matrix(K, [ a 0; 0 a ]) ],
     [ matrix(L, 2, 2, [ b, 0, -b - 1, 1 ]), matrix(L, 2, 2, [ 1, b + 1, 0, b ]) ]
   ]

   @testset "... over ring $(base_ring(mats[1]))" for mats in inputs
     G0 = matrix_group(mats)
     @test !has_is_finite(G0)
     G, g = Oscar.isomorphic_group_over_finite_field(G0)

     @test has_is_finite(G0)
     @test has_order(G)
     @test has_order(G0)
     @test order(G0) == order(G)

     for i in 1:10
       x, y = rand(G), rand(G)
       @test (g\x) * (g\y) == g\(x * y)
       @test g(g\x) == x
     end

     H = GAPWrap.Group(GAP.Obj(gens(G0); recursive = true))
     f = Oscar.GAPWrap.GroupHomomorphismByImages(GapObj(G), H)
     @test GAP.Globals.IsBijective(f)
     @test order(G) == GAP.Globals.Order(H)

     Gap_G0 = GapObj(G0)
     @test GAP.Globals.HasNiceMonomorphism(GapObj(G0))
     iso = GAP.Globals.NiceMonomorphism(Gap_G0)
     @test GAP.Globals.IsPermGroup(GAP.Globals.Range(iso))
     x = GAP.Globals.Product(GAPWrap.GeneratorsOfGroup(Gap_G0))
     img = GAP.Globals.ImagesRepresentative(iso, x)
     @test x == GAP.Globals.PreImagesRepresentative(iso, img)
     @test length(collect(G0)) == order(G0)

     iso = isomorphism(PermGroup, G0)
     @test order(codomain(iso)) == order(G0)

     # `isomorphism(PermGroup, G1)` uses the reduction also if nothing is known
     G1 = matrix_group(mats)
     iso = isomorphism(PermGroup, G1)
     @test has_attribute(G1, :isomorphic_group_over_fq)
     @test order(codomain(iso)) == order(G0)
   end

   G = matrix_group(QQ, 2, dense_matrix_type(QQ)[])
   @test order(Oscar.isomorphic_group_over_finite_field(G)[1]) == 1

   # no reduction is available over the abelian closure
   K, z = abelian_closure(QQ)
   G = matrix_group(matrix(K, [z(5) 0; 0 z(5)^-1]))
   @test GAP.Globals.IsHandledByNiceMonomorphism(GapObj(G))
   @test order(PermGroup(G)) == 5

   @testset "with prescribed minimal characteristic" begin
     G0 = matrix_group(inputs[1])
     G, g = Oscar.isomorphic_group_over_finite_field(G0)
     @test characteristic(base_ring(G)) == 3
     G7, g = Oscar.isomorphic_group_over_finite_field(G0, min_char = 7)
     @test characteristic(base_ring(G7)) == 7
     G3, g = Oscar.isomorphic_group_over_finite_field(G0, min_char = 3)
     @test G === G3
   end

   @testset "membership test" begin
     K, a = cyclotomic_field(12, "a")
     M = K[a^3 0; 0 a^-3]
     G = matrix_group([K[a^2 0; 0 inv(a^2)], K[0 -1; 1 0]])
     @test !(M in G)
     G = matrix_group([K[a^2 0; 0 inv(a^2)], K[0 -1; 1 0]])
     @test order(G) == 12
     @test !(M in G)
   end
end

@testset "small_generating_set" begin
   inputs = [
     # finite group over an infinite base domain
     (matrix(QQ, [0 1; 1 0]), matrix(QQ, [0 1; -1 -1])),
 #   # infinite group
 #   (matrix(QQ, [0 -1; 1 0]), matrix(QQ, [0 1; -1 -1])),
#TODO: do not run into a GAP error message, see
# https://github.com/gap-system/gap/issues/5790
   ]

   for (x, y) in inputs
     G = matrix_group([x, y, x*y, y*x])
     @test length(small_generating_set(G)) < length(gens(G))
   end
end

@testset "matrix group over QQBar" begin
   K = algebraic_closure(QQ)
   e = one(K)
   s, c = sinpi(2*e/5), cospi(2*e/5)
   r = matrix([ c -s ; s c ]);
   t = matrix(K, [ -1 0 ; 0 1 ]);
   G = matrix_group(r, t)
   @test order(G) == 10

   p = K.([0,1])
   orb = orbit(G, *, p)
   @test length(orb) == 5

end

@testset "Classical groups over rings that are not supported by GAP" begin
   G = GL(2, QQ)
   @test_throws ErrorException G[1]
   G = GL(2, ZZ)
   @test nrows(G[1]) == 2
   G = GL(2, residue_ring(ZZ, 6)[1])
   @test nrows(G[1]) == 2

   G = SL(2, QQ)
   @test_throws ErrorException G[1]
   G = SL(2, ZZ)
   @test nrows(G[1]) == 2
   G = SL(2, residue_ring(ZZ, 6)[1])
   @test nrows(G[1]) == 2

   G = Sp(2, QQ)
   @test_throws ErrorException G[1]
   G = Sp(2, ZZ)
   @test_throws ErrorException G[1]
   G = Sp(2, residue_ring(ZZ, 6)[1])
   @test_throws ErrorException G[1]
   G = Sp(2, residue_ring(ZZ, 4)[1])
   @test nrows(G[1]) == 2
   G = Sp(2, residue_ring(ZZ, 9)[1])
   @test nrows(G[1]) == 2

   G = GO(3, QQ)
   @test_throws ErrorException G[1]
   G = GO(3, ZZ)
   @test_throws ErrorException G[1]
   G = GO(3, residue_ring(ZZ, 6)[1])
   @test_throws ErrorException G[1]
   G = GO(3, residue_ring(ZZ, 9)[1])
   @test nrows(G[1]) == 3

   G = SO(3, QQ)
   @test_throws ErrorException G[1]
   G = SO(3, ZZ)
   @test_throws ErrorException G[1]
   G = SO(3, residue_ring(ZZ, 6)[1])
   @test_throws ErrorException G[1]
   G = SO(3, residue_ring(ZZ, 9)[1])
   @test nrows(G[1]) == 3

   G = GL(2, QQ)
   @test_throws ErrorException GapObj(G)
   S = sub(G, [G(QQ[0 -1; 1 0])])
   @test order(S) == 4
   S = sub(G, [G(QQ[1 2; 5 6])])
   @test ! is_finite(S)
end

@testset "Type operations" begin
   G = GL(5,5)
   x = rand(G)
   @test ring_elem_type(typeof(G))==typeof(one(base_ring(G)))
   @test mat_elem_type(typeof(G))==typeof(matrix(x))
   @test elem_type(typeof(G))==typeof(x)
   @test Oscar._gap_filter(typeof(G))(GapObj(G))
end

#FIXME : this may change in future. It can be easily skipped.
@testset "Fields assignment" begin
   T,t=polynomial_ring(GF(3),:t)
   F,z=finite_field(t^2+1,"z")

   G = GL(2,F)
   @test G isa MatGroup
   @test F==base_ring(G)
   @test 2==degree(G)
   @test !isdefined(G,:X)
   @test !isdefined(G,:gens)
   @test !isdefined(G,:ring_iso)

   @test order(G)==5760
   @test order(G) isa ZZRingElem
   @test order(Int64, G) isa Int64
   @test order(Int64, SL(2,F))==720
   @test isdefined(G,:X)
   @test !isdefined(G,:gens)

   @test ngens(G)==2
   @test isdefined(G,:gens)
   @test typeof(gens(G)) == Vector{elem_type(G)}

   x = matrix(F,2,2,[1,0,0,1])
   x = G(x)
   @test !isdefined(x,:X)
   @test GapObj(x) isa GapObj
   x = matrix(G[1])
   x = G(x)
   @test !isdefined(x,:X)
   x = matrix(F,2,2,[1,z,z,1])
   x = G(x)
   @test !isdefined(x,:X)
   @test order(x)==8
   @test isdefined(x,:X)

   x = G([2,1,2,0])
   y = G([z+1,0,0,z+2])
   @test parent(x)==G
   H,f = sub(G,[x,y])
   @test gens(H)==[x,y]
   @test isdefined(H,:gens)
   @test typeof(gens(H)) == Vector{elem_type(H)}
   @test H==SL(2,F)
   @test parent(x)==G
   @test parent(H[1])==H
   @test parent(f(H[1]))==G

   K1 = matrix_group(x,y,x*y)
   @test GapObj(K1) isa GapObj
   @test GapObj(K1)==GapObj(H)

   K = matrix_group(x,x^2,y)
   @test isdefined(K, :gens)
   @test !isdefined(K,:X)
   @test K.gens==[x,x^2,y]
   @test typeof(gens(K)) == Vector{elem_type(K)}
   @test parent(x)==G
   @test x==K[1]                           #TODO changes in future if we decide to keep track of the parent
   @test parent(K[1])==K
   @test H==K
   @test H.gens != K.gens
   @test K==matrix_group([x,x^2,y])
   @test K==matrix_group(matrix(x), matrix(x^2), matrix(y))
   @test K==matrix_group([matrix(x), matrix(x^2), matrix(y)])

   # The following group is incomplete (no `gens`) but knows its identity.
   G = matrix_group(F, nrows(x))
   @test one(G) == one(x)

   G = GL(3,F)
   x = G([1,z,0,0,z,0,0,0,z+1])
   @test order(x)==8

   # The following group is incomplete (no `gens`).
   G = matrix_group(F, 4)
   @test !has_gens(G)
   @test_throws ErrorException GapObj(G)
   setfield!(G,:descr,:GX)
   @test isdefined(G,:descr)
   @test !has_gens(G)
   @test_throws ErrorException GapObj(G)

   G = GL(2, 3)
   @test has_gens(G)

   G = GL(2, QQ)
   @test !has_gens(G)
   @test_throws ErrorException GapObj(G)
   @test_throws ErrorException gens(G)
end

@testset "matrix_group(Ring, Vector)" begin
   # Base case: coerce ZZ matrices into QQ
   G = matrix_group(QQ, [identity_matrix(ZZ, 3)])
   @test base_ring(G) == QQ
   @test degree(G) == 3

   # Coerce ZZ matrices into a finite field
   G = matrix_group(GF(101), [ZZ[1 2; 3 4]])
   @test base_ring(G) == GF(101)
   @test degree(G) == 2

   # Same ring, no coercion needed
   G = matrix_group(QQ, [identity_matrix(QQ, 2)])
   @test base_ring(G) == QQ
   @test degree(G) == 2

   # Empty list should error
   @test_throws ArgumentError matrix_group(QQ, dense_matrix_type(ZZ)[])
end

@testset "Construct a matrix group from a GAP group" begin
   G = matrix_group(GAP.Globals.GL(2, 4))
   @test degree(G) == 2
   @test order(base_ring(G)) == 4

   iso = Oscar.iso_oscar_gap(GF(2, 6))
   G = matrix_group(iso, GAP.Globals.GL(2, 4))
   @test degree(G) == 2
   @test order(base_ring(G)) == 2^6

   @test_throws ArgumentError matrix_group(GAPWrap.SymmetricGroup(5))
   @test_throws ArgumentError matrix_group(iso, GAPWrap.SymmetricGroup(5))
   @test_throws ArgumentError matrix_group(iso, GAP.Globals.GL(2,2^4))
   @test_throws ArgumentError matrix_group(identity_map(GF(2)), GAP.Globals.GL(2,2))
end

@testset "Constructors" begin
   @testset for n in 4:5, F in [GF(2, 2), GF(3, 1)]
      q = Int(order(F))
      G = GL(n,F)
      S = SL(n,F)
      @test G==GL(n,q)
      @test G==general_linear_group(n,F)
      @test G==general_linear_group(n,q)
      @test S==SL(n,q)
      @test S==special_linear_group(n,F)
      @test S==special_linear_group(n,q)
      @test order(S)==prod(BigInt[q^n-q^i for i in 0:(n-1)])÷(q-1)
      @test index(G,S)==q-1
   end

   @testset for n in 1:3, q in [2,3,4]
      @test unitary_group(n,q)==GU(n,q)
      @test special_unitary_group(n,q)==SU(n,q)
      @test index(GU(n,q),SU(n,q))==q+1
   end

   @testset for n in [4,6], F in [GF(2, 2), GF(3, 1)]
      q = Int(order(F))
      G = Sp(n,F)
      @test G==Sp(n,q)
      @test G==symplectic_group(n,F)
      @test G==symplectic_group(n,q)
   end

   @testset for F in [GF(3, 1), GF(2, 2), GF(5, 1)]
      q = Int(order(F))
      @testset for n in [4,6], e in [+1,-1]
         G = GO(e,n,F)
         S = SO(e,n,F)
         O = omega_group(e,n,F)
         @test G==GO(e,n,q)
         @test G==orthogonal_group(e,n,F)
         @test G==orthogonal_group(e,n,q)
         @test S==SO(e,n,q)
         @test S==special_orthogonal_group(e,n,F)
         @test S==special_orthogonal_group(e,n,q)
         @test O==omega_group(e,n,q)
         @test index(S,O)==2
         @test index(G,S) == gcd(2, q-1)
      end
      @testset for n in [3,5]
         G = GO(n,F)
         S = SO(n,F)
         O = omega_group(n,F)
         @test G==GO(n,q)
         @test G==orthogonal_group(n,F)
         @test G==orthogonal_group(n,q)
         @test S==SO(n,q)
         @test S==special_orthogonal_group(n,F)
         @test S==special_orthogonal_group(n,q)
         @test O==omega_group(n,q)
         @test index(G,S) == gcd(2, q-1)
         @test index(S,O) == gcd(2, q-1)
      end
   end

   @test order(omega_group(+1,4,3))==288
   @test order(omega_group(-1,4,3))==360
   @test order(omega_group(3,3))==12
   @test order(omega_group(3,4)) == 60

   @test_throws ArgumentError GO(+2,2,5)
   @test_throws ArgumentError SO(+2,2,5)
   @test_throws ArgumentError omega_group(-2,4,3)

   @test omega_group(1,5)==SO(1,5)
   @test index(GO(1,7),omega_group(1,7))==2
   @test order(omega_group(1,5))==1
   G = omega_group(1,4,2)
   @testset for x in gens(G)
       @test iseven(rank(matrix(x)-1))
   end

   G = matrix_group(matrix(QQ, 2, 2, [ -1 0 ; 0 -1 ]))
   K, _ = cyclotomic_field(4)
   H = change_base_ring(K, G)
   @test H == matrix_group(matrix(K, 2, 2, [ -1 0 ; 0 -1 ]))
end


@testset "Assignments and generators" begin

   G = GL(3,5)
   S = SL(3,5)
   x1 = G([-1,0,1,-1,0,0,0,-1,0])
   x2 = G([2,0,0,0,3,0,0,0,1])
   @test x1==G([4,0,1,4,0,0,0,4,0])
   @test x1==G([4 0 1; 4 0 0; 0 4 0])
   @test matrix_group(x1,x2) == matrix_group(base_ring(x1), 3, [x1,x2])
   @test matrix_group(x1,x2) == matrix_group([x1,x2])
   H = matrix_group([x1,x2])
   @test isdefined(H,:gens)
   @test H[1]==x1
   @test H[2]==x2
   @test parent(H[1])==H
   @test parent(x1)==G
   @test H==S
   H1 = matrix_group([x1,x2])
   @test H==H1
   @test !isdefined(H1,:X)
   H1 = matrix_group([matrix(x1),matrix(x2)])
   @test H==H1
   @test parent(H1[1])==H1
   @test !isdefined(H1,:X)
   H1 = matrix_group(x1,x2)
   @test H==H1
   @test parent(H1[1])==H1
   @test !isdefined(H1,:X)
   H1 = matrix_group(matrix(x1),matrix(x2))
   @test H==H1
   @test parent(H1[1])==H1
   @test !isdefined(H1,:X)
   x3 = matrix(base_ring(G),3,3,[0,0,0,0,1,0,0,0,1])
   @test_throws ArgumentError matrix_group(matrix(x1),x3)
   @test parent(x1)==G

   G4 = GL(4,5)
   x3 = G4([1,0,2,0,0,1,0,2,0,0,1,0,0,0,0,1])
   @test_throws ArgumentError matrix_group([x1,x3])

   G4 = GL(3,7)
   x3 = G4([2,0,0,0,3,0,0,0,1])
   @test_throws ArgumentError matrix_group([x1,x3])
end

@testset "map_entries for matrix groups" begin
  mat = matrix(ZZ, 2, 2, [1, 1, 0, 1])
  G = matrix_group(mat)
  T = trivial_subgroup(G)[1]
  @test length(gens(T)) == 0
  for R in [GF(2), GF(3, 2), residue_ring(ZZ, 6)[1]]
    red = map_entries(R, G)
    @test matrix(gen(red, 1)) == map_entries(R, mat)
    red = map_entries(R, T)
    @test matrix(one(red)) == map_entries(R, one(mat))
  end

  F = GF(2)
  mp = MapFromFunc(ZZ, F, F)
  red = map_entries(mp, G)
  @test red == map_entries(F, G)
  red = map_entries(mp, T)
  @test red == map_entries(F, T)

  G1 = special_linear_group(2, 9)
  G2 = map_entries(x -> x^3, G1)
  @test gens(G1) != gens(G2)
  @test G1 == G2
  T = trivial_subgroup(G1)[1]
  @test length(gens(T)) == 0
  @test map_entries(x -> x^3, T) == trivial_subgroup(G2)[1]

  mat = matrix(QQ, 2, 2, [2, 1, 0, 1])
  G = matrix_group(mat)
  @test_throws ArgumentError map_entries(GF(2), G)
end

@testset "Iterator" begin
   G = SL(2,3)
   N = 0
   for x in G
      N+=order(x)
   end
   @test N==99

   @test Set(collect(G))==Set([x for x in G])
end

@testset "Membership" begin
   T,t=polynomial_ring(GF(3),:t)
   F,z=finite_field(t^2+1,"z")

   G = GL(2,F)
   S = SL(2,F)
   O = GO(1,2,F)

   x = matrix(F,2,2,[1,z,0,z])
   @test x in G
   @test !(x in S)
   @test !(matrix(F,2,2,[0,0,0,1]) in G)
   @test_throws ArgumentError S(x)
   @test G(x) isa MatGroupElem
   @test S(x; check=false)==G(x)
   @test S(G(x); check=false)==G(x)
   x = G(x)
   y = MatGroupElem(G,GapObj(x))
   @test_throws ArgumentError S(y)
   @test G(y) isa MatGroupElem
   @test G(y*y)==G(y)*G(y)
   @test x==G([1,z,0,z])
   @test x==G([1 z; 0 z])
   @test parent(x)==G
   @test x==G(x)
   @test_throws ArgumentError G([1,1,0,0])

   x = matrix(F,2,2,[1,z,0,1])
   @test x in S
   x = S(x)
   @test parent(x)==S
   @test x in G
   @test parent(G(x))==G
   @test parent(S(x))==S

   x = matrix(O[1]*O[2])
   @test x in G
   @test x in O
   @test parent(O(x))==O
   x = G(x)
   @test parent(O(x))==O
   @test_throws ArgumentError O([z,0,0,1])

   K = matrix_group(S[1],S[2],S[1]*S[2])
   x = S(matrix(F,2,2,[2,z,0,2]))
   @test x in K
   @test isdefined(K,:X)
   @test isdefined(x,:X)

end

@testset "Methods on elements" begin
   G = GL(2, ZZ)
   x = gen(G, 1)
   xi = x^-1
   n = -1
   @test xi == x^n

   T,t=polynomial_ring(GF(3),:t)
   F,z=finite_field(t^2+1,"z")

   G = GL(2,F)
   x = G([1,z,0,1])
   y = G([z+2,0,0,1])
   @test y[1,1]==z+2
   @test x[1,2]==z
   @test x*y==G([z+2,z,0,1])
   @test x^-1==G([1,2*z,0,1])
   @test y^x==G([z+2,z+2,0,1])
   @test comm(y,x)==G([1,1,0,1])
   @test isone(G([1,0,0,1]))
   @test !isone(x)
   @test det(x)==1
   @test det(y)==z+2
   @test tr(x)==2
   @test tr(y)==z
   @test order(x)==3
   @test order(y)==8
   @test base_ring(x)==F
   @test nrows(y)==2
   @test x*matrix(y) isa typeof(matrix(y))
   @test matrix(x*y)==matrix(x)*y
   @test G(x*matrix(y))==x*y
   @test matrix(x)==x.elm
   @test_throws ErrorException -1 * x
   @test_throws ErrorException x * -1

   # minimal and characteristic polynomial
   @test charpoly(x)(matrix(x)) == 0
   @test charpoly(y)(matrix(y)) == 0
   @test minpoly(x)(matrix(x)) == 0
   @test minpoly(y)(matrix(y)) == 0
   Fx, = polynomial_ring(F; cached = false)
   @test charpoly(Fx, x)(matrix(x)) == 0
   @test charpoly(Fx, y)(matrix(y)) == 0
   @test minpoly(Fx, x)(matrix(x)) == 0
   @test minpoly(Fx, y)(matrix(y)) == 0
   @test parent(charpoly(Fx, x)) === Fx
   @test parent(minpoly(Fx, x)) === Fx

   xg = GAPWrap.Random(GapObj(G))
   yg = GAPWrap.Random(GapObj(G))
   pg = MatGroupElem(G, xg*yg)
   @test pg == MatGroupElem(G, Oscar.preimage_matrix(G.ring_iso, xg))*MatGroupElem(G, Oscar.preimage_matrix(G.ring_iso, yg))

   O = GO(-1,2,F)
   S = SL(2,F)
   xo = O([2,0,2,1])
   xs = S([1,z,0,1])
   @test parent(xs*xo)==G
   xo = xo^2
   @test parent(xs*xo)==G
   @test parent(xs*S(xo))==S
end

@testset "Subgroups" begin
   T,t=polynomial_ring(GF(3),:t)
   F,z=finite_field(t^2+1,"z")

   G = GL(2,F)
   s1 = G([2,1,2,0])
   s2 = G([z+1,0,0,z+2])
   S,f = sub(G,[s1,s2])
   @test gens(S)==[s1,s2]
   @test base_ring(S)==F
   @test index(G,S)==8
   @test S==SL(2,F)
   @test parent(f(S[1]))==G
   @test f(S[1])==G(S[1])
   @test f(S[2])==G(S[2])
   O = GO(1,2,F)
   H = intersect(S,O)[1]
   @test H==SO(1,2,F)
   @test is_normal_subgroup(H, O)
   @test index(O,H)==2
#   @test index(GO(0,3,3), omega_group(0,3,3))==4
   @test index(GO(1,2,8), omega_group(1,2,8))==2
   @test index(GO(1,2,9), omega_group(1,2,9))==4
end

@testset "Cosets and conjugacy classes" begin
   T,t=polynomial_ring(GF(3),:t)
   F,z=finite_field(t^2+1,"z")

   G = GL(2,F)
   H = GO(-1,2,F)
   x = G[1]
   lc = x*H
   @test order(lc)==order(H)
   @test representative(lc)==x
   @test acting_group(lc)==H
   @test x in lc
   C = centralizer(G,x)[1]
   @test order(C)==64

   cc = conjugacy_class(G,x)
   @test x^G[2] in collect(cc)
   @test representative(cc)==x
   @test parent(representative(cc))==G
   @test length(cc)==index(G,C)

   cc = conjugacy_class(G,H)
   @test H^G[2] in collect(cc)
   @test representative(cc)==H
   @test length(cc)==index(G,normalizer(G,H)[1])
   @test rand(cc) in collect(cc)

   x = G([1,z,0,1])
   y = G([1,0,0,z+1])
   H = matrix_group([x])
   @test gens(H)==[x]
   K = H^y
   @test gens(K)==[x^y]
   @test !isdefined(K,:X)


   G = GL(2,3)
   @test length(conjugacy_classes(G))==8
   @test length(@inferred subgroup_classes(G))==16
   @test length(@inferred maximal_subgroup_classes(G))==3
end

@testset "centralizers in matrix groups" begin
   # Oscar computes the centralizer and its order
   G = GL(6, 2)
   x = gen(G, 1)
   C, emb = centralizer(G, x)
   @test emb isa Oscar.GAPGroupEmbedding
   @test order(C) == 10321920
   @test !isdefined(C, :X)

   # GAP computes the centralizer
   U, _ = sylow_subgroup(GL(4, 2), 2)
   x = gen(U, 1)
   C, emb = centralizer(U, x)
   @test emb isa Oscar.GAPGroupEmbedding
   @test isdefined(C, :X)
   @test order(C) == 16
end

@testset "Jordan structure" begin
   F = GF(3, 1)
   R,t = polynomial_ring(F,:t)
   G = GL(9,F)

   L_big = [
        [(t-1,3), (t^2+1,1), (t^2+1,2)],
        [(t^9 + t^7 + 2*t^6 + t^5 + 2*t^4 + t^3 + 2*t^2 + 2*t + 1, 1)],
        [(t-2,9)]
       ]
   @testset for L in L_big
      x = cat([generalized_jordan_block(a...) for a in L]..., dims=(1,2))
   # TODO: the change_base_ring is necessary, otherwise the equality between polynomials does not work
      @test MSet([(change_base_ring(F,f[1]),f[2]) for f in pol_elementary_divisors(x) ])==MSet([(change_base_ring(F,f[1]),f[2]) for f in L])
      @test MSet([(change_base_ring(F,f[1]),f[2]) for f in pol_elementary_divisors(G(x)) ])==MSet([(change_base_ring(F,f[1]),f[2]) for f in L])
      s, u = multiplicative_jordan_decomposition(G(x))
      @test parent(s)==G
      @test parent(u)==G
      @test is_coprime(order(s),3)
      @test isone(u) || is_perfect_power_with_data(order(u))[2]==3
      @test is_semisimple(s)
      @test is_unipotent(u)
      @test s*u==G(x)
      @test s*u==u*s

      z = matrix(rand(G))
      x = z^-1*x*z
      a,b = generalized_jordan_form(x)
      @test b^-1*a*b==x
      z = matrix(rand(G))
      @test generalized_jordan_form(z^-1*x*z)[1]==a
      @test generalized_jordan_form(a)[1]==a
   end

   x = one(G)
   @test is_semisimple(x) && is_unipotent(x)

   F,z = finite_field(5,3,"z")
   G = GL(6,F)
   R,t = polynomial_ring(F,:t)
   f = t^3+t*z+1
   x = generalized_jordan_block(f,2)
   @test generalized_jordan_block(f,2)==hvcat((2,2),companion_matrix(f),identity_matrix(F,3),zero_matrix(F,3,3),companion_matrix(f))
   @testset for i in [2,4,42,62]
      y = Oscar._elem_given_det(G(x),z^i)
      @test x*y==y*x
      @test det(y)==z^i
   end
   @test_throws ErrorException Oscar._elem_given_det(G(x),z)

   @testset "Low-level methods in linear_centralizer.jl" begin
      @test Oscar._SL_order(3,ZZRingElem(8))== ZZRingElem(div(prod([8^3-8^i for i in 0:2]),7))
      @test Oscar._SL_order(4, GF(3, 1))== ZZRingElem(div(prod([3^4-3^i for i in 0:3]),2))
      L = Oscar._gens_for_GL(1,GF(7, 1))
      @test length(L)==1
      @test L[1]^2 !=1 && L[1]^3 !=1
      L = Oscar._gens_for_GL(4,GF(2, 2))
      @test length(L)==2
      @test matrix_group(L...)==GL(4,GF(2, 2))
      L = Oscar._gens_for_SL(5,GF(3, 1))
      @test matrix_group(L...)==SL(5,GF(3, 1))
      L = Oscar._gens_for_GL(5,GF(2, 1))
      @test length(L)==2
      @test matrix_group(L...)==GL(5,GF(2, 1))
      _,t = polynomial_ring(GF(3, 1),:t)
      f = t^2+t-1
      L = Oscar._gens_for_GL_matrix(f,2,GF(3, 1); D=2)
      @test length(L)==2
      @test nrows(L[1])==8
      @test L[1]^8==1
      @test L[2]^3==1
      @test order(matrix_group(L...))==order(GL(2,9))
      L = Oscar._gens_for_SL_matrix(f,2,GF(3, 1); D=2)
      @test length(L)==3
      @test nrows(L[1])==8
      @test L[1]^8==1
      @test L[2]^3==1
      @test order(matrix_group(L...))==div(order(GL(2,9)),2)
      x = cat([generalized_jordan_block(f,n) for n in [1,1,1,2,2,3]]..., dims=(1,2))
      L,c = Oscar._centr_block_unipotent(f,GF(3, 1),[1,1,1,2,2,3])
      @testset for l in L
         @test l*x==x*l
      end
      @test c==order(GL(3,9))*order(GL(2,9))*8*BigInt(9)^32
   end
end

@testset "isometry group" begin
   q = quadratic_space(QQ,QQ[2 1; 1 2])
   L = lattice(q, QQ[1 0; 0 1])
   G = isometry_group(L)
   @test order(G) == 12
   @test isometry_group(L) == orthogonal_group(L)
   L = lattice(q, QQ[1 0; 0 1]) # avoid caching
   @test isometry_group(L, depth = 1, bacher_depth = 0) == orthogonal_group(L)
   # L = lattice(q, QQ[0 0; 0 0]; is_basis=false)
   # @test order(isometry_group(L)) == 1

   Qx, x = polynomial_ring(QQ, :x, cached = false)
   f = x^2-2;
   K, a = number_field(f)
   D = matrix(K, 3, 3, [2, 0, 0, 0, 1, 0, 0, 0, 7436]);
   gens = [[13, 0, 0], [156*a+143, 0, 0], [3//2*a+5, 1, 0], [3//2*a+5, 1, 0], [21//2*a, 0, 1//26], [21//2*a, 0, 1//26]]
   L = quadratic_lattice(K, gens, gram = D)
   G = orthogonal_group(L)
   g = -identity_matrix(K, 3)
   @test g in G
end

@testset "deepcopy" begin
   g = general_linear_group(2, 4)

   m = MatGroupElem(g, gen(g, 1).X);  # do not call `show`!
   @test isdefined(m, :X)
   @test ! isdefined(m, :elm)
   c = deepcopy(m);
   @test isdefined(c, :X)
   @test ! isdefined(c, :elm)
   @test GapObj(c) == GapObj(m)

   m = MatGroupElem(g, matrix(gen(g, 1)), gen(g, 1).X)
   @test isdefined(m, :X)
   @test isdefined(m, :elm)
   c = deepcopy(m);
   @test isdefined(c, :X)
   @test isdefined(c, :elm)
   @test GapObj(c) == GapObj(m)
   @test matrix(c) == matrix(m)

   m = MatGroupElem(g, matrix(gen(g, 1)))
   @test ! isdefined(m, :X)
   @test isdefined(m, :elm)
   c = deepcopy(m);
   @test ! isdefined(c, :X)
   @test isdefined(c, :elm)
   @test matrix(c) == matrix(m)

   @test deepcopy([one(g)]) == [one(g)]
end

@testset "matrix action on vectors" begin
   for R in [ZZ, QQ, GF(2,2)]
     T = elem_type(R)
     mat = matrix(R, [1 0; 0 1])
     G = matrix_group([mat])
     h = gen(G, 1)
     v = [R(x) for x in [1, 1]]
     @test v * h isa Vector{T}
     @test v * h == v * mat
     @test h * v isa Vector{T}
     @test h * v == mat * v
   end
end

@testset "hashing matrix elements" begin
   matrices = [matrix(ZZ, [0 -1; 1 -1]), matrix(ZZ, [0 1; 1 0])]
   G = matrix_group(matrices)
   A = matrix(ZZ, [1 -1; 0 -1])
   B = matrix(ZZ, [-1 0; -1 1])
   C = G([1 0; 0 1])

   @test hash(C) == hash(one(G))
   @test hash(G(A)) == hash(G(A))
end
