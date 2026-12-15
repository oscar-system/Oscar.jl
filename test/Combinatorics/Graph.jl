@testset "Graphs" begin
    @testset "core functionality" begin
        g = Graph{Directed}(5)
        @test n_vertices(g) == 5
        @test n_edges(g) == 0
        @test vertices(g) == 1:5
        add_edge!(g, 1, 2)
        @test n_edges(g) == 1
        @test has_edge(g, 1, 2)
        h = copy(g)
        rem_edge!(g, 1, 2)
        @test n_edges(g) == 0
        @test n_edges(h) == 1
        @test !has_edge(g, 1, 2)
        @test has_edge(h, 1, 2)
        @test add_vertex!(g)
        @test n_vertices(g) == 6
        @test n_vertices(h) == 5
        @test has_vertex(g, 6)
        @test !has_vertex(h, 6)
        rem_vertex!(g, 1)
        @test n_vertices(g) == 5
        @test has_vertex(g, 1)
        @test !has_vertex(g, 6)
        @test add_vertices!(g, 5) == 5
        @test n_vertices(g) == 10
        @test vertices(g) == 1:10
        @test rem_vertices!(g, [2, 4, 6, 11])
        @test n_vertices(g) == 7
        @test vertices(g) == 1:7

        @test degree(g) == zeros(Int,7)
        @test indegree(g) == zeros(Int,7)
        @test outdegree(g) == zeros(Int,7)
        @test degree(g,2) == 0

        g = Graph{Directed}(4)
        add_edge!(g, 1, 2)
        add_edge!(g, 2, 3)
        add_edge!(g, 3, 1)
        @test signed_incidence_matrix(g) == Matrix([-1 0 1; 1 -1 0; 0 1 -1; 0 0 0])

        @test indegree(g) == [1,1,1,0]
        @test outdegree(g) == [1,1,1,0]

        @test indegree(g, 1) == 1
        @test outdegree(g, 1) == 1

        # Check bulk degree properties on a directed graph with unequal
        # in-degrees and out-degrees.
        g = Graph{Directed}(4)
        add_edge!(g, 1, 2)
        add_edge!(g, 1, 3)
        add_edge!(g, 3, 2)
        @test degree(g) == [2, 0, 1, 0]
        @test indegree(g) == [0, 2, 1, 0]
        @test outdegree(g) == [2, 0, 1, 0]
        @test degree(g, 1) == 2
        @test degree(g, 2) == 0
        @test degree(g, 3) == 1
        @test indegree(g, 2) == 2
        @test outdegree(g, 1) == 2

        # Check the undirected degree property as well.
        g = Graph{Undirected}(4)
        add_edge!(g, 1, 2)
        add_edge!(g, 1, 3)
        @test degree(g) == [2, 1, 1, 0]
        @test degree(g, 1) == 2

        e = Edge(1,2)
        @test 1 in e
        @test 2 in e
        @test !(3 in e)
    end

    triangle = simplex(2)
    c = cube(3)
    cr = cross_polytope(3)
    pos = convex_hull([0 0 0; 1 0 0], [0 1 0; 0 0 1])
    pl = convex_hull([0 0 0; 1 0 0], nothing, [0 1 1])
    egtriangle = vertex_edge_graph(triangle)
    dgtriangle = dual_graph(triangle)
    egcube = vertex_edge_graph(c)
    dgcube = dual_graph(c)
    egcr = vertex_edge_graph(cr)
    egpos = vertex_edge_graph(pos)
    egpl = vertex_edge_graph(pl)
    egplc = vertex_edge_graph(pl, modulo_lineality=true)

    @testset "graphs from polytopes" begin
        @test n_vertices(egtriangle) == 3
        @test n_edges(egtriangle) == 3
        @test n_vertices(dgtriangle) == 3
        @test n_edges(dgtriangle) == 3
        @test n_vertices(egcube) == 8
        @test n_edges(egcube) == 12
        @test n_vertices(dgcube) == 6
        @test n_edges(dgcube) == 12

        @test is_isomorphic(dgtriangle, egtriangle)

        @test is_isomorphic(egcr, dgcube)
        @test !is_isomorphic(egcr, egcube)

        # unbounded examples
        @test n_vertices(egpos) == 2
        @test n_edges(egpos) == 1

        @test n_vertices(egpl) == 0
        @test n_edges(egpl) == 0
        @test n_vertices(egplc) == 2
        @test n_edges(egplc) == 1

        @test incidence_matrix(egtriangle) == incidence_matrix([[1,2],[1,3],[2,3]])

        @test is_isomorphic(dual_graph(convex_hull([0 0 0; 1 0 0], nothing, [0 1 0])), Graph{Undirected}(2))
        @test is_isomorphic(dual_graph(convex_hull([0 0 0], [0 0 1; 0 1 0; 1 0 0])), complete_graph(3))
        g = dual_graph(convex_hull([0 0 0; 1 0 0], [0 0 1; 0 1 0]))
        @test n_vertices(g) == 4
        @test n_edges(g) == 5

        @test egtriangle == graph_from_edges(triangle)
        @test egcube == graph_from_edges(c)
        @test egpl == graph_from_edges(pl)
        @test egplc == graph_from_edges(pl, modulo_lineality=true)
    end

    @testset "isomorphic" begin
        g = Graph{Directed}(5)
        add_edge!(g, 1, 2)
        add_edge!(g, 2, 3)
        add_edge!(g, 3, 1)

        gg = Graph{Directed}(5)
        add_edge!(gg, 3, 5)
        add_edge!(gg, 5, 4)
        @test !is_isomorphic(g, gg)

        add_edge!(gg, 3, 4)
        @test !is_isomorphic(g, gg)

        rem_edge!(gg, 3, 4)
        add_edge!(gg, 4, 3)
        @test is_isomorphic(g, gg)

        G = matrix(ZZ, 3, 3, [0,1,0,1,0,1,0,1,0])
        J = [2,3,1]
        H = G[J,J]
        b, I = Oscar._is_equal_up_to_permutation_with_permutation(G, H)
        @assert G[I,I] == H

        gc = complete_graph(3)
        gcc = complete_graph(3)
        gc2 = complete_graph(2)
        @test gc == gcc
        @test hash(gc) == hash(gcc)
        @test gc2 != gc
        d = Dict(gc=>1)
        d[gcc] = 2
        d[gc2] = 3
        @test length(keys(d)) == 2
        @test d[gc] == 2

        label!(gc,  nothing, Dict(1=>5,2=>7,3=>11))
        label!(gcc, nothing, Dict(1=>5,2=>7,3=>11))
        @test gc == gcc
        gcc.label[1] = 13
        @test gc != gcc

        @test g != gg

        is_iso, perm = is_isomorphic_with_permutation(g,gg)
        @test is_iso
        gp = graph_from_adjacency_matrix(Directed, adjacency_matrix(g)[perm,perm])
        @test gp == gg
        @test hash(gp) == hash(gg)
    end

    @testset "connectivity" begin
        g = Graph{Directed}(5)
        @test !is_weakly_connected(g)
        @test !is_strongly_connected(g)
        @test length(weakly_connected_components(g)) == 5
        @test length(strongly_connected_components(g)) == 5

        add_edge!(g, 1, 2)
        add_edge!(g, 2, 3)
        add_edge!(g, 3, 1)
        add_edge!(g, 3, 4)
        add_edge!(g, 5, 3)
        @test is_weakly_connected(g)
        @test !is_strongly_connected(g)
        @test length(weakly_connected_components(g)) == 1
        @test length(strongly_connected_components(g)) == 3

        add_edge!(g, 4, 5)
        @test is_weakly_connected(g)
        @test is_strongly_connected(g)
        @test length(weakly_connected_components(g)) == 1
        @test length(strongly_connected_components(g)) == 1
        @test diameter(g) == 4

        g = Graph{Undirected}(5)
        @test !is_connected(g)
        @test connectivity(g) == 0
        @test length(connected_components(g)) == 5

        add_edge!(g, 1, 2)
        add_edge!(g, 2, 3)
        add_edge!(g, 1, 3)
        add_edge!(g, 4, 5)
        @test !is_connected(g)
        @test connectivity(g) == 0
        @test length(connected_components(g)) == 2

        add_edge!(g, 3, 5)
        @test is_connected(g)
        @test connectivity(g) == 1
        @test length(connected_components(g)) == 1
        @test diameter(g) == 3

        @test shortest_path_dijkstra(g, 1, 5) == [1, 3, 5]
        @test_throws ArgumentError shortest_path_dijkstra(g, 1, 6)
        @test_throws ArgumentError shortest_path_dijkstra(g, 7, 1)
    end

    @testset "errors" begin
        g = Graph{Undirected}(1)
        @test !add_edge!(g,1,2)
    end

    @testset "graph_from_edges" begin
        x1 = [[5,6],[7,8],[11,12]]
        G1 = graph_from_edges(x1)

        @test n_vertices(G1) == 12
        @test n_edges(G1) == 3

        x2 = [[11,3],[3,5],[4,5],[2,4],[2,3]]
        G2 = graph_from_edges(Undirected, x2, 13)

        @test n_vertices(G2) == 13
        @test n_edges(G2) == 5

        ei = edges(G2)
        @test length(ei) == 5

        ee = collect(ei)
        @test length(ei) == 0
        @test collect(ei) == Edge[]

        GG2 = graph_from_edges(Undirected, ee, 13)
        @test is_isomorphic(G2, GG2)
    end

      @testset "graph_from_labeled_edges" begin
        G1 = graph_from_edges([[1, 2], [3, 4]])
        vertex_labels = Dict(1 => 2, 3 => 4)
        label!(G1, nothing, vertex_labels; name=:color)
        @test_throws ArgumentError G1.color[1, 2]
        @test G1.color[1] == 2

        edge_labels = Dict((1, 2) => 1, (3, 4) => 2)
        label!(G1, edge_labels, nothing; name=:color)
        @test G1.color[1, 2] == 1
        @test G1.color[1] == 2
        
        edge_labels = Dict((5, 6) => 4, (7, 8) => 3)
        G2 = graph_from_labeled_edges(edge_labels)
        @test G2.label[6, 5] == G2.label[5, 6] == 4
        @test_throws ArgumentError G2.label[6, 7]
        @test_throws ArgumentError G2.label[6]
        label!(G2, nothing, Dict(1 => 1))
        @test G2.label[1] ==  1
        @test G2.label[6, 5] == G2.label[5, 6] == 4

        vertex_labels = Dict(9 => 10)
        @test_throws ArgumentError graph_from_labeled_edges(Directed, edge_labels, vertex_labels)

        edge_labels = Dict{NTuple{2, Int}, QQFieldElem}((5, 6) => 3//4, (7, 8) => 3)
        vertex_labels = Dict{Int, QQFieldElem}(3 => 1//4, 9 => 10)
        G3 = graph_from_labeled_edges(Directed, edge_labels, vertex_labels; n_vertices=9)
        @test_throws ArgumentError G3.label[10]
        @test_throws ArgumentError G3.label[6, 5]
        @test G3.label[7, 8] == 3
        @test G3.label[9] == 10
        @test G3.label[1] == 0
        @test labelings(G3) == [:label]
        @test G3.label[5, 6] isa QQFieldElem
        @test G3.label[3] isa QQFieldElem
        
        vertex_labels[5] = 3
        edge_labels[2, 3] = 4
        @test_throws ArgumentError label!(G1, nothing, vertex_labels)
        @test_throws ArgumentError label!(G1, edge_labels, vertex_labels)
        @test_throws ArgumentError label!(G1, edge_labels, nothing)
    end
  
    @testset "adjacency_matrix laplacian_matrix" begin
      G0 = Graph{Directed}(3)
      add_edge!(G0,1,2)
      add_edge!(G0,1,3)
      @test matrix(ZZ, adjacency_matrix(G0)) == matrix(ZZ, [0 1 1; 0 0 0; 0 0 0])
      @test laplacian_matrix(G0) == matrix(ZZ, [2 -1 -1; 0 0 0; 0 0 0])
      G1 = vertex_edge_graph(cube(2))
      @test matrix(ZZ, adjacency_matrix(G1)) == matrix(ZZ, [0 1 1 0; 1 0 0 1; 1 0 0 1; 0 1 1 0])
      @test laplacian_matrix(G1) == matrix(ZZ, [2 -1 -1 0; -1 2 0 -1; -1 0 2 -1; 0 -1 -1 2])
    end

    @testset "is_bipartite" begin
      G0 = Graph{Undirected}(3)
      add_edge!(G0,1,2)
      add_edge!(G0,1,3)
      add_edge!(G0,2,3)
      @test is_bipartite(G0) == false

      G1 = graph_from_edges([[1,2],[2,3],[3,4]])
      @test is_bipartite(G1) == true
    end

    @testset "maximal_cliques" begin
      G = complete_bipartite_graph(2, 2)
      @test maximal_cliques(G) == Set{Set{Int}}(Set.([[1, 3], [1, 4], [2, 3], [2, 4]]))
    end

    @testset "is_acyclic" begin
      G = graph_from_edges(Directed, [[1, 2], [2, 3], [3, 1]])
      @test !is_acyclic(G)
      rem_edge!(G, 3, 1)
      @test is_acyclic(G)
    end

    @testset "subgraph" begin
      G = graph_from_edges(Directed, [[1, 2], [2, 3], [3, 1]])
      sg = induced_subgraph(G, [1, 2])
      @test ne(sg) == 1
      @test nv(sg) == 2
      @test sg isa Graph{Directed}
      G2 = complete_bipartite_graph(3, 3)
      sg2 = induced_subgraph(G2, [1, 2, 3])
      @test ne(sg2) == 0
      @test nv(sg2) == 3

      G3 = graph_from_labeled_edges(Undirected, Dict((1, 2) => 4, (2, 3) => 5, (1, 3) => 6), Dict(3 => 9); name=:color)
      sg3 = induced_subgraph(G3, [3, 2])
      @test ne(sg3) == 1
      @test nv(sg3) == 2
      @test sg3.color[2] == 9
      @test sg3.vertexlabels[2] == 3
      @test sg3.color[1,2] == G3.color[2,3] == 5

      @test sg3 == induced_subgraph(G3, [3, 2])
      @test sg3 != induced_subgraph(G3, [3, 1])
      @test hash(sg3) == hash(induced_subgraph(G3, [3, 2]))

      G4 = complete_graph(4)
      label!(G4,nothing,Dict(1=>"first",2=>"second",3=>"third",4=>"fourth"), name=:vertexlabels)
      sg4 = induced_subgraph(G4, [2,4])
      @test sg4.vertexlabels[1] == "second"
      @test sg4.vertexlabels[2] == "fourth"
    end

    @testset "cycle_graph" begin
      G = cycle_graph(4)
      @test n_vertices(G) == 4
      @test n_edges(G) == 4
      @test degree(G) == fill(2,4)
    end

    @testset "petersen_graph" begin
      P = petersen_graph()
      @test n_vertices(P) == 10
      @test n_edges(P) == 15
      @test degree(P) == fill(3,10)
    end
    
    @testset "clebsch_graph" begin
      C = clebsch_graph()
      @test n_vertices(C) == 16
      @test n_edges(C) == 40
      @test degree(C) == fill(5,16)
    end

    @testset "automorphism group" begin
      # edge-labeled: triangle with two equal edges, one different
      # edges (1,2)=1, (2,3)=1, (1,3)=2 → only (1,2) swap preserves labels
      g = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (1,3)=>2))
      gens = automorphism_group_generators(g; label=:label)
      @test length(gens) == 1
      ag = automorphism_group(g; label=:label)
      @test order(ag) == 2

      # fully symmetric edge labels → full automorphism group
      g_sym = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (1,3)=>1))
      @test order(automorphism_group(g_sym; label=:label)) == order(automorphism_group(g_sym))
    end

    @testset "disjoint automorphism" begin
      P = petersen_graph()
      @test !has_disjoint_automorphisms(P)
      @test_throws ArgumentError disjoint_automorphisms(P)

      C = clebsch_graph()
      @test has_disjoint_automorphisms(C)
      a,b = disjoint_automorphisms(C)
      @test !is_one(a)
      @test !is_one(b)
      @test fixed_points(a) == moved_points(b)
      @test fixed_points(b) == moved_points(a)
    end

    @testset "graph isomorphism" begin
      G1_empty = graph(Undirected, 0)
      G2_empty = graph(Undirected, 0)
      @test is_isomorphic(G1_empty, G2_empty) == true

      G1_one = graph(Undirected, 1)
      G2_one = graph(Undirected, 1)
      @test is_isomorphic(G1_one, G2_one) == true
      @test is_isomorphic(G1_empty, G2_one) == false

      G1_two = graph(Undirected, 2)
      G2_two = graph(Undirected, 2)
      @test is_isomorphic(G1_two, G2_two) == true
      @test is_isomorphic(G1_two, G2_one) == false
      
      #vertex indistinguishable, edge indistinguishable
      G1 = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (3,4)=>1, (4,5)=>1, (5,1)=>1,
                                         (1,3)=>2, (3,5)=>2, (5,2)=>2, (2,4)=>2, (4,1)=>2))
      G2 = graph_from_labeled_edges(Dict((1,2)=>2, (2,3)=>2, (3,4)=>2, (4,5)=>2, (5,1)=>2,
                                         (1,3)=>1, (3,5)=>1, (5,2)=>1, (2,4)=>1, (4,1)=>1))
      G3 = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (3,1)=>1, (4, 5)=>1,
                                         (1,4)=>2, (1,5)=>2, (2,4)=>2, (2,5)=>2, (3,4)=>2, (3,5)=>2))
      G1_hash = Oscar._canonical_hash(G1; label=:label, vertex_distinguishable=false, edge_distinguishable=false)
      G2_hash = Oscar._canonical_hash(G2; label=:label, vertex_distinguishable=false, edge_distinguishable=false)
      @test G1_hash == G2_hash
      G3_hash = Oscar._canonical_hash(G3; label=:label, vertex_distinguishable=false, edge_distinguishable=false)
      @test G3_hash != G1_hash
      
      #vertex indistinguishable, edge distinguishable
      G1 = graph_from_labeled_edges(Dict((1,2)=>3, (2,3)=>5, (3,1)=>7))
      G2 = graph_from_labeled_edges(Dict((3,1)=>3, (1,2)=>5, (2,3)=>7))
      G3 = graph_from_labeled_edges(Dict((4,5)=>3, (5,6)=>5, (6,4)=>8))
      @test Oscar._canonical_hash(G1; label=:label, vertex_distinguishable=false) == Oscar._canonical_hash(G2; label=:label, vertex_distinguishable=false)
      @test Oscar._canonical_hash(G1; label=:label, vertex_distinguishable=false) != Oscar._canonical_hash(G3; label=:label, vertex_distinguishable=false)
      
      #vertex distinguishable, edge indistinguishable
      G1 = graph(Undirected, 2)
      add_edge!(G1, 1, 2)
      G2 = graph(Undirected, 2)
      add_edge!(G2, 1, 2)
      G3 = graph(Undirected, 3)
      add_edge!(G3, 1, 2)
      label!(G1, nothing, Dict(1=>1, 2=>2))
      label!(G2, nothing, Dict(1=>2, 2=>1))
      label!(G3, nothing, Dict(1=>1, 2=>2, 3=>3))

      @test Oscar._canonical_hash(G1; label=:label, edge_distinguishable=false) == Oscar._canonical_hash(G2; label=:label, edge_distinguishable=false)
      @test Oscar._canonical_hash(G1; label=:label, edge_distinguishable=false) != Oscar._canonical_hash(G3; label=:label, edge_distinguishable=false)
      
      #vertex distinguishable, edge distinguishable
      G1 = graph_from_labeled_edges(Dict((1,2)=>3, (2,3)=>5, (3,1)=>7), Dict(1=>1, 2=>3, 3=>3))
      G2 = graph_from_labeled_edges(Dict((2,3)=>3, (3,1)=>5, (1,2)=>7), Dict(2=>1, 3=>3, 1=>3))
      G3 = graph_from_labeled_edges(Dict((4,5)=>3, (5,6)=>5, (6,4)=>8), Dict(4=>1, 5=>2, 6=>4))
      @test Oscar._canonical_hash(G1; label=:label) == Oscar._canonical_hash(G2; label=:label)
      @test Oscar._canonical_hash(G1; label=:label) != Oscar._canonical_hash(G3; label=:label)

      let	
        # the canonical hash must not depend on the order in which the labels are stored internally
        g = graph_from_labeled_edges(
                                     Dict((1, 10) => 1),
                                     Dict(i => i for i in 1:22);
                                     n_vertices=22,
                                    )

        p = collect(1:22)
        p[11], p[19] = p[19], p[11]
        h = on_graph(g, perm(p))
        @test Oscar._canonical_hash(g; label=:label) == Oscar._canonical_hash(h; label=:label)
      end
    end

    @testset "_canonical_perm with labels" begin
      G1 = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (3,4)=>1, (4,5)=>1, (5,1)=>1,
                                         (1,3)=>2, (3,5)=>2, (5,2)=>2, (2,4)=>2, (4,1)=>2))
      G2 = graph_from_labeled_edges(Dict((1,2)=>2, (2,3)=>2, (3,4)=>2, (4,5)=>2, (5,1)=>2,
                                         (1,3)=>1, (3,5)=>1, (5,2)=>1, (2,4)=>1, (4,1)=>1))

      p1 = Oscar._canonical_perm(G1; label=:label, edge_distinguishable=false, vertex_distinguishable=false)
      p2 = Oscar._canonical_perm(G2; label=:label, edge_distinguishable=false, vertex_distinguishable=false)

      @test on_graph(G1, inv(perm(symmetric_group(5), p2)) * perm(symmetric_group(5), p1)) == G2
      
      G1 = graph_from_labeled_edges(Dict((1,2)=>3, (2,3)=>5, (1,3)=>7, (3,4)=>9), Dict(1=>1, 2=>2, 3=>3, 4=>2))
      G2 = graph_from_labeled_edges(Dict((1,2)=>3, (2,3)=>7, (1,3)=>5, (3,4)=>9), Dict(1=>2, 2=>1, 3=>3, 4=>2))
      p1 = Oscar._canonical_perm(G1; label=:label)
      p2 = Oscar._canonical_perm(G2; label=:label)

      @test on_graph(G1, inv(perm(symmetric_group(4), p2)) * perm(symmetric_group(4), p1)) == G2

      # 4-edge-colorings of K5 whose _canonical_hash collides (seed 42) although
      # they are not isomorphic, even up to renaming colors
      G1 = graph_from_labeled_edges(Dict((1,4)=>1, (3,4)=>1, (4,5)=>2, (1,2)=>3, (1,3)=>3, (2,3)=>3,
                                         (1,5)=>4, (2,4)=>4, (2,5)=>4, (3,5)=>4))
      G2 = graph_from_labeled_edges(Dict((1,4)=>1, (1,5)=>1, (2,5)=>1, (3,5)=>1, (2,4)=>2,
                                         (1,2)=>3, (1,3)=>3, (2,3)=>3, (3,4)=>4, (4,5)=>4))
      @test !is_isomorphic(G1, G2; label=:label, vertex_distinguishable=false, edge_distinguishable=false)

      # isomorphic after permuting vertices and renaming edge colors
      G1 = graph_from_labeled_edges(Dict((1,2)=>1, (1,3)=>2, (1,4)=>3, (1,5)=>2, (2,3)=>3,
                                         (2,4)=>2, (2,5)=>2, (3,4)=>1, (3,5)=>1, (4,5)=>1))
      G2 = graph_from_labeled_edges(Dict((1,2)=>2, (1,3)=>2, (1,4)=>3, (1,5)=>3, (2,3)=>3,
                                         (2,4)=>1, (2,5)=>2, (3,4)=>2, (3,5)=>1, (4,5)=>3))
      @test is_isomorphic(G1, G2; label=:label, vertex_distinguishable=false, edge_distinguishable=false)

      # vertex labels only
      G1 = graph_from_edges([[1,2], [2,3]])
      G2 = graph_from_edges([[1,2], [2,3]])
      label!(G1, nothing, Dict(1=>1, 2=>2, 3=>1))
      label!(G2, nothing, Dict(1=>2, 2=>1, 3=>2))
      @test !is_isomorphic(G1, G2; label=:label)

      # edge labels
      G1 = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>1, (3,4)=>2))
      G2 = graph_from_labeled_edges(Dict((1,2)=>2, (2,3)=>2, (3,4)=>1))
      @test !is_isomorphic(G1, G2; label=:label)
      @test is_isomorphic(G1, G2; label=:label, edge_distinguishable=false)

      # vertex and edge labels
      G1 = graph_from_labeled_edges(Dict((1,2)=>1, (2,3)=>2), Dict(1=>1, 2=>1, 3=>2))
      G2 = graph_from_labeled_edges(Dict((1,2)=>5, (2,3)=>7), Dict(1=>4, 2=>4, 3=>9))
      @test !is_isomorphic(G1, G2; label=:label)
      @test !is_isomorphic(G1, G2; label=:label, edge_distinguishable=false)
      @test is_isomorphic(G1, G2; label=:label, vertex_distinguishable=false, edge_distinguishable=false)
    end

    @testset "on_graph" begin
      id = perm(3, [1, 2, 3])

      # identity permutation gives equal graph
      G = graph_from_edges(Directed, [[1, 2], [2, 3]])
      @test on_graph(G, id) == G

      # applying a permutation relabels edges
      p = perm(3, [2, 1, 3])  # (1,2)
      H = on_graph(G, p)
      @test n_vertices(H) == n_vertices(G)
      @test n_edges(H) == n_edges(G)
      @test has_edge(H, 2, 1)
      @test has_edge(H, 1, 3)
      @test !has_edge(H, 1, 2)
      @test !has_edge(H, 2, 3)

      # applying an automorphism gives an isomorphic graph
      K4 = complete_graph(4)
      S4 = symmetric_group(4)
      q = perm(S4, [2, 3, 4, 1])
      @test is_isomorphic(K4, on_graph(K4, q))

      # degree mismatch throws
      G2 = graph_from_edges(Directed, [[1, 2]])
      @test_throws ArgumentError on_graph(G2, perm(3, [2, 1, 3]))

      # labels are carried along
      GL = graph_from_labeled_edges(Directed, Dict((1, 2) => 10, (2, 3) => 20))
      label!(GL, nothing, Dict(1 => "red", 2 => "blue", 3 => "green"); name=:color)
      HL = on_graph(GL, p)
      @test HL.label[2, 1] == 10
      @test HL.label[1, 3] == 20
      @test HL.color[2] == GL.color[1]
    end

    @testset "permute_nodes!" begin
      p = perm(3, [2, 1, 3])  # (1,2)
      G = graph_from_edges(Directed, [[1, 2], [2, 3]])
      permute_nodes!(G, p)
      @test collect(edges(G)) == [ Edge(1, 3),  Edge(2, 1)]
      permute_nodes!(G, p)
      label!(G, Dict((1, 2) => 10, (2, 3) => 20), nothing)
      label!(G, nothing, Dict(1 => "red", 2 => "blue", 3 => "green"); name=:color)
      permute_nodes!(G, p)
      @test G.label[2, 1] == 10
      @test G.label[1, 3] == 20
      @test G.color[2] == "red"

      H = copy(G)
      permute_nodes!(H, p)
      @test G.label[1, 3] == H.label[2, 3]
    end

    @testset "graph_from_edge_orbits" begin
      G = @permutation_group(5, (1, 3), (1, 2)(3, 4))
      D = graph_from_edge_orbits(Directed, G, [[1, 2], [4, 5]], 5)
      @test n_vertices(D) == 5
      @test n_edges(D) == 12
      @test [outneighbors(D, i) for i in 1:5] ==
            [[2, 4, 5], [1, 3, 5], [2, 4, 5], [1, 3, 5], Int[]]

      # the undirected version interprets the orbit pairs as undirected edges
      U = graph_from_edge_orbits(Undirected, G, [[1, 2], [4, 5]], 5)
      @test n_vertices(U) == 5
      @test n_edges(U) == 8
      @test has_edge(U, 1, 2) && has_edge(U, 2, 1)
      @test has_edge(U, 4, 5)
      @test !has_edge(U, 1, 3)

      # a single edge is also accepted
      D2 = graph_from_edge_orbits(Directed, @permutation_group(3, ()), [3, 2], 3)
      @test n_vertices(D2) == 3
      @test n_edges(D2) == 1
      @test has_edge(D2, 3, 2)
      @test !has_edge(D2, 2, 3)

      # default n is the largest moved point
      D3 = graph_from_edge_orbits(Directed, @permutation_group(3, ()), [3, 2])
      @test n_vertices(D3) == 0
      @test n_edges(D3) == 0

      # the group may move points beyond n as long as 1:n is fixed setwise
      G4 = @permutation_group(5, (1, 2), (2, 3), (4, 5))
      D4 = graph_from_edge_orbits(Directed, G4, [[1, 2]], 3)
      @test n_vertices(D4) == 3
      @test n_edges(D4) == 6

      # input checks
      G5 = @permutation_group(3, ())
      @test_throws ArgumentError graph_from_edge_orbits(Directed, G5, [[1, 2], [3, 6, 5]], 3)
      @test_throws ArgumentError graph_from_edge_orbits(Directed, G5, [[1, 2], [3, -6]], 3)
      @test_throws ArgumentError graph_from_edge_orbits(Directed, G5, [[1, 2], [3, 6]], -1)
      @test_throws ArgumentError graph_from_edge_orbits(Directed, G5, [[1, 2], [3, 6]], 2)
    end
end
