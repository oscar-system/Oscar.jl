# Notes for polymake users

OSCAR uses polymake for polyhedral geometry and parts of combinatorics,
via the Julia package
[Polymake.jl](https://github.com/oscar-system/Polymake.jl).
This page describes differences between polymake and OSCAR,
and translates a polymake session into OSCAR.

Not every polymake function has a counterpart in OSCAR.
If you need one that does not, you can call it directly,
see [Using polymake from OSCAR](@ref); in that case please also
[open an issue](https://github.com/oscar-system/Oscar.jl/issues),
so that we can add a proper OSCAR interface for it.

!!! note "Help wanted"
    This page is a start. Please tell us what is missing, see
    [Notes for users of other computer algebra systems](@ref).

## Differences in syntax

- Polymake's language is Perl, so variables start with `$`,
  every statement ends with `;`, and values are shown with `print`.
  In Julia, `P = cube(3)` assigns, and entering `P` or `f_vector(P)`
  shows the value, see [Semicolons and output](@ref).

- Properties become functions:
  `$p->VERTICES` is `vertices(P)`, `$p->N_VERTICES` is `n_vertices(P)`,
  `$p->SIMPLE` is `is_simple(P)`.
  Objects are constructed by functions, too:
  `new Polytope(POINTS=>[[1,0,0],[1,1,0],[1,0,1]])` is
  `convex_hull([0 0; 1 0; 0 1])`,
  and `new Cone(INPUT_RAYS=>[[1,0],[1,1]])` is `positive_hull([1 0; 1 1])`.

- There are no applications to switch between.
  `application "fan";` is not needed, `normal_fan(P)` is available
  directly, and so are matroids, graphs, and simplicial complexes.

- `help "cube";` is `?cube`, and `$p->VISUAL;` is `visualize(P)`.

- `save($p, "file.poly");` and `load("file.poly")` are
  `save("file.mrdi", P)` and `load("file.mrdi")`,
  see [Serialization](@ref serialization).

## Differences in semantics

- OSCAR (and Julia) is `1`-based, meaning that it counts from `1`, rather than
  from `0` like polymake. For most properties we have taken care of the
  translation but be aware that it might pop up at some point and generate
  confusion.

  For convenience, `Polymake.jl` provides `Polymake.to_one_based_indexing` and
  `Polymake.to_zero_based_indexing`.

- Polyhedra and polyhedral complexes in OSCAR are represented inhomogeneously,
  i.e. without the leading `1` for vertices or `0` for rays. Hence constructors
  take points, rays, and lineality generators separately.
  Similarly, a row `[b, a1, a2]` of polymake's `INEQUALITIES` encodes
  ``b + a_1 x_1 + a_2 x_2 \geq 0``,
  whereas OSCAR's `polyhedron(A, b)` encodes ``Ax \leq b``.
  The homogeneous coordinates are still visible when accessing the
  polymake object directly, as in the example above.

- Properties are computed on demand in both systems.
  A polymake object stores every property that has been computed;
  the OSCAR functions store their results in the wrapped polymake
  object in the same way, so calling `volume(P)` twice computes the
  volume only once.

- Many OSCAR functions return iterators over OSCAR objects instead of
  matrices, for example `vertices(P)` yields the vertices as vectors,
  `facets(P)` yields halfspaces, and `faces(P, 1)` yields the edges as
  polyhedra.
  Use `point_matrix(vertices(P))` for the matrix of vertices,
  and `facets(IncidenceMatrix, P)` for `$p->VERTICES_IN_FACETS`.

## A polymake session in OSCAR

The polymake session
```
polytope > $p = new Polytope(POINTS=>[[1,0,0],[1,1,0],[1,0,1],[1,1,1],[1,1/2,1/2]]);
polytope > print $p->N_VERTICES;
4
polytope > print $p->VERTICES;
1 0 0
1 1 0
1 0 1
1 1 1
polytope > print $p->F_VECTOR;
4 4
polytope > print $p->VOLUME;
1
```
corresponds to
```jldoctest
julia> P = convex_hull([0 0; 1 0; 0 1; 1 1; 1//2 1//2]);

julia> n_vertices(P)
4

julia> vertices(P)
4-element SubObjectIterator{PointVector{QQFieldElem}}:
 [0, 0]
 [1, 0]
 [0, 1]
 [1, 1]

julia> f_vector(P)
2-element Vector{ZZRingElem}:
 4
 4

julia> volume(P)
1
```
Both drop the point ``(\frac{1}{2}, \frac{1}{2})``, which is not a vertex
but an interior point, and OSCAR omits the leading `1` of polymake's
homogeneous coordinates.
