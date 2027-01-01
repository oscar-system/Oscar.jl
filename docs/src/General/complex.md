# Complex Algorithms

On this page we will list some of the more involved algorithmic problems of
OSCAR which you may encounter in the background. For larger examples these may
not terminate, due to lack of memory or time. We will not go into the details
of the respective complexity, as there is sufficient literature.

Often there are several algorithms in OSCAR solving a particular problem, and
trying different alternatives may be worthwhile, as some algorithms may not
terminate, while others finish in an instant.

## Groebner and Standard Bases
A standard basis of an ideal is a generating set with special properties. A
standard basis is necessary for many (mathematical) low level operations from
commutative algebra.
- Ideal membership
- Radical of an ideal
- Kernel of a ring homomorphism
- Krull dimension of an ideal
- Primary decomposition and minimal primes
- Normalization of an affine algebra
- Free resolutions
- Fundamental invariants of a finite group

The cost depends heavily on the monomial ordering: `lex` is usually far more
expensive than `degrevlex`. `groebner_basis` and `standard_basis` accept an
`algorithm` keyword; over the rationals `:f4` and `:modular` are often faster
than the default, and for a zero-dimensional ideal `:fglm` computes a basis for
a cheap ordering first and converts it. `primary_decomposition` offers
`algorithm = :GTZ` and `:SY`, `minimal_primes` offers `:GTZ` and `:charSets`.

## Double Description
A polyhedron may be described as the convex hull of a finite set of points or
as the intersection of finitely many halfspaces. We omit the more complex cases
of unbounded or non-fulldimensional polyhedra here. Computing one description
from the other is done via double description algorithms. Many simple
algorithms on polyhedra need a double description.
- Equality of polyhedra
- Face lattice
- Lattice points
- Hilbert basis

## Triangulations
The number of triangulations of a point configuration grows exponentially with
the number of points, and all of them are enumerated by
- `all_triangulations` and `regular_triangulations`
- `secondary_polytope`

If one triangulation suffices, use `regular_triangulation`.

## Coset Enumeration
For a finitely presented group, the Todd–Coxeter algorithm enumerates the
cosets of a subgroup. It does not terminate if the index is infinite, and even
for finite index the intermediate coset table can be far larger than the
index. Coset enumeration is used for
- `order`, `is_finite` and `index` for an `FPGroup`
- `isomorphism(PermGroup, G)` for an `FPGroup` `G`
- Comparing elements of an `FPGroup` with `==`: this needs a faithful
  permutation representation or a normal form from a Knuth–Bendix rewriting
  system. The word problem is undecidable in general.

`maximal_abelian_quotient` always terminates and detects some infinite groups.
`low_index_subgroup_classes` finds finite quotients without enumerating the
whole group. If `G` is finite and other operations are needed, convert it once
with `isomorphism(PermGroup, G)` and work in the image.

## Permutation and Matrix Groups
The order of a permutation group and membership in it are computed in
polynomial time from a stabilizer chain (Schreier–Sims). Subgroups defined by a
property are instead found by a backtrack search through the group, which is
exponential in the worst case:
- `centralizer`, `normalizer` and `intersect`
- `is_conjugate_with_data` for elements and for subgroups
- Set stabilizers, `stabilizer(G, S, on_sets)`

Further problems combine many such steps:
- `subgroup_classes`
- `automorphism_group`, `is_isomorphic` and `isomorphism`
- `character_table` (Dixon–Schneider)

A finite matrix group is handled via a faithful permutation action, usually on
the vectors of the natural module. For ``n \times n`` matrices over a field
with ``q`` elements an orbit can have ``q^n - 1`` points. A matrix group over
the rationals or a number field is first mapped to a finite field. Both
conversions happen in the background for `order`, `is_finite` and the
functions above.

## Number Fields
- `maximal_order` avoids a complete factorization of the discriminant, but may
  have to factor parts of it. If the ramified primes are known, pass them as
  `ramified_primes`.
- `class_group` and `unit_group` use a subexponential relation search. By
  default the result is correct only under the Generalized Riemann
  Hypothesis; `class_group(O; GRH = false)` proves it, which can take much
  longer.
- `galois_group` uses Stauduhar's descent through subgroups of the symmetric
  group; the cost grows quickly with the degree.
  `set_verbosity_level(:GaloisGroup, 1)` shows progress.

## Lattice Enumeration
Short vectors of an integer lattice are found by Fincke–Pohst enumeration,
which is exponential in the rank. It is used by
- `short_vectors`, `minimum` and `kissing_number`
- `isometry_group` and `is_isometric` (Plesken–Souvignier); the keywords
  `depth` and `bacher_depth` may speed them up
- `genus_representatives`, which tests isometry repeatedly

## Omitted input sanity checks
Some input sanity checks are omitted on purpose, since they would be too
expensive to verify performance wise. We will continue to add to the following
list.
- Checking that the input for `subdivision_of_points` actually defines a proper
  polyhedral complex covering the convex hull of the given points.
