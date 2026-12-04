# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
tries to adhere to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

The following gives an overview of the changes compared to the previous releases. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

## [1.9.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.9.0) - 2026-12-02

### Algebraic Geometry

- [#6558](https://github.com/oscar-system/Oscar.jl/pull/6558) Improve Performance of Vinberg

### Combinatorics

#### Only changes experimental parts of OSCAR

- [#6207](https://github.com/oscar-system/Oscar.jl/pull/6207) Fixed bug in the matroid realization space code

#### Miscellaneous changes

- [#6137](https://github.com/oscar-system/Oscar.jl/pull/6137) Add `cycle_graph(::Int)`
- [#6304](https://github.com/oscar-system/Oscar.jl/pull/6304) `is_isomorphic` working for labeled graphs
- [#6504](https://github.com/oscar-system/Oscar.jl/pull/6504) Add induced_subcomplex for simplicial complexes
- [#6538](https://github.com/oscar-system/Oscar.jl/pull/6538) Add internal unchecked `add_edge` method for graphs

### Commutative Algebra

#### New features or extended functionality

- [#6168](https://github.com/oscar-system/Oscar.jl/pull/6168) Add generation of invariant polynomials via orbit sums for permutation groups
- [#6277](https://github.com/oscar-system/Oscar.jl/pull/6277) Add some SAGBI basis functionalities
- [#6380](https://github.com/oscar-system/Oscar.jl/pull/6380) Allow coefficient maps for Laurent polynomial rings

#### Fixed bugs that resulted in unexpected errors

- [#6281](https://github.com/oscar-system/Oscar.jl/pull/6281) Fix unexpected errors in `is_canonically_isomorphic`

#### Miscellaneous changes

- [#6264](https://github.com/oscar-system/Oscar.jl/pull/6264) Support monomial bases and homogeneous components for gradings with torsion
- [#6319](https://github.com/oscar-system/Oscar.jl/pull/6319) Implement determinants of complexes
- [#6330](https://github.com/oscar-system/Oscar.jl/pull/6330) Add torus_saturation via Bayer's method
- [#6477](https://github.com/oscar-system/Oscar.jl/pull/6477) Fix an issue with free resolutions of subquotients that are free in disguise
- [#6505](https://github.com/oscar-system/Oscar.jl/pull/6505) Make `free_resolution` with `length = 0` return a length-zero resolution (it used to compute the full resolution, use `length = PosInf()` for that instead)
- [#6518](https://github.com/oscar-system/Oscar.jl/pull/6518) Add `comprehensive_groebner_system`

### Cryptography

- [#6236](https://github.com/oscar-system/Oscar.jl/pull/6236) Unbalanced Oil and Vinegar implementation
- [#6494](https://github.com/oscar-system/Oscar.jl/pull/6494) Learning with errors encryption scheme
- [#6530](https://github.com/oscar-system/Oscar.jl/pull/6530) Add hash-based signature schemes

### F-Theory Tools

#### Performance improvements or improved testing

- [#6151](https://github.com/oscar-system/Oscar.jl/pull/6151) Improve FTheoryTools performance and model-data safety
- [#6162](https://github.com/oscar-system/Oscar.jl/pull/6162) Document random-number generator keywords consistently across the `FTheoryTools` docu.
- [#6162](https://github.com/oscar-system/Oscar.jl/pull/6162) Forward the flux-family algorithm and random source through wrapper functions and cached delegates.
- [#6162](https://github.com/oscar-system/Oscar.jl/pull/6162) While symbols should be used by default to select algorithms, we used strings before (in our FTheoryTools paper for instance); restore support for algorithm selection via strings, but inform users about its deprecation.
- [#6170](https://github.com/oscar-system/Oscar.jl/pull/6170) FTheoryTools: Refresh zero-section class after toric blowups
- [#6171](https://github.com/oscar-system/Oscar.jl/pull/6171) Cautiously initialize and copy exceptional divisor and exceptional classes information. Also, do not return a default value when missing; rather raise an error.
- [#6222](https://github.com/oscar-system/Oscar.jl/pull/6222) Streamline and accelerate FTheoryTools resolutions

#### Miscellaneous changes

- [#6149](https://github.com/oscar-system/Oscar.jl/pull/6149) Keep resolution recipes and exceptional-divisor metadata isolated from derived models.
- [#6149](https://github.com/oscar-system/Oscar.jl/pull/6149) Preserve affine offsets when constructing flux instances from empty coefficient lists.
- [#6216](https://github.com/oscar-system/Oscar.jl/pull/6216) Fix G4Flux hashing after hypersurface restriction

### Groups

#### New features or extended functionality

- [#6241](https://github.com/oscar-system/Oscar.jl/pull/6241) Support degree 1 in the transitive groups library

#### Performance improvements or improved testing

- [#6138](https://github.com/oscar-system/Oscar.jl/pull/6138) Use Hecke orbit stabilizer for matrix groups over GF(2)
- [#6237](https://github.com/oscar-system/Oscar.jl/pull/6237) Make `orbits` of G-sets faster (linear in the number of points, not quadratic in the number of orbits)
- [#6497](https://github.com/oscar-system/Oscar.jl/pull/6497) Speed up orbits

#### Fixed bugs that returned incorrect results

- [#6015](https://github.com/oscar-system/Oscar.jl/pull/6015) Fix centralizers of elements in GL_n and SL_n

#### Other fixed bugs

- [#6278](https://github.com/oscar-system/Oscar.jl/pull/6278) Fix `isomorphism(PcGroup, G)` for non-full images

#### Miscellaneous changes

- [#6055](https://github.com/oscar-system/Oscar.jl/pull/6055) Change serialization format for subgroups of f.p. groups
- [#6361](https://github.com/oscar-system/Oscar.jl/pull/6361) Change identification of transitive and primitive permutation groups to require `is_transitive` resp. `is_primitive`

### Lie Theory

#### Renamings

- [#6395](https://github.com/oscar-system/Oscar.jl/pull/6395) Replace `coerce_to_lie_algebra_elem(L, mat)` by `L(mat)` for linear Lie algebras

#### New features or extended functionality

- [#6395](https://github.com/oscar-system/Oscar.jl/pull/6395) Add `LieAlgebraElem(L, coeffs)` to construct Lie algebra elements from coefficient vectors, sparse rows or `1 x dim(L)` matrices
- [#6395](https://github.com/oscar-system/Oscar.jl/pull/6395) Add `in(::MatElem, ::LinearLieAlgebra)`
- [#6396](https://github.com/oscar-system/Oscar.jl/pull/6396) Add `lie_algebra(gens)` and `lie_algebra(R, gens)` to construct the linear Lie algebra generated by a list of matrices, or with `is_basis=true` the one with this basis
- [#6433](https://github.com/oscar-system/Oscar.jl/pull/6433) Add `LieAlgebraModuleElem(V, coeffs)` to construct Lie algebra module elements from coefficient vectors, sparse rows or `1 x dim(V)` matrices

#### Only changes experimental parts of OSCAR

- [#6395](https://github.com/oscar-system/Oscar.jl/pull/6395) Remove `L(::MatElem)` for coefficient rows of Lie algebras, use `LieAlgebraElem(L, mat)` instead
- [#6396](https://github.com/oscar-system/Oscar.jl/pull/6396) Change `lie_algebra(R, n, mats, s)` and `lie_algebra(L, elems)` to take generators by default, pass `is_basis=true` for a basis
- [#6433](https://github.com/oscar-system/Oscar.jl/pull/6433) Remove `V(::MatElem)` for coefficient rows of Lie algebra modules, use `LieAlgebraModuleElem(V, mat)` instead

#### Performance improvements or improved testing

- [#6465](https://github.com/oscar-system/Oscar.jl/pull/6465) Speed up powers of Weyl group elements and improve support for Weyl groups of rank 0

#### Fixed bugs that returned incorrect results

- [#6354](https://github.com/oscar-system/Oscar.jl/pull/6354) Fix integer overflow in `order(::WeylGroup)` for rank 17 and above
- [#6354](https://github.com/oscar-system/Oscar.jl/pull/6354) Make `rand(rng, ::WeylGroup)` use `rng` for infinite Weyl groups

#### Improvements or additions to documentation

- [#6354](https://github.com/oscar-system/Oscar.jl/pull/6354) Fix return types and cross-references in `src/LieTheory` docstrings

### Number Theory

#### New features or extended functionality

- [#6102](https://github.com/oscar-system/Oscar.jl/pull/6102) Add a canonical form for lattices

#### Performance improvements or improved testing

- [#5949](https://github.com/oscar-system/Oscar.jl/pull/5949) Refactor the code for computing primitive extensions and primitive embeddings of integer lattices, with major improvements on decision time

#### Miscellaneous changes

- [#6191](https://github.com/oscar-system/Oscar.jl/pull/6191) Update Hecke to 0.40
- [#6510](https://github.com/oscar-system/Oscar.jl/pull/6510) Rename keyword `isbasis` to `is_basis`
- [#6527](https://github.com/oscar-system/Oscar.jl/pull/6527) representatives_of_hermitian type for non-maximal equation orders

### Polyhedral Geometry

#### New features or extended functionality

- [#6294](https://github.com/oscar-system/Oscar.jl/pull/6294) Add rand_dual_bounding_body for random outer approximations of polytopes

### Toric Geometry

#### New features or extended functionality

- [#6286](https://github.com/oscar-system/Oscar.jl/pull/6286) Support Hodge numbers for toric varieties

#### Performance improvements or improved testing

- [#6154](https://github.com/oscar-system/Oscar.jl/pull/6154) Add and improve functionality surrounding toric divisors

#### Miscellaneous changes

- [#6190](https://github.com/oscar-system/Oscar.jl/pull/6190) Update printing of toric varieties

### Tropical Geometry

- [#6139](https://github.com/oscar-system/Oscar.jl/pull/6139) Add support for puiseux polynomials
- [#6188](https://github.com/oscar-system/Oscar.jl/pull/6188) Add support for tiebreakers in (tropical) groebner bases
- [#6547](https://github.com/oscar-system/Oscar.jl/pull/6547) Add tropical varieties of polynomial ideals over finite prime fields

### Changes related to the package AbstractAlgebra

- [#6346](https://github.com/oscar-system/Oscar.jl/pull/6346) Update AbstractAlgebra to v0.51
- [#6567](https://github.com/oscar-system/Oscar.jl/pull/6567) Update AbstractAlgebra to v0.52

### Changes related to the package AlgebraicSolving

- [#6114](https://github.com/oscar-system/Oscar.jl/pull/6114) AlgebraicSolving v0.12.0 providing signature-based Gröbner basis algorithms

### Changes related to the package Hecke

- [#6346](https://github.com/oscar-system/Oscar.jl/pull/6346) Update Hecke to v0.41

### Changes related to the package Nemo

#### Fixed bugs that resulted in unexpected errors

- [#6404](https://github.com/oscar-system/Oscar.jl/pull/6404) Fix Singular conversion for prime fields with large word-size primes

#### Miscellaneous changes

- [#6346](https://github.com/oscar-system/Oscar.jl/pull/6346) Update Nemo to v0.57
- [#6567](https://github.com/oscar-system/Oscar.jl/pull/6567) Update Nemo to v0.58

### Changes related to the package Singular

- [#6570](https://github.com/oscar-system/Oscar.jl/pull/6570) Update Singular to v0.29

### Other changes

#### Renamings

- [#6161](https://github.com/oscar-system/Oscar.jl/pull/6161) Rename action polynomial ring terminology from elementary symbols to action indeterminates and `diff_action` to `apply_action`

#### Changes related to serializing data in the MRDI file format

- [#6129](https://github.com/oscar-system/Oscar.jl/pull/6129) Update to mrdi file schema
- [#6463](https://github.com/oscar-system/Oscar.jl/pull/6463) Change the callbacks of `load_node` and `load_array_node` to no longer receive the current entry as an argument; it is available as `s.obj` instead. This breaks serialization code in other packages that uses these functions, see the PR description for how to adapt.

#### New features or extended functionality

- [#5864](https://github.com/oscar-system/Oscar.jl/pull/5864) Galois cohomology of number fields
- [#6073](https://github.com/oscar-system/Oscar.jl/pull/6073) Add new experimental package `ModularGroup` for working with finite-index subgroups of SL_2(Z)
- [#6161](https://github.com/oscar-system/Oscar.jl/pull/6161) Add methods `pseudorem` and `pseudodivrem` for action polynomial rings
- [#6161](https://github.com/oscar-system/Oscar.jl/pull/6161) Add `getindex` for action polynomials - a QoL change for fast access to jet variables
- [#6166](https://github.com/oscar-system/Oscar.jl/pull/6166) Implement Ritt orderings of action polynomials via the method `is_ritt_less`
- [#6166](https://github.com/oscar-system/Oscar.jl/pull/6166) Add `partially_reduce`, `reduce` and `autoreduce` as standard reduction methods for action polynomials
- [#6187](https://github.com/oscar-system/Oscar.jl/pull/6187) Add the methods `action_shift` and `action_derivation` create nontrivial action maps
- [#6187](https://github.com/oscar-system/Oscar.jl/pull/6187) Add more constructors to `difference_polynomial_ring` and `differential_polynomial_ring` that enable the creation of action polynomial rings with nontrivial action maps
- [#6187](https://github.com/oscar-system/Oscar.jl/pull/6187) Add the getters `action_maps` and `action_map` that return the action maps associated with a given action polynomial ring (or a specific map specified by an index)

#### Only changes experimental parts of OSCAR

- [#5168](https://github.com/oscar-system/Oscar.jl/pull/5168) Provide first API for Drinfeld-Hecke algebras
- [#6047](https://github.com/oscar-system/Oscar.jl/pull/6047) Experimental: Add new project QuiverGrassmannian

## [1.8.2](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.8.2) - 2026-09-02

### Combinatorics

#### Fixed bugs that returned incorrect results

- [#6202](https://github.com/oscar-system/Oscar.jl/pull/6202) Fix `is_isomorphic` function for matroids

### Commutative Algebra

#### Only changes experimental parts of OSCAR

- [#6074](https://github.com/oscar-system/Oscar.jl/pull/6074) Speed up arithmetic in simplicial cohomology rings

### Toric Geometry

#### Fixed bugs that returned incorrect results

- [#6156](https://github.com/oscar-system/Oscar.jl/pull/6156) Fix degree of rank-one toric line bundles

## [1.8.1](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.8.1) - 2026-08-10

### Lie Theory

#### Fixed bugs that resulted in unexpected errors

- [#6147](https://github.com/oscar-system/Oscar.jl/pull/6147) Fix `dual(::RootSpaceElem)` for a zero input

### Other changes

#### Improvements or additions to documentation

- [#6119](https://github.com/oscar-system/Oscar.jl/pull/6119) Overhaul linear algebra documentation

## [1.8.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.8.0) - 2026-07-14

### Algebraic Geometry

#### New features or extended functionality

- [#5629](https://github.com/oscar-system/Oscar.jl/pull/5629) DrawingCurves: New experimental project for drawing real plane curves
- [#5762](https://github.com/oscar-system/Oscar.jl/pull/5762) FreeAssociativeAlgebraIdeal: add algorithm option for ideal_membership
- [#5762](https://github.com/oscar-system/Oscar.jl/pull/5762) quantum_symmetric_group: fix rare Groebner basis errors

#### Other fixed bugs



#### Miscellaneous changes

- [#6031](https://github.com/oscar-system/Oscar.jl/pull/6031) Add  non-commutative `normal_form` from `f4ncgb`

### Combinatorics

#### New features or extended functionality

- [#5809](https://github.com/oscar-system/Oscar.jl/pull/5809) Add `tutte_group` and `is_tutte_realizable`
- [#5823](https://github.com/oscar-system/Oscar.jl/pull/5823) Add `bergman_fan` function for matroids
- [#6058](https://github.com/oscar-system/Oscar.jl/pull/6058) Add `on_graph` for acting on a graph with a `PermGroupElem`

#### Only changes experimental parts of OSCAR

- [#6117](https://github.com/oscar-system/Oscar.jl/pull/6117) Speed up realization space computation
- [#6029](https://github.com/oscar-system/Oscar.jl/pull/6029) Fix a rare type issue in matroid realization space computation
- [#6029](https://github.com/oscar-system/Oscar.jl/pull/6029) Allow non-simple matroids in matroid realization space computation
- [#6029](https://github.com/oscar-system/Oscar.jl/pull/6029) Fix an issue where the dimension of the realization space might be too large for matroids of rank at least 4

#### Performance improvements or improved testing

- [#6033](https://github.com/oscar-system/Oscar.jl/pull/6033) Speedup for `tutte_group`

#### Fixed bugs that returned incorrect results

- [#5894](https://github.com/oscar-system/Oscar.jl/pull/5894) Fix `tutte_group`

#### Miscellaneous changes

- [#5430](https://github.com/oscar-system/Oscar.jl/pull/5430) Graph & GraphMap: add equality and hash
- [#5770](https://github.com/oscar-system/Oscar.jl/pull/5770) Isomorphism functionality for edge labeled Graphs
- [#5833](https://github.com/oscar-system/Oscar.jl/pull/5833) Add `is_transversal(::Matroid)` and `is_transversal_with_presentation(::Matroid)`

### Commutative Algebra

#### New features or extended functionality

- [#5729](https://github.com/oscar-system/Oscar.jl/pull/5729) Allow general subquotient modules as input to `vector_space_dimension` and friends.
- [#5781](https://github.com/oscar-system/Oscar.jl/pull/5781) Add linear solving for matrices over multivariate polynomial and laurent rings
- [#5848](https://github.com/oscar-system/Oscar.jl/pull/5848) Cohomology rings of complexes with a DG-algebra structure
- [#5915](https://github.com/oscar-system/Oscar.jl/pull/5915) Speed up `vector_space_basis` for `SubquoModule`
- [#5769](https://github.com/oscar-system/Oscar.jl/pull/5769) Add full support for `vector_space_dim` and friends for ungraded `SubquoModule` over a `MPolyQuoLocRing` localized at a point
- [#5769](https://github.com/oscar-system/Oscar.jl/pull/5769) Refactor the existing code for ungraded modules over a `MPolyLocRing` localized at a point to the new code structure and extend the functionality to modules with true sub-part
- [#5769](https://github.com/oscar-system/Oscar.jl/pull/5769) Improve performance for `vector_space[_dim/basis]` by using `M.quo` and its cached `groebner_basis` instead of creating the submodule of relations and computing its `groebner_basis` and then discarding it multiple times.

#### Performance improvements or improved testing

- [#5913](https://github.com/oscar-system/Oscar.jl/pull/5913) Support sparse matrices for transformations in Groebner basis computations
- [#5971](https://github.com/oscar-system/Oscar.jl/pull/5971) Add a modular algorithm for determinant of matrix over univariate polynomial rings over the integers

#### Miscellaneous changes

- [#6019](https://github.com/oscar-system/Oscar.jl/pull/6019) Add special type for finite morphisms of ZZ-graded polynomial algebras and restriction of scalars along such maps
- [#6026](https://github.com/oscar-system/Oscar.jl/pull/6026) Add function `prune` for modules

### Groups

#### New features or extended functionality

- [#5831](https://github.com/oscar-system/Oscar.jl/pull/5831) Add `maximal_supersolvable_quotient`
- [#5898](https://github.com/oscar-system/Oscar.jl/pull/5898) Add `character_table_rational`
- [#5932](https://github.com/oscar-system/Oscar.jl/pull/5932) Allow `matrix_group(::Ring, ::Vector)`
- [#5986](https://github.com/oscar-system/Oscar.jl/pull/5986) Optimize `stabilizer(G, v, permuted)`
- [#6068](https://github.com/oscar-system/Oscar.jl/pull/6068) Add `regular_action_homomorphism` function for a finite group

### Lie Theory

#### New features or extended functionality

- [#6014](https://github.com/oscar-system/Oscar.jl/pull/6014) Add `kostant_kumar_character`
- [#6098](https://github.com/oscar-system/Oscar.jl/pull/6098) Add `dual` for roots and coroots

### Number Theory

#### New features or extended functionality

- [#5808](https://github.com/oscar-system/Oscar.jl/pull/5808) Invariant function based on graph hash for ZZLattices
- [#5941](https://github.com/oscar-system/Oscar.jl/pull/5941) Extend the use of databases of `ZZLat`in `QuadFormAndIsom`

#### Performance improvements or improved testing

- [#5804](https://github.com/oscar-system/Oscar.jl/pull/5804) Fix a bug for odd lattices in automorphism group and isometry computations of quadratic lattices and tune the heuristics

### Polyhedral Geometry

#### New features or extended functionality

- [#5748](https://github.com/oscar-system/Oscar.jl/pull/5748) Add `contains` and `contains_in_interior` for polyhedra and cones
- [#5803](https://github.com/oscar-system/Oscar.jl/pull/5803) Add `common_refinement` also for polyhedral fans
- [#6030](https://github.com/oscar-system/Oscar.jl/pull/6030) Migrating slack ideals from polymake to Oscar
- [#6087](https://github.com/oscar-system/Oscar.jl/pull/6087) Add `n_rays_modulo_lineality`
- [#6089](https://github.com/oscar-system/Oscar.jl/pull/6089) Add `n_minimal_faces`

### Tropical Geometry

#### New features or extended functionality

- [#6056](https://github.com/oscar-system/Oscar.jl/pull/6056) Add `is_feasible(::TropicalPolyhedron)`
- [#6090](https://github.com/oscar-system/Oscar.jl/pull/6090) Add `visualize(::TropicalPolyhedron)`

#### Fixed bugs that resulted in unexpected errors

- [#6097](https://github.com/oscar-system/Oscar.jl/pull/6097) covector_decomposition: fix properties of output object

### Changes related to the package AbstractAlgebra

- [#5982](https://github.com/oscar-system/Oscar.jl/pull/5982) Update AbstractAlgebra to v0.49
- [#6051](https://github.com/oscar-system/Oscar.jl/pull/6051) Update AbstractAlgebra to v0.50

### Changes related to the package GAP

- [#6054](https://github.com/oscar-system/Oscar.jl/pull/6054) Update GAP.jl to 0.17, i.e. GAP to 4.16.0

### Changes related to the package Nemo
- [#5982](https://github.com/oscar-system/Oscar.jl/pull/5982) Update Nemo to v0.55
- [#6051](https://github.com/oscar-system/Oscar.jl/pull/6051) Update Nemo to v0.56

### Other changes

#### Changes related to serializing data in the MRDI file format

- [#5754](https://github.com/oscar-system/Oscar.jl/pull/5754) Optional pretty print arguments for `save`
- [#5812](https://github.com/oscar-system/Oscar.jl/pull/5812) Serialize Bools as immediate Bools (instead of strings)
- [#5822](https://github.com/oscar-system/Oscar.jl/pull/5822) Allow loading files with a default type
- [#5839](https://github.com/oscar-system/Oscar.jl/pull/5839) Fixes for phylogenetic model serialization
- [#6034](https://github.com/oscar-system/Oscar.jl/pull/6034) Add new `MultiFileRefSerializer` for serialization of references into separate files

#### New features or extended functionality

- [#5597](https://github.com/oscar-system/Oscar.jl/pull/5597) BasisLieHighestWeight: Add kwarg `compute_polytope` to compute the polytope of essential exponents as a side-product
- [#5880](https://github.com/oscar-system/Oscar.jl/pull/5880) Ring Conformance for Clifford algebras and Clifford orders + Documentation

#### Only changes experimental parts of OSCAR

- [#5758](https://github.com/oscar-system/Oscar.jl/pull/5758) Add conversion methods between OSCAR and HomotopyContinuation as a julia extension
- [#5908](https://github.com/oscar-system/Oscar.jl/pull/5908) Fix full_parametrization and improve PhylogeneticNetworks

## [1.7.3](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.7.3) - 2026-05-18

### Combinatorics

- [#5931](https://github.com/oscar-system/Oscar.jl/pull/5931) `shortest_path_dijkstra`: add checks for input vertices

### Other changes

- [#5972](https://github.com/oscar-system/Oscar.jl/pull/5972) Remove obsolete pretty printing for IJulia notebooks, that errors with recent IJulia versions


## [1.7.2](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.7.2) - 2026-04-08

### Commutative Algebra

#### Other fixed bugs

- [#5918](https://github.com/oscar-system/Oscar.jl/pull/5918) Fix parent of the generators of the ideal returned from `groebner_basis_f4` when used with `eliminate > 0`

#### Miscellaneous changes

- [#5903](https://github.com/oscar-system/Oscar.jl/pull/5903) Fix `fitting_ideal` to always return an ideal, even if it is the ideal generate by `1` (where sometimes the ring was returned instead)

### Polyhedral Geometry

#### Improvements or additions to documentation

- [#5917](https://github.com/oscar-system/Oscar.jl/pull/5917) Fix documentation for `polyhedral_fan` to give the correct argument order

### Other changes

#### Changes related to serializing data in the MRDI file format

- [#5906](https://github.com/oscar-system/Oscar.jl/pull/5906) Fix a bug that could prevent loading some serialized data

## [1.7.1](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.7.1) - 2026-03-26

### Commutative Algebra

#### Fixed bugs that returned incorrect results

- [#5785](https://github.com/oscar-system/Oscar.jl/pull/5785) Fix `issubset` for complements of prime and kpoint ideals
- [#5875](https://github.com/oscar-system/Oscar.jl/pull/5875) Fix Fitting ideal for free modules
- [#5876](https://github.com/oscar-system/Oscar.jl/pull/5876) Fix `mres` issue due to presentation

#### Miscellaneous changes

- [#5873](https://github.com/oscar-system/Oscar.jl/pull/5873) Fix length of free resolution of free module

### Polyhedral Geometry

#### Fixed bugs that returned incorrect results

- [#5856](https://github.com/oscar-system/Oscar.jl/pull/5856) Fix `f_vector` for fans with positive lineality dimension

### Other changes

#### Changes related to serializing data in the MRDI file format

- [#5850](https://github.com/oscar-system/Oscar.jl/pull/5850) Fix deserialization of `SMat` with trailing zero cols
- [#5883](https://github.com/oscar-system/Oscar.jl/pull/5883) Fix deserialization of `MatGroup`

#### Only changes experimental parts of OSCAR

- [#5892](https://github.com/oscar-system/Oscar.jl/pull/5892) Fix bug in `diff_action` and provide convenience constructors

#### Fixed bugs that returned incorrect results

- [#5800](https://github.com/oscar-system/Oscar.jl/pull/5800) Remove incorrect `*` method for FreeAssociativeAlgebraIdeal

## [1.7.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.7.0) - 2026-02-13

### Algebraic Geometry

#### New features or extended functionality

- [#5681](https://github.com/oscar-system/Oscar.jl/pull/5681) Add some minor improvements for finitely presented modules and cache representatives of inverses in quotient rings
- [#5626](https://github.com/oscar-system/Oscar.jl/pull/5626) Add `ample_class` for `EllipticSurface`

#### Other fixed bugs

- [#5626](https://github.com/oscar-system/Oscar.jl/pull/5626) Fix a bug in `K3_surface_automorphism_group`

### Combinatorics

#### New features or extended functionality

- [#5558](https://github.com/oscar-system/Oscar.jl/pull/5558) Add new collection `SelfProjectingMatroidRealizations` to the OscarDB
- [#5618](https://github.com/oscar-system/Oscar.jl/pull/5618) Extend `betti_numbers` for `SimplicialComplex` to allow computing Betti numbers over a field instead of the integers
- [#5696](https://github.com/oscar-system/Oscar.jl/pull/5696) Provide access to phylogenetic tree data available from OscarDB
- [#5708](https://github.com/oscar-system/Oscar.jl/pull/5708) Add `(has_)disjoint_automorphisms`, `petersen_graph`, and `clebsch_graph`

### Commutative Algebra

#### New features or extended functionality

- [#5588](https://github.com/oscar-system/Oscar.jl/pull/5588) Add `puiseux_expansion`
- [#5689](https://github.com/oscar-system/Oscar.jl/pull/5689) Improve `is_principal` for ideals in multivariate rings to handle some "easy" cases better
- [#5729](https://github.com/oscar-system/Oscar.jl/pull/5729) Allow general subquotient modules as input to `vector_space_dimension` and friends.

#### Other fixed bugs

- [#5596](https://github.com/oscar-system/Oscar.jl/pull/5596) Check that all variables are from the same ring when generating an ordering
- [#5652](https://github.com/oscar-system/Oscar.jl/pull/5652) Fix regression in `components_of_kernel`

### Groups

#### Renamings

- [#5704](https://github.com/oscar-system/Oscar.jl/pull/5704) Rename `MatrixGroup`, `MatrixGroupElem` to `MatGroup`, `MatGroupElem`, to better fit in with `MatElem` and `MatRingElem`

#### New features or extended functionality

- [#5619](https://github.com/oscar-system/Oscar.jl/pull/5619) Add variant of `perm` function which takes a degree
- [#5640](https://github.com/oscar-system/Oscar.jl/pull/5640) Add `ree_group` and `suzuki_group` constructors
- [#5755](https://github.com/oscar-system/Oscar.jl/pull/5755) Add characteristc and minimal polynomial for matrix group elements

### Number Theory

#### New features or extended functionality

- [#5583](https://github.com/oscar-system/Oscar.jl/pull/5583) Introduce `TorQuadModuleWithIsom`
- [#5634](https://github.com/oscar-system/Oscar.jl/pull/5634) Add `isometry_positive` function for `ZZLatWithIsom`
- [#5761](https://github.com/oscar-system/Oscar.jl/pull/5761) Add unit groups of finite rings

#### Fixed bugs that returned incorrect results

- [#5684](https://github.com/oscar-system/Oscar.jl/pull/5684) Improve the handling of non-nice polynomials in `galois_group`

### Polyhedral Geometry

#### New features or extended functionality

- [#5610](https://github.com/oscar-system/Oscar.jl/pull/5610) Improve `normal_cone` to support multiple vertices as input, and provide an option for calculating outer or inner normal cones.
- [#5670](https://github.com/oscar-system/Oscar.jl/pull/5670) Allow field coercion and pre-set coefficient fields for polyhedra

#### Fixed bugs that returned incorrect results

- [#5716](https://github.com/oscar-system/Oscar.jl/pull/5716) Fix `f_vector` for cones with lineality (and the point)

#### Other fixed bugs

- [#5647](https://github.com/oscar-system/Oscar.jl/pull/5647) Fix and improve polymake visualization with jupyter

### Changes related to the package AbstractAlgebra

- [#5710](https://github.com/oscar-system/Oscar.jl/pull/5710) Update AbstractAlgebra to v0.48

### Changes related to the package Nemo

- [#5613](https://github.com/oscar-system/Oscar.jl/pull/5613) Update Nemo to v0.53, FLINT to 3.4.0
- [#5710](https://github.com/oscar-system/Oscar.jl/pull/5710) Update Nemo to v0.54

### Other changes

#### Renamings

- [#5702](https://github.com/oscar-system/Oscar.jl/pull/5702) Replace `induced_map_on_exterior_powers` by `exterior_power(::Map)`

#### Changes related to serializing data in the MRDI file format

- [#5672](https://github.com/oscar-system/Oscar.jl/pull/5672) Fix loading of empty tuples
- [#5717](https://github.com/oscar-system/Oscar.jl/pull/5717) Add kwarg `compression=:gzip` to produce gzip compressed serialization files

#### Only changes experimental parts of OSCAR

- [#5587](https://github.com/oscar-system/Oscar.jl/pull/5587) Las Vegas algorithm for exterior algebraic shifting
- [#5660](https://github.com/oscar-system/Oscar.jl/pull/5660) Allow `oscar_worker_pool` to accept abstract cluster managers

## [1.6.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.6.0) - 2025-11-29

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Algebraic Geometry

#### New features or extended functionality

- [#5265](https://github.com/oscar-system/Oscar.jl/pull/5265) Add `f4ncgb` algorithm for non-commutative groebner basis computation
- [#5403](https://github.com/oscar-system/Oscar.jl/pull/5403) Add `factoring_standard_basis` command which uses `facstd` from `Singular.jl`
- [#5585](https://github.com/oscar-system/Oscar.jl/pull/5585) Precomputed Gröbner basis for quantum symmetric groups

#### Fixed bugs that returned incorrect results

- [#5492](https://github.com/oscar-system/Oscar.jl/pull/5492) Fix computing saturation of modules over quotient rings

### Combinatorics

#### New features or extended functionality

- [#5235](https://github.com/oscar-system/Oscar.jl/pull/5235) Construct `PhylogeneticTree` from graph 
- [#5477](https://github.com/oscar-system/Oscar.jl/pull/5477) Add `multicombinations` to Oscar
- [#5530](https://github.com/oscar-system/Oscar.jl/pull/5530) Support optional "inplace" iteration for combinations and multicombinations

#### Improvements or additions to documentation

- [#5431](https://github.com/oscar-system/Oscar.jl/pull/5431) Improve combinatorics documentation
- [#5446](https://github.com/oscar-system/Oscar.jl/pull/5446) Further improvements to documentation for `combinations`

#### Miscellaneous changes

- [#5228](https://github.com/oscar-system/Oscar.jl/pull/5228) Major changes and updates to AlgebraicStatistics 
- [#5485](https://github.com/oscar-system/Oscar.jl/pull/5485) Fix spelling of `is_acyclic` for directed graphs. Deprecate `is_acylic`.

### F-Theory Tools

#### Performance improvements or improved testing

- [#5295](https://github.com/oscar-system/Oscar.jl/pull/5295) Reduce yet more randomness in FTheoryTools

### Groups

#### New features or extended functionality

- [#4826](https://github.com/oscar-system/Oscar.jl/pull/4826) Improve the handling of matrix groups over number fields
- [#5250](https://github.com/oscar-system/Oscar.jl/pull/5250) Add `fixed_points` for `PermGroup` and `PermGroupElem`
- [#5267](https://github.com/oscar-system/Oscar.jl/pull/5267) Add `order_bound` keyword argument to `subgroup_classes`
- [#5270](https://github.com/oscar-system/Oscar.jl/pull/5270) Add an iterator of subspaces of finite vector spaces
- [#5288](https://github.com/oscar-system/Oscar.jl/pull/5288) Add `p_rump` for `GAPGroup` and extend `torsion_subgroup` for `GAPGroup` and `WeylGroup`
- [#5453](https://github.com/oscar-system/Oscar.jl/pull/5453) Add `character_degrees` for a given group or character table, or for given invariants of a finite abelian group and finite field
- [#5456](https://github.com/oscar-system/Oscar.jl/pull/5456) Add `encode` and `pc_group` for encoding finite pc groups into integers and back
- [#5532](https://github.com/oscar-system/Oscar.jl/pull/5532) Add a constructive membership test for double cosets

#### Fixed bugs that resulted in unexpected errors

- [#5594](https://github.com/oscar-system/Oscar.jl/pull/5594) Fix raising matrix group elements to negative powers

### Lie Theory

#### Only changes experimental parts of OSCAR

- [#5290](https://github.com/oscar-system/Oscar.jl/pull/5290) Add `basis_coordinate_ring_kodaira_demazure`

### Number Theory

#### New features or extended functionality

- [#5251](https://github.com/oscar-system/Oscar.jl/pull/5251) Allow `discriminant_annihilator` as input for `enumerate_classes_of_lattices_with_isometry`
- [#5339](https://github.com/oscar-system/Oscar.jl/pull/5339) Methods for group actions on `ZZLat`
- [#5457](https://github.com/oscar-system/Oscar.jl/pull/5457) Allow to specify several characteristic polynomials in lattice with isometry enumeration

#### Performance improvements or improved testing

- [#5545](https://github.com/oscar-system/Oscar.jl/pull/5545) Implement the decomposition approach for orthogonal group computation and isometry testing of integer lattices. This results in a vast speedup for lattices which are not generated by their shortest vectors.

### Polyhedral Geometry

#### New features or extended functionality

- [#4444](https://github.com/oscar-system/Oscar.jl/pull/4444) Add transformations for polyhedral fans and complexes
- [#4709](https://github.com/oscar-system/Oscar.jl/pull/4709) Introduce various variants of `halfspace_matrix_pair(ZZ, ...)` for polyhedral objects to access facets etc as matrices
- [#5372](https://github.com/oscar-system/Oscar.jl/pull/5372) Add `castelnuovo_excess` and `is_castelnuovo` for lattice polytopes
- [#5384](https://github.com/oscar-system/Oscar.jl/pull/5384) Enhance documentation and add further functions inherited from polymake 

### Toric Geometry

#### New features or extended functionality

- [#5032](https://github.com/oscar-system/Oscar.jl/pull/5032) Improve vector of minimal exponents method for cohomology computations
- [#5512](https://github.com/oscar-system/Oscar.jl/pull/5512) Deprecate `all_cohomologies` in favor of `sheaf_cohomology`
- [#5512](https://github.com/oscar-system/Oscar.jl/pull/5512) Support line bundle cohomology computation via local cohomology, including functorial aspects

### Tropical Geometry

#### New features or extended functionality

- [#4001](https://github.com/oscar-system/Oscar.jl/pull/4001) Tropical polyhedra: Types and basic properties

### Changes related to the package GAP

- [#5374](https://github.com/oscar-system/Oscar.jl/pull/5374) Update GAP.jl to 0.16, i.e. GAP to 4.15.1

### Changes related to the package Hecke

- [#5533](https://github.com/oscar-system/Oscar.jl/pull/5533) Update Hecke to 0.39

### Changes related to the package Singular

- [#5489](https://github.com/oscar-system/Oscar.jl/pull/5489) Update Singular.jl to 0.27
- [#5578](https://github.com/oscar-system/Oscar.jl/pull/5578) Update Singular.jl to 0.28

### Other changes

#### Changes related to serializing data in the MRDI file format

- [#5137](https://github.com/oscar-system/Oscar.jl/pull/5137) Add OscarDB to experimental

#### Only changes experimental parts of OSCAR

- [#4798](https://github.com/oscar-system/Oscar.jl/pull/4798) Implement multigraded implicitization
- [#5329](https://github.com/oscar-system/Oscar.jl/pull/5329) Add documentation for action polynomial rings

## [1.5.1](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.5.1) - 2025-11-20

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Lie Theory

#### Only changes experimental parts of OSCAR

- [#5304](https://github.com/oscar-system/Oscar.jl/pull/5304) Fix `basis_lie_demazure` which wouldn't finish for some inputs

### Other changes

#### Improvements or additions to documentation

- [#5314](https://github.com/oscar-system/Oscar.jl/pull/5314) Improve documentation of fields

## [1.5.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.5.0) - 2025-09-11

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Highlights

- [#4983](https://github.com/oscar-system/Oscar.jl/pull/4983) Don't export internal helpers `singular`, `singular_assure`, `singular_coeff_ring`, `singular_poly_ring` (they were never meant to be exported)
- [#5046](https://github.com/oscar-system/Oscar.jl/pull/5046) Graduate "Quadratic forms and isometries" from experimental to officially supported

### Renamings

- [#5102](https://github.com/oscar-system/Oscar.jl/pull/5102) Rename some potentially ambiguous usages of `dim` and use `krull_dim`, `rank` or `vector_space_dim` instead

### Algebraic Geometry

- [#4951](https://github.com/oscar-system/Oscar.jl/pull/4951) Add support for spectral sequences in Cech cohomology
- [#5065](https://github.com/oscar-system/Oscar.jl/pull/5065) Irreducible components for schemes
- [#5186](https://github.com/oscar-system/Oscar.jl/pull/5186) Improve `is_smooth` for affine schemes.

### Combinatorics

- [#4933](https://github.com/oscar-system/Oscar.jl/pull/4933) Add type parameter to `Matroid`
- [#4995](https://github.com/oscar-system/Oscar.jl/pull/4995) Add `maximal_cliques(::Graph{Undirected})`
- [#5091](https://github.com/oscar-system/Oscar.jl/pull/5091) Add documentation for multi-sets and subset iterators to manual
- [#5179](https://github.com/oscar-system/Oscar.jl/pull/5179) Add mixed graphs (graphs with both directed and undirected edges)
- [#5182](https://github.com/oscar-system/Oscar.jl/pull/5182) Fix a bug in the computation of matroid realization spaces with saturated defining ideal
- [#5193](https://github.com/oscar-system/Oscar.jl/pull/5193) Add documentation for graph visualization using Graphviz
- [#5211](https://github.com/oscar-system/Oscar.jl/pull/5211) Add `is_acyclic` function for directed graphs
- [#5244](https://github.com/oscar-system/Oscar.jl/pull/5244) Add `induced_subgraph`

### Commutative Algebra

- [#4915](https://github.com/oscar-system/Oscar.jl/pull/4915) Add support for generic modules over the integers and fields
- [#4967](https://github.com/oscar-system/Oscar.jl/pull/4967) Introduce and use additional `is_noetherian`, `krull_dim` & `vector_space_dim` methods
- [#5004](https://github.com/oscar-system/Oscar.jl/pull/5004) Print sheaf cohomology tables more compactly
- [#5030](https://github.com/oscar-system/Oscar.jl/pull/5030) Deprecate `vector_space_dimension`, use `vector_space_dim` instead
- [#5078](https://github.com/oscar-system/Oscar.jl/pull/5078) Support `kernel` of maps with Laurent polynomials as codomain
- [#5080](https://github.com/oscar-system/Oscar.jl/pull/5080) Don't allow `grade` on graded polynomial ring
- [#5185](https://github.com/oscar-system/Oscar.jl/pull/5185) Fix `radical` for ideals in polynomial rings over the integers
- [#5240](https://github.com/oscar-system/Oscar.jl/pull/5240) Add `change_base_ring` for graded multivariate rings
- [#5241](https://github.com/oscar-system/Oscar.jl/pull/5241) Add `rational_solutions` over larger field

### F-Theory Tools

- [#5017](https://github.com/oscar-system/Oscar.jl/pull/5017) Chern classes can be serialized
- [#5019](https://github.com/oscar-system/Oscar.jl/pull/5019) For all QSMs, remember that toric ambient space is complete and smooth
- [#5031](https://github.com/oscar-system/Oscar.jl/pull/5031) Compute integral and rational coefficients for **all** `G_4`-fluxes
- [#5031](https://github.com/oscar-system/Oscar.jl/pull/5031) Upon construction, automatically express the defining cohomology class of each `G_4`-flux using the internally chosen generating set
- [#5031](https://github.com/oscar-system/Oscar.jl/pull/5031) Deprecate `basis_of_h22_hypersurface` in favor of `gens_of_h22_hypersurface`
- [#5031](https://github.com/oscar-system/Oscar.jl/pull/5031) Deprecate `basis_of_h22_hypersurface_indices` in favor of `gens_of_h22_hypersurface_indices`
- [#5048](https://github.com/oscar-system/Oscar.jl/pull/5048) **Breaking:** Stop support for `su5_weierstrass_model_over_arbitrary_3d_base`
- [#5048](https://github.com/oscar-system/Oscar.jl/pull/5048) **Breaking:** Stop support for `su5_tate_model_over_arbitrary_3d_base`
- [#5071](https://github.com/oscar-system/Oscar.jl/pull/5071) Extended flexibility for `HypersurfaceModel` constructors
- [#5071](https://github.com/oscar-system/Oscar.jl/pull/5071) Improved implementation of `set_weierstrass_model(h::HypersurfaceModel)`
- [#5071](https://github.com/oscar-system/Oscar.jl/pull/5071) Improved implementation of `set_global_tate_model(h::HypersurfaceModel)`
- [#5071](https://github.com/oscar-system/Oscar.jl/pull/5071) **Breaking:** Remove support for `sample_toric_variety()`
- [#5071](https://github.com/oscar-system/Oscar.jl/pull/5071) **Breaking:** Remove support for `weierstrass_model(w::WeierstrassModel)`
- [#5083](https://github.com/oscar-system/Oscar.jl/pull/5083) **Breaking:** Remove support for `set`-functions of metadata attributes of literature models.
- [#5083](https://github.com/oscar-system/Oscar.jl/pull/5083) **Breaking:** Remove support for (most) `has`-functions, to tell if a (literature) model has a particular attribute.
- [#5083](https://github.com/oscar-system/Oscar.jl/pull/5083) Introduce `add_torsion_section` method.
- [#5156](https://github.com/oscar-system/Oscar.jl/pull/5156) Stabilize `singular_loci`'s refined Tate fiber type computation (Monte Carlo) with fixed seed
- [#5161](https://github.com/oscar-system/Oscar.jl/pull/5161) **Breaking:** Drop support for `add_model_parameter(m::AbstractFTheoryModel, addition::String)`
- [#5198](https://github.com/oscar-system/Oscar.jl/pull/5198) Serialize mappings of properties of toric varieties and update QSMDB
- [#5200](https://github.com/oscar-system/Oscar.jl/pull/5200) Drop support for `cox_ring` of `FamilyOfSpaces`
- [#5214](https://github.com/oscar-system/Oscar.jl/pull/5214) **Breaking:** Kwarg `check` renamed according to the role it plays/adjusting its role when needed. In most places, it was renamed to `completeness_check`. For constructors of G4-fluxes, we introduced the kwarg `consistency_check` (is the flux properly quantized? does it pass the transversality constraints?).
- [#5214](https://github.com/oscar-system/Oscar.jl/pull/5214) Support for kwarg `completeness_check` extended. For instance, it is now allowed as input to `is_well_quantized`, `passes_transversality_checks`, `d3_tadpole` for individual G4-fluxes. But it is also used internally in many more places.
- [#5214](https://github.com/oscar-system/Oscar.jl/pull/5214) Kwargs `completeness_check` and `consistency_check` are described in docstrings.
- [#5214](https://github.com/oscar-system/Oscar.jl/pull/5214) **Breaking:** Stop support for `chosen_g4_flux_basis`, `basis_of_h22_hypersurface` and `basis_of_h22_hypersurface_indices`.
- [#5269](https://github.com/oscar-system/Oscar.jl/pull/5269) **Breaking:** Stop support for `_blowup_global`, `_blowup_global_sequence`, and `_is_nontrivial`
- [#5278](https://github.com/oscar-system/Oscar.jl/pull/5278) Make `generic_section` and functions derived thereby less random by providing a seed as kwarg

### Groups

- [#4987](https://github.com/oscar-system/Oscar.jl/pull/4987) Add `natural_gset` method for permutation, matrix & Weyl groups
- [#4999](https://github.com/oscar-system/Oscar.jl/pull/4999) Add `extraspecial_group` and `is_extraspecial_group`
- [#5026](https://github.com/oscar-system/Oscar.jl/pull/5026) Add functionality for pc groups and their elements: `hirsch_length`, `depth`, `relative_order`, `exponent_vector`, `leading_exponent`
- [#5055](https://github.com/oscar-system/Oscar.jl/pull/5055) Add `permutation_character(G::GAPGroup, H::GAPGroup)`
- [#5140](https://github.com/oscar-system/Oscar.jl/pull/5140) Add `smallest_moved_point` and `largest_moved_point`

### Lie Theory

- [#4570](https://github.com/oscar-system/Oscar.jl/pull/4570) Extend functionality of the experimental `BasisLieHighestWeight` module to Demazure modules

### Number Theory

- [#5082](https://github.com/oscar-system/Oscar.jl/pull/5082) Change `root_of_unity(K::QQAbField, n::Int)` to return always the root corresponding to $\exp(2\pi i/n)$
- [#5109](https://github.com/oscar-system/Oscar.jl/pull/5109) Fix a bug in `galois_group` that resulted in too small groups being returned
- [#5126](https://github.com/oscar-system/Oscar.jl/pull/5126) Add `isinteger`, `is_rational` and `is_integral` for `QQAbFieldElem`

### Polyhedral Geometry

- [#5217](https://github.com/oscar-system/Oscar.jl/pull/5217) `n_cones` and `cones` now properly consider all cones
- [#5220](https://github.com/oscar-system/Oscar.jl/pull/5220) Add `filename` and `backend` keyword arguments to `visualize`
- [#5246](https://github.com/oscar-system/Oscar.jl/pull/5246) Add support for serializing linear programs over non-rational fields

### Toric Geometry

- [#4928](https://github.com/oscar-system/Oscar.jl/pull/4928) Use symbols instead of strings for variables in toric geometry
- [#5064](https://github.com/oscar-system/Oscar.jl/pull/5064) Introduce `class_group_with_map` and `picard_group_with_map`
- [#5073](https://github.com/oscar-system/Oscar.jl/pull/5073) Use Laurent polynomial ring approach to speed up computation of `toric_ideal`
- [#5234](https://github.com/oscar-system/Oscar.jl/pull/5234) Refine optional checks in toric varieties: introduce kwarg `completeness_check`
- [#5278](https://github.com/oscar-system/Oscar.jl/pull/5278) Make `generic_section` and functions derived thereby less random by providing a seed as kwarg
- [#5284](https://github.com/oscar-system/Oscar.jl/pull/5284) Implement chamber counting algorithm for toric line bundles
- [#5287](https://github.com/oscar-system/Oscar.jl/pull/5287) **Breaking:** Require simplicial, projective toric varieties in the current cohomCalg implementation; update input tests

### Changes related to serializing data in the MRDI file format

- [#4992](https://github.com/oscar-system/Oscar.jl/pull/4992) Fix loading `FreeAssociativeAlgebraElem`s
- [#4997](https://github.com/oscar-system/Oscar.jl/pull/4997) Allow loading matrices with non-commutative entries
- [#5024](https://github.com/oscar-system/Oscar.jl/pull/5024) Move serialization code into new submodule `Oscar.Serialization`, replace `@import_all_serialization_functions` by `using Oscar.Serialization`
- [#5094](https://github.com/oscar-system/Oscar.jl/pull/5094) Add option to `JSONSerializer` to suppress saving refs
- [#5122](https://github.com/oscar-system/Oscar.jl/pull/5122) Add serialization for Matrix Groups
- [#5191](https://github.com/oscar-system/Oscar.jl/pull/5191) Add support for multidimensional Array serialization
- [#5196](https://github.com/oscar-system/Oscar.jl/pull/5196) Add serialization of `FinGenAbGroupHom`

### Only changes experimental parts of OSCAR

- [#5212](https://github.com/oscar-system/Oscar.jl/pull/5212) Add difference polynomial rings and differential polynomial rings

### Changes related to the package AbstractAlgebra

- [#4965](https://github.com/oscar-system/Oscar.jl/pull/4965) No longer export misleading `@perm_str` from AA
- [#5110](https://github.com/oscar-system/Oscar.jl/pull/5110) Bump AbstractAlgebra to v0.46
- [#5282](https://github.com/oscar-system/Oscar.jl/pull/5282) Bump AbstractAlgebra to v0.47

### Changes related to the package GAP

- [#4952](https://github.com/oscar-system/Oscar.jl/pull/4952) Add a `QQBar` interface to GAP
- [#5049](https://github.com/oscar-system/Oscar.jl/pull/5049) Add support for GAP.jl 0.14
- [#5226](https://github.com/oscar-system/Oscar.jl/pull/5226) Update to GAP.jl 0.15

### Changes related to the package Hecke

- [#5110](https://github.com/oscar-system/Oscar.jl/pull/5110) Bump Hecke to v0.37
- [#5282](https://github.com/oscar-system/Oscar.jl/pull/5282) Bump Hecke to v0.38

### Changes related to the package Nemo

- [#5110](https://github.com/oscar-system/Oscar.jl/pull/5110) Bump Nemo to v0.51
- [#5282](https://github.com/oscar-system/Oscar.jl/pull/5282) Bump Nemo to v0.52

### Changes related to the package Polymake

- [#5114](https://github.com/oscar-system/Oscar.jl/pull/5114) Update Polymake.jl to v0.13, polymake to v4.14

### Changes related to the package Singular

- [#5281](https://github.com/oscar-system/Oscar.jl/pull/5281) Update Singular.jl to 0.26

### Other changes

- [#4988](https://github.com/oscar-system/Oscar.jl/pull/4988) New implementation of `map_from_func` with changed argument order
- [#5051](https://github.com/oscar-system/Oscar.jl/pull/5051) Drop support for julia versions older than current LTS (1.10)

## [1.4.1](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.4.1) - 2025-06-07

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Commutative Algebra

- [#4950](https://github.com/oscar-system/Oscar.jl/pull/4950) Fix `minimal_generating_set` for ideals created by a f4 groebner basis

### F-Theory Tools

- [#4957](https://github.com/oscar-system/Oscar.jl/pull/4957) Resolve hash error for FTM-1511-03209 artifact

## [1.4.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.4.0) - 2025-05-30

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Algebraic Geometry

- [#4452](https://github.com/oscar-system/Oscar.jl/pull/4452) Add `graph_curve(::Graph)`

### Combinatorics

- [#4746](https://github.com/oscar-system/Oscar.jl/pull/4746) Import `Multipartition` functionality from JuLie
- [#4735](https://github.com/oscar-system/Oscar.jl/pull/4735) Add iterator for combinations
- [#4663](https://github.com/oscar-system/Oscar.jl/pull/4663) Add labelings for graphs
- [#3928](https://github.com/oscar-system/Oscar.jl/pull/3928) Add partially ordered sets
- [#3928](https://github.com/oscar-system/Oscar.jl/pull/3928) Add `indegree` and `outdegree` for graphs

### Commutative Algebra

- [#4890](https://github.com/oscar-system/Oscar.jl/pull/4890) Restrict `is_global`, `is_local` to total monomial orderings, add `is_(global|local)_block`
- [#4850](https://github.com/oscar-system/Oscar.jl/pull/4850) Add `quo` for `LaurentMPolyWrapRing`
- [#4810](https://github.com/oscar-system/Oscar.jl/pull/4810) Fix `tensor_product` for `SubquoModules`
- [#4765](https://github.com/oscar-system/Oscar.jl/pull/4765) New wrapper for Singular triangular decompositions
- [#4706](https://github.com/oscar-system/Oscar.jl/pull/4706) Improve comparison of morphisms of modules
- [#4683](https://github.com/oscar-system/Oscar.jl/pull/4683) Add hint for `eliminate` using a proper subring
- [#4626](https://github.com/oscar-system/Oscar.jl/pull/4626) Allow sorting w.r.t. monomial orderings / module orderings

### F-Theory Tools

- [#4876](https://github.com/oscar-system/Oscar.jl/pull/4876) Rename `global_gauge_quotients` to `global_gauge_group_quotient`
- [#4869](https://github.com/oscar-system/Oscar.jl/pull/4869) Update QSM Artifact
- [#4844](https://github.com/oscar-system/Oscar.jl/pull/4844) Improve printing of G4-flux and families thereof
- [#4844](https://github.com/oscar-system/Oscar.jl/pull/4844) Bug fix in computing smallest containing flux family for a given individual G4-flux
- [#4844](https://github.com/oscar-system/Oscar.jl/pull/4844) Update .mrdi-files (artifact) for model 1511.03209
- [#4779](https://github.com/oscar-system/Oscar.jl/pull/4779) Add exceptional classes and indices
- [#4728](https://github.com/oscar-system/Oscar.jl/pull/4728) Include 1/2 c2 in identification of flux families
- [#4711](https://github.com/oscar-system/Oscar.jl/pull/4711) Add convenience constructors for flux instances
- [#4694](https://github.com/oscar-system/Oscar.jl/pull/4694) Rename `is_vertical` to `passes_transversality_checks` and execute related checks

### Groups

- [#4921](https://github.com/oscar-system/Oscar.jl/pull/4921) Allow inducing G-sets along group homomorphisms
- [#4888](https://github.com/oscar-system/Oscar.jl/pull/4888) Document the relation between "abelian invariants" and "elementary divisors"
- [#4839](https://github.com/oscar-system/Oscar.jl/pull/4839) Add accessors `group` and `subgroup` for `SubgroupTransversal`
- [#4821](https://github.com/oscar-system/Oscar.jl/pull/4821) Export/document `character_table_complex_reflection_group`
- [#4771](https://github.com/oscar-system/Oscar.jl/pull/4771) Use `Set` for `GSet` block systems
- [#4698](https://github.com/oscar-system/Oscar.jl/pull/4698) Add `rank` and `torsion_free_rank` methods for permutation groups, pc groups, free groups
- [#4692](https://github.com/oscar-system/Oscar.jl/pull/4692) Add `GSet` methods for `blocks` and related functions
- [#4661](https://github.com/oscar-system/Oscar.jl/pull/4661) Add `dicyclic_group`, `is_dicyclic_group` and have `quaternion_group` and `is_quaternion_group` be aliases of those
- [#4659](https://github.com/oscar-system/Oscar.jl/pull/4659) Implement `transitivity` and `rank_action` for G-sets
- [#4628](https://github.com/oscar-system/Oscar.jl/pull/4628) Add local Schur indices for a character (Unger's algorithm)
- [#4609](https://github.com/oscar-system/Oscar.jl/pull/4609) Generalize G-sets to Weyl groups

### Lie Theory

- [#4878](https://github.com/oscar-system/Oscar.jl/pull/4878) Fix `symmetric_power` of a dim 0 module
- [#4807](https://github.com/oscar-system/Oscar.jl/pull/4807) Change default ordering in `universal_enveloping_algebra` to be admissible
- [#4789](https://github.com/oscar-system/Oscar.jl/pull/4789) Add `highest_root(R::RootSystem)` for convenience
- [#4729](https://github.com/oscar-system/Oscar.jl/pull/4729) Experimental: Add support for reducible types in `isomorphism(PermGroup, ::WeylGroup)`
- [#4687](https://github.com/oscar-system/Oscar.jl/pull/4687) Experimental: Add braid moves for words in Weyl groups
- [#4641](https://github.com/oscar-system/Oscar.jl/pull/4641) Experimental: Add `irreducible_factors` and `inner_direct_product` for Weyl groups

### Number Theory

- [#4905](https://github.com/oscar-system/Oscar.jl/pull/4905) Fix `pc_group_with_isomorphism(::FinGenAbGroup)`
- [#4903](https://github.com/oscar-system/Oscar.jl/pull/4903) Fix irreducibility test for `AbsSimpleNumFieldOrderElem`
- [#4879](https://github.com/oscar-system/Oscar.jl/pull/4879) Add `is_perfect` for algebraic closures of finite fields
- [#4837](https://github.com/oscar-system/Oscar.jl/pull/4837) Fix `maximal_order` for `NfNSGen`
- [#4740](https://github.com/oscar-system/Oscar.jl/pull/4740) Add `degree_of_character_field`

### Tropical Geometry

- [#4838](https://github.com/oscar-system/Oscar.jl/pull/4838) Fix `tropical_variety_zerodimensional`
- [#4781](https://github.com/oscar-system/Oscar.jl/pull/4781) Add `roots` for tropical polynomials
- [#4703](https://github.com/oscar-system/Oscar.jl/pull/4703) Add tropical prevarieties generated by intersecting tropical hypersurfaces
- [#4697](https://github.com/oscar-system/Oscar.jl/pull/4697) Remove broken tropical Groebner basis shortcut for binomial ideals
- [#4447](https://github.com/oscar-system/Oscar.jl/pull/4447) Add `positive_tropical_variety`
- [#4445](https://github.com/oscar-system/Oscar.jl/pull/4445) Add tropical linear spaces from graphs
- [#4061](https://github.com/oscar-system/Oscar.jl/pull/4061) Overhaul tropical varieties, add various new options

### Changes related to serializing data in the MRDI file format

- [#4331](https://github.com/oscar-system/Oscar.jl/pull/4331) Unify type encoding for similar types
- [#4162](https://github.com/oscar-system/Oscar.jl/pull/4162) Cleaner handling of type parameter serialization. This update forces entries of container types to share the same output of `Oscar.type_params` when serializing. Deserialization speed improvements.

### New features or extended functionality

- [#4797](https://github.com/oscar-system/Oscar.jl/pull/4797) Add experimental support for wreath Macdonald polynomials

### Only changes experimental parts of OSCAR

- [#4899](https://github.com/oscar-system/Oscar.jl/pull/4899) IntersectionTheory: Rename `abstract_projective_bundle` -> `projective_bundle` and `abstract_flag_bundle` -> `flag_bundle`
- [#4845](https://github.com/oscar-system/Oscar.jl/pull/4845) GroebnerWalk: Remove perturbed walk
- [#4780](https://github.com/oscar-system/Oscar.jl/pull/4780) Oscar Worker Pool and parallel functions functionality such as pmap.
- [#4772](https://github.com/oscar-system/Oscar.jl/pull/4772) Intersection theory: Introduce Gromov-Witten invariants
- [#4769](https://github.com/oscar-system/Oscar.jl/pull/4769) Intersection theory: extend documentation on Bott formula
- [#4764](https://github.com/oscar-system/Oscar.jl/pull/4764) Intersection Theory: Kontsevich spaces
- [#4100](https://github.com/oscar-system/Oscar.jl/pull/4100) Injective and irreducible resolutions of Q-graded modules
- [#2183](https://github.com/oscar-system/Oscar.jl/pull/2183) Add basics for quantum analogs

### Improvements or additions to documentation

- [#4758](https://github.com/oscar-system/Oscar.jl/pull/4758) Collapse docstrings in documentation to allow for easier navigation

### Changes related to the package AbstractAlgebra

- [#4894](https://github.com/oscar-system/Oscar.jl/pull/4895) Bump AbstractAlgebra to v0.45

### Changes related to the package AlgebraicSolving

- [#4894](https://github.com/oscar-system/Oscar.jl/pull/4894) Bump AlgebraicSolving to v0.9.0

### Changes related to the package Hecke

- [#4894](https://github.com/oscar-system/Oscar.jl/pull/4895) Bump Hecke to v0.36

### Changes related to the package Nemo

- [#4894](https://github.com/oscar-system/Oscar.jl/pull/4895) Bump Nemo to v0.50

### Changes related to the package Polymake

- [#4894](https://github.com/oscar-system/Oscar.jl/pull/4895) Bump Polymake.jl to v0.12

### Changes related to the package Singular

- [#4613](https://github.com/oscar-system/Oscar.jl/pull/4613) Optimize conversions from/to Singular

## [1.3.1](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.3.1) - 2025-03-14

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Lie Theory

- [#4676](https://github.com/oscar-system/Oscar.jl/pull/4676) Fix `bracket` for `LieSubalgebra`s (the return value had the wrong type)
- [#4695](https://github.com/oscar-system/Oscar.jl/pull/4695) Fix `chevalley_basis` (sometimes returning wrong results)
- [#4695](https://github.com/oscar-system/Oscar.jl/pull/4695) Add `change_base_ring(::Field, ::LieAlgebra)`
- [#4695](https://github.com/oscar-system/Oscar.jl/pull/4695) Add `structure_constant_table(::LieAlgebra, basis)`

### Polyhedral Geometry

- [#4690](https://github.com/oscar-system/Oscar.jl/pull/4690) SubdivisionOfPoints: reject duplicate points

### Other fixed bugs

- [#4696](https://github.com/oscar-system/Oscar.jl/pull/4696) Restore Oscar<->Singular conversion for multivariate rational function fields

### Improvements or additions to documentation

- [#4701](https://github.com/oscar-system/Oscar.jl/pull/4701) Include linear solving doc page in the Oscar docs

## [1.3.0](https://github.com/oscar-system/Oscar.jl/releases/tag/v1.3.0) - 2025-02-28

The following gives an overview of the changes compared to the previous release. This list is not
complete, many more internal or minor changes were made, but we tried to only list those changes
which we think might affect some users directly.

### Highlights

- [#4399](https://github.com/oscar-system/Oscar.jl/pull/4399) Graduate Weyl groups and root systems from experimental to officially supported
- [#4294](https://github.com/oscar-system/Oscar.jl/pull/4294) Graduate elliptic surfaces from experimental

### Renamings

- [#4526](https://github.com/oscar-system/Oscar.jl/pull/4526) Rename `blowup` and `blow_up_points`  to ` blow_up` and `blow_up_points`, and other intersection theory changes
- [#4433](https://github.com/oscar-system/Oscar.jl/pull/4433) Rename `new_ray` to `exceptional_ray`
- [#4304](https://github.com/oscar-system/Oscar.jl/pull/4304) Change `hom` to `map` in in intersection theory
- [#4302](https://github.com/oscar-system/Oscar.jl/pull/4302) Rename `acting_domain` to `acting_group` and some improvements for group cosets
- [#4278](https://github.com/oscar-system/Oscar.jl/pull/4278) Rename `minimal_generating_set` for groups to `minimal_size_generating_set`

### Algebraic Geometry

- [#4615](https://github.com/oscar-system/Oscar.jl/pull/4615) Speed up computations for EllipticSurface by reduction to positive characteristic.
- [#4560](https://github.com/oscar-system/Oscar.jl/pull/4560) Add a database of Enriques surfaces
- [#4540](https://github.com/oscar-system/Oscar.jl/pull/4540) Support for computing automorphism groups of Enriques surfaces
- [#4534](https://github.com/oscar-system/Oscar.jl/pull/4534) Add `stabilizer_in_orthogonal_group` to compute stabilisers of timelike vectors
- [#4485](https://github.com/oscar-system/Oscar.jl/pull/4485) Make `saturation` for principal ideals faster by delegating to `remove`
- [#4393](https://github.com/oscar-system/Oscar.jl/pull/4393) Introduce `-inf` as potential output for the dimension of an ideal
- [#4352](https://github.com/oscar-system/Oscar.jl/pull/4352) Add documentation for coherent sheaves
- [#4345](https://github.com/oscar-system/Oscar.jl/pull/4345) Add a prototype for a moving lemma in concrete intersection theory
- [#4327](https://github.com/oscar-system/Oscar.jl/pull/4327) Add Eagon-Northcott complexes
- [#4272](https://github.com/oscar-system/Oscar.jl/pull/4272) Add Hasse-Schmidt derivatives
- [#4256](https://github.com/oscar-system/Oscar.jl/pull/4256) Print Betti tables more nicely
- [#4183](https://github.com/oscar-system/Oscar.jl/pull/4183) Add tweaks for enabling a 2-neighbor-step in characteristic 0

### Combinatorics

- [#4633](https://github.com/oscar-system/Oscar.jl/pull/4633) Fix `vertices(G)` to return all vertices, including isolated ones
- [#4499](https://github.com/oscar-system/Oscar.jl/pull/4499) Add `is_bipartite(::Graph)`
- [#4459](https://github.com/oscar-system/Oscar.jl/pull/4459) Make vertex labels in graph visualization start at 1
- [#4450](https://github.com/oscar-system/Oscar.jl/pull/4450) Add `in(::Int, ::Edge)`, `signed_incidence_matrix(::Graph{Undirected})`, `connectivity(::Graph{Undirected})`
- [#4441](https://github.com/oscar-system/Oscar.jl/pull/4441) Fix `degree(::Graph)` documentation
- [#4299](https://github.com/oscar-system/Oscar.jl/pull/4299) Fix leading zero bug in `matroid_hex`
- [#4270](https://github.com/oscar-system/Oscar.jl/pull/4270) Fix `BoundError` in `weights(hook_lengths(...))`

### Commutative Algebra

- [#4601](https://github.com/oscar-system/Oscar.jl/pull/4601) Fix Krull dimension of polynomial rings over number fields
- [#4596](https://github.com/oscar-system/Oscar.jl/pull/4596) Support computing Gröbner basis for lattice ideals using 4ti2, and improve `eliminate` to avoid recomputing a Gröbner basis
- [#4497](https://github.com/oscar-system/Oscar.jl/pull/4497) Allow variables of same positive degree in `monomials_of_degree`
- [#4492](https://github.com/oscar-system/Oscar.jl/pull/4492) Add links to commutative algebra tutorials
- [#4488](https://github.com/oscar-system/Oscar.jl/pull/4488) Overhaul preprocessing for `radical`, `primary_decomposition`, and friends over number fields
- [#4468](https://github.com/oscar-system/Oscar.jl/pull/4468) Graduate `present_finite_extension_ring` from experimental to supported (and fix a bug in it)
- [#4456](https://github.com/oscar-system/Oscar.jl/pull/4456) Generalize `monomials_of_degree` to allow graded rings with grading group Z
- [#4400](https://github.com/oscar-system/Oscar.jl/pull/4400) Speed up evaluation of maps of `MPolyRing`s which take variables to variables 
- [#4379](https://github.com/oscar-system/Oscar.jl/pull/4379) Fix bug in comparison function in module orderings
- [#4346](https://github.com/oscar-system/Oscar.jl/pull/4346) Fix `characteristic` method for localized rings
- [#4248](https://github.com/oscar-system/Oscar.jl/pull/4248) Add Cartan eilenberg resolutions of complexes
- [#4235](https://github.com/oscar-system/Oscar.jl/pull/4235) Add `monomial_basis` for `MPolyQuoLocRing`

### F-Theory Tools

- [#4636](https://github.com/oscar-system/Oscar.jl/pull/4636) Add attribute for more detailed info on tunable sections
- [#4597](https://github.com/oscar-system/Oscar.jl/pull/4597) Update `tune` function and related definitions/functions
- [#4562](https://github.com/oscar-system/Oscar.jl/pull/4562) Align names of properties and attributes among families of and individual G4-fluxes
- [#4503](https://github.com/oscar-system/Oscar.jl/pull/4503) Fix and extend strict_transform
- [#4500](https://github.com/oscar-system/Oscar.jl/pull/4500) Extend support for G4-flux families and individual G4-fluxes
- [#4491](https://github.com/oscar-system/Oscar.jl/pull/4491) Save updated intersection numbers after costly computation
- [#4487](https://github.com/oscar-system/Oscar.jl/pull/4487) Compute D3-tadpole for family of G4-fluxes
- [#4466](https://github.com/oscar-system/Oscar.jl/pull/4466) Introduce families of G4-fluxes
- [#4446](https://github.com/oscar-system/Oscar.jl/pull/4446) Add support for all vertical, well-quantized G4s that do not break the non-abelian gauge group
- [#4423](https://github.com/oscar-system/Oscar.jl/pull/4423) Use Zenodo data as artifact
- [#4422](https://github.com/oscar-system/Oscar.jl/pull/4422) Print known properties of G4-fluxes
- [#4343](https://github.com/oscar-system/Oscar.jl/pull/4343) Extend support for zero section and zero section class
- [#4286](https://github.com/oscar-system/Oscar.jl/pull/4286) Support computation of all well-quantized and vertical G4-fluxes
- [#4268](https://github.com/oscar-system/Oscar.jl/pull/4268) Implement ambient space models for G4-flux candidates
- [#4243](https://github.com/oscar-system/Oscar.jl/pull/4243) Support computation of basis of H^(2,2) and H^4

### Groups

- [#4608](https://github.com/oscar-system/Oscar.jl/pull/4608) Add `is_primitive` for $G$-sets
- [#4594](https://github.com/oscar-system/Oscar.jl/pull/4594) Add $G$-set docstrings to main documentation
- [#4582](https://github.com/oscar-system/Oscar.jl/pull/4582) Cache parents for permutations in `perm`, `cperm` and `@perm`
- [#4490](https://github.com/oscar-system/Oscar.jl/pull/4490) Make the `@perm` macro more powerful by supporting more argument variants and increased consistency
- [#4469](https://github.com/oscar-system/Oscar.jl/pull/4469) Add dedicated `stabilizer` methods for matrix groups for improved performance
- [#4465](https://github.com/oscar-system/Oscar.jl/pull/4465) Add `orbit_representatives_and_stabilizers` for 0-dim. subspaces
- [#4416](https://github.com/oscar-system/Oscar.jl/pull/4416) Add `is_atlas_character_table`
- [#4411](https://github.com/oscar-system/Oscar.jl/pull/4411) Support `character_field` for a vector of characters
- [#4409](https://github.com/oscar-system/Oscar.jl/pull/4409) Add the library of groups with at most 14 conjugacy classes
- [#4401](https://github.com/oscar-system/Oscar.jl/pull/4401) Add `isomorphic_subgroups`
- [#4378](https://github.com/oscar-system/Oscar.jl/pull/4378) Fix wrong result of `isomorphism(FPGroup, G, on_gens = true)` for trivial `G` with more than 0 generators
- [#4361](https://github.com/oscar-system/Oscar.jl/pull/4361) Speed up `cperm`
- [#4359](https://github.com/oscar-system/Oscar.jl/pull/4359) Add `cycle_length` for `PermGroupElem`
- [#4357](https://github.com/oscar-system/Oscar.jl/pull/4357) Improve `isomorphism` from pc groups and fp groups to `FinGenAbGroup`
- [#4337](https://github.com/oscar-system/Oscar.jl/pull/4337) Speed up `orbit_representatives_and_stabilizers` for not too large examples
- [#4319](https://github.com/oscar-system/Oscar.jl/pull/4319) Make `isomorphism(PcGroup, A)` for infinite abelian `A` work
- [#4311](https://github.com/oscar-system/Oscar.jl/pull/4311) Add action on matrices in row reduced echelon form
- [#4307](https://github.com/oscar-system/Oscar.jl/pull/4307) Speed up orbits of permutation groups on integers
- [#4298](https://github.com/oscar-system/Oscar.jl/pull/4298) Add `is_left` and `is_right` for `SubgroupTransversal`
- [#4281](https://github.com/oscar-system/Oscar.jl/pull/4281) Speed up `stabilizer` methods for the natural action of permutation groups, and the actions on sets, tuples, and vectors of pos. integers
- [#4265](https://github.com/oscar-system/Oscar.jl/pull/4265) Add `stabilizer` for $G$-sets with action on `Set`, `Vector` or `Tuple` objects
- [#4259](https://github.com/oscar-system/Oscar.jl/pull/4259) Add argument check to $G$-set constructor
- [#4202](https://github.com/oscar-system/Oscar.jl/pull/4202) Add `letters` function for `PcGroupElem`

### Lie Theory

- [#4676](https://github.com/oscar-system/Oscar.jl/pull/4676) Fix `bracket` for `LieSubalgebra`s (it sometimes returned the wrong result)
- [#4621](https://github.com/oscar-system/Oscar.jl/pull/4621) Add `(dual_)geometric_representation(::WeylGroup)`, `is_finite_order(::WeylGroupElem)` and `order(::WeylGroupElem)`
- [#4589](https://github.com/oscar-system/Oscar.jl/pull/4589) Implement `syllables`, `letters` and their inverse for `WeylGroup` and `WeylGroupElem`
- [#4536](https://github.com/oscar-system/Oscar.jl/pull/4536) Add `weyl_group(::Matrix{<:IntegerUnion})` convenience constructor
- [#4519](https://github.com/oscar-system/Oscar.jl/pull/4519) Add `map_word` and `parabolic_subgroup` for Weyl groups
- [#4478](https://github.com/oscar-system/Oscar.jl/pull/4478) Add `isomorphism(PermGroup, ::WeylGroup)` for missing irreducible types
- [#4414](https://github.com/oscar-system/Oscar.jl/pull/4414) Add `WeightLattice` serialization
- [#4374](https://github.com/oscar-system/Oscar.jl/pull/4374) Change Weyl group action to a right action
- [#4339](https://github.com/oscar-system/Oscar.jl/pull/4339) Add `demazure_character`
- [#4264](https://github.com/oscar-system/Oscar.jl/pull/4264) Add `isomorphism(::Type{PermGroup}, ::WeylGroup)` for some cases

### Number Theory

- [#4585](https://github.com/oscar-system/Oscar.jl/pull/4585) Improve usability of `abelian_closure(QQ)`, e.g. for elements representing real values allow comparisons and conversion to `Float64`
- [#4429](https://github.com/oscar-system/Oscar.jl/pull/4429) Fix `R()` when `R` is a `BoundedRing`
- [#4424](https://github.com/oscar-system/Oscar.jl/pull/4424) Fix `is_irreducible` for number field order elements
- [#4396](https://github.com/oscar-system/Oscar.jl/pull/4396) Fix regression in `galois_group`
- [#4370](https://github.com/oscar-system/Oscar.jl/pull/4370) Experimental: Add Clifford algebras and Clifford orders

### Polyhedral Geometry

- [#4482](https://github.com/oscar-system/Oscar.jl/pull/4482) Add `integer_hull` and `gomory_chvatal_closure`
- [#4454](https://github.com/oscar-system/Oscar.jl/pull/4454) Fix blowups along rays and singular cones
- [#4451](https://github.com/oscar-system/Oscar.jl/pull/4451) Add `tutte_lifting(::Graph)`
- [#4392](https://github.com/oscar-system/Oscar.jl/pull/4392) Allow checking containment of points in hyperplanes and halfspaces via `in`
- [#4260](https://github.com/oscar-system/Oscar.jl/pull/4260) Experimental: Add algebraic shifting

### Toric Geometry

- [#4529](https://github.com/oscar-system/Oscar.jl/pull/4529) Add lattice of one-parameter subgroups
- [#4509](https://github.com/oscar-system/Oscar.jl/pull/4509) Implement equality for toric varieties
- [#4508](https://github.com/oscar-system/Oscar.jl/pull/4508) Change diagonal to barycenter in toric blowup docs
- [#4505](https://github.com/oscar-system/Oscar.jl/pull/4505) Simplify code for toric blowup along a cone
- [#4484](https://github.com/oscar-system/Oscar.jl/pull/4484) Improve performance of strict transform under toric blowups
- [#4437](https://github.com/oscar-system/Oscar.jl/pull/4437) Support blow up along minimal supercone coordinates
- [#4266](https://github.com/oscar-system/Oscar.jl/pull/4266) Serialize cohomology classes
- [#4154](https://github.com/oscar-system/Oscar.jl/pull/4154) Support computing strict transform of an ideal in Cox ring

### Improvements or additions to documentation

- [#4549](https://github.com/oscar-system/Oscar.jl/pull/4549) Fix experimental not showing up in search
- [#4480](https://github.com/oscar-system/Oscar.jl/pull/4480) Add more links to tutorials
- [#4458](https://github.com/oscar-system/Oscar.jl/pull/4458) Add `weights` method for graded rings and improve some documentation

### Changes related to the package AbstractAlgebra

- [#4405](https://github.com/oscar-system/Oscar.jl/pull/4405) Update AbstractAlgebra to 0.44.0

### Changes related to the package GAP

- [#4421](https://github.com/oscar-system/Oscar.jl/pull/4421) Update GAP.jl to 0.13

### Changes related to the package Hecke

- [#4405](https://github.com/oscar-system/Oscar.jl/pull/4405) Update Hecke to 0.35.0

### Changes related to the package Nemo

- [#4645](https://github.com/oscar-system/Oscar.jl/pull/4645) Update Nemo to 0.49

### Changes related to the package Singular

- [#4548](https://github.com/oscar-system/Oscar.jl/pull/4548) Update Singular.jl to 0.25.0


## [1.2.2] - 2024-12-13

### Fixed

- Fixed a problem with `galois_group` [PR #4396](https://github.com/oscar-system/Oscar.jl/pull/4396)

- Fixed zero-dimensional cone in `cones` in PolyhedralGeometry. [PR
  #4336](https://github.com/oscar-system/Oscar.jl/pull/4336)

- Fixed up generic characteristic method for localized rings. [issue
  #4324](https://github.com/oscar-system/Oscar.jl/issues/4324) [PR
  #4346](https://github.com/oscar-system/Oscar.jl/pull/4346)

- Added hash method for `RayVector`. [partial fix for issue
  #2222](https://github.com/oscar-system/Oscar.jl/issues/2222) [PR
  #4354](https://github.com/oscar-system/Oscar.jl/pull/4354)
