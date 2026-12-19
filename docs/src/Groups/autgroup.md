# Groups of automorphisms

## Introduction

The automorphisms of a group $G$ form a group, see [`automorphism_group`](@ref).
A group of automorphisms of a group of type `T` has the type
[`AutomorphismGroup{T}`](@ref AutomorphismGroup),
its elements have the type `AutomorphismGroupElem{T}`.
All functions for general groups described in [Basics](@ref basics_of_groups)
are supported for groups of automorphisms.

The usual way to create an automorphism is to create a bijective
[group homomorphism](@ref "Group homomorphisms") `g` from $G$ to itself
and then to call `A(g)`, where `A` is a group of automorphisms of $G$
that contains `g`.
Conversely, `hom(f)` returns the automorphism `f`
as a [`GAPGroupHomomorphism`](@ref).
The product of an automorphism and a homomorphism is a homomorphism.

An automorphism `f` is applied to an element or a subgroup `x` of $G$
via `f(x)` or `x^f`.

```jldoctest autgroupxpl
julia> G = symmetric_group(4);

julia> A = automorphism_group(G)
Automorphism group of
  symmetric group of degree 4

julia> order(A)
24

julia> a = cperm(G, [1, 2]);

julia> g = hom(G, G, x -> x^a);

julia> g in A
false

julia> f = A(g);

julia> f in A
true

julia> hom(f) == g
true

julia> x = cperm(G, [1, 2, 3]);

julia> f(x)
(1,3,2)

julia> x^f
(1,3,2)

julia> typeof(f * g)
GAPGroupHomomorphism{PermGroup, PermGroup}
```

## Basic Creation

```@docs
automorphism_group(G::GAPGroup)
```

## Functions for automorphisms

The following functions are available for automorphisms,
some of them similar to the corresponding functions for homomorphisms of groups.

```@docs
domain(A::AutomorphismGroup)
domain(f::AutomorphismGroupElem)
hom(x::GAPGroupElem{AutomorphismGroup{T}}) where T <: GAPGroup
is_invariant(f::GAPGroupElem{AutomorphismGroup{T}}, H::GAPGroup) where T <: GAPGroup
restrict_automorphism(f::GAPGroupElem{AutomorphismGroup{T}}, H::GAPGroup, A=automorphism_group(H)) where T <: GAPGroup
induced_automorphism(f::GAPGroupHomomorphism, mH::GAPGroupHomomorphism)
```

## Automorphisms of abelian groups

For a finitely generated abelian group `G` of type `FinGenAbGroup`,
`automorphism_group(G)` has the type `AutomorphismGroup{FinGenAbGroup}`.
Its elements are applied to elements of `G` as described above,
`hom(f)` returns a `FinGenAbGroupHom`,
and automorphisms can be converted from and to integer matrices.

```jldoctest
julia> A = abelian_group([2, 3, 4]);

julia> Aut = automorphism_group(A)
Automorphism group of
  finitely generated abelian group with 3 generators and 3 relations

julia> order(Aut)
16

julia> M = matrix(ZZ, [1 0 0; 0 2 0; 0 0 3]);

julia> defines_automorphism(A, M)
true

julia> f = Aut(M)
Automorphism of
  finitely generated abelian group with 3 generators and 3 relations
with matrix representation
  [1   0   0]
  [0   2   0]
  [0   0   3]

julia> f(A[2])
Abelian group element [0, 2, 0]

julia> matrix(f^2)
[1   0   0]
[0   1   0]
[0   0   1]
```

```@docs
matrix(f::AutomorphismGroupElem{FinGenAbGroup})
defines_automorphism(G::FinGenAbGroup, M::ZZMatrix)
```

## [Inner automorphisms](@id inner_automorphisms)

OSCAR provides the following functions to handle inner automorphisms of a group.

```@docs
inner_automorphism(g::GAPGroupElem)
is_inner_automorphism(f::GAPGroupHomomorphism)
inner_automorphism_group(A::AutomorphismGroup{T}) where T <: GAPGroup
```

## Technicalities

```@docs
AutomorphismGroup
```
