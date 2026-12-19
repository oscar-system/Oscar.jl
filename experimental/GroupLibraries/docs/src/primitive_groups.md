# Library of primitive groups

```@docs
primitive_groups_library
```

## Contents

The library contains one representative of each conjugacy class of primitive
subgroups of the symmetric group on ``d`` points, for ``2 \leq d \leq 4095``.
There are 24558 groups. The trivial group on one point is not among them.
The groups of degree 4096 to 8191 are an optional part of `PrimGrp` and not
installed with OSCAR; the package describes how to obtain them.

Some of the groups have a name, in the notation of the ATLAS
[CCNPW85](@cite); different groups can have the same name.
[`information`](@ref) shows the name and the O'Nan-Scott type of a group.

```jldoctest
julia> information(primitive_groups_library(), (49, 36))
Primitive group (49, 36)
  group 36 of the 40 groups of degree 49
  name: (A(7) x A(7)):2^2
  O'Nan-Scott type: 4c
  references:
    GAP package PrimGrp [PrimGrp]
    Roney-Dougal: The primitive permutation groups of degree less than
      2500 (2005) [Ron05]
```

## Numbering

The numbers of the groups are stable: a missing group would be added at the
end of its degree. The chosen representatives, their generators and their names
may change.
The groups of one degree are not always sorted by their order.

The numbering differs from that of Magma for degrees up to 999.
The entry `[d][i]` of GAP's variable `PRIMITIVE_INDICES_MAGMA` is the number
in Magma of the group with identifier `(d, i)`.

```jldoctest
julia> GAP.Globals.PRIMITIVE_INDICES_MAGMA[25][4]
5
```

For degrees up to 50 the numbering also differs from the list of C. Sims, which
was used in GAP 3.

## Supported features

- [`identify`](@ref) works up to permutation isomorphism, that is, up to
  conjugacy in the symmetric group on ``d`` points.
- `order`, `transitivity`, `is_simple` and `is_solvable` are decided from
  precomputed data. Any other filter is checked on each group that satisfies
  these filters.
- `length` and `keys` of a selection construct groups if there is a filter
  besides the degree, also if it is decided from precomputed data.

## Examples

Up to degree 30, the groups that are exactly 4-transitive or 5-transitive are
the symmetric and alternating groups of degree at most 7 and four of the Mathieu
groups.

```jldoctest
julia> L = primitive_groups_library();

julia> [id => describe(G) for (id, G) in pairs(find(L, 2:30, transitivity => 4:5))]
8-element Vector{Pair{Tuple{Int64, Int64}, String}}:
  (4, 2) => "S4"
  (5, 5) => "S5"
  (6, 3) => "A6"
  (7, 6) => "A7"
 (11, 6) => "M11"
 (12, 2) => "M12"
 (23, 5) => "M23"
 (24, 1) => "M24"
```

The library of transitive groups contains the same primitive groups, with
different numbers.

```jldoctest
julia> L = primitive_groups_library(); T = transitive_groups_library();

julia> count(L, 2:20) == count(T, 2:20, is_primitive)
true

julia> identify(T, L[10, 3])
(10, 26)
```

## Origin and references

`PrimGrp` [PrimGrp](@cite) is due to Alexander Hulpke, Jesse Lansdown, Colva
Roney-Dougal and Christopher Russell. It was part of GAP until 2017.
The groups are those of [Ron05](@cite) for degrees less than 2500, and of
[CQR11](@cite) for the others. They include the results of earlier
classifications:

| Groups | References |
|:---|:---|
| degree up to 50 | C. Sims |
| insoluble socle, degree less than 1000 | [DM88](@cite) |
| solvable, degree less than 256 | [Sho92](@cite) |
| some insolvable affine groups of degree less than 256 | [The97](@cite) |
| solvable, degree up to 999 | [EH03](@cite) |
| affine, degree less than 1000 | [RU03](@cite) |

The list in [Ron05](@cite) corrects omissions in [DM88](@cite),
[Sho92](@cite) and [The97](@cite).

## See also

The functions [`primitive_group`](@ref), [`all_primitive_groups`](@ref) and
others in [Primitive permutation groups of small degree](@ref) access the same
groups.
