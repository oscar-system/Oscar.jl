# Library of perfect groups

```@docs
perfect_groups_library
```

## Contents

The library contains 15768 groups, for 453 different orders, which
[`orders_perfect_groups`](@ref) returns.
The data for the 1639 groups of order 1376256 and the 7344 groups of order
1966080 are downloaded when a group of one of these orders is accessed for the
first time.

The groups are stored by presentations, and a `PermGroup` is obtained from them
by coset enumeration. Some of the groups have no faithful permutation
representation of small degree, so computations with them may take long.
The representation need not be transitive.

```jldoctest
julia> L = perfect_groups_library();

julia> degree(L[823080, 2])
6859
```

## Numbering

The identifiers are those of `PerfGrp`. They are not the pairs by which
[HP89](@cite) refers to the groups; those pairs number the groups in a class
of that book. For a group from the book,
`GAP.Globals.DisplayInformationPerfectGroups(n, i)` prints its pair.

The name that GAP stores for a group describes its structure.
For the groups from [HP89](@cite) it lists composition factors from the top of
the group downwards, so the first group below is the direct product of ``A_5``
and ``SL(2, 7)``. The notation is explained in section 5.1.2 of [HP89](@cite)
and in the manual of `PerfGrp`.
For the groups from [Hul22](@cite) the name is usually just the identifier.

```jldoctest
julia> L = perfect_groups_library();

julia> [String(GAP.Globals.Name(GapObj(G))) for G in find(L, 20160)]
5-element Vector{String}:
 "A5 x L3(2) 2^1"
 "A5 2^1 x L3(2)"
 "( A5 x L3(2) ) 2^1"
 "A8"
 "L3(4)"

julia> String(GAP.Globals.Name(GapObj(L[1866240, 12])))
"PG1866240.12"
```

## Supported features

- [`identify`](@ref) works up to isomorphism, for all orders.
  It tests for isomorphism with the library groups of the given order one after
  the other, which may take long if there are many.
- `length` and `keys` of a selection construct groups if there is a filter
  besides the order.

## Examples

```jldoctest
julia> L = perfect_groups_library();

julia> count(L, 1:10^4), count(L, 1:10^4, is_simple)
(67, 16)

julia> identify(L, SL(2, 7))
(336, 1)

julia> relators(perfect_groups_library(FPGroup)[120, 1])
5-element Vector{FPGroupElem}:
 a^2*d^-1
 b^3
 (a*b)^5
 d^2
 d^-1*b^-1*d*b
```

## Origin and references

Derek Holt and Wilhelm Plesken enumerated the groups of order up to ``10^6``
in [HP89](@cite) and contributed their data to GAP, where Volkmar Felsch
converted them to the format of the library. The generators and relators of
these groups as `FPGroup` are those of the book, which contains further
information on many of them.

The book does not list all groups:

- For the orders 86016, 368640 and 737280 it only gives the number of groups.
- It omits the orders 61440, 122880, 172032, 245760, 344064, 491520, 688128
  and 983040.
- Two groups were found in 2005 by Jack Schmidt: one of order 450000 with a
  factor group ``A_6``, and the one of order 962280.
- Five groups were found in 2020 by Alexander Hulpke: two of order 243000 and
  one each of the orders 729000, 871200 and 878460.

Alexander Hulpke classified the groups missing in the book and those of order
between ``10^6`` and ``2 \cdot 10^6`` in [Hul22](@cite), which also describes how the
data were verified.
All these groups are part of the package `PerfGrp` [PerfGrp](@cite), which was
split off from GAP in 2026.

## See also

The functions [`perfect_group`](@ref), [`all_perfect_groups`](@ref) and others in
[Perfect groups of small order](@ref) access the same groups.
