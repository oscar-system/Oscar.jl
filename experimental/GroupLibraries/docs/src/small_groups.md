# Library of small groups

```@docs
small_groups_library
```

## Contents

For each order in this table, where ``p`` and ``q`` are distinct primes, the
library contains all groups of that order.

| Package | Orders |
|:---|:---|
| `SmallGrp` | at most 2000, except 1024 |
| | cubefree and at most 50000 |
| | squarefree |
| | products of at most 3 primes |
| | ``p^n`` for ``n \leq 6`` |
| | ``p^7`` for ``p \leq 11`` |
| | ``q^n p`` where ``q^n`` divides ``2^8``, ``3^6``, ``5^5`` or ``7^4`` |
| `SOTGrps` | products of at most 4 primes |
| | ``p^4 q`` |
| `SglPPow` | ``p^7`` for ``p > 11`` |
| | ``3^8`` |

If several packages provide an order, its groups are taken from `SmallGrp`.

For the order 1024 the library knows only the number of groups, as corrected
in [Bur22](@cite).
The first access to a group of order ``p^7`` with ``p > 11`` constructs a
batch of groups, which may take a while.

## Numbering

The numbering of the groups from `SmallGrp` agrees with that of Magma 2.23.
It has remained stable, except for the orders ``3^7``, ``5^7``, ``7^7`` and
``11^7``: in publications that used `SmallGrp` before version 1.4, the numbers
for these orders have a different meaning.
The functions of the package `SOTGrps` itself, such as `IdSOTGroup`, number
the groups differently where `SmallGrp` provides the order as well.

How the groups of order ``n`` are sorted depends on ``n``;
`GAP.Globals.SmallGroupsInformation(n)` prints an overview.

## Supported features

- [`identify`](@ref) works up to isomorphism. It is not available for the
  orders 512, 1536, ``3^8``, ``p^5`` with ``p \geq 7``, ``p^6`` with
  ``p \geq 5`` and ``p^7`` with ``p \geq 3``.
- The orders for which the library knows the four properties named above are
  those from `SmallGrp` with more than 3 prime factors. The exceptions are
  `is_abelian` for ``p^5`` with ``p \geq 7``, and `is_supersolvable` for the
  cubefree orders above 2000 that are not squarefree.
- `length` and `keys` of a selection construct no groups if the library knows
  all properties in question. Any other filter is checked on each group that
  satisfies the filters for known properties. Without such filters these are
  all groups of the given order, for example 408641062 groups of order 1536.

## Examples

Adding `!is_solvable` to the second selection reduces the number of groups
that have to be constructed from 11394 to 107.

```jldoctest
julia> L = small_groups_library();

julia> [describe(G) for G in find(L, 120, !is_solvable)]
3-element Vector{String}:
 "SL(2,5)"
 "S5"
 "C2 x A5"

julia> collect(keys(find(L, 960, is_perfect, !is_solvable)))
2-element Vector{Tuple{ZZRingElem, ZZRingElem}}:
 (960, 11357)
 (960, 11358)
```

The number of groups is known also where there are too many to list them.

```jldoctest
julia> L = small_groups_library();

julia> count(L, 1536)
408641062

julia> count(L, ZZ(101)^7)
32826263845
```

## Origin and references

`SmallGrp` [SmallGrp](@cite) was constructed by Hans Ulrich Besche, Bettina
Eick and Eamonn O'Brien; see [BEO02](@cite) for a survey and the history of
such classifications. It includes the libraries of 2-groups and 3-groups of
GAP 3.
`SOTGrps` [SOTGrps](@cite) is due to Eileen Pan, and
`SglPPow` [SglPPow](@cite) to Michael Vaughan-Lee and Bettina Eick.

The groups were determined in the following publications.

| Orders | References |
|:---|:---|
| products of at most 3 primes, ``p^4`` | [Hld93](@cite) |
| ``p^5`` | [Bag98](@cite), [Gir03](@cite) |
| ``p^6`` | [NOV04](@cite) |
| ``p^7`` | [OV05](@cite) |
| 128 | [JNO90](@cite) |
| 256 | [OBr91](@cite) |
| 512 | [EO99](@cite), [EO99*1](@cite), [BEO02](@cite) |
| squarefree | [Hld95](@cite), [DE05](@cite) |
| cubefree | [DE05](@cite) |
| ``q^n p``, 1536 | [BE01](@cite) |
| other orders up to 2000 | [BE99](@cite), [BE99*1](@cite), [BEO02](@cite) |
| products of 4 primes, ``p^4 q`` | [DEP22](@cite) |

The ``p``-groups were computed with the ``p``-group generation algorithm
[OBr90](@cite). This includes those of order ``3^8``, which are due to Michael
Vaughan-Lee. The groups of order ``p^7`` with ``p > 11`` are obtained from the
classification of nilpotent Lie rings in [OV05](@cite).

## See also

The functions [`small_group`](@ref), [`all_small_groups`](@ref) and others in
[Groups of small order](@ref) access the same groups.
