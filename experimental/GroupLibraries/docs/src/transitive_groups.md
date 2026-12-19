# Library of transitive groups

```@docs
transitive_groups_library
```

## Contents

The library contains one representative of each conjugacy class of transitive
subgroups of the symmetric group on ``d`` points.
The trivial group on one point is added by OSCAR, as `TransGrp` starts with
degree 2.

The 2801324 groups of degree 32 and the 195826352 groups of degree 48 are not
installed with OSCAR because of their size, more than 1 GB and 30 GB;
the manual of `TransGrp` describes how to obtain them.
The groups of degree 48 can then be accessed by their number, but neither
`identify` nor filters work for them.

## Numbering

The groups of each degree are sorted by their order.
The numbering is intended to agree with that of Magma for all degrees, so one
can refer to a group by its identifier; `(12, 181)` is often written as
`12T181`.

For degree up to 15 also the names of the groups and the generators are those
of [CHM98](@cite), with two exceptions: the point 0 is replaced by ``d``, and
the symmetric and alternating groups are given by the generators that OSCAR
uses for [`symmetric_group`](@ref) and [`alternating_group`](@ref).
The names describe the structure of the groups in the notation of that
article, and are shown by [`information`](@ref).

```jldoctest
julia> information(transitive_groups_library(), (12, 181))
Transitive group (12, 181)
  group 181 of the 301 groups of degree 12
  name: M_10(12)=[A_6[1/360]{M_10}A_6]2_2
  references:
    GAP package TransGrp [TransGrp]
    Conway, Hulpke, McKay: On transitive permutation groups (1998) [CHM98]
    Royle: The transitive groups of degree twelve (1987) [Roy87]
```

## Supported features

- [`identify`](@ref) works up to permutation isomorphism, that is, up to
  conjugacy in the symmetric group on ``d`` points.
- `order`, `transitivity` and `is_primitive` are decided from precomputed
  data. Any other filter is checked on each group that satisfies these
  filters.
- `length` and `keys` of a selection construct groups if there is a filter
  besides the degree, also if it is decided from precomputed data.

## Examples

The transitive groups of degree 8 and order 8 are the regular representations
of the groups of order 8.

```jldoctest
julia> L = transitive_groups_library();

julia> [id => describe(G) for (id, G) in pairs(find(L, 8, order => 8))]
5-element Vector{Pair{Tuple{Int64, Int64}, String}}:
 (8, 1) => "C8"
 (8, 2) => "C4 x C2"
 (8, 3) => "C2 x C2 x C2"
 (8, 4) => "D8"
 (8, 5) => "Q8"
```

The Galois group of an irreducible polynomial acts transitively on its roots.

```jldoctest
julia> Qx, x = QQ[:x];

julia> G, _ = galois_group(x^7 - 7*x + 3);

julia> identify(transitive_groups_library(), G)
(7, 5)

julia> describe(G)
"PSL(3,2)"
```

## Origin and references

`TransGrp` [TransGrp](@cite) was created by Alexander Hulpke.
The groups and their generators are due to Gregory Butler, John McKay, Gordon
Royle, Alexander Hulpke, John Cannon, Derek Holt and Gareth Tracy.
Jesse Lansdown contributed to the conversion of the groups of degree 48 to GAP.

| Degree | References |
|:---|:---|
| up to 11 | [BM83](@cite) |
| 12 | [Roy87](@cite) |
| 14, 15 | [But93](@cite) |
| 16 to 30 | [Hul96](@cite), [Hul05](@cite) |
| 32 | [CH08](@cite) |
| 34 to 46 | [HR20](@cite) |
| 48 | [HRT22](@cite) |

The transitive groups of prime degree are primitive, and were known before.

## See also

The functions [`transitive_group`](@ref), [`all_transitive_groups`](@ref) and
others in [Transitive permutation groups of small degree](@ref) access the
same groups.
