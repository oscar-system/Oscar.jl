# Library of groups with given class number

```@docs
groups_with_class_number_library
```

## Contents

The class number of a group is the number of its conjugacy classes.
By a theorem of Landau [Lan03](@cite) there are only finitely many finite groups
with a given class number.
The library contains the following numbers of groups.

| Class number | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Groups | 1 | 1 | 2 | 4 | 8 | 8 | 12 | 21 | 26 | 37 | 35 | 51 | 53 | 93 |

`SmallClassNr` also contains a classification of the groups with 15 to 20
conjugacy classes by Thomas Breuer. It has not been refereed yet and is
therefore disabled.

## Numbering

The groups with a given class number are sorted by their order.
[`information`](@ref) shows the identifier of a group in the other libraries,
where it is known.

```jldoctest
julia> information(groups_with_class_number_library(), (12, 51))
Group (12, 51) with 12 conjugacy classes
  group 51 of the 51 groups with 12 conjugacy classes
  perfect group (443520, 1)
  primitive group (22, 1)
  transitive group (22, 38)
  Atlas group M22
  references:
    GAP package SmallClassNr [SmallClassNr]
    Vera López, Vera López: Classification of finite groups according to
      the number of conjugacy classes II (1986) [V-LV-L86]
```

## Supported features

- [`identify`](@ref) works up to isomorphism, for all groups in the library.
- `length` of a selection constructs groups if there is a filter besides the
  class number and the order, `keys` if there is one besides the class number.

## Examples

```jldoctest
julia> L = groups_with_class_number_library();

julia> count(L, 1:14, order => 1:100)
179

julia> [id => describe(G) for (id, G) in pairs(find(L, 1:9, !is_solvable))]
12-element Vector{Pair{Tuple{ZZRingElem, ZZRingElem}, String}}:
  (5, 8) => "A5"
  (6, 8) => "PSL(3,2)"
 (7, 11) => "S5"
 (7, 12) => "A6"
 (8, 20) => "PSL(2,11)"
 (8, 21) => "A6 . C2"
 (9, 16) => "SL(2,5)"
 (9, 20) => "PSL(3,2) : C2"
 (9, 21) => "PSL(2,8)"
 (9, 22) => "(C2 x C2 x C2 x C2) : A5"
 (9, 23) => "PSL(2,13)"
 (9, 26) => "A7"

julia> identify(L, GL(2, 3))
(8, 10)
```

## Origin and references

`SmallClassNr` [SmallClassNr](@cite) is due to Sam Tertooy.
The groups were classified in the following publications.

| Class number | References |
|:---|:---|
| up to 5 | [Mil11](@cite), [Bur11](@cite) |
| 6, 7 | [Pol68](@cite) |
| 8 | [Kos74](@cite) |
| 9 | [OS76](@cite) |
| 10, 11 | [V-LV-L85](@cite) |
| 12 | [V-LV-L86](@cite) |
| 13, 14 | [VS07](@cite) |

The library corrects two errors in these lists.
In [V-LV-L85](@cite) there are three groups of the form
``(C_5 \times C_5) \rtimes C_4`` with 10 conjugacy classes, but only two exist:
`(10, 25)` and `(10, 26)`.
Three groups with 12 conjugacy classes are missing in [V-LV-L86](@cite) and were
added in the appendix of [VS07](@cite): `(12, 13)`, `(12, 16)` and `(12, 39)`.

## See also

The functions [`group_with_class_number`](@ref),
[`all_groups_with_class_number`](@ref) and others in
[Groups with a small number of conjugacy classes](@ref) access the same groups.
