# Library of Atlas groups

```@docs
atlas_groups_library
```

## Contents

The Atlas of Group Representations contains permutation and matrix
representations of many almost simple groups and of related groups, such as their
central extensions. The table of contents is installed with OSCAR. In version
2.1.12 of `AtlasRep` it lists 5275 representations for 521 groups, and the names
of 59 groups without a representation.

The generators of a group `L[info]` are *standard generators* in the sense of
[Wil96](@cite), that is, they satisfy conditions which determine them up to
automorphisms of the group. Hence the straight line programs of the Atlas
apply to them, for example those used by [`atlas_subgroup`](@ref) to compute
maximal subgroups.

The data of a group are downloaded only once, and then stored on the computer.

## Names

Each admissible name of the character table of a group, see
[Library of character tables](@ref), is also a name of the group.
Names are not case sensitive, and a group can have several names.
A selection shows the name that the Atlas uses.

```jldoctest
julia> find(atlas_groups_library(), ["l2(4)", "S5"])
Selection of Atlas groups: name => ["A5", "A5.2"]
```

## Supported features

- [`information`](@ref) is not available.
- A filter for permutation groups selects only permutation groups, and one for
  matrix groups only matrix groups. Any other filter is checked on each group
  that satisfies these filters, so these groups have to be downloaded, also
  for `length` and `keys`.
- Some representations are listed but cannot be constructed in OSCAR:
  those over quaternion algebras and over residue rings that are not fields.

## Examples

The smallest representation of the Janko group ``J_1`` has dimension 7, over the
field with 11 elements.

```jldoctest
julia> L = atlas_groups_library();

julia> [info[:dim] for info in keys(find(L, "J1", characteristic => 11))]
13-element Vector{Int64}:
   7
  14
  27
  49
  56
  64
  69
  77
  77
  77
 106
 119
 209

julia> [info[:degree] for info in keys(find(L, "M12", is_primitive))]
7-element Vector{Int64}:
  12
  12
  66
  66
 144
 220
 220
```

The filter `base_ring` also determines the field of the matrices.

```jldoctest
julia> L = atlas_groups_library();

julia> first(find(L, "A5", dim => 4, characteristic => 2))
Matrix group of degree 4
  over prime field of characteristic 2

julia> first(find(L, "A5", dim => 4, base_ring => GF(2, 2)))
Matrix group of degree 4
  over finite field of degree 2 and characteristic 2
```

## Origin and references

The Atlas [ATLAS](@cite) was prepared by Robert Wilson, Peter Walsh, Jonathan
Tripp, Ibrahim Suleiman, Richard Parker, Simon Norton, Simon Nickerson, Steve
Linton, John Bray and Rachel Abbott.
Its interface to GAP, the package `AtlasRep` [AtlasRep](@cite), is due to
Thomas Breuer, with contributions by Simon Nickerson.
Publications that use the data should cite both.

The names and the notation follow the ATLAS of Finite Groups
[CCNPW85](@cite), which is a different work: it contains character tables and
further information on the groups, but no representations.

## See also

The functions [`atlas_group`](@ref), [`all_atlas_group_infos`](@ref) and others
in [Atlas of Group Representations](@ref) access the same groups.
[`show_atlas_info`](@ref) prints an overview of all data for a group, including the
available straight line programs.
