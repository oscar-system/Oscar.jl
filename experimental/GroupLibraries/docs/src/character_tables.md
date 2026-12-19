# Library of character tables

```@docs
character_table_library
```

## Contents

The library contains 2750 ordinary character tables (in version 1.3.11 of
`CTblLib`), namely those of

- the groups in the ATLAS of Finite Groups [CCNPW85](@cite), that is, simple
  groups and their cyclic and bicyclic extensions; these are the tables for
  which [`is_atlas_character_table`](@ref) returns `true`,
- most maximal subgroups of the sporadic simple groups, and many
  maximal subgroups of other groups in the ATLAS,
- many Sylow normalizers of the sporadic simple groups,
- some centralizers of elements, Sylow subgroups and other groups.

Several tables can belong to the same group. `!is_duplicate_table` selects one of
the tables that agree up to the order of their rows and columns.
Groups that are not isomorphic can have the same character table, for example the
dihedral group and the quaternion group of order 8.

Brauer tables are not members of the library, but `mod(L[name], p)` returns
those that are available: all tables in the Atlas of Brauer Characters
[JLPW95](@cite), and many others.
Generic character tables, for example for all symmetric groups, are available via
[`character_table(series::Symbol, parameter::Union{Int, Vector{Int}})`](@ref).

## Names

Names are not case sensitive. They are formed as follows.

- A table in the ATLAS has a name similar to the notation there, for example
  `"M22"`, `"L2(13).2"` and `"12_1.U4(3).2_1"`.
- `"J3M2"` denotes the second class of maximal subgroups of `"J3"`, by
  decreasing order of the subgroups.
- `"J4N11"` denotes the normalizer of a Sylow 11-subgroup of `"J4"`.

`keys` and [`identify`](@ref) return one name for each table.

```jldoctest
julia> L = character_table_library();

julia> identify(L, L["J3M2"])
"L2(19)"
```

For a simple group in the ATLAS, the characters and classes are in the same order
as there; for its extensions, the manual of `CTblLib` describes the rules.

## Supported features

- [`information`](@ref) is not available.
- `identify` does not find a table in the library that agrees with a given
  table up to the order of rows and columns. A function of GAP does that, see
  the second example below.
- A filter that the library does not evaluate is checked on each table that
  satisfies the other filters.

## Examples

The nonabelian simple groups of order at most 10000 that have an irreducible
character of degree 7:

```jldoctest
julia> L = character_table_library();

julia> has_degree_7(t) = any(chi -> degree(chi) == 7, t)
has_degree_7 (generic function with 1 method)

julia> S = find(L, is_simple, !is_abelian, !is_duplicate_table, has_degree_7, order => 1:10^4);

julia> collect(keys(S))
4-element Vector{String}:
 "L2(13)"
 "L2(8)"
 "L3(2)"
 "U3(3)"
```

A table computed from a group does not belong to the library, but GAP can find
an equivalent table there.

```jldoctest
julia> t = character_table(alternating_group(5));

julia> String(GAP.Globals.NameOfEquivalentLibraryCharacterTable(GapObj(t)))
"A5"
```

## Origin and references

`CTblLib` [CTblLib](@cite) is maintained by Thomas Breuer. It continues the library
of the system CAS [NPP84](@cite) and was part of GAP until 2002.
The two main sources of the ordinary tables are the ATLAS of Finite Groups
[CCNPW85](@cite) and the CAS library. The latter includes the tables of Sylow
normalizers of sporadic simple groups from [Ost86](@cite).
Tables of factor groups of space groups, which were computed by W. Hanrath,
come from [HP89](@cite).
`GAP.Globals.InfoText(GapObj(t))` names the source of a table `t`.

The tables in the ATLAS include the corrections that became known after its
publication, as listed in the appendix of [JLPW95](@cite) and later.
[BMO17](@cite) discusses how reliable these tables are, and to what extent they
have been recomputed.

## See also

The functions [`character_table(id::String, p::Int = 0)`](@ref) and
[`all_character_table_names`](@ref) access the same tables; see
[Characters and character tables](@ref) for computing with them.
