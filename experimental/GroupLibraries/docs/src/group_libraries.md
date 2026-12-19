# Using a library of groups

A library is represented by a handle, which is the first argument of the
functions below.
Which groups a library provides, and whether their number and their
identification are available, depends on the library.

| Expression | Meaning |
|:---|:---|
| `L[id]`, `L[k, i]` | the group with identifier `id`, with identifier `(k, i)` |
| `find(L, filters...; kwargs...)` | a lazy selection `S` of groups |
| `count(L, filters...; kwargs...)` | the number of groups in `find(L, filters...; kwargs...)` |
| `for G in S`, `collect(S)`, `first(S)`, `isempty(S)` | the groups in `S` |
| `length(S)` | the number of groups in `S` |
| `keys(S)` | the identifiers of the groups in `S` |
| `pairs(S)` | the pairs `identifier => group` for the groups in `S` |
| `identify(L, G)` | the identifier of the group `G` |

```@docs
Oscar.GroupLibrary
find(L::Oscar.GroupLibrary, filters...)
count(L::Oscar.GroupLibrary, filters...)
identify
has_groups
has_number_of_groups
has_identification
```

## Information about the data

```@docs
information
references
precomputed_filters
```

## Available libraries

Each library has a page about its contents, the numbering of its groups, the
features it supports, and its origin.

| Library | Primary key | Identifier | Contents |
|:---|:---|:---|:---|
| [small groups](@ref "Library of small groups") | `order` | `(n, i)` | order at most 2000 except 1024, and many larger orders |
| [transitive groups](@ref "Library of transitive groups") | `degree` | `(d, i)` | degree at most 47 except 32 |
| [primitive groups](@ref "Library of primitive groups") | `degree` | `(d, i)` | degree at most 4095 |
| [perfect groups](@ref "Library of perfect groups") | `order` | `(n, i)` | order less than ``2 \cdot 10^6`` |
| [groups with given class number](@ref "Library of groups with given class number") | `number_of_conjugacy_classes` | `(k, i)` | at most 14 conjugacy classes |
| [Atlas groups](@ref "Library of Atlas groups") | the name | dictionary | permutation and matrix representations of almost simple and related groups |
| [character tables](@ref "Library of character tables") | none | name | ordinary character tables, among them those in the ATLAS of Finite Groups |

The libraries support the following features.
The last column lists the filters that are decided from precomputed data.

| Library | `identify` | `has_groups` etc. | `information` | Precomputed filters |
|:---|:---|:---|:---|:---|
| small groups | most orders | yes | yes | `is_abelian`, `is_nilpotent`, `is_solvable`, `is_supersolvable`, for most orders |
| transitive groups | yes | yes | yes | `order`, `transitivity`, `is_primitive` |
| primitive groups | yes | yes | yes | `order`, `transitivity`, `is_simple`, `is_solvable` |
| perfect groups | yes | yes | yes | none |
| groups with given class number | yes | yes | yes | `order` |
| Atlas groups | no | yes | no | all that the library evaluates |
| character tables | only tables from the library | no | no | most that the library evaluates |

The data of all libraries come from GAP packages.
Publications that use them should cite the package and the references given on
the page of the library; [`references`](@ref) returns their keys.
