# Implementing a library of groups

A library is a subtype of `Oscar.GroupLibrary{T}`, where `T` is the type of
the groups it returns, with methods for the functions below.
The functions of [Using a library of groups](@ref) are built on them; those
whose names start with an underscore are internal.
The files in `experimental/GroupLibraries/src` serve as examples:
`perfect_groups.jl` implements only what is required,
`transitive_groups.jl` passes filters to GAP's selection functions.

## Required functions

| Function | Meaning |
|:---|:---|
| `_name(L)` | the name of the library as a `String`, for printing |
| `_primary_key(L)` | the function whose value is the primary key, such as `order`, a `Symbol` naming the key if there is no such function, or `nothing` if there is no key |
| `_filter_attrs(L)` | the filters the library evaluates, or `nothing` |
| `L[k, i]` or `L[id]` | the group with identifier `(k, i)`, or `id` if the identifiers are not pairs |

A library with a primary key also implements the following functions.

| Function | Meaning |
|:---|:---|
| `_key_type(L)` | the type of the values of the primary key |
| `_number(L, k)` | the number of groups with primary key `k` |
| `identify(L, G)` | the identifier of the group `G` |
| `has_groups(L, k)` | whether the groups with primary key `k` are available |
| `has_number_of_groups(L, k)` | whether `_number(L, k)` is available |
| `has_identification(L, k)` | whether `identify` is available for primary key `k` |

The handle is returned by an exported function such as
`transitive_groups_library()`, whose docstring names the primary key, the
source of the data and the functions the library evaluates.

`_filter_attrs(L)` is a dictionary such as `Oscar._group_filter_attrs`, see
`src/Groups/libraries/libraries.jl`.
It maps a function to the type of its values and to the GAP function that
GAP's selection functions take in its place.
`find` checks all other filters, and filters whose condition is a function,
on each group the library returns.

If the primary key has several names, such as `degree` and
`number_of_moved_points`, the library overrides `_is_primary_key(L, f)`,
which by default is `f === _primary_key(L)`.

## Evaluating a selection

`find` returns a `GroupLibrarySelection` `S`, with the fields

- `S.library`, the handle,
- `S.keys`, the values of the primary key, in the order of evaluation,
- `S.rest`, the filters the library evaluates, pairs `func => value` with
  `func` in `_filter_attrs(L)`,
- `S.gaprest`, `S.rest` in the form GAP's selection functions take, such as
  the arguments after the degree in `AllTransitiveGroups`,
- `S.options`, the options of `find` as a `NamedTuple`.

The groups of `S` are evaluated one value `k` of the primary key at a time,
by the following functions.
A library overrides those that its data answer faster than the default.

| Function | Meaning | Default |
|:---|:---|:---|
| `_pairs(S, k)` | lazy iterator of the pairs `(id, group)` that satisfy `S.rest` | constructs each `L[k, i]` and checks `S.rest` |
| `_ids(S, k)` | lazy iterator of their identifiers | without `S.rest`, all `(k, i)`; otherwise from `_pairs` |
| `_count(S, k)` | their number | without `S.rest`, `_number(L, k)`; otherwise counts `_ids` |
| `_first(S, k)` | the first group, or `nothing` | the first pair of `_pairs` |
| `_isempty(S, k)` | whether there is no group | `_first(S, k) === nothing` |

A method of `_pairs` or `_first` calls `_check_groups(L, k)` first, which
throws an error if `has_groups(L, k)` is `false`.
The defaults are available as `_pairs_by_index(S, k)` and
`_first_by_iteration(S, k)`, for a method that delegates some keys to them.
`_wrap(L, G)` converts a group `G` returned by GAP to the type `T`, and
`_ConsumingGapIterator(it)` turns a GAP iterator into a Julia iterator.

## Keys that are not positive integers

The filters on the primary key are interpreted by two functions, whose
defaults accept positive integers.

| Function | Meaning | Default |
|:---|:---|:---|
| `_key_values(L, x)` | the key values that `x` stands for in a filter, or `nothing` | `x` an integer or a vector of integers, `1:n` for `<=(n)`, `1:n-1` for `<(n)` |
| `_normalize_keys(L, vals)` | the values of `S.keys`, in the order of evaluation | the positive values, sorted, of type `_key_type(L)` |

A leading argument `x` of `find` with `_key_values(L, x) !== nothing`
abbreviates a filter on the primary key.

## Libraries without a primary key

A library whose `_primary_key(L)` is `nothing`, such as the library of
character tables, evaluates a selection as a whole, by the following
functions.
With a primary key, they default to evaluating `S.keys` one at a time.

| Function | Meaning |
|:---|:---|
| `_pairs(S)` | lazy iterator of the pairs `(id, object)` that satisfy `S.rest` |
| `_ids(S)` | lazy iterator of their identifiers |
| `_count(S)` | their number |
| `_first(S)` | the first object, or `nothing` |
| `_isempty(S)` | whether there is no object |

Such a library also implements `find`.
Its method creates the selection from
`_split_filters(L, _filter_pairs(L, filters, kwargs))`, with no keys and
with the options of `find` in `S.options`; see `character_tables.jl`.

## Information about the data

A library can describe its data by methods of `information(L)`,
`information(L, k)` and `information(L, id)`, see [`information`](@ref).
Each returns `LibraryInformation(title; lines, references, filters)`, where
`lines` are the lines of the overview, `references` are keys in
`docs/oscar_references.bib`, and `filters` are the functions the library
decides from precomputed data, as returned by
[`precomputed_filters`](@ref).
`_count_line`, `_filters_line`, `_availability_line` and
`_gap_package_version` produce the usual lines; see `transitive_groups.jl`.
