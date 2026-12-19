struct PrimitiveGroupsLibrary <: GroupLibrary{PermGroup} end

@doc raw"""
    primitive_groups_library()

Return a handle for the library of primitive permutation groups,
see [`Oscar.GroupLibrary`](@ref) for what one can do with it.

The primary key is the `degree`; the group `L[d, i]` is the `i`-th
primitive group on `d` points, up to permutation isomorphism.
The groups are provided by the GAP package `PrimGrp` [PrimGrp](@cite).

`identify(L, G)` returns `(d, i)` where `d` is the degree of `G`,
and requires that `G` is primitive on `1:d`.
[`find(L::GroupLibrary, filters...)`](@ref) accepts `number_of_moved_points`
in place of `degree`; the two agree for the groups in the library.

For [`find(L::GroupLibrary, filters...)`](@ref), the library evaluates the
same functions as [`transitive_groups_library`](@ref).

# Examples
```jldoctest
julia> L = primitive_groups_library()
Library of primitive groups

julia> L[10, 1]
Permutation group of degree 10 and order 60

julia> S = find(L, degree => 10, !is_solvable, order => 1:1000)
Selection of primitive groups: degree => 10, !is_solvable, order => 1:1000

julia> collect(keys(S))
6-element Vector{Tuple{Int64, Int64}}:
 (10, 1)
 (10, 2)
 (10, 3)
 (10, 4)
 (10, 5)
 (10, 6)
```
"""
primitive_groups_library() = PrimitiveGroupsLibrary()

_name(::PrimitiveGroupsLibrary) = "primitive groups"
_primary_key(::PrimitiveGroupsLibrary) = degree
_key_type(::PrimitiveGroupsLibrary) = Int
_filter_attrs(::PrimitiveGroupsLibrary) = _permgroup_filter_attrs
_number(::PrimitiveGroupsLibrary, d) = number_of_primitive_groups(Int(d))

function _is_primary_key(::PrimitiveGroupsLibrary, f)
  return f === degree || f === number_of_moved_points
end

function Base.getindex(::PrimitiveGroupsLibrary, d::IntegerUnion, i::IntegerUnion)
  return primitive_group(Int(d), Int(i))
end

identify(::PrimitiveGroupsLibrary, G::PermGroup) = primitive_group_identification(G)

has_groups(::PrimitiveGroupsLibrary, d::IntegerUnion) = has_primitive_groups(Int(d))

function has_number_of_groups(::PrimitiveGroupsLibrary, d::IntegerUnion)
  return has_number_of_primitive_groups(Int(d))
end

function has_identification(::PrimitiveGroupsLibrary, d::IntegerUnion)
  return has_primitive_group_identification(Int(d))
end

function _pairs(S::GroupLibrarySelection{PrimitiveGroupsLibrary}, d)
  isempty(S.rest) && return _pairs_by_index(S, d)

  _check_groups(S.library, d)
  it = GAP.Globals.PrimitiveGroupsIterator(GAP.Globals.NrMovedPoints, d, S.gaprest...)
  return (
    ((d, GAP.Globals.PrimitiveIdentification(G)::Int), PermGroup(G, d)) for
    G in _ConsumingGapIterator(it)
  )
end

################################################################################
#
#  Information
#
################################################################################

# the publications that determined the primitive groups of degree `d`
_primitive_groups_references(d::Int) = ["PrimGrp", d < 2500 ? "Ron05" : "CQR11"]

const _PRIMITIVE_GROUPS_FILTERS = Any[order, transitivity, is_simple, is_solvable]

function information(::PrimitiveGroupsLibrary)
  lines = [
    "PrimGrp $(_gap_package_version("primgrp")): degree less than 4096",
  ]
  references = ["PrimGrp", "Ron05", "CQR11", "DM88", "Sho92", "The97", "EH03", "RU03"]
  return LibraryInformation("Library of primitive groups"; lines, references)
end

function information(L::PrimitiveGroupsLibrary, d::IntegerUnion)
  d = Int(d)
  title = "Primitive groups of degree $d"
  has_groups(L, d) || return LibraryInformation(title; lines=["not available"])
  lines = [
    _count_line(number_of_primitive_groups(d), "group"),
    _filters_line(_PRIMITIVE_GROUPS_FILTERS),
    "identify: " * _availability_line(has_identification(L, d)),
  ]
  return LibraryInformation(
    title; lines, references=_primitive_groups_references(d), filters=_PRIMITIVE_GROUPS_FILTERS
  )
end

function information(L::PrimitiveGroupsLibrary, id::Tuple{IntegerUnion,IntegerUnion})
  d, i = Int(id[1]), Int(id[2])
  G = GapObj(L[d, i])
  lines = ["group $i of the $(number_of_primitive_groups(d)) groups of degree $d"]
  GAP.Globals.HasName(G)::Bool && push!(lines, "name: " * String(GAP.Globals.Name(G)))
  push!(lines, "O'Nan-Scott type: " * String(GAP.Globals.ONanScottType(G)))
  return LibraryInformation(
    "Primitive group ($d, $i)"; lines, references=_primitive_groups_references(d)
  )
end
