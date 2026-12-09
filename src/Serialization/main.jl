module Serialization

using ..Oscar
using UUIDs
import JSON
import TranscodingStreams # for gzip
import CodecZlib          # for gzip

using ..Oscar: _grading,
  FreeAssociativeAlgebraIdeal,
  IdealGens,
  LaurentMPolyIdeal,
  MPolyAnyMap,
  MPolyLocalizedRingHom,
  MPolyQuoLocalizedRingHom,
  NormalToricVarietyType,
  Orderings,
  PhylogeneticTree,
  pm_object,
  PolyhedralObject,
  scalar_types,
  VERSION_NUMBER,
  _pmdata_for_oscar

using ..Oscar: is_terse, Lowercase, pretty, terse, Indent, Dedent

using Distributed: RemoteChannel

# This type should not be exported and should be before serializers
const BasicTypeUnion = Union{String, QQFieldElem, Symbol,
                       Number, ZZRingElem, TropicalSemiringElem}

include("serializers.jl")

const type_key = :_type

################################################################################
# Meta Data

@Base.kwdef struct MetaData
  author_orcid::Union{String, Nothing} = nothing
  name::Union{String, Nothing} = nothing
  description::Union{String, Nothing} = nothing
end

# FIXME: this function is exported but undocumented
function metadata(;args...)
  return MetaData(;args...)
end

# FIXME: this function is exported but undocumented
function read_metadata(filename::String)
  open(filename) do io
    obj = JSON.lazy(io)
    println(JSON.json(JSON.parse(obj[:meta]), 2))
  end
end

################################################################################
# Serialization info

function serialization_version_info(obj::AbstractDict{Symbol, Any})
  ns = obj[:_ns]
  version_info = ns[:Oscar][2]
  return version_number(version_info)
end

serialization_version_info(obj::JSON.LazyValue) = version_number(obj[:_ns][:Oscar][2][])

function version_number(v_number::String)
  return VersionNumber(v_number)
end

# needed for older versions
function version_number(dict::AbstractDict)
  return VersionNumber(dict[:major], dict[:minor], dict[:patch])
end

const oscar_serialization_version = Ref{Dict{Symbol, Any}}()

function get_oscar_serialization_version()
  if isassigned(oscar_serialization_version)
    return oscar_serialization_version[]
  end
  if Oscar.is_dev
    next_version = "$(VERSION_NUMBER.major).$(VERSION_NUMBER.minor).$(VERSION_NUMBER.patch)"
    n_upgrades = count(x -> startswith(x, next_version) && endswith(x, ".jl"),
                       readdir(joinpath(@__DIR__, "Upgrades")))


    commit_hash = get(Oscar._get_oscar_git_info(), :commit, "unknown")
    version_info = iszero(n_upgrades) ? "$VERSION_NUMBER-$commit_hash" : "$VERSION_NUMBER-$n_upgrades-$commit_hash"
    result = Dict{Symbol, Any}(
      :Oscar => ["https://github.com/oscar-system/Oscar.jl", version_info]
    )
  else
    result = Dict{Symbol, Any}(
      :Oscar => ["https://github.com/oscar-system/Oscar.jl", VERSION_NUMBER]
    )
  end
  return oscar_serialization_version[] = result
end

################################################################################
# Type attribute map
const type_attr_map = Dict{String, Vector{Symbol}}()

attrs_list(T::Type) = get(type_attr_map, encode_type(T), Symbol[])

with_attrs(s::T) where T <: Union{DeserializerState, SerializerState} = s.with_attrs

################################################################################
# (De|En)coding types

# parameters of type should not matter here
const reverse_type_map = Dict{String, Union{Dict{String, Type}, Type}}()

function encode_type(::Type{T}) where T
  error(
    """Unsupported type '$T' for encoding. To add support see
    https://docs.oscar-system.org/stable/DeveloperDocumentation/serialization/
    """
  )
end

function node_is_string(s::DeserializerState)::Bool
  s.obj isa JSON.LazyValue || return false
  return JSON.gettype(s.obj) == JSON.JSONTypes.STRING
end

function node_is_array(s::DeserializerState)::Bool
  s.obj isa JSON.LazyValue || return false
  return JSON.gettype(s.obj) == JSON.JSONTypes.ARRAY
end

function node_is_object(s::DeserializerState)::Bool
  s.obj isa JSON.LazyValue || return false
  return JSON.gettype(s.obj) == JSON.JSONTypes.OBJECT
end

function decode_type(s::String)
  return get(reverse_type_map, s) do
    error("unsupported type '$s' for decoding")
  end
end

function decode_type(s::DeserializerState)::Type
  if node_is_string(s)
    str = load_json(s, String)
    uuid = tryparse(UUID, str)
    if !isnothing(uuid)
      if isempty(s.refs)
        return typeof(global_serializer_state.id_to_obj[uuid])
      end
      lazy_obj = s.obj
      s.obj = s.refs[uuid]
      T = decode_type(s)
      s.obj = lazy_obj
      result = T
    else
      result = decode_type(str)
    end
    result isa AbstractDict && return result["default"]
    return result
  end

  if haskey(s, type_key)
    return load_node(s, type_key) do
      obj = decode_type(s)
      obj isa AbstractDict && return obj["default"]
      return obj
    end
  end

  if haskey(s, :name)
    if haskey(s, :_instance)
      name = load_node(s, :name) do; load_json(s, String); end
      instance = load_node(s, :_instance) do; load_json(s, String); end
      return get(reverse_type_map[name], instance) do
        error("unsupported instance '$instance' for decoding")
      end
    else
      return load_node(s, :name) do
        obj = decode_type(s)
        obj isa AbstractDict && return obj["default"]
        return obj
      end
    end
  end
  error("cannot decode type from $(s.obj)")
end

################################################################################
# TypeAndParams Struct
@doc raw"""
    TypeAndParams{T, S}
    TypeAndParams(T::Type, params)
    TypeAndParams(T::Type, pairs::Pair...)

A container pairing a Julia type `T` with its contextual parameters `params`.

`TypeAndParams` values are created by [`type_and_params`](@ref) and consumed by
`load_object`. The `params` field holds whatever context is needed to
reconstruct an object of type `T`: a parent ring, a base field, a
domain/codomain pair, etc.

Access named parameters with `tp[:key]` when `params` is a tuple of `Pair`s.
Retrieve the raw parameters with `params(tp)` and the type with `type(tp)`.

See [`type_and_params`](@ref) for usage examples.
"""
struct TypeAndParams{T, S}
  type::Type{T}
  params::S

  function TypeAndParams(T::Type, params)
    if Base.issingletontype(T)
      return new{T, Nothing}(T, nothing)
    else
      return new{T, typeof(params)}(T, params)
    end
  end
end

TypeAndParams(T::Type, args::Pair...) = TypeAndParams(T, args)

params(tp::TypeAndParams) = tp.params
Oscar.type(tp::TypeAndParams) = tp.type

function Base.getindex(tp::TypeAndParams{T, <:Tuple{Vararg{Pair}}}, key::Symbol) where T
  for (k, v) in tp.params
    k === key && return v
  end
  error("key $key not found in TypeAndParams")
end

Base.haskey(tp::TypeAndParams{T, <:Tuple{Vararg{Pair}}}, key::Symbol) where T =
  any(k === key for (k, _) in tp.params)

@doc raw"""
    type_and_params(obj)

Return a [`TypeAndParams`](@ref) value capturing the type and parent parameters of `obj`.

The result can be passed as the second argument to [`load`](@ref) to reconstruct a
serialized object into the same context as `obj`. See the [`load`](@ref) docstring for
details and examples.
"""
type_and_params(obj::T) where T = TypeAndParams(T, nothing)

function Base.show(io::IO, tp::TypeAndParams{T, Tuple}) where T
  if is_terse(io)
    print(io, "Type parameters for $T")
  else
    io = pretty(io)
    print(io, "Type parameters for $T")
    for param in params(tp)
      println(io, "")
      print(terse(io), Lowercase(), param)
    end
  end
end

function Base.show(io::IO, tp::TypeAndParams{T, S}) where {T, S}
  if is_terse(io)
    print(io, "Type parameters for $T")
  else
    io = pretty(io)
    print(io, "Type parameters for $T ")
    print(terse(io), Lowercase(), params(tp))
  end
end

# ATTENTION
# We need to distinguish between data with a globally defined normal form and data where such a normal form depends on some parameters.
# In particular, this does NOT ONLY depend on the type; see, e.g., FqField.

################################################################################
# High level

function save_object(s::SerializerState, x::Any, key::Symbol)
  set_key(s, key)
  save_object(s, x)
end

function save_json(s::SerializerState, x::Any)
  save_data_json(s, x)
end

function save_json(s::SerializerState, x::Any, key::Symbol)
  set_key(s, key)
  save_json(s, x)
end

function save_header(s::SerializerState, h::Dict{Symbol, Any}, key::Symbol)
  save_data_dict(s, key) do
    for (k, v) in h
      save_object(s, v, k)
    end
  end
end

function save_typed_object(s::SerializerState, x::T) where T
  if Base.issingletontype(T)
    save_object(s, encode_type(T), type_key)
  else
    save_type_and_params(s, x, type_key)
    save_object(s, x, :data)
  end
  if with_attrs(s)
    attrs = attrs_list(T)
    !isempty(attrs) && save_attrs(s, x)
  end
end

function save_typed_object(s::SerializerState, x::T, key::Symbol) where T
  set_key(s, key)
  if serialize_with_id(x)
    # key should already be set before function call
    ref = save_as_ref(s, x)
    save_object(s, ref)
  else
    save_data_dict(s) do
      save_typed_object(s, x)
    end
  end
end

################################################################################
# (save | load) TypeAndParams

function save_type_and_params(s::SerializerState, obj::Any, key::Symbol)
  set_key(s, key)
  save_type_and_params(s, obj)
end

function save_type_and_params(s::SerializerState, obj::T) where T
  save_type_and_params(s, type_and_params(obj))
end

function save_type_and_params(s::SerializerState, tp::TypeAndParams)
  save_data_dict(s) do
    T = type(tp)
    type_encoding = encode_type(T)
    if reverse_type_map[type_encoding] isa Dict
      save_object(s, convert_type_to_string(T), :_instance)
    end
    
    save_object(s, type_encoding, :name)

    # params(tp) isa TypeAndParams if the type isa container type
    if params(tp) isa TypeAndParams
      save_type_and_params(s, params(tp), :params)
    else
      save_typed_object(s, params(tp), :params)
    end
  end
end

function save_type_and_params(s::SerializerState,
                          ::TypeAndParams{T, Nothing}) where T
  type_encoding = encode_type(T)
  if reverse_type_map[type_encoding] isa Dict
    save_data_dict(s) do
      save_object(s, type_encoding, :name)
      save_object(s, convert_type_to_string(T), :_instance)
    end
  else
    save_object(s, type_encoding)
  end
end

function save_type_and_params(s::SerializerState,
                          tp::TypeAndParams{<:TypeAndParams, <:Tuple{Vararg{Pair}}})
  for param in params(tp)
    save_type_and_params(s, param.second, Symbol(param.first))
  end
end

function save_type_and_params(s::SerializerState,
                          tp::TypeAndParams{<:TypeAndParams, <:Tuple})
  save_data_array(s) do 
    for param in params(tp)
      save_type_and_params(s, param)
    end
  end
end

function save_type_and_params(s::SerializerState,
                          tp::TypeAndParams{T, <:Tuple{Vararg{Pair}}}) where T
  save_data_dict(s) do
    save_object(s, encode_type(T), :name)
    save_data_dict(s, :params) do
      for param in params(tp)
        if param.second isa Type
          save_object(s, encode_type(param.second), Symbol(param.first))
        elseif !(param.second isa TypeAndParams)
          if param.second isa Tuple
            save_data_array(s, Symbol(param.first)) do
              for entry in param.second
                if serialize_with_id(entry)
                  save_object(s, save_as_ref(s, entry))
                else
                  save_data_dict(s) do
                    save_typed_object(s, entry)
                  end
                end
              end
            end
          else
            save_typed_object(s, param.second, Symbol(param.first))
          end
        else
          save_type_and_params(s, param.second, Symbol(param.first))
        end
      end
    end
  end
end

function load_type_and_params(s::DeserializerState, T::Type, key::Symbol)
  load_node(s, key) do
    load_type_and_params(s, T)
  end
end

function load_type_array_params(s::DeserializerState)
  load_array_node(s) do _
    T = decode_type(s)
    if node_is_string(s)
      !isnothing(tryparse(UUID, load_json(s, String))) && return load_ref(s)
      return TypeAndParams(T, nothing)
    end
    haskey(s, type_key) && return load_typed_object(s)
    return load_type_and_params(s, T)
  end
end

function load_type_and_params(s::DeserializerState, T::Type)
  if node_is_string(s)
    val = load_json(s, String)
    !isnothing(tryparse(UUID, val)) && return TypeAndParams(T, load_ref(s))
    return TypeAndParams(T, nothing)
  end
  if haskey(s, :params)
    load_node(s, :params) do
      if node_is_array(s)
        p = load_type_array_params(s)
      elseif node_is_string(s) || haskey(s, :params)
        U = decode_type(s)
        if Base.issingletontype(U)
          p = U()
        elseif node_is_string(s) && !isnothing(tryparse(UUID, load_json(s, String)))
          # a reference: the param is the referenced object itself
          p = load_ref(s)
        else
          # a nested type node: keep its type, matching `type_and_params`
          p = load_type_and_params(s, U)
        end
      # handle cases where type_and_params is a dict of params
      elseif !haskey(s, type_key)
        pairs_vec = Pair{Symbol, Any}[]
        for k in propertynames(s.obj)
          v = load_node(s, k) do
            if node_is_array(s)
              return load_type_array_params(s)
            end
            if haskey(s, type_key)
              return load_typed_object(s)
            end
            U = decode_type(s)
            if node_is_string(s)
              uuid_str = load_json(s, String)
              !isnothing(tryparse(UUID, uuid_str)) && return load_ref(s)
              return TypeAndParams(U, nothing)
            end
            return load_type_and_params(s, U)
          end
          push!(pairs_vec, k => v)
        end
        return TypeAndParams(T, pairs_vec...)
      else
        p = load_typed_object(s)
      end
      # all types where the type T should be updated with a subtype i.e. T -> T{U}
      # need to implement their own method, see for example containers
      return TypeAndParams(T, p)
    end
  elseif haskey(s, :_instance)
    TypeAndParams(T, nothing)
  else
    return TypeAndParams(T, load_typed_object(s))
  end
end

function load_typed_object(s::DeserializerState, key::Symbol; override_params::Any = nothing)
  load_node(s, key) do
    load_typed_object(s; override_params=override_params)
  end
end

# The load mechanism first checks if the type needs to load necessary
# parameters before loading its data, if so a type tree is traversed
function load_typed_object(s::DeserializerState; override_params::Any = nothing)
  T = decode_type(s)
  if !isnothing(override_params)
    tp = load_type_and_params(s, T, type_key)
    tp = TypeAndParams(type(tp), override_params)
  else
    node_is_string(s) && !isnothing(tryparse(UUID, load_json(s, String))) && return load_ref(s)
    tp = load_type_and_params(s, T, type_key)
  end
  Base.issingletontype(type(tp)) && return type(tp)()
  obj = load_node(s, :data) do
    return load_object(s, tp)
  end
  load_attrs(s, obj)
  return obj
end

function load_object(s::DeserializerState, T::Type, key::Union{Symbol, Int})
  load_node(s, key) do
    load_object(s, T)
  end
end

function load_object(s::DeserializerState, tp::TypeAndParams,
                     key::Union{Symbol, Int})
  load_node(s, key) do
    load_object(s, tp)
  end
end

load_object(s::DeserializerState, tp::TypeAndParams{T, Nothing}) where T = load_object(s, T)
load_object(s::DeserializerState, tp::TypeAndParams{Vector{T}, Nothing}) where T = load_object(s, Vector{T})
load_object(s::DeserializerState, tp::TypeAndParams{Matrix{T}, Nothing}) where T = load_object(s, Matrix{T})
load_object(s::DeserializerState, tp::TypeAndParams{Array{T, N}, Nothing}) where {T, N} = load_object(s, Array{T, N})
load_object(s::DeserializerState, tp::TypeAndParams{Set{T}, Nothing}) where T = load_object(s, Set{T})

################################################################################
# Backwards compatibility with the `load_object(s, T, params)` convention
#
# External code may still define `load_object(s, ::Type{<:T}, params)` and call
# `load_object(s, T, params)` or `load(file; params=...)` with the old
# representation of the parameters: a `Dict{Symbol, Any}` for named parameters
# and a `Type` for type-only parameters.

# old -> new representation of parameters
_modern_params(p::Dict{Symbol}) = Tuple(k => _modern_params(v) for (k, v) in p)
_modern_params(p::Type) = TypeAndParams(p, nothing)
_modern_params(p::Tuple) = map(_modern_params, p)
_modern_params(p::NamedTuple) = map(_modern_params, p)
_modern_params(p) = p

# new -> old representation of parameters
_legacy_params(p::Tuple{Vararg{Pair}}) = Dict{Symbol, Any}(k => _legacy_params(v) for (k, v) in p)
_legacy_params(tp::TypeAndParams{T, Nothing}) where T = T
_legacy_params(tp::TypeAndParams) = _legacy_params(params(tp))
_legacy_params(p::Tuple) = map(_legacy_params, p)
_legacy_params(p::NamedTuple) = map(_legacy_params, p)
_legacy_params(p) = p

# calls with the old convention
load_object(s::DeserializerState, T::Type, params::Any) =
  load_object(s, TypeAndParams(T, _modern_params(params)))

function load_object(s::DeserializerState, T::Type, params::Any,
                     key::Union{Symbol, Int})
  load_node(s, key) do
    load_object(s, T, params)
  end
end

# methods that match `load_object(s, T, legacy)` without being a legacy definition
const _legacy_call_shims = (
  which(load_object, Tuple{DeserializerState, Type, Any}),
  which(load_object, Tuple{DeserializerState, Type, Symbol}),
)

# definitions with the old convention: when no method takes the `TypeAndParams`,
# fall back to a `load_object(s, ::Type{<:T}, params)` method, if there is one
function load_object(s::DeserializerState, tp::TypeAndParams{T, S}) where {T, S}
  legacy = _legacy_params(params(tp))
  if !(which(load_object, Tuple{typeof(s), Type{T}, typeof(legacy)}) in _legacy_call_shims)
    return load_object(s, T, legacy)
  end
  modern = _modern_params(params(tp))
  modern === params(tp) && throw(MethodError(load_object, (s, tp)))
  return load_object(s, TypeAndParams(T, modern))
end

################################################################################
# serializing attributes
function save_attrs(s::SerializerState, obj::T) where T
  if any(attr -> has_attribute(obj, attr), attrs_list(T))
    save_data_dict(s, :attrs) do
      for attr in attrs_list(T)
        has_attribute(obj, attr) && save_typed_object(s, get_attribute(obj, attr), attr)
      end
    end
  end
end

function load_attrs(s::DeserializerState, obj::T) where T
  !with_attrs(s) && return

  haskey(s, :attrs) && load_node(s, :attrs) do
    for attr in propertynames(s.obj)
      set_attribute!(obj, attr, load_typed_object(s, attr))
    end
  end
end

################################################################################
# Type Registration
function register_serialization_type(@nospecialize(T::Type), str::String, default::Bool)
  if haskey(reverse_type_map, str) 
    init = reverse_type_map[str]
    # promote the value to a dictionary if necessary
    if init isa Type
      init = Dict{String, Type}(convert_type_to_string(init) => init)
    end
    reverse_type_map[str] = merge(Dict{String, Type}(convert_type_to_string(T) => T), init)
  elseif default
    reverse_type_map[str] = Dict{String, Type}(convert_type_to_string(T) => T)
  else
    reverse_type_map[str] = T
  end

  if default
    if haskey(reverse_type_map[str], "default")
      S = reverse_type_map[str]["default"]
      error("Attempting to overwrite registered default type $S with $T")
    end
    reverse_type_map[str]["default"] = T
  end
end

function register_attr_list(@nospecialize(T::Type),
                            attrs::Union{Vector{Symbol}, Nothing})
  if !isnothing(attrs)
    serialize_with_id(T) || error("Only types that are stored as references can store attributes")
    type_attr_map[encode_type(T)] = attrs
  end
end

import Serialization.serialize
import Serialization.deserialize
import Serialization.serialize_type
import Distributed.AbstractSerializer

# add these here so that the proper errors are thrown
# when the type hasn't been registered
serialize_with_id(::Type) = false
serialize_with_id(obj::Any) = false

function register_serialization_type(ex::Any, str::String, uses_id::Bool, attrs::Any, default::Bool)
  return esc(
    quote
      Oscar.Serialization.register_serialization_type($ex, $str, $default)
      Oscar.Serialization.encode_type(::Type{<:$ex}) = $str
      # There exist types where equality cannot be discerned from the serialization
      # these types require an id so that equalities can be forced upon load.
      # The ids are only necessary for parent types, checking for element type equality
      # can be done once the parents are known to be equal.
      # For example two serializations of QQ[x] require ids to check for equality.
      # Although they're isomorphic rings, they may want to be treated as separate
      # This is done since other software might not use symbols in their serialization of QQ[x].
      # Which will then still allow for the distinction between QQ[x] and QQ[y], i.e.
      # whenever there is a possibility (amongst any software system) that the objects
      # cannot be distinguish on a syntactic level we use ids.
      # Types like ZZ, QQ, and ZZ/nZZ do not require ids since there is no syntactic
      # ambiguities in their encodings.

      Oscar.Serialization.serialize_with_id(obj::T) where T <: $ex = $uses_id
      Oscar.Serialization.serialize_with_id(T::Type{<:$ex}) = $uses_id

      # add list of possible attributes to save for a given type to a global dict
      Oscar.Serialization.register_attr_list($ex, $attrs)

      # only extend serialize on non std julia types
      if !($ex <: Union{Number, String, Bool, Symbol, Vector, Tuple, Matrix, NamedTuple, Dict, Set, Array, Nothing})
        function Oscar.Serialization.serialize(s::Oscar.Serialization.AbstractSerializer, obj::T) where T <: $ex
          Oscar.Serialization.serialize_type(s, T)
          Oscar.Serialization.save(s.io, obj; serializer=Oscar.Serialization.IPCSerializer())

        end
        function Oscar.Serialization.deserialize(s::Oscar.Serialization.AbstractSerializer, T::Type{<:$ex})
          Oscar.Serialization.load(s.io; serializer=Oscar.Serialization.IPCSerializer())
        end
      end
    end)
end

"""
    @register_serialization_type NewType "String Representation of type" uses_id default [:attr1, :attr2]

`@register_serialization_type` is a macro to ensure that the string we generate
matches exactly the expression passed as first argument, and does not change
in unexpected ways when import/export statements are adjusted.

Passing a string argument will override how the type is stored as a string.

When setting `uses_id` the object will be stored as a reference and
will be referred to throughout the serialization sessions using a `UUID`.
This should typically only be used for types that do not have a fixed
normal form for example `PolyRing` and `MPolyRing`.

When registering a type with a "String representation of type" that is shared amongst more than one type, use the `default` flag to declare which type should be loaded by default.
All other types with the same "String  representation of type" are stored with an additional `_instance` key describing their type. 

```
{
  "_ns": {
    "Oscar": [
      "https://github.com/oscar-system/Oscar.jl",
      "1.8.0"
    ]
  },
  "_type": "FiniteField",
  "data": "2",
  "id": "7dc83bd8-4f11-4d30-9e4d-d96629c9a8f4"
}
```
is loaded as a `FqField`

where as 
```
{
  "_ns": {
    "Oscar": [
      "https://github.com/oscar-system/Oscar.jl",
      "1.8.0"
    ]
  },
  "_type": {
    "_instance": "fpField",
    "name": "FiniteField"
  },
  "data": "2"
}
```
is loaded as a `fpField`.
Passing a vector of symbols that correspond to attributes of type
indicates which attributes will be serialized when using save with `with_attrs=true`.

"""
macro register_serialization_type(ex::Any, args...)
  uses_id = false
  str = nothing
  attrs = nothing
  default = false
  for el in args
    if el isa String
      str = el
    elseif el == :uses_id
      uses_id = true
    elseif el == :default
      default = true
    else
      attrs = el
    end
  end
  if str === nothing
    # here we use string since on an expression.
    # this choice means we should write types without the namespace in front
    # when registering, and in convert_type_to_string
    str = string(ex)
  end

  return register_serialization_type(ex, str, uses_id, attrs, default)
end

################################################################################
# Include serialization implementations for various types

include("basic_types.jl")
include("containers.jl")
include("PolyhedralGeometry.jl")
include("Combinatorics.jl")
include("Fields.jl")
include("ToricGeometry.jl")
include("Rings.jl")
include("MPolyMap.jl")
include("Algebras.jl")
include("polymake.jl")
include("TropicalGeometry.jl")
include("QuadForm.jl")
include("GAP.jl")
include("Groups.jl")
include("LieTheory.jl")

include("Upgrades/main.jl")
include("parallel.jl")


################################################################################
# Interacting with IO streams and files

"""
    save(io::IO, obj::Any; metadata::MetaData=nothing, with_attrs::Bool=true, serializer::OscarSerializer=JSONSerializer())
    save(filename::String, obj::Any; metadata::MetaData=nothing, with_attrs::Bool=true, compression::Symbol=:none, pretty_print::Bool=false, serializer::OscarSerializer=JSONSerializer())

Save an object `obj` to the given io stream respectively to the file `filename`.
When used with `with_attrs=true` the object will save its attributes along with
all the attributes of the types used in the object's struct. The attributes that
will be saved are defined during type registration, see
[`@register_serialization_type`](@ref).

The optional `serializer` argument controls the output format and layout.
The default `JSONSerializer` writes a single `.mrdi` file. Other serializers
such as `MultiFileRefSerializer` (multi-file prefix-based) and `LPSerializer` (external LP
file for linear programs) are available. See the
[serialization documentation](@ref serialization) for details and examples.

Setting the optional argument `compression` will compress the file using the
given compression method. The `filename` must have the appropriate file
extension for the chosen compression method.
Currently, only `:none` (default) and `:gzip` are supported.

The `pretty_print` optional argument can be used similar to the standard [JSON](https://juliaio.github.io/JSON.jl/stable/writing/#Pretty-Printing) functionality.

See [`load`](@ref).

# Examples

```jldoctest; setup=:(current=pwd(); cd(mktempdir())), teardown=:(cd(current))
julia> meta = metadata(author_orcid="0000-0000-0000-0042", name="42", description="The meaning of life, the universe and everything")
Oscar.Serialization.MetaData("0000-0000-0000-0042", "42", "The meaning of life, the universe and everything")

julia> save("fourtitwo.mrdi", 42; metadata=meta);

julia> read_metadata("fourtitwo.mrdi")
{
  "author_orcid": "0000-0000-0000-0042",
  "name": "42",
  "description": "The meaning of life, the universe and everything"
}

julia> load("fourtitwo.mrdi")
42
```
"""
function save(io::IO, obj::T; metadata::Union{MetaData, Nothing}=nothing,
              with_attrs::Bool=true,
              pretty_print::Bool=false,
              serializer::OscarSerializer = JSONSerializer()) where T
  if pretty_print
    io = pretty(io)
  end
  s = serializer_open(io, serializer, with_attrs, pretty_print)
  save_data_dict(s) do 
    # write out the namespace first
    save_header(s, get_oscar_serialization_version(), :_ns)

    save_typed_object(s, obj)

    if serialize_with_id(T)
      ref = get(global_serializer_state.obj_to_id, obj, nothing)
      if isnothing(ref)
        ref = global_serializer_state.obj_to_id[obj] = uuid4()
        global_serializer_state.id_to_obj[ref] = obj
      end
      save_object(s, string(ref), :id)
    end

    handle_refs(s)

    if !isnothing(metadata)
      save_json(s, JSON.json(metadata), :meta)
    end
  end
  serializer_close(s)
  return nothing
end

function save(filename::String, obj::Any;
              compression::Symbol=:none,
              serializer::OscarSerializer=JSONSerializer(),
              kwargs...)
  if serializer isa MultiFileRefSerializer
    prefix = if endswith(filename, ".mrdi.gz")
      chopsuffix(filename, ".mrdi.gz")
    elseif endswith(filename, ".mrdi")
      chopsuffix(filename, ".mrdi")
    else
      filename
    end
    main_ext = compression == :gzip ? ".mrdi.gz" : ".mrdi"
    main_file = prefix * main_ext
    prefix_dir = isempty(dirname(prefix)) ? pwd() : dirname(prefix)

    inner_serializer = MultiFileRefSerializer(prefix, compression)
    temp_file = tempname(prefix_dir)
    if compression == :gzip
      open(CodecZlib.GzipCompressorStream, temp_file, "w") do file
        save(file, obj; serializer=inner_serializer, kwargs...)
      end
    else
      open(temp_file, "w") do file
        save(file, obj; serializer=inner_serializer, kwargs...)
      end
    end
    Base.Filesystem.rename(temp_file, main_file)
    return nothing
  end
  temp_file = tempname(dirname(abspath(filename)))
  
  if compression == :none
    open(temp_file, "w") do file
      save(file, obj; serializer=serializer, kwargs...)
    end
  elseif compression == :gzip
    @req endswith(filename, ".gz") "For gzip compression the filename should end with .gz"
    open(CodecZlib.GzipCompressorStream, temp_file, "w") do file
      save(file, obj; serializer=serializer, kwargs...)
    end
  else
    error("Unsupported compression method: $compression")
  end
  Base.Filesystem.rename(temp_file, filename) # atomic "multi process safe"
  return nothing
end

function _load_with_state(do_load, io::IO, serializer::OscarSerializer, with_attrs::Bool)
  s = deserializer_open(io, serializer, with_attrs)
  if :id in propertynames(s.obj)
    id = JSON.parse(s.obj[:id], UUID)
    if haskey(global_serializer_state.id_to_obj, id)
      return global_serializer_state.id_to_obj[id]
    end
  end

  # handle different namespaces
  polymake_obj = load_node(s) do
    @req :_ns in propertynames(s.obj) "Namespace is missing"
    outer_obj = s.obj
    load_node(s, :_ns) do
      if :polymake in propertynames(s.obj)
        return load_from_polymake(JSON.parse(outer_obj; dicttype=Dict{Symbol, Any}))
      end
    end
  end
  if !isnothing(polymake_obj)
    return polymake_obj
  end

  load_node(s, :_ns) do
    @req :Oscar in propertynames(s.obj) "Not an Oscar object"
  end

  # deal with upgrades
  file_version = load_node(s) do
    serialization_version_info(s.obj)
  end
  # A file needs upgrading iff some upgrade script targets a version newer than the
  # file's effective version. Gate on the newest upgrade script rather than on
  # VERSION_NUMBER: for DEV builds the file's version string carries a commit hash
  # (e.g. "1.8.0-DEV-<hash>"), and comparing that against VERSION_NUMBER orders the two
  # by hash characters rather than by upgrade state, which can wrongly skip upgrades.
  if effective_upgrade_version(file_version) < version(last(upgrade_scripts))
    # we need a mutable dictionary
    jsondict = upgrade(file_version, load_json(s, Dict{Symbol, Any}))
    jsondict_str = JSON.json(jsondict)
    s = deserializer_open(IOBuffer(jsondict_str),
                          serializer,
                          with_attrs)
  end

  try
    loaded = do_load(s)
    if haskey(s, :id)
      load_node(s, :id) do
        id = load_json(s, UUID)
        global_serializer_state.obj_to_id[loaded] = id
        global_serializer_state.id_to_obj[id] = loaded
      end
    end
    return loaded
  catch e
    if VersionNumber(replace(string(file_version), r"DEV.+" => "DEV")) > VERSION_NUMBER
      @warn """
      Attempted loading file stored with Oscar version $file_version
      using Oscar version $VERSION_NUMBER
      """
    end
    if contains(string(file_version), "DEV")
      commit = split(string(file_version), "-")[end]
      @warn "Attempted loading file stored using a DEV version with commit $commit"
    end
    rethrow(e)
  end
end

"""
    load(io::IO; params::Any = nothing, type::Any = nothing, with_attrs::Bool=true, serializer::OscarSerializer=JSONSerializer())
    load(filename::String; params::Any = nothing, type::Any = nothing, with_attrs::Bool=true, serializer::OscarSerializer=JSONSerializer())
    load(io::IO, tp::TypeAndParams; with_attrs::Bool=true, serializer::OscarSerializer=JSONSerializer())
    load(filename::String, tp::TypeAndParams; with_attrs::Bool=true, serializer::OscarSerializer=JSONSerializer())

Load the object stored in the given io stream respectively in the file `filename`.

If `params` is specified, then the root object of the loaded data will attempt a
load using these parameters. In the case of rings this results in setting its
parent, or in the case of a container of ring types such as `Vector` or `Tuple`,
the parent of the entries will be set using their `params`.

If a type `T` is given then attempt to load the root object of the data being
loaded with this type; if this fails, an error is thrown.

If `with_attrs=true` the object will be loaded with attributes available from
the file (or serialized data).

The optional `serializer` argument must match the one used when saving. Pass the
same serializer instance (e.g. `MultiFileRefSerializer()` or `LPSerializer(basepath)`)
that was used with `save`. See the
[serialization documentation](@ref serialization) for details and examples.

If the file was created with `compression=:gzip` and the filename ends in `.gz`,
the file will be decompressed on-the-fly automatically.

See [`save`](@ref).

## Using `TypeAndParams` directly

Call [`type_and_params`](@ref) on an already-loaded object to capture its type and
parent context, then pass the result as the second argument to `load`. The root object
of the file is reconstructed using the supplied context (`TypeAndParams`) taken from a given
loaded object instead of the one stored in the file.

Because the context is taken from the supplied `TypeAndParams`, the type and parameters
stored in the file's `_type` branch are not used for the root object. In particular, any
UUID-based parameter references stored there (the file's `_refs` for the root's parent
context) are ignored — the supplied parameters are used instead. Only the object's `data`
branch is read from the file.

```jldoctest; setup=:(current=pwd(); cd(mktempdir())), teardown=:(cd(current))
julia> R, x = QQ[:x]
(Univariate polynomial ring in x over QQ, x)

julia> p = x^2 - x + 1
x^2 - x + 1

julia> save("p.mrdi", p)

julia> p_loaded = load("p.mrdi", type_and_params(p))
x^2 - x + 1

julia> parent(p_loaded) === R
true
```

Loading a ring homomorphism back into the same rings it was defined over:
```jldoctest; setup=:(current=pwd(); cd(mktempdir())), teardown=:(cd(current))
julia> R, (x, y) = QQ[:x, :y];

julia> S, (a, b) = QQ[:a, :b];

julia> phi = hom(R, S, [a + b, a - b])
Ring homomorphism
  from multivariate polynomial ring in 2 variables over QQ
  to multivariate polynomial ring in 2 variables over QQ
defined by
  x -> a + b
  y -> a - b

julia> save("phi.mrdi", phi)

julia> U, (u, v) = QQ[:u, :v];

julia> T, (z, w) = QQ[:z, :w];

julia> psi = hom(U, T, [w,  - z])
Ring homomorphism
  from multivariate polynomial ring in 2 variables over QQ
  to multivariate polynomial ring in 2 variables over QQ
defined by
  u -> w
  v -> -z

julia> tp = type_and_params(psi);

julia> load("phi.mrdi", tp)
Ring homomorphism
  from multivariate polynomial ring in 2 variables over QQ
  to multivariate polynomial ring in 2 variables over QQ
defined by
  u -> z + w
  v -> z - w
```

# Examples

```jldoctest; setup=:(current=pwd(); cd(mktempdir())), teardown=:(cd(current))
julia> save("fourtitwo.mrdi", 42);

julia> load("fourtitwo.mrdi")
42

julia> load("fourtitwo.mrdi"; type=Int64)
42

julia> R, x = QQ[:x]
(Univariate polynomial ring in x over QQ, x)

julia> p = x^2 - x + 1
x^2 - x + 1

julia> save("p.mrdi", p)

julia> p_loaded = load("p.mrdi", params=R)
x^2 - x + 1

julia> parent(p_loaded) === R
true

julia> save("p_v.mrdi", [p, p])

julia> loaded_p_v = load("p_v.mrdi", params=R)
2-element Vector{QQPolyRingElem}:
 x^2 - x + 1
 x^2 - x + 1

julia> parent(loaded_p_v[1]) === parent(loaded_p_v[2]) === R
true
```
"""
function load(io::IO, tp::TypeAndParams;
              serializer::OscarSerializer=JSONSerializer(), with_attrs::Bool=true)
  _load_with_state(io, serializer, with_attrs) do s
    Base.issingletontype(type(tp)) && return type(tp)()
    obj = load_object(s, tp, :data)
    load_attrs(s, obj)
    return obj
  end
end


function load(io::IO; params::Any=nothing, type::Any=nothing,
              serializer::OscarSerializer=JSONSerializer(), with_attrs::Bool=true)
  # backwards compatibility: the `params` keyword used to take a `TypeAndParams`
  params isa TypeAndParams && return load(io, params; serializer, with_attrs)
  _load_with_state(io, serializer, with_attrs) do s
    if type !== nothing
      U = load_node(s, type_key) do
        decode_type(s)
      end
      U <: type || U >: type || error("Type in file doesn't match target type: $U not a subtype of $type")
      Base.issingletontype(type) && return type()
      if isnothing(params)
        tp_inner = load_node(s, type_key) do
          load_type_and_params(s, U)
        end
        params = tp_inner.params
      end
      load_object(s, TypeAndParams(type, params), :data)
    else
      load_typed_object(s; override_params=params)
    end
  end
end

# `args` is empty or a single `TypeAndParams`
function load(filename::String, args::TypeAndParams...;
              serializer::OscarSerializer=JSONSerializer(), kwargs...)
  if serializer isa MultiFileRefSerializer
    if endswith(filename, ".mrdi.gz")
      main_file = filename
      prefix = chopsuffix(filename, ".mrdi.gz")
    elseif endswith(filename, ".mrdi")
      main_file = filename
      prefix = chopsuffix(filename, ".mrdi")
    else
      prefix = filename
      main_gz = prefix * ".mrdi.gz"
      main_file = isfile(main_gz) ? main_gz : prefix * ".mrdi"
    end
    compression = endswith(main_file, ".gz") ? :gzip : :none
    if compression == :gzip
      open(CodecZlib.GzipDecompressorStream, main_file) do file
        return load(file, args...; serializer=MultiFileRefSerializer(prefix, compression), kwargs...)
      end
    else
      open(main_file) do file
        return load(file, args...; serializer=MultiFileRefSerializer(prefix), kwargs...)
      end
    end
  elseif endswith(filename, ".gz")
    open(CodecZlib.GzipDecompressorStream, filename) do file
      return load(file, args...; serializer=serializer, kwargs...)
    end
  else
    open(filename) do file
      return load(file, args...; serializer=serializer, kwargs...)
    end
  end
end

export @register_serialization_type
export DeserializerState
export encode_type
export load
export load_array_node
export load_attrs
export load_node
export load_object
export load_ref
export save
export save_as_ref
export save_attrs
export save_data_array
export save_data_basic
export save_data_dict
export save_data_json
export save_object
export SerializerState
export serialize_with_id
export set_key
export TypeAndParams
export type_and_params
export with_attrs

end # module Serialization

using Oscar.Serialization
import Oscar.Serialization: load_object, save_object, type_and_params
import Oscar.Serialization: reset_global_serializer_state

# FIXME: the following functions are exported by us but undocumented
import Oscar.Serialization: metadata, read_metadata
