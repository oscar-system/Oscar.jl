################################################################################
# The mrdi namespace
#
# Types that are agreed upon between the systems implementing the mrdi format
# form the `mrdi` namespace. It is the default namespace of a file whose header
# lists `mrdi`, so these types are written without a namespace tag. All other
# types are tagged with `"_ns": "Oscar"`.

const mrdi_namespace_url = "https://www.mardi4nfdi.de/mrdi"
const mrdi_namespace_version = v"1.0.0"

const mrdi_types = Set{String}([
  "Boolean",
  "String",
  "Symbol",
  "Integers",
  "Integer",
  "Rationals",
  "Rational",
  "HomogeneousList",
  "InhomogeneousList",
  "Set",
  "FiniteField",
  "FiniteFieldElement",
  "PolynomialRing",
  "Polynomial",
  "PolynomialIdeal",
  "PolynomialQuotientRing",
  "PolynomialQuotientRingElement",
  "Dictionary",
  "MatrixSpace",
  "MatrixElement",
  "IntegerResidueRing",
  "IntegerResidueRingElement",
  "NumberField",
  "NumberFieldElement",
  "FractionField",
  "FractionFieldElement",
  "PermutationGroup",
  "PermutationGroupElement",
])

# Namespaces whose types Oscar loads. Types of any other namespace are
# loaded as a `Dict{String, Any}` holding the `_type` and `data` of the
# object as they appear in the file (and the `_refs` they use).
is_known_namespace(ns::String) = ns == "Oscar" || ns == "mrdi"

is_mrdi_type(T::Type) = encode_type(T) in mrdi_types

# writes the name of `T` and, if needed, its namespace into the current dict
function save_type_name(s::SerializerState, T::Type)
  save_object(s, encode_type(T), :name)
  is_mrdi_type(T) || save_object(s, "Oscar", :_ns)
end

# writes `T` as a type without params, at `key` or at the key already set
function save_type_name(s::SerializerState, T::Type, key::Union{Symbol, Nothing})
  isnothing(key) || set_key(s, key)
  if is_mrdi_type(T)
    save_object(s, encode_type(T))
  else
    save_data_dict(s) do
      save_type_name(s, T)
    end
  end
end

# whether the current node is a type given as a dict, as opposed to, for example,
# the per-key value types of a `Dict` before 1.9.0
function is_type_node(s::DeserializerState)
  haskey(s, :name) || return false
  load_node(() -> node_is_string(s), s, :name) || return false
  all(in((:name, :params, :_ns, :_instance)), propertynames(s.obj)) || return false
  return haskey(s, :params) || haskey(s, :_ns) || haskey(s, :_instance)
end

# whether the current node is a type without params, that is a type name
# or a dict holding only the name and the namespace of a type
function is_type_without_params(s::DeserializerState)
  node_is_string(s) && return true
  return node_is_object(s) && haskey(s, :name) && haskey(s, :_ns) &&
    !haskey(s, :params) && !haskey(s, :_instance)
end

# writes the instance of `T` for the Oscar system; other systems write
# their own entries into the same dict
function save_instance(s::SerializerState, T::Type)
  save_data_dict(s, :_instance) do
    save_object(s, encode_instance(T), :Oscar)
  end
end

################################################################################
# Types of other namespaces

# returned by `decode_type` for a type of a namespace that Oscar does not know
abstract type ForeignType end

# the params of a type of another namespace, the type node as given in the file
struct ForeignTypeParams
  type::Any
end

load_raw_json(s::DeserializerState) = JSON.parse(s.obj; dicttype=Dict{String, Any})

# adds the entries of `_refs` that `d` refers to, directly or indirectly
function add_foreign_refs!(s::DeserializerState, d::Dict{String, Any})
  refs = Dict{String, Any}()
  todo = Any[d]
  while !isempty(todo)
    x = pop!(todo)
    if x isa AbstractDict || x isa AbstractVector
      append!(todo, values(x))
    elseif x isa String
      id = tryparse(UUID, x)
      if !isnothing(id) && haskey(s.refs, id) && !haskey(refs, x)
        refs[x] = JSON.parse(s.refs[id]; dicttype=Dict{String, Any})
        push!(todo, refs[x])
      end
    end
  end
  isempty(refs) || (d["_refs"] = refs)
  return d
end

function load_type_and_params(s::DeserializerState, ::Type{ForeignType})
  return TypeAndParams(Dict{String, Any}, ForeignTypeParams(load_raw_json(s)))
end

# the current node is a typed object whose type is of another namespace
load_foreign_object(s::DeserializerState) = add_foreign_refs!(s, load_raw_json(s))

# the current node is the data of an object of another namespace
function load_object(s::DeserializerState, tp::TypeAndParams{Dict{String, Any}, ForeignTypeParams})
  d = Dict{String, Any}("_type" => params(tp).type, "data" => load_raw_json(s))
  return add_foreign_refs!(s, d)
end
