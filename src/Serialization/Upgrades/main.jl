# Upgrade scripts contain code to upgrade files that were serialized with an older
# format to the next file format version. Thus to upgrade a file to
# the latest format, one needs to apply all possible upgrade scripts in
# successive order as determined by their version until finally the file has
# been upgraded to the latest format.

# Warning: The object is not saved to the new format, that is left to the user

@doc raw"""
    UpgradeScript(version::VersionNumber, script::Function)

Any upgrade scripts should be created using the `UpgradeScript`
constructor and then pushed to the `upgrade_scripts_set`. The
name of the function is not particularly important however one
should be assigned so that it can be used for recursion if
necessary for upgrade. The upgrade script should be independent
from any Oscar code and should rely solely on `julia` core
functionality so to avoid conflicts with any future Oscar code
deprecations.

# Examples
```
push!(upgrade_scripts_set, UpgradeScript(
  v"0.13.0",
  function upgrade_0_13_0(s::UpgradeState, dict::AbstractDict{String, Any})
      ...
  end
))
```
"""
struct UpgradeScript
  version::VersionNumber # version to be upgraded to
  script::Function
end

function version(upgrade_script::UpgradeScript)
  return upgrade_script.version
end

function script(upgrade_script::UpgradeScript)
  return upgrade_script.script
end

mutable struct UpgradeState
  id_to_dict::Dict{String, Any}
  nested_level::Int
end

function UpgradeState()
  return UpgradeState(Dict{String, Any}(), 0)
end

(u_s::UpgradeScript)(s::UpgradeState,
                     dict::AbstractDict{String, Any}) = script(u_s)(s, dict)

# The list of all available upgrade scripts
const upgrade_scripts_set = Set{UpgradeScript}()

"""
    upgrade_data(upgrade::Function, s::UpgradeState, dict::AbstractDict)

`upgrade_data` is a helper function that provides functionality for
recursing on the tree structure. Used for upgrades up to 0.12.2.
"""
function upgrade_data(upgrade::Function, s::UpgradeState, dict::AbstractDict)
  s.nested_level += 1
  # file comes from polymake
  haskey(dict, "_ns") && haskey(dict["_ns"], "polymake") && return dict

  upgraded_dict = Dict{String, Any}()
  for (key, dict_value) in dict
    if dict_value isa String || dict_value isa Int64 || dict_value isa Bool
      upgraded_dict[key] = dict_value
    elseif dict_value isa AbstractDict
      s.nested_level += 1
      upgraded_dict[key] = upgrade(s, dict_value)
      s.nested_level -= 1
    else  # not a string or a dictionary, so must be a vector
      new_value = []
      for v in dict_value
        if v isa String
          push!(new_value, v)
        else
          s.nested_level += 1
          push!(new_value, upgrade(s, v))
          s.nested_level -= 1
        end
      end
      upgraded_dict[key] = new_value
    end
  end
  s.nested_level -= 1
  return upgraded_dict
end

# whether `d` is a type given as a dict, rather than the per-key value types of a Dict
function is_type_dict(d::AbstractDict)
  haskey(d, "name") && d["name"] isa String || return false
  all(in(("name", "params", "_ns", "_instance")), keys(d)) || return false
  return haskey(d, "params") || haskey(d, "_ns") || haskey(d, "_instance")
end

"""
    rename_types(dict::AbstractDict, renamings::AbstractDict{String})

Provides functionality for recursing on the tree structure of `dict`
and replace all type names that occur as keys in renamings with the values.
A value may also be a dict, such as one holding a `name` and an `_instance`,
which is then merged into the type description.
"""
function rename_types(dict::AbstractDict, renamings::AbstractDict{String})
  function upgrade_type(d::String)
    new_type = get(renamings, d, d)
    return new_type isa AbstractDict ? Dict{String, Any}(new_type) : new_type
  end

  # params may hold values that are not types, such as the dims of an array
  upgrade_type(x::Any) = x

  function upgrade_type(v::Vector)
    return map(upgrade_type, v)
  end
  
  function upgrade_type(d::AbstractDict)
    upg_d = d

    if haskey(d, "name")
      new_type = get(renamings, d["name"], d["name"])
      if new_type isa AbstractDict
        merge!(upg_d, new_type)
      else
        upg_d["name"] = new_type
      end
    elseif haskey(d, "_type")
      upg_d["_type"] = upgrade_type(d["_type"])
      return upg_d
    else
      # a dict of types, such as the per-key types of a Dict
      for (k, v) in d
        upg_d[k] = upgrade_type(v)
      end
      return upg_d
    end

    if haskey(d, "params")
      if d["params"] isa AbstractDict
        if haskey(d["params"], "_type")
          upg_d["params"]["_type"] = upgrade_type(d["params"]["_type"])

        else
          for (k, v) in d["params"]
            if k == "value_params" && v isa Vector
              # per-key value types of a Dict, as [key, type] pairs
              upg_d["params"][k] = [[kv[1], upgrade_type(kv[2])] for kv in v]
            elseif k == "value_params" && v isa AbstractDict && !is_type_dict(v)
              # per-key value types of a Dict, as a dict
              upg_d["params"][k] = Dict{String, Any}(kk => upgrade_type(vv) for (kk, vv) in v)
            else
              upg_d["params"][k] = upgrade_type(v)
            end
          end
        end
      elseif d["params"] isa Vector
        upg_d["params"] = upgrade_type(d["params"])
      elseif d["params"] isa String
        upg_d["params"] = upgrade_type(d["params"])
      end
    end

    return upg_d
  end

  if haskey(dict, "_type")
    dict["_type"] = upgrade_type(dict["_type"])
  end
  return dict
end

function upgrade_recursive(upgrade::Function, s::UpgradeState, dict::AbstractDict)
  # all containers have a Dict for their type description
  # with a name and a params key
  if haskey(dict, "data") && dict["data"] isa AbstractDict && !isempty(dict["data"]) && all(e -> e isa String, dict["data"])
    ref_entry = get(s.id_to_dict, dict["data"][1], nothing)
    if !isnothing(ref_entry)
      ref_entry = upgrade(s, ref_entry)
      dict["_type"]["params"] = ref_entry["_type"]
    end
  end

  if haskey(dict, "attrs")
    for (k, v) in dict["attrs"]
      if v isa AbstractDict
        dict["attrs"][k] = upgrade(s, v)
      end
    end
  end

  if dict["_type"] isa AbstractDict && haskey(dict["_type"], "name")
    type_name = dict["_type"]["name"]
  else
    type_name = dict["_type"]
  end

  if type_name in ["Vector", "Set", "Matrix"]
    subtype = dict["_type"]["params"]
    upgraded_entry = nothing
    dict["data"] = upgrade_entries(dict["data"]) do entry
      upgraded_entry = upgrade(s, Dict{String, Any}("_type" => subtype, "data" => entry))
      return upgraded_entry["data"]
    end
    if !isnothing(upgraded_entry)
      dict["_type"]["params"] = upgraded_entry["_type"]
    end
  elseif type_name == "MultiDimArray"
    subtype = dict["_type"]["params"]["subtype_params"]
    upgraded_entries = Dict{String, Any}[]
    upgraded_entry = nothing
    for entry in dict["data"]
      upgraded_entry = upgrade(s, Dict{String, Any}("_type" => subtype, "data" => entry))
      push!(upgraded_entries, upgraded_entry)
    end
    if !isnothing(upgraded_entry)
      dict["_type"]["params"]["subtype_params"] = upgraded_entry["_type"]
    end
    dict["data"] = [u_e["data"] for u_e in upgraded_entries]

  elseif type_name == "Tuple"
    upgraded_entries = Dict{String, Any}[]
    upgraded_entry = nothing

    # catch empty tuples here before zip
    !haskey(dict, "data") && return dict
    for (type, entry) in zip(dict["_type"]["params"], dict["data"])
      upgraded_entry = upgrade(s, Dict{String, Any}("_type" => type, "data" => entry))
      push!(upgraded_entries, upgraded_entry)
    end
    dict["_type"]["params"] = [u_e["_type"] for u_e in upgraded_entries]
    dict["data"] = [u_e["data"] for u_e in upgraded_entries]
  elseif type_name == "NamedTuple"
    upgraded_entries = Dict{String, Any}[]
    upgraded_entry = nothing
    params = dict["_type"]["params"]
    if params isa AbstractDict && haskey(params, "tuple_params")
      # old format: {names: [...], tuple_params: [...]}
      for (type, entry) in zip(dict["_type"]["params"]["tuple_params"], dict["data"])
        upgraded_entry = upgrade(s, Dict{String, Any}("_type" => type, "data" => entry))
        push!(upgraded_entries, upgraded_entry)
      end
      dict["_type"]["params"]["tuple_params"] = [u_e["_type"] for u_e in upgraded_entries]
    else
      # new format: field names as keys, a NamedTuple if an earlier upgrade
      # had to keep the order of the fields
      upgraded_params = Pair{Symbol, Any}[]
      for (k, entry) in zip(keys(params), dict["data"])
        upgraded_entry = upgrade(s, Dict{String, Any}("_type" => params[k], "data" => entry))
        push!(upgraded_entries, upgraded_entry)
        push!(upgraded_params, Symbol(k) => upgraded_entry["_type"])
      end
      if params isa NamedTuple
        dict["_type"]["params"] = NamedTuple(upgraded_params)
      else
        for (k, v) in upgraded_params
          params[string(k)] = v
        end
      end
    end
    dict["data"] = [u_e["data"] for u_e in upgraded_entries]
  elseif type_name == "Dict"
    key_params = dict["_type"]["params"]["key_params"]

    if haskey(dict["_type"]["params"], "value_params")
      value_params = dict["_type"]["params"]["value_params"]
      # Heterogeneous Dict (new format): value_params is a dict of per-key types
      # detected by absence of "name"/"_type" keys (those indicate a type encoding)
      if value_params isa AbstractDict && !haskey(value_params, "name") && !haskey(value_params, "_type")
        for k in keys(value_params)
          haskey(dict["data"], k) || continue
          upgraded_entry = upgrade(s, Dict{String, Any}("_type" => value_params[k],
                                                        "data" => dict["data"][k]))
          dict["data"][k] = upgraded_entry["data"]
          value_params[k] = upgraded_entry["_type"]
        end
      else
        first_pair = nothing
        function upgrade_pair(k, v)
          upgraded_v = upgrade(s, Dict{String, Any}("_type" => value_params, "data" => v))
          upgraded_k = upgrade(s, Dict{String, Any}("_type" => key_params, "data" => k))
          isnothing(first_pair) && (first_pair = (upgraded_k, upgraded_v))
          return Any[upgraded_k["data"], upgraded_v["data"]]
        end
        if key_params in ["Symbol", "Base.Int", "String"]
          upgraded_data = Dict{String, Any}()
          for (k, v) in dict["data"]
            upgraded_k, upgraded_v = upgrade_pair(k, v)
            upgraded_data[upgraded_k] = upgraded_v
          end
          dict["data"] = upgraded_data
        else
          # non-string keys are stored as an array of [key, value] pairs
          dict["data"] = upgrade_entries(((k, v),) -> upgrade_pair(k, v), dict["data"])
        end

        if !isnothing(first_pair)
          dict["_type"]["params"]["key_params"] = first_pair[1]["_type"]
          dict["_type"]["params"]["value_params"] = first_pair[2]["_type"]
        end
      end
    else
      for k in keys(dict["_type"]["params"])
        k == "key_params" && continue
        upgraded_entry = upgrade(s, Dict{String, Any}("_type" => dict["_type"]["params"][k],
                                         "data" => dict["data"][k]))
        dict["data"][k] = upgraded_entry["data"]
        dict["_type"]["params"][k] = upgraded_entry["_type"]
      end
    end
  elseif type_name in ("Polyhedron", "Cone", "PolyhedralComplex", "PolyhedralFan", "SubdivisionOfPoints")
    if haskey(dict["_type"]["params"], "pm_params")
      pm_dict = Dict{String, Any}(
        "_type" => dict["_type"]["params"]["pm_params"],
        "data" => dict["data"]
      )
      upgraded_pm_dict = upgrade(s, pm_dict)
      dict["_type"]["params"]["pm_params"] = upgraded_pm_dict["_type"]
      dict["data"] = upgraded_pm_dict["data"]
    end
  elseif type_name in ("LinearProgram", "MixedIntegerLinearProgram")
    if haskey(dict["_type"]["params"], "pm_params")
      pm_dict = Dict{String, Any}(
        "_type" => dict["_type"]["params"]["pm_params"],
        "data" => dict["data"]["feasible_region"]
      )
      upgraded_pm_dict = upgrade(s, pm_dict)
      dict["_type"]["params"]["pm_params"] = upgraded_pm_dict["_type"]
      dict["data"]["feasible_region"] = upgraded_pm_dict["data"]
    end
  else
    if dict["_type"] isa AbstractDict && haskey(dict["_type"], "params") && dict["_type"]["params"] isa AbstractDict
      if haskey(dict["_type"]["params"], "_type")
        d = Dict{String, Any}(
          "_type" => dict["_type"]["params"]["_type"],
          "data" => dict["data"]
        )
        upgraded_d = upgrade(s, d)
        dict["_type"]["params"]["_type"] = upgraded_d["_type"]
        dict["data"] = upgraded_d["data"]
      else
        for (k, v) in dict["_type"]["params"]
          if dict["data"] isa AbstractDict && haskey(dict["data"], k)
            d = Dict{String, Any}(
              "_type" => dict["_type"]["params"][k],
              "data" => dict["data"][k]
            )
            upgraded_d = upgrade(s, d)
            dict["_type"]["params"][k] = upgraded_d["_type"]
            dict["data"][k] = upgraded_d["data"]
          elseif dict["_type"]["params"][k] isa AbstractDict && haskey(dict["_type"]["params"][k], "_type")
            dict["_type"]["params"][k] = upgrade(s, dict["_type"]["params"][k])
          end
        end
      end
    end
  end
end

# following order is the order in which upgrades will happen
include("0.11.3.jl")
include("0.12.0.jl")
include("0.12.2.jl")
include("0.13.0.jl")
include("0.15.0.jl")
include("1.1.0.jl")
include("1.2.0.jl")
include("1.3.0.jl")
include("1.4.0.jl")
include("1.6.0.jl")
include("1.6.0+1.jl")
include("1.7.0.jl")
include("1.8.0.jl")
include("1.8.0+1.jl")
include("1.8.0+2.jl")
include("1.9.0.jl")
include("1.9.0+1.jl")

const upgrade_scripts = collect(upgrade_scripts_set)
sort!(upgrade_scripts; by=version)

# For DEV versions like "1.8.0-DEV-1-hash", the n_upgrades count tells us how many
# upgrade scripts for that base version existed when the file was saved — meaning those
# scripts were already applied. Map to the version of the n-th script so upgrade()
# correctly skips already-applied scripts.
#
# Julia parses "1.8.0-DEV-1-hash" with prerelease = ("DEV-1-hash",) as a single
# identifier, so we split on "-" to extract n_upgrades.
function effective_upgrade_version(format_version::VersionNumber)
  pre = format_version.prerelease
  isempty(pre) && return format_version

  # pre[1] has format "DEV-<n_upgrades>-<hash>" or "DEV-<hash>" (n_upgrades=0)
  pre_str = string(only(pre))
  startswith(pre_str, "DEV-") || return format_version

  parts = split(pre_str, "-")
  length(parts) < 3 && return format_version  # no n_upgrades encoded

  n_upgrades = tryparse(Int, string(parts[2]))
  (isnothing(n_upgrades) || iszero(n_upgrades)) && return format_version

  base = Base.thispatch(format_version)
  base_num = findfirst(s -> version(s) == base, upgrade_scripts)
  return version(upgrade_scripts[base_num+n_upgrades-1])
end

################################################################################
# Parsing files for upgrading

# Large arrays without nested objects (e.g. polynomial terms) are kept as raw JSON
# and only parsed when an upgrade script accesses them. This keeps the memory
# needed for upgrading close to the file size.
mutable struct RawJSONArray <: AbstractVector{Any}
  text::String
  parsed::Union{Nothing, Vector{Any}}
end

function parsed(v::RawJSONArray)
  if isnothing(v.parsed)
    v.parsed = JSON.parse(v.text)
    # the text is never read once parsed, so free it
    v.text = ""
  end
  return v.parsed
end

Base.size(v::RawJSONArray) = size(parsed(v))
Base.getindex(v::RawJSONArray, i::Int) = parsed(v)[i]
Base.setindex!(v::RawJSONArray, x, i::Int) = (parsed(v)[i] = x)
JSON.StructUtils.lower(::JSON.JSONStyle, v::RawJSONArray) = isnothing(v.parsed) ? JSON.JSONText(v.text) : v.parsed

const raw_array_min_size = 2^16

# Applies `f` to each entry of a container's data. For a raw array the entries
# are parsed and written back one at a time, so the result stays raw.
function upgrade_entries(f::Function, data)
  data isa RawJSONArray && isnothing(data.parsed) || return map(f, data)
  io = IOBuffer()
  write(io, '[')
  is_first = true
  foreach(JSON.lazy(data.text)) do entry
    is_first || write(io, ',')
    is_first = false
    JSON.json(io, f(upgrade_parse(entry)))
  end
  write(io, ']')
  return RawJSONArray(String(take!(io)), nothing)
end

function upgrade_parse(x::JSON.LazyValues)
  T = JSON.gettype(x)
  if T == JSON.JSONTypes.OBJECT
    obj = JSON.Object{String, Any}()
    foreach(x) do (k, v)
      obj[String(k)] = upgrade_parse(v)
    end
    return obj
  elseif T == JSON.JSONTypes.ARRAY
    text = JSON.parse(x, JSON.JSONText).value
    sizeof(text) < raw_array_min_size && return JSON.parse(text)
    occursin('{', text) || return RawJSONArray(text, nothing)
    arr = Any[]
    foreach(v -> push!(arr, upgrade_parse(v)), x)
    return arr
  end
  return x[]
end

################################################################################
# Loading with upgrade checks on dict
const backref_str = "#backref"

@doc raw"""
    upgrade(format_version::VersionNumber, dict::AbstractDict{String, Any})

Find the first version where an upgrade can be applied and then incrementally
upgrades to each intermediate version until the structure of the current version
has been achieved.
"""
function upgrade(format_version::VersionNumber, dict::AbstractDict{String, Any})
  upgraded_dict = dict
  eff_version = effective_upgrade_version(format_version)
  for upgrade_script in upgrade_scripts
    script_version = version(upgrade_script)
    if eff_version < script_version
      # TODO: use a macro from Hecke that will allow user to suppress
      # such a message
      @debug("upgrading serialized data....",
             maxlog=1)

      upgrade_state = UpgradeState()
      upgraded_dict = upgrade_script(upgrade_state, upgraded_dict)
      if script_version > v"0.13.0"
        if haskey(upgraded_dict, "_refs")
          upgraded_refs = Dict{String, Any}()
          for (k, v) in upgraded_dict["_refs"]
            upgraded_refs[k] = upgrade_script(upgrade_state, v)
          end
          upgraded_dict["_refs"] = upgraded_refs
        end
      end
    end
  end
  upgraded_dict["_ns"] = get_oscar_serialization_version()
  return upgraded_dict
end
