################################################################################
# Upgrade Summary
# More types are moved to the mrdi namespace and renamed accordingly.
# Types that share a name with other types get an `_instance`, given per system,
# as in `"_instance": {"Oscar": "zzModRing"}`.
# The per-key value types of a `Dict` are stored as a list of [key, type] pairs,
# since a dict of per-key types cannot always be told apart from a type.

const renamings_1_9_0_1 = Dict{String, String}([
  ("MPolyIdeal", "PolynomialIdeal"),
  ("MPolyQuoRing", "PolynomialQuotientRing"),
  ("MPolyQuoRingElem", "PolynomialQuotientRingElement"),
  ("Dict", "Dictionary"),
  ("MatSpace", "MatrixSpace"),
  ("MatElem", "MatrixElement"),
  ("Nemo.ZZModRing", "IntegerResidueRing"),
  ("ZZModRingElem", "IntegerResidueRingElement"),
  ("zzModRingElem", "IntegerResidueRingElement"),
  ("AbsSimpleNumField", "NumberField"),
  ("AbsSimpleNumFieldElem", "NumberFieldElement"),
  ("Hecke.RelSimpleNumField", "NumberField"),
  ("Hecke.RelSimpleNumFieldElem", "NumberFieldElement"),
  ("FracField", "FractionField"),
  ("FracElem", "FractionFieldElement"),
  ("PermGroup", "PermutationGroup"),
  ("PermGroupElem", "PermutationGroupElement"),
])

# types that are renamed and need an instance to be loaded as before
const instances_1_9_0_1 = Dict{String, Tuple{String, String}}([
  ("Nemo.zzModRing", ("IntegerResidueRing", "Nemo.zzModRing")),
])

function upgrade_types_1_9_0_1!(t::AbstractDict)
  for k in collect(keys(t))
    k == "data" && continue
    v = t[k]
    if k in ("_type", "params") && v isa String && haskey(instances_1_9_0_1, v)
      name, instance = instances_1_9_0_1[v]
      t[k] = Dict{String, Any}("name" => name, "_instance" => Dict{String, Any}("Oscar" => instance))
    elseif k == "name" && v isa String && haskey(instances_1_9_0_1, v)
      name, instance = instances_1_9_0_1[v]
      t["name"] = name
      t["_instance"] = Dict{String, Any}("Oscar" => instance)
    elseif k == "_instance" && v isa String
      t[k] = Dict{String, Any}("Oscar" => v)
    elseif v isa AbstractDict || v isa AbstractVector
      upgrade_types_1_9_0_1!(v)
    end
  end
  if get(t, "name", nothing) == "Dict" && get(t, "params", nothing) isa AbstractDict
    vp = get(t["params"], "value_params", nothing)
    if vp isa AbstractDict && !is_type_dict(vp)
      t["params"]["value_params"] = Any[Any[k, v] for (k, v) in vp]
    end
  end
  return t
end

function upgrade_types_1_9_0_1!(v::AbstractVector)
  foreach(x -> x isa AbstractDict || x isa AbstractVector ? upgrade_types_1_9_0_1!(x) : nothing, v)
  return v
end

push!(upgrade_scripts_set, UpgradeScript(
  v"1.9.0+1",
  function upgrade_1_9_0_1(s::UpgradeState, dict::AbstractDict{String, Any})
    upgrade_recursive(upgrade_1_9_0_1, s, dict)
    upgrade_types_1_9_0_1!(dict)
    return rename_types(dict, renamings_1_9_0_1)
  end
))
