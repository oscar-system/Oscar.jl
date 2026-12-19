module EnriquesKodaira
using ..Oscar

export canonical_module_projection
export init_plurigenus_cache
export enriques_kodaira
export ideal_component_dim

include("enriques_kodaira.jl")

end # module

using .EnriquesKodaira

export canonical_module_projection
export init_plurigenus_cache
export enriques_kodaira
export ideal_component_dim
