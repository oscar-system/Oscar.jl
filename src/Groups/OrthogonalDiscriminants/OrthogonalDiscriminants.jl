include("utils.jl")
include("data.jl")
include("gram_det.jl")
include("direct.jl")
include("theoretical.jl")

# backwards compatibility for the examples from the Oscar book
module OrthogonalDiscriminants

using Oscar

const character_of_entry = Oscar.character_of_entry
const od_for_specht_module = Oscar.orthogonal_discriminant_for_specht_module
const od_from_eigenvalues = Oscar.orthogonal_discriminant_from_eigenvalues
const od_from_order = Oscar.orthogonal_discriminant_from_order
const od_from_p_subgroup = Oscar.orthogonal_discriminant_from_p_subgroup
const show_with_ODs = Oscar.show_with_orthogonal_discriminants

end
