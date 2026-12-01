# Credits for software and papers that Oscar uses. See `Credit`, `@credit` and
# `@collect_credits` in AbstractAlgebra. Define a credit by its key in
# docs/oscar_references.bib, as a `const` next to the code that uses it:
#
#   const CREDIT_Kem99 = _credit("Kem99")
#   ...
#   @credit CREDIT_Kem99

const _dois = let file = joinpath(@__DIR__, "..", "..", "docs", "oscar_references.bib")
  include_dependency(file)
  dois = Dict{String, String}()
  for entry in split(read(file, String), r"^@"m)
    key = match(r"^\w+\s*\{\s*([^,\s]+)\s*,", entry)
    doi = match(r"^\s*doi\s*=\s*\{([^{}]*)\}"m, entry)
    key === nothing || doi === nothing || (dois[key[1]] = doi[1])
  end
  dois
end

function _credit(key::String)
  haskey(_dois, key) || error("key $key has no DOI in docs/oscar_references.bib")
  return Credit(key, _dois[key])
end
