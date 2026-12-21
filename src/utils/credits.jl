# Credits for the entries of docs/oscar_references.bib that have a DOI, by their
# key. See `@credit` and `@collect_credits` in AbstractAlgebra:
#
#   @credit OscarCredits[:Kem99]
#   @credit OscarCredits[Symbol("BES-E-D21")]

const OscarCredits = let file = joinpath(@__DIR__, "..", "..", "docs", "oscar_references.bib")
  include_dependency(file)
  read_credits(file)
end
