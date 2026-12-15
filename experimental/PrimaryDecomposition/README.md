# Primary decomposition

Native implementation of the functionality of Singular's `primdec.lib`
(GTZ and Shimoyama–Yokoyama primary decomposition, minimal associated primes,
radicals and equidimensional decompositions). Benchmark scripts comparing it to
Singular are in `etc/benchmark_primary_decomposition*.jl`.

All results are exact. Over `QQ`, some steps for zero-dimensional ideals use
msolve, whose results are verified exactly before they are used; see the
section "Verification of results over `QQ`" in `docs/src/primary_decomposition.md`.
