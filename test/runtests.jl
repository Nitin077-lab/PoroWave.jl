# Package tests (`Pkg.test()`): the self-contained gates, which need nothing outside this source tree.
# The frozen-number regression is tied to the reference machine and is off here; the complete gate set with its
# reference inputs is run with `julia --project=. runtests.jl` (see VERIFICATION.md).
get!(ENV,"POROWAVE_TEST_TIER","portable")
get!(ENV,"POROWAVE_REGRESSION","0")
include(joinpath(@__DIR__,"..","runtests.jl"))
include(joinpath(@__DIR__,"assembly_allocation.jl"))
