# G15 Robustness probes beyond the physics gates (scripts/probe_strength.jl): mode solver vs strong form, generic
# eigenproblem and Biot limits; Rayleigh-root scan over k_D and frequency with limit checks; manufactured solution at
# extreme omega/omega_c; FE solve residual / iterative refinement at extreme drag. Record: results/probe_strength.json.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "scripts", "probe_strength.jl"))
@testset "G15 robustness probes" begin
    @test isempty(fails)
end

save_result("g15_robustness", Dict("status"=>"PASS", "probes"=>out))
