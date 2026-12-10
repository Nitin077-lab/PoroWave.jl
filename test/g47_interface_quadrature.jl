include("common.jl")
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
include("interface_power_runs.jl")
const FIXED_DARCY=5.263855775739199e-7
@testset "M4.I04 fine candidate assembly and volume quadrature" begin
    id="N64_h0.00625_L8_far0.125"
    previous=JSON3.read(read(joinpath(ROOT,"reference/interface_q5_candidate_20261012.json"),String))
    q5=only(filter(c->c.id==id,previous.cases))
    f=merge(curved_hydraulic_fixture(64,.00625;liner_elements=8,far_max=.125),(;case_id=id,interface_reference=true))
    ref=hydraulic_request(f);run=curved_hydraulic_solve(f,ref;nq=7)
    m7=curved_hydraulic_mechanics(f,run,ref;nq=7)
    m9=curved_hydraulic_mechanics(f,run,ref;nq=9)
    trace=interface_power_observe(f,run,ref;nq=7)
    z(x)=complex(x[1],x[2])
    assembly_active=100abs(real(m7.raw_interface_power_sum_W_per_m)-real(z(q5.mechanics.raw_interface_power_sum_W_per_m)))/FIXED_DARCY
    assembly_outer=100abs(real(m7.physical_outer_complex_power_W_per_m)-real(z(q5.mechanics.physical_outer_complex_power_W_per_m)))/FIXED_DARCY
    volume=100abs(m7.Darcy_average_W_per_m-m9.Darcy_average_W_per_m)/FIXED_DARCY
    case=(;id,nt=64,h=.00625,liner_elements=8,far_max=.125,assembly_nq=7,trace,mechanics=m7,mechanics_q9=m9,
        fixed_Darcy_W_per_m=FIXED_DARCY,assembly_interface_change_percent_fixed_Darcy=assembly_active,
        assembly_outer_change_percent_fixed_Darcy=assembly_outer,volume_7_9_change_percent_fixed_Darcy=volume,
        interface_active_power_percent_fixed_Darcy=100abs(real(m7.raw_interface_power_sum_W_per_m))/FIXED_DARCY,
        baseline_source="Frozen original G45 case record packed into reference/interface_q5_candidate_20261012.json; reference file SHA retained in source archive.",
        scope="Fine mesh assembly5/7 and independent volume7/9 sensitivity only; physical field results remain those of G45 and are not relabelled by this diagnostic.")
    save_result("g47_interface_quadrature",(;cases=[case]))
    println("QUADRATURE ",case);flush(stdout)
    @test run.diagnostics["backward_error"]<1e-9
    @test assembly_active<.1
    @test assembly_outer<.1
    @test volume<.1
end
