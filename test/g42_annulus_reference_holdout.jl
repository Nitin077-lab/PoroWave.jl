include("common.jl")
@testset "M0 held-out 80-digit annulus reference qualification" begin
    radii=["2.000000000000","2.000000031416","2.004123456789","2.017321456789","2.048371456789",
           "2.113571456789","3.141592653590","7.987654321012"]
    input=joinpath(RESULTS,"annulus_holdout_request.json")
    high=joinpath(RESULTS,"annulus_holdout80.json");fast=joinpath(RESULTS,"annulus_holdout_fast.json")
    open(input,"w") do io;JSON3.write(io,(;radii,digits=80));end
    python=get(ENV,"ANNULUS_REF_PYTHON","python3")
    run(`$python $(joinpath(ROOT,"scripts/annulus_reference_v2.py")) $input $high`)
    run(`$python $(joinpath(ROOT,"scripts/annulus_reference_v3.py")) $input $fast $(joinpath(ROOT,"reference/annulus_trusted50.json"))`)
    a=JSON3.read(read(high,String));b=JSON3.read(read(fast,String));c(z)=complex(z[1],z[2])
    differences=Any[]
    @test !isempty(a.rows) && length(a.rows)==length(b.rows)
    for (hi,lo) in zip(a.rows,b.rows)
        @test hi.r==lo.r
        d=abs.(c.(hi.total)-c.(lo.total));di=abs.(c.(hi.incident)-c.(lo.incident))
        dr=abs(c(hi.relative)-c(lo.relative));dg=abs(c(hi.gradp)-c(lo.gradp))
        @test maximum(d[1:2])<1e-13 && maximum(di[1:2])<1e-13
        @test maximum(d[3:5])<1e-7 && maximum(di[3:5])<1e-7
        @test dr<1e-18 && dg<1e-7
        push!(differences,(;radius_m=hi.r,state_absolute=d,incident_absolute=di,relative_m=dr,gradient_Pa_per_m=dg))
    end
    save_result("g42_annulus_reference_holdout",Dict("differences"=>differences,
        "scope"=>"Held-out wall-layer and far-field coordinates: Float64 stable functions versus original 80-digit continuum coefficients and functions. No FE input or parameter fitting."))
end
