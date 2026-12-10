include("common.jl")
include("closed_form_runs.jl")
using SHA
records=Any[]
refroot=joinpath(ROOT,"reference","comsol_column")
@testset "G26 RT1 direct independent COMSOL comparison" begin
    m=P.production_material();om=2pi;L=20.;ub=1e-6
    oldpath=joinpath(refroot,"continuous_comparison.json")
    old=JSON3.read(read(oldpath,String))
    delta=sqrt(2P.diffusivity(m)/om)
    base=sort(-cumsum(vcat([0.],P.twosided_steps(L,delta/10,delta/10,1.08,.5))))
    base[1]=-L;base[end]=0.
    lines=vcat([base[e]+j*(base[e+1]-base[e])/4 for e in 1:length(base)-1 for j in 0:3],[0.])
    for top in (:drained,:sealed)
        path=joinpath(refroot,"$(top)_800.csv")
        raw=permutedims(reduce(hcat,[parse.(Float64,split(strip(s),r"[\s,]+")) for s in readlines(path) if !isempty(strip(s)) && !startswith(strip(s),"%")]))
        y=raw[:,1];cm=complex.(raw[:,2:2:8],-raw[:,3:2:9])
        @test length(y)==801 && abs(first(y)+L)<1e-10 && abs(last(y))<1e-10
        mesh=column_mesh(lines);dm=P.conservative_rt1_dofs(mesh);c=P.Constraints()
        for k in axes(mesh.X,2);P.fix!(c,dm.U[1,k]);end
        for k in mesh.sets[:base];P.fix!(c,dm.U[2,k],ub);end
        for owners in dm.owners
            length(owners)==1 || continue
            e,j=only(owners);j==3 && top==:drained && continue
            for d in dm.F[2j-1:2j,e];P.fix!(c,d);end
        end
        A=P.conservative_matrix(mesh,dm,[m],om;ps=m.G);T,g=P.conservative_transformation(dm,c)
        z,_=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3)
        ex=P.column_solution(m,om,L;ub=ub+0im,top)
        vals=zeros(ComplexF64,801,4);refs=similar(vals)
        for j in eachindex(y)
            e=clamp(searchsortedlast(lines,y[j]),1,length(lines)-1);eta=2*(y[j]-lines[e])/(lines[e+1]-lines[e])-1
            f=P.conservative_fields(mesh,dm,z,e,0.,eta;ps=m.G)
            sigma=P.lame(m)*tr(f.gU)+2m.G*f.gU[2,2]-m.alpha*f.p
            vals[j,:]=[f.U[2],f.p,-im*om*f.r[2],sigma]
            v=ex(y[j]);refs[j,:]=[v[1],v[3],-im*om*m.n*(v[2]-v[1]),v[4]]
        end
        wt=ones(801);wt[[1,end]].=.5;metrics=Dict{String,Any}()
        for (j,name) in enumerate(("solid_displacement","pore_pressure","relative_discharge","total_normal_stress"))
            peak=maximum(abs,refs[:,j]);r2=sum(wt.*abs2.(refs[:,j]))
            metrics[name]=Dict("rt1_reference_peak_relative"=>maximum(abs,vals[:,j]-refs[:,j])/peak,
                "rt1_reference_L2_relative"=>sqrt(sum(wt.*abs2.(vals[:,j]-refs[:,j]))/r2),
                "rt1_comsol_difference_fixed_reference_peak"=>maximum(abs,vals[:,j]-cm[:,j])/peak,
                "comsol_reference_peak_relative"=>maximum(abs,cm[:,j]-refs[:,j])/peak,
                "reference_peak"=>peak)
        end
        a=P.conservative_audit(mesh,dm,z,[m],om;ps=m.G)
        previous=only(filter(r->r.case==string(top) && haskey(r,:porowave_mesh_level) && r.porowave_mesh_level==4,old.records))
        olddenom=previous.local_sum_abs_storage_m2+previous.local_sum_abs_outward_m2
        fixedclosure=sum(abs,a.defect)/olddenom
        energy_path=joinpath(refroot,"$(top)_800_energy.csv")
        eng=parse.(Float64,split(only([s for s in readlines(energy_path) if !isempty(strip(s)) && !startswith(strip(s),"%")]),','))
        # COMSOL reports power per horizontal area; FE width is 0.5 m.
        energy_difference=abs(a.darcy_power/.5-eng[1])/eng[1]
        @test fixedclosure<1e-6
        @test metrics["pore_pressure"]["rt1_comsol_difference_fixed_reference_peak"]<1e-5
        @test metrics["relative_discharge"]["rt1_comsol_difference_fixed_reference_peak"]<.01
        @test energy_difference<1e-5
        push!(records,Dict("case"=>string(top),"elements"=>460,"fields"=>metrics,
            "old_closure_relative"=>previous.local_closure,"new_closure_fixed_old_denominator"=>fixedclosure,
            "old_activity_m2"=>olddenom,"new_activity_m2"=>a.activity,"new_sum_abs_defect_m2"=>sum(abs,a.defect),
            "darcy_power_relative_difference_comsol"=>energy_difference,
            "comsol_sha256"=>bytes2hex(sha256(read(path))),"comsol_energy_sha256"=>bytes2hex(sha256(read(energy_path))),
            "old_comparison_sha256"=>bytes2hex(sha256(read(oldpath)))))
    end
end
save_result("g26_conservative_external",Dict("cases"=>records,"scope"=>"Direct comparison to existing independent COMSOL dynamic custom PDE, not native acoustics. Identical material/loading and 801 positions; opposite phasor convention conjugated. Fixed old activity denominator for conservation comparison. COMSOL flux-gradient boundary error remains distinct from RT1 reference error."))
