# Model checks (check_model) on the level-0 mesh of the earthquake models, box from CMP_BOX (the stored result used
# CMP_BOX=16:16, a 32 x 16 m box), with prescribed row moduli G/Gmax = 0.5-0.9 (not the converged equivalent-linear
# state), the conductivities and wall conditions of Table 4. Elements of the absorbing layers are not counted.
# Output: $EQL_OUT/check_paper_models.json.
include(joinpath(@__DIR__, "..", "eql", "common.jl"))
include(joinpath(@__DIR__, "..", "eql", "levels.jl"))
out = Any[]
for kD in (1e-7, 1e-5, 1e-3, 1e-2), wall in ("impermeable", "free_draining")
    soil = eql_sand(kD=kD)
    hw = wall == "impermeable" ? IMPERMEABLE : FREE_DRAINING
    md0 = P.fd_model(; soil, liner=reference_liner(eql_sand(kD=1e-4)), meshkw=level_kw(0; yrows=load_rows(0)),
                     hydraulics=Dict(:wall => hw, :surface => IMPERMEABLE))
    yl = P.mesh_ylines(md0); nl = length(yl) - 1
    col = P.BiotColumn(yl, 1, Any[P.EQBiot(soil, (0.5 + 0.4i / nl) * soil.G, 0.03 + 0.02(1 - i / nl)) for i in 1:nl], soil)
    md = P.set_layered(md0, col)
    for f in (0.5, 2.0, 8.0)
        c = check_model(md, 2pi * f; hydraulics=Dict(:wall => hw, :surface => IMPERMEABLE))
        warn = [x.message for x in c.findings if x.level === :warning]; notes = [x.message for x in c.findings if x.level === :note]
        @printf("kD %.0e %-13s f %.1f Hz: ok %-5s shear %.1f el/wavelength, fast %.1f, zone attenuation %.1f, phase %.2f rad\n", kD, wall, f, c.ok,
                c.resolution.shear.n, c.resolution.fast.n, minimum(r.attenuation for r in c.boundary_zone.rows), maximum(r.phase_per_element for r in c.boundary_zone.rows))
        foreach(m -> println("      WARNING ", m), warn); foreach(m -> println("      note    ", m), notes)
        push!(out, Dict("kD" => kD, "wall" => wall, "f" => f, "ok" => c.ok, "warnings" => warn, "notes" => notes,
                        "shear_per_wavelength" => c.resolution.shear.n, "drainage" => [Dict(pairs(d)) for d in c.drainage]))
    end
end
save("check_paper_models", out)
