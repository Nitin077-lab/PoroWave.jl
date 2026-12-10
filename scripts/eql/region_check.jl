# Region check of the equivalent-linear update: is the fully updated region large enough? Reads the outputs of
# compare_practice.jl (full analyses with the region_summary) for an increasing updated region, in the order given,
# and applies eql_region_convergence (default tolerance 5 %): every run against the largest, all runs converged. The runs
# must share level, case and PGA; box size and zone define the region (box width also moves the lateral absorbing layers).
#   REGION_TOL=0.01 julia region_check.jl C_full_..._box_32_16_pga0p1.json C_full_..._box_48_16_pga0p1.json ...  (default 0.05; the paper uses 0.01)
include(joinpath(@__DIR__, "common.jl"))
tol = parse(Float64, get(ENV, "REGION_TOL", "0.05"))
sums = Any[]
length(unique(ARGS)) == length(ARGS) || error("the same file is given twice")
meta = Any[]
for f in ARGS
    d = JSON3.read(read(f, String))
    k = only(filter(x -> endswith(String(x), "g"), collect(keys(d))))
    s = d[k]["full"]["region_summary"]; conv = Bool(d[k]["full"]["converged"])
    push!(meta, (; case=String(d["case"]), pga=String(k), level=d["level"], box=string(get(d, "box", get(d, "zone", ""))),
                 zone=string(get(d, "zone", "")), radial=string(get(d, "radial_zone", "")), surface=string(get(d, "surface_zone", "")),
                 iface=string(get(d, "interface", "")), rg=d["Rgamma"],
                 nolocal=get(d, "nolocal", false), gmax=get(d, "gmax_m", 0.0), pmlr=Float64(get(d, "pml_ratio", 0.0))))
    push!(sums, (; M=Float64(s["M"]), N=Float64(s["N"]), GG_min_near=Float64(s["GG_min_near"]), GG_crown=Float64(s["GG_crown"]),
                 converged=conv))
    @printf("%s: M %.4g N %.4g G/G0 min(r<=2R) %.3f crown %.3f, converged %s, level %s, zone %s\n", basename(f), s["M"], s["N"],
            s["GG_min_near"], s["GG_crown"], conv, string(get(d, "level", "?")), string(get(d, "zone", "?")))
end
# the runs must differ only in the region (box, side zone, radial or surface zone), in the order given
for m in meta[2:end]
    (m.case, m.pga, m.level, m.iface, m.rg, m.nolocal, m.gmax, m.pmlr) ==
        (meta[1].case, meta[1].pga, meta[1].level, meta[1].iface, meta[1].rg, meta[1].nolocal, meta[1].gmax, meta[1].pmlr) ||
        error("runs differ in case, PGA, level, interface, R_gamma or PML ratio: $(meta[1]) vs $(m)")
end
length(unique([(m.box, m.zone, m.radial, m.surface) for m in meta])) == length(meta) || error("two runs have the same region")
v = P.eql_region_convergence(sums; tol)
for (j, c) in enumerate(v.changes)
    @printf("run %d -> %d: %s\n", j, j + 1, join(["$(k) $(round(100c[k]; digits=2)) %" for k in keys(c)], ", "))
end
for (j, c) in enumerate(v.cumulative)
    @printf("run %d vs largest: %s\n", j, join(["$(k) $(round(100c[k]; digits=2)) %" for k in keys(c)], ", "))
end
v.all_runs_converged || println("NOT ALL RUNS CONVERGED: the verdict is negative")
println(v.converged ? "CONVERGED" : "NOT CONVERGED", " (tolerance $(100tol) %)")
save("region_check", Dict("files" => basename.(ARGS), "pml_ratio_runs" => meta[1].pmlr, "summaries" => sums, "changes" => v.changes, "cumulative" => v.cumulative, "all_runs_converged" => v.all_runs_converged, "converged" => v.converged, "tol" => tol))
