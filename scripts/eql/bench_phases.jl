# Revision R1 (Dec 2026), reviewer 2 point 2: cost of one frequency of the earthquake model (box 32 x 16 m, level 0,
# undrained sand, bonded reference liner): assembly, DRM load, constraint reduction, MUMPS analysis, factorization,
# solve and the accuracy check, at three frequencies. Single thread. Output bench_phases.json.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
using MUMPS
P.load_solver_backend(:mumps)
soil = eql_sand(kD=1e-5)
# revision R1 efficiency study: BENCH_LEVEL (default 0) and the box of CMP_BOX; BENCH_BLR = 0 (default) | 1 (MUMPS block
# low-rank factorization, ICNTL(35)=2) with BENCH_BLR_EPS (CNTL(7), default 1e-12); MUMPS threads via OPENBLAS_NUM_THREADS
const BL = parse(Int, get(ENV, "BENCH_LEVEL", "0"))
const BLR = get(ENV, "BENCH_BLR", "0") == "1"; const BLR_EPS = parse(Float64, get(ENV, "BENCH_BLR_EPS", "1e-12"))
md = P.fd_model(; soil, liner=reference_liner(soil), meshkw=level_kw(BL; yrows=load_rows(BL)), hydraulics=Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE))
out = Dict{String,Any}("dofs" => size(md.T, 2), "elements" => size(md.mesh.E, 2), "rows" => Any[], "level" => BL, "blr" => BLR,
                       "blr_eps" => BLR_EPS, "blas_threads" => get(ENV, "OPENBLAS_NUM_THREADS", "?"),
                       "pml_elements" => count(==(:pml), md.mesh.region), "soil_interior_elements" => length(md.soil_int))
function phases(f)
    w = 2pi * f; inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
    t = time(); A = P.assemble(md.meq, md.dm, md.emats, w; pml=P.fd_pml(md, w), ps=md.ps); ta = time() - t
    t = time(); fr, _ = P.drm_force(md.meq, md.dm, md.emats, w, inc; ps=md.ps); tf = time() - t
    t = time(); Tt = sparse(transpose(md.T)); Ar = Tt * A * md.T; b = Tt * (fr .- A * md.g); tr = time() - t
    m = MUMPS.Mumps{ComplexF64}(2; backend=MUMPS.Sequential())
    MUMPS.suppress_display!(m)
    MUMPS.set_icntl!(m, 14, 100; displaylevel=0)
    for (i, v) in ((7, 5), (10, 0), (22, 0), (24, 0), (28, 1), (35, BLR ? 2 : 0), (47, 0), (48, 0)); MUMPS.set_icntl!(m, i, v; displaylevel=0); end
    BLR && MUMPS.set_cntl!(m, 7, BLR_EPS; displaylevel=0)
    MUMPS.associate_matrix!(m, Ar; unsafe=true)
    t = time(); m.job = MUMPS.ANALYZE; MUMPS.invoke_mumps_unsafe!(m); tan = time() - t
    t = time(); MUMPS.mumps_factorize!(m); tfa = time() - t
    x = similar(b); t = time(); MUMPS.mumps_solve!(x, m, b); ts = time() - t
    relres = norm(Ar * x .- b) / norm(b)
    MUMPS.finalize!(m)
    t = time(); x2 = P.fd_solve(md, w, inc); ttot = time() - t
    r = Dict("f_Hz" => f, "assemble_s" => ta, "drm_s" => tf, "reduce_s" => tr, "analysis_s" => tan, "factor_s" => tfa, "solve_s" => ts,
             "fd_solve_total_s" => ttot, "n" => size(Ar, 1), "nnz" => nnz(Ar), "relres_mumps" => relres)
    @printf("f %.1f Hz: assemble %.2f drm %.2f reduce %.2f analysis %.2f factor %.2f solve %.2f | fd_solve %.2f s (n %d)\n",
            f, ta, tf, tr, tan, tfa, ts, ttot, size(Ar, 1)); flush(stdout)
    r
end
phases(1.0)                       # compilation
for f in (0.5, 2.0, 6.0); push!(out["rows"], phases(f)); end
# fd_solve with the planned assembly (FD_ASSEMBLY = :planned, bitwise identical matrices), same frequencies
P.FD_ASSEMBLY[] = :planned
out["planned"] = Any[]
for f in (1.0, 0.5, 2.0, 6.0)
    w = 2pi * f; inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
    t = time(); x = P.fd_solve(md, w, inc); dt = time() - t
    f == 1.0 || push!(out["planned"], Dict("f_Hz" => f, "fd_solve_total_s" => dt))
    @printf("planned assembly f %.1f Hz: fd_solve %.2f s\n", f, dt); flush(stdout)
end
P.FD_ASSEMBLY[] = :original
save("bench_phases_L$(BL)" * (BLR ? "_blr" * string(BLR_EPS) : "") * "_t" * get(ENV, "OPENBLAS_NUM_THREADS", "1"), out)
