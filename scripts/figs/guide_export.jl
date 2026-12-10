# Data of the figures of the user guide (run with the package project after the guide examples):
#   julia --project=. scripts/figs/guide_export.jl <out dir of the examples> <data dir>
# writes guide_first_run.jls (mesh and |p| of examples/01_first_run, solved again) and guide_eq_box.jls (mesh of
# examples/04_earthquake/tunnel_eql_box.json and G/Gmax of every soil element from soil_field.csv and column.csv).
using PoroWave, Serialization, DelimitedFiles
const P = PoroWave
const OUT = ARGS[1]; const DATA = ARGS[2]; mkpath(DATA)
root = normpath(joinpath(@__DIR__, "..", ".."))

prob = Problem(joinpath(root, "examples", "01_first_run", "tunnel_unlined.json"))
sol = solve(prob)
nf = P.nodal_fields(sol; fields=(:p, :U), total=true)
# motion added by the opening: total minus the free-field incident wave, at every node
Us = Matrix(nf[:U]); for k in axes(Us, 2); Us[:, k] .-= P.field(sol.inc, sol.mesh.X[1, k], sol.mesh.X[2, k]).U; end
m = sol.mesh
pn = [k for k in axes(m.X, 2) if sol.dm.P[k] > 0]
serialize(joinpath(DATA, "guide_first_run.jls"), Dict{String,Any}("X" => Matrix(m.X), "E" => Matrix(m.E), "mat" => collect(m.mat),
    "region" => String.(m.region), "pnodes" => pn, "pabs" => [abs(nf[:p][1, k]) for k in pn], "pre" => [real(nf[:p][1, k]) for k in pn],
    "pim" => [imag(nf[:p][1, k]) for k in pn], "U" => Matrix(nf[:U]), "Us" => Us, "omega" => sol.omega, "R" => 2.0, "H" => 4.0))

isfile(joinpath(OUT, "eq_box", "soil_field.csv")) || (println("no earthquake output yet: guide_eq_box.jls skipped"); exit(0))
p = EarthquakeProblem(joinpath(root, "examples", "04_earthquake", "tunnel_eql_box.json"))
md = P.eq_design(p; io=devnull).model
sf = readdlm(joinpath(OUT, "eq_box", "soil_field.csv"), ','; skipstart=1)
col = readdlm(joinpath(OUT, "eq_box", "column.csv"), ','; skipstart=1)
size(sf, 1) == length(md.soil_int) || error("soil_field.csv does not belong to this model")
pos = Dict(e => i for (i, e) in enumerate(md.soil_int))
rowGG(yc) = (i = findfirst(r -> col[r, 1] <= -yc <= col[r, 2], axes(col, 1)); i === nothing ? NaN : col[i, 3])
GG = [md.mesh.mat[e] == 2 ? NaN : haskey(pos, e) ? sf[pos[e], 3] : rowGG(P.centroid(md.mesh, e)[2]) for e in axes(md.mesh.E, 2)]
serialize(joinpath(DATA, "guide_eq_box.jls"), Dict{String,Any}("X" => Matrix(md.mesh.X), "E" => Matrix(md.mesh.E),
    "mat" => collect(md.mesh.mat), "region" => String.(md.mesh.region), "GG" => GG, "R" => p.R, "H" => p.H))
println("wrote ", DATA)
