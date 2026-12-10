# Mesh levels of the B (equivalent-linear) runs and the wavelength rule of the rows (protocol addenda 1, 2 and 6).
# Rows (horizontal element lines between 0 and -Ly outside the opening patch) follow
#   h_row <= min(hmax, lambda_S / nlambda),  lambda_S = sqrt(G_sc / rho_sat) / FMAX,
# G_sc = strain-compatible secant modulus of the 0.4 g column; the column layers are these rows (one element each)
# and the 2-D model uses the same rows everywhere (interior, DRM layer, exterior and PML strips).
# CMP_BOX = "<a>:<d>" [m] sets the DRM box (half-width a, depth d); the exterior keeps Lx - a = 4R0, and Ly and Lpml
# are unchanged. Default: a = 8 m, d = 12 m (16 x 12 m box: Figure 2 and Section 6.3); Section 6.1 and Table 6 use
# CMP_BOX=32:16 (64 x 16 m).
# CMP_PML = "<Lpml>:<Npml>" (absorbing-layer check): thickness [m] and number of element layers of the
# absorbing layers (default 8R0 and the Npml of the level).
const BOX = let s = get(ENV, "CMP_BOX", ""), q = get(ENV, "CMP_PML", "")
    b = isempty(s) ? (a=4R0, d=6R0, Lx=8R0, Ly=10R0, Lpml=8R0) :
        (v = parse.(Float64, split(s, ":")); (a=v[1], d=v[2], Lx=v[1] + 4R0, Ly=10R0, Lpml=8R0))
    isempty(q) ? b : (w = split(q, ":"); (; b..., Lpml=parse(Float64, w[1]), Npml=parse(Int, w[2])))
end
const FMAX_B = 8.0
# CMP_INTERFACE = bonded (default, no-slip) | slip (full-slip liner interface)
#               | spring:<k_n>:<k_s> (interface of finite stiffness [Pa/m], k_n may be Inf)
const IFACE = get(ENV, "CMP_INTERFACE", "bonded")
const SLIP = (IFACE in ("bonded", "slip") || startswith(IFACE, "spring:")) ? IFACE != "bonded" : error("CMP_INTERFACE must be bonded, slip or spring:<k_n>:<k_s>")
"Interface stiffness (k_n, k_s) of CMP_INTERFACE = spring:<k_n>:<k_s>, nothing otherwise."
const IFACE_K = startswith(IFACE, "spring:") ? (v = split(IFACE, ":"); length(v) == 3 || error("CMP_INTERFACE spring needs spring:<k_n>:<k_s>");
                                                (parse(Float64, v[2]), parse(Float64, v[3]))) : nothing
const LEVELS = Dict(0 => (Nth=64, Nl=4, hmax=1.0, dr_wall=R0 / 50, Npml=16, nlambda=20),
                    1 => (Nth=96, Nl=6, hmax=0.67, dr_wall=R0 / 100, Npml=24, nlambda=30),
                    2 => (Nth=144, Nl=9, hmax=0.45, dr_wall=R0 / 200, Npml=36, nlambda=45))
function level_kw(level; R=R0, yrows=Float64[], box=BOX)
    L = LEVELS[level]
    npml = haskey(box, :Npml) ? box.Npml : L.Npml
    bx = Base.structdiff(box, NamedTuple{(:Npml,)})
    P.eq_mesh_kwargs(; R, H=H0, tl=TL, Nth=L.Nth, Nl=L.Nl, hmax=L.hmax, dr_wall=L.dr_wall, Npml=npml, bx..., yrows, slip=SLIP)
end
rows_path() = joinpath(OUT, "B_rows.json")
load_rows(level) = Float64.(collect(JSON3.read(read(rows_path(), String))["rows_L$level"]))
"Fixed lines (0, patch top/bottom, DRM base, box base) and the patch segment, taken exactly from mesh lines yl."
function fixed_lines(yl)
    pick(v) = yl[argmin(abs.(yl .- v))]
    top = pick(-H0 + 1.3R0); bot = pick(-H0 - 1.3R0)
    ([0.0, top, bot, pick(-BOX.d), pick(-BOX.Ly)], [(top, bot)])
end
