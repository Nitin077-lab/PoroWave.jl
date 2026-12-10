# Shared comparison of FE wall fields with TUSTRevised solution C (quasi-static correction).
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "src", "tust_reference.jl"))

const TUST_SOIL = (G=1e8, nu=0.3, rho=2500.0, n=0.35, rho_f=1000.0)
tust_rho_s() = (TUST_SOIL.rho - TUST_SOIL.n * TUST_SOIL.rho_f) / (1 - TUST_SOIL.n)

"Standard tunnel mesh for the limit gates (R = 2 m)."
function limit_mesh(; R=2.0, hR, Nth=64, sc=1.0, dr_wall=R / 200, hmax=5.0, dy_surf=nothing)
    h = hR * R
    a = 10R * sc; d = h + 10R * sc; Lx = 2a; Ly = d + a; Lp = 2a
    (R=R, h=h, Nth=Nth, hmax=hmax, a=a, d=d, Lx=Lx, Ly=Ly, Lpml=Lp, Npml=10, dr_wall=dr_wall, dy_surf=dy_surf)
end

"""
Compare FE wall fields with TUST for one mode (:drained or :undrained). Quantities: total hoop stress
(drained) or effective hoop stress + pore pressure (undrained), and Delta d. Metrics per family:
err_own = max|FE - TUST| / max|TUST family|, err_env = max|FE - TUST| / max_theta |TUST complex amplitude|,
and for the shear family also the error after removing the best-fit global phase (the O((kR)^2) dynamic lag).
"""
function compare_with_tust(wf, mode::Symbol, k, G, R, hR; nu=0.3, total=false)
    th = wf.theta; AkG = k * G
    ref = tust_wall(mode, nu, hR, k * R, th)
    qty = (mode === :drained || total) ? [(:stt, wf.stt ./ AkG, :stt)] :
          [(:stt_eff, wf.stt_eff ./ AkG, :stt_eff), (:p, wf.p ./ AkG, :p)]
    push!(qty, (:dd, P.diametral(wf.ur) ./ (k * R), :dd))
    out = Dict{String,Any}()
    # complex TUST amplitude: drained R^ = R^(c) - i R^(s) with (c)=shear, (s)=normal; undrained (c)=normal, (s)=shear
    cplxref(s) = mode === :drained ? ref[:shear][s] .- im .* ref[:normal][s] : ref[:normal][s] .- im .* ref[:shear][s]
    # global phase from the dominant quantity (hoop stress)
    Sr = cplxref(qty[1][3]); Sf = qty[1][2]
    cfit = dot(Sr, Sf) / dot(Sr, Sr); eps = angle(cfit)
    out["phase_eps"] = eps; out["phase_eps_over_kR2"] = eps / (k * R)^2; out["amp_ratio_minus_1"] = abs(cfit) - 1
    for (name, fe, s) in qty
        f = P.normal_shear(fe, mode); fr = P.normal_shear(fe .* cis(-eps), mode)
        env = maximum(abs.(cplxref(s)))
        for br in (:normal, :shear)
            r = ref[br][s]; v = getfield(f, br); vr = getfield(fr, br)
            pk = maximum(abs.(r))
            out["$(name)_$(br)"] = Dict("err_own_peak" => maximum(abs.(v .- r)) / pk, "err_envelope_peak" => maximum(abs.(v .- r)) / env,
                "err_own_peak_phase_removed" => maximum(abs.(vr .- r)) / pk, "peak_tust" => pk, "peak_fe" => maximum(abs.(v)))
        end
    end
    out, ref
end

function print_compare(tag, c)
    @printf("  %s: dynamic phase eps = %.2e (= %.2f (kR)^2)\n", tag, c["phase_eps"], c["phase_eps_over_kR2"])
    for k in sort([k for k in keys(c) if c[k] isa Dict])
        d = c[k]
        @printf("    %-16s err/own peak %.2e | err/envelope %.2e | phase-removed err/own %.2e  (TUST peak %.4f)\n", k,
            d["err_own_peak"], d["err_envelope_peak"], d["err_own_peak_phase_removed"], d["peak_tust"])
    end
end

"Gate criterion (physically based): every quantity within 1 % of the envelope peak; normal terms within 1 %
of their own peak; shear terms within 1 % of their own peak once the O((kR)^2) dynamic phase is removed."
function gate_ok(c; tol=0.01)
    ok = true
    for (k, d) in c
        d isa Dict || continue
        ok &= d["err_envelope_peak"] < tol
        if endswith(k, "normal")
            ok &= d["err_own_peak"] < tol
        else
            ok &= d["err_own_peak_phase_removed"] < tol
        end
    end
    ok
end
