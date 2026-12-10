"""
Independent outgoing cylindrical derivative ratios; G52 preparation only.

No PoroWave or Float64 Bessel helper is used. Supported: integer |n|<=4096,
nonzero k*R in the closed first quadrant, positive finite R. Small/moderate
arguments use convergent J0/Y0 series (DLMF10.2.2,10.8.2) and the derivative
of that series for J1/Y1. Large arguments use the scaled H0/H1 asymptotic
series (DLMF10.17.1,10.17.5), followed by exact order-ratio recurrence.

Geometric truncation bounds are used for the convergent series. The complex
asymptotic next-term indicator and precision doubling are CHECKS, not a
rigorous complex-domain error bound. Requested tolerances unsupported by a
descending asymptotic expansion raise errors. Independent K-based comparison
is required before use as a cavity response referee.
"""
module CylindricalBig
export outgoing_ratio_big, outgoing_wall_big, wall_radial_big

const SERIES_ARGUMENT_LIMIT = 128
const MAX_ORDER = 4096
const MAX_TERMS = 20000

function input_guard(n,k,R)
    -MAX_ORDER<=n<=MAX_ORDER || error("Unsupported cylindrical order: $n")
    isfinite(R) && R>0 && isfinite(k) || error("Finite k and positive finite R required")
    z=complex(BigFloat(real(k)),BigFloat(imag(k)))*BigFloat(R)
    z!=0 || error("Zero-wavenumber limits require a separate harmonic basis/gauge")
    real(z)>=0 && imag(z)>=0 || error("Only the passive first-quadrant outgoing branch is supported")
    z
end

function series_seed(z,target_bits)
    zeta=-z*z/4
    t=one(z);J0=one(z);K=zero(z);H=zero(z);KH=zero(z)
    harmonic=zero(BigFloat)
    ell=log(z/2)+BigFloat(Base.MathConstants.eulergamma)
    two_over_pi=2/BigFloat(pi)
    tolerance=ldexp(BigFloat(1),-target_bits-32)
    for j in 1:MAX_TERMS
        t*=zeta/(BigFloat(j)^2)
        harmonic+=inv(BigFloat(j))
        J0+=t;K+=j*t;H+=harmonic*t;KH+=j*harmonic*t
        # All four infinite sum tails are bounded by a common l^2 geometric
        # majorant: H_(j+l)<=H_j+l, j+l<=(j+1)l for l>=1.
        ratio=abs(zeta)/(BigFloat(j+1)^2)
        ratio<big"0.5" || continue
        tail=abs(t)*(j+1)*(harmonic+1)*ratio*(1+ratio)/(1-ratio)^3
        J1=-2K/z
        Y0=two_over_pi*(ell*J0-H)
        Y1=two_over_pi*(-J0/z+ell*J1+2KH/z)
        H0=J0+im*Y0;H1=J1+im*Y1
        abs(H0)>0 && abs(H1)>0 || continue
        bound0=tail*(1+two_over_pi*(abs(ell)+1))
        bound1=tail*(2/abs(z)+two_over_pi*(3+2*abs(ell))/abs(z))
        relative=max(bound0/abs(H0),bound1/abs(H1))
        if relative<tolerance
            return (;ratio=H1/H0,method=:convergent_series,terms=(j,j),
                    seed_error_indicator=2*relative/(1-relative),rigorous_complex_error_bound=false)
        end
    end
    error("Convergent Hankel seed did not meet its tail budget")
end

function asymptotic_sum(order,z,target_bits)
    term=one(z);total=one(z)
    tolerance=ldexp(BigFloat(1),-target_bits-32)
    previous=BigFloat(Inf);small_count=0;indicator=BigFloat(Inf)
    for j in 1:MAX_TERMS
        term*=im*(4*BigFloat(order)^2-BigFloat(2*j-1)^2)/(8*j*z)
        magnitude=abs(term)
        magnitude<previous || error("Requested precision exceeds descending asymptotic range at z=$z")
        total+=term
        indicator=magnitude/abs(total)
        small_count=indicator<tolerance ? small_count+1 : 0
        if small_count>=3
            return (;value=total,terms=j,indicator)
        end
        previous=magnitude
    end
    error("Asymptotic Hankel seed exceeded its term budget")
end

function asymptotic_seed(z,target_bits)
    a0=asymptotic_sum(0,z,target_bits);a1=asymptotic_sum(1,z,target_bits)
    # The common exp(i*z)*sqrt(2/(pi*z)) factor cancels exactly. The order
    # phase H1/H0 is exp(-i*pi/2)=-i, NOT +i.
    (;ratio=-im*a1.value/a0.value,method=:scaled_asymptotic,
      terms=(a0.terms,a1.terms),seed_error_indicator=a0.indicator+a1.indicator,
      rigorous_complex_error_bound=false)
end

function compute_wall(n,k,R,target_bits)
    # Bounded extra precision protects J+iY cancellation and alternating-series
    # cancellation for |z|<=128. Input values are converted inside this context.
    rough=setprecision(BigFloat,target_bits+64) do
        z=input_guard(n,k,R)
        ceil(Int,4*Float64(min(abs(z),BigFloat(SERIES_ARGUMENT_LIMIT)))/log(2.0))
    end
    setprecision(BigFloat,target_bits+96+rough) do
        z=input_guard(n,k,R);r=BigFloat(R);kk=z/r;m=abs(n)
        seed=abs(z)<=SERIES_ARGUMENT_LIMIT ? series_seed(z,target_bits) : asymptotic_seed(z,target_bits)
        ratio=seed.ratio
        for j in 1:m
            isfinite(ratio) && ratio!=0 || error("Singular/nonfinite Hankel order ratio")
            ratio=2j/z-inv(ratio)
        end
        first=m/r-kk*ratio
        second=-first/r-(kk^2-BigFloat(m)^2/r^2)
        all(isfinite,(ratio,first,second)) || error("Nonfinite outgoing derivative ratio")
        (;f=one(z),fp=first,fpp=second,ratio,method=seed.method,
          seed_terms=seed.terms,seed_error_indicator=seed.seed_error_indicator,
          working_bits=precision(BigFloat),target_bits,
          rigorous_complex_error_bound=false)
    end
end

"""High-precision wall derivatives of H_|n|^(1)(kr)/H_|n|^(1)(kR).
Always recomputes with64additional requested bits. This checks arithmetic and
truncation stability, not a uniform error theorem for every complex argument.
"""
function outgoing_wall_big(n::Integer,k,R::Real;bits=256)
    bits>=128 && bits<=2048 || error("Supported requested precision is128..2048bits")
    coarse=compute_wall(n,k,R,bits);fine=compute_wall(n,k,R,bits+64)
    comparison=setprecision(BigFloat,bits+96) do
        r=BigFloat(R)
        maximum((abs(coarse.fp-fine.fp)/max(abs(fine.fp),inv(r)),
                 abs(coarse.fpp-fine.fpp)/max(abs(fine.fpp),inv(r^2)),
                 abs(coarse.ratio-fine.ratio)/max(abs(fine.ratio),one(BigFloat))))
    end
    comparison<=ldexp(BigFloat(1),-bits+12) || error("Outgoing radial precision check failed: $comparison")
    merge(fine,(;requested_bits=bits,precision_relative_change=comparison,
                natural_derivative_scales="max(|f'|,1/R), max(|f''|,1/R^2); dimensionless ratio max(|ratio|,1)"))
end

outgoing_ratio_big(n::Integer,z;bits=256)=outgoing_wall_big(n,z,one(real(z));bits).ratio

"Tuple adapter; inspect outgoing_wall_big receipts separately for qualification."
function wall_radial_big(n::Integer,k,R::Real;bits=256)
    r=outgoing_wall_big(n,k,R;bits)
    (r.f,r.fp,r.fpp)
end
end
