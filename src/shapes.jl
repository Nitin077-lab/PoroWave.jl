# Shape functions and quadrature.
# Node order (Abaqus/RWQ8 convention): corners 1..4 at (-1,-1),(1,-1),(1,1),(-1,1);
# midsides 5..8 on edges 1-2, 2-3, 3-4, 4-1; Q9 centre node 9.

const REF_XI = (-1.0, 1.0, 1.0, -1.0, 0.0, 1.0, 0.0, -1.0, 0.0)
const REF_ETA = (-1.0, -1.0, 1.0, 1.0, -1.0, 0.0, 1.0, 0.0, 0.0)

@inline lag(a, x) = a < 0 ? x * (x - 1) / 2 : (a > 0 ? x * (x + 1) / 2 : 1 - x^2)
@inline dlag(a, x) = a < 0 ? x - 0.5 : (a > 0 ? x + 0.5 : -2x)

"Biquadratic Lagrange Q9: N (9), dN (2x9) w.r.t. (xi, eta)."
function shape_q9(xi, eta)
    N = zeros(9); dN = zeros(2, 9)
    @inbounds for k in 1:9
        a, b = REF_XI[k], REF_ETA[k]
        la, lb = lag(a, xi), lag(b, eta)
        N[k] = la * lb
        dN[1, k] = dlag(a, xi) * lb
        dN[2, k] = la * dlag(b, eta)
    end
    N, dN
end

"Eight-node serendipity Q8 (identical to RWQ8 in frozen_uw.f)."
function shape_q8(x, y)
    N = zeros(8); dN = zeros(2, 8)
    sx = (-1.0, 1.0, 1.0, -1.0); sy = (-1.0, -1.0, 1.0, 1.0)
    for i in 1:4
        N[i] = 0.25 * (1 + sx[i] * x) * (1 + sy[i] * y) * (sx[i] * x + sy[i] * y - 1)
        dN[1, i] = 0.25 * sx[i] * (1 + sy[i] * y) * (2sx[i] * x + sy[i] * y)
        dN[2, i] = 0.25 * sy[i] * (1 + sx[i] * x) * (sx[i] * x + 2sy[i] * y)
    end
    N[5] = 0.5(1 - x^2) * (1 - y); N[6] = 0.5(1 + x) * (1 - y^2); N[7] = 0.5(1 - x^2) * (1 + y); N[8] = 0.5(1 - x) * (1 - y^2)
    dN[1, 5] = -x * (1 - y); dN[2, 5] = -0.5(1 - x^2)
    dN[1, 6] = 0.5(1 - y^2); dN[2, 6] = -(1 + x) * y
    dN[1, 7] = -x * (1 + y); dN[2, 7] = 0.5(1 - x^2)
    dN[1, 8] = -0.5(1 - y^2); dN[2, 8] = -(1 - x) * y
    N, dN
end

"Bilinear Q1 on the four corner nodes."
function shape_q1(xi, eta)
    N = zeros(4)
    for k in 1:4
        N[k] = 0.25 * (1 + REF_XI[k] * xi) * (1 + REF_ETA[k] * eta)
    end
    N
end

"Gauss-Legendre points and weights on [-1,1] (Golub-Welsch)."
function gauss1d(n::Int)
    n == 1 && return [0.0], [2.0]
    b = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    E = eigen(SymTridiagonal(zeros(n), b))
    x = E.values
    w = 2 .* E.vectors[1, :] .^ 2
    x, w
end

"Tensor Gauss rule: vector of (xi, eta, w)."
function gauss2d(n::Int)
    x, w = gauss1d(n)
    [(x[i], x[j], w[i] * w[j]) for i in 1:n for j in 1:n]
end
