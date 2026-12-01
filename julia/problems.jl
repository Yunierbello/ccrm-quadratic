# problems.jl
#
# Projections used in the examples and experiments of the paper.  Every routine
# works for Float64 and BigFloat.  Symmetric eigendecompositions use LAPACK for
# Float64 and a cyclic Jacobi method for other types (no packages needed).

using LinearAlgebra

# ------------------------------------------------------------ balls, ellipses
proj_ball(z, c, r) = (d = z .- c; n = norm(d); n <= r ? copy(z) : c .+ (r / n) .* d)

"""
    proj_ellipse(z, c, a)

Projection onto the axis-aligned ellipsoid {x : sum(((x - c) ./ a).^2) <= 1}.
For z outside, the projection is c + a.^2 .* t ./ (a.^2 .+ λ) with t = z - c and
λ > 0 the root of f(λ) = sum(a.^2 .* t.^2 ./ (a.^2 .+ λ).^2) - 1, a convex
decreasing function; Newton's method from λ = 0 increases monotonically to the
root.  A bisection safeguard is kept for robustness.
"""
function proj_ellipse(z, c, a)
    t = z .- c
    sum((t ./ a) .^ 2) <= 1 && return copy(z)
    T = eltype(t)
    a2 = a .^ 2
    f(λ) = sum(a2 .* t .^ 2 ./ (a2 .+ λ) .^ 2) - 1
    df(λ) = -2 * sum(a2 .* t .^ 2 ./ (a2 .+ λ) .^ 3)
    lo = zero(T); hi = one(T)
    while f(hi) > 0
        hi *= 2
    end
    λ = zero(T)
    for _ in 1:10_000
        fλ = f(λ)
        fλ > 0 ? (lo = max(lo, λ)) : (hi = min(hi, λ))
        λn = λ - fλ / df(λ)
        (λn < lo || λn > hi) && (λn = (lo + hi) / 2)
        if abs(λn - λ) <= 4 * eps(T) * (1 + abs(λ))
            λ = λn
            break
        end
        λ = λn
    end
    return c .+ a2 .* t ./ (a2 .+ λ)
end

in_ellipse(z, c, a; slack = 0) = sum(((z .- c) ./ a) .^ 2) <= 1 + slack

# ------------------------------------------------- symmetric eigendecomposition
"""
    jacobi_eigen(S) -> (λ, V)

Cyclic Jacobi method for a symmetric matrix of any real type; eigenvalues in
increasing order, orthonormal eigenvectors in the columns of V.
"""
function jacobi_eigen(S::AbstractMatrix{T}) where {T}
    A = Matrix{T}((S .+ transpose(S)) ./ 2)
    n = size(A, 1)
    V = Matrix{T}(I, n, n)
    scale = max(norm(A), floatmin(T))
    for _ in 1:200
        off = zero(T)
        for j in 1:n, i in 1:n
            i != j && (off += A[i, j]^2)
        end
        off <= (eps(T) * scale)^2 && break
        for p in 1:n-1, q in p+1:n
            apq = A[p, q]
            iszero(apq) && continue
            θ = (A[q, q] - A[p, p]) / (2 * apq)
            t = (θ >= 0 ? one(T) : -one(T)) / (abs(θ) + sqrt(θ^2 + 1))
            c = 1 / sqrt(t^2 + 1); s = t * c
            for k in 1:n
                akp = A[k, p]; akq = A[k, q]
                A[k, p] = c * akp - s * akq; A[k, q] = s * akp + c * akq
            end
            for k in 1:n
                apk = A[p, k]; aqk = A[q, k]
                A[p, k] = c * apk - s * aqk; A[q, k] = s * apk + c * aqk
            end
            for k in 1:n
                vkp = V[k, p]; vkq = V[k, q]
                V[k, p] = c * vkp - s * vkq; V[k, q] = s * vkp + c * vkq
            end
        end
    end
    λ = [A[i, i] for i in 1:n]
    perm = sortperm(λ)
    return λ[perm], V[:, perm]
end

function symeig(S::AbstractMatrix{Float64})
    F = eigen(Symmetric((S .+ S') ./ 2))
    return F.values, F.vectors
end
symeig(S::AbstractMatrix) = jacobi_eigen(S)

recompose(λ, V) = V * Diagonal(λ) * transpose(V)

# ------------------------------------------------------ fixed-trace problem
"Projection onto the hyperplane L = {S : tr S = 1} of symmetric matrices."
proj_trace(S) = (n = size(S, 1); S .- ((tr(S) - 1) / n) .* Matrix{eltype(S)}(I, n, n))

"""
    clip_simplex_top(λ, a)

Projection of λ ∈ R^n onto Q = {x : sum(x) = 1, x_i <= a}: x_i = min(λ_i - μ, a)
with μ the root of the nonincreasing piecewise-linear function
φ(μ) = sum(min(λ_i - μ, a)) - 1, found exactly on the segment between two
consecutive breakpoints λ_i - a.  Requires n*a >= 1.
"""
function clip_simplex_top(λ, a)
    n = length(λ)
    φ(μ) = sum(min.(λ .- μ, a)) - 1                 # nonincreasing, piecewise linear
    bp = sort(λ .- a)                                 # breakpoints
    φ(bp[1]) < 0 && error("clip_simplex_top: Q is empty (n*a < 1)")
    if φ(bp[end]) >= 0                                # root beyond the last breakpoint
        μ = (sum(λ) - 1) / n
        return min.(λ .- μ, a)
    end
    j = findlast(k -> φ(bp[k]) >= 0, 1:n)            # φ(bp[j]) >= 0 > φ(bp[j+1])
    μ1 = bp[j]; μ2 = bp[j+1]; f1 = φ(μ1); f2 = φ(μ2)
    μ = μ1 + f1 * (μ2 - μ1) / (f1 - f2)               # φ is affine on [μ1, μ2]
    return min.(λ .- μ, a)
end

"Projection onto X = {S : tr S = 1, λ_max(S) <= a}: project onto L, then clip the spectrum."
function proj_lambdamax_trace(S, a)
    λ, V = symeig(proj_trace(S))
    return recompose(clip_simplex_top(λ, a), V)
end

"Projection onto Y = {S : tr S = 1, ||S - C||_F <= r} with C ∈ L."
proj_ball_trace(S, C, r) = proj_ball(proj_trace(S), C, r)

# ------------------------------------------------------------ PSD and affine
"Projection onto the cone of positive semidefinite matrices."
function proj_psd(S)
    λ, V = symeig(S)
    return recompose(max.(λ, zero(eltype(λ))), V)
end

"""
    AffineSym(As, b)

The affine subspace {S symmetric : <A_i, S> = b_i, i = 1..m} of the space of
symmetric matrices with the Frobenius inner product.
"""
struct AffineSym{T}
    As::Vector{Matrix{T}}
    b::Vector{T}
    G::Matrix{T}            # Gram matrix <A_i, A_j>
end
function AffineSym(As::Vector{Matrix{T}}, b::Vector{T}) where {T}
    m = length(As)
    G = [dot(As[i], As[j]) for i in 1:m, j in 1:m]
    return AffineSym{T}(As, b, G)
end
function proj_affine(S, Y::AffineSym)
    r = [dot(A, S) for A in Y.As] .- Y.b
    y = Y.G \ r
    out = copy(S)
    for (yi, A) in zip(y, Y.As)
        out .-= yi .* A
    end
    return out
end
