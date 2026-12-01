# verify_numerics.jl
#
# High-precision checks of the worked examples in
#   Y. Bello-Cruz, "Q-quadratic convergence of the centralized
#   circumcentered-reflection method under a relative interior condition".
#
# Everything here runs in BigFloat (256 bits, about 77 decimal digits, unless
# stated otherwise), so the
# comparisons with the paper are not limited by rounding.  Each check prints
# PASS or FAIL; the script exits with status 1 if any check fails.
#
#   (1) Table 1: two overlapping discs in a plane of R^3.
#   (2) The same example: nearest point, error-bound modulus, rate accounting.
#   (3) The descent inequality |T z - s|^2 <= |z - s|^2 - (1/8)|z - T z|^2.
#   (4) The tangent-hyperplane estimate dist(w, C) <= (1/2) kappa |w - p|^2.
#   (5) Epigraph example with beta = 0: expansions and the linear rate 1 - 1/alpha
#       (this part uses 2048 bits; see the comment above `epigraph`).
#
# Results are identified by name rather than by number because the arXiv and
# journal versions number them differently.
#
# Run:  julia verify_numerics.jl

include(joinpath(@__DIR__, "ccrm.jl"))

setprecision(BigFloat, 256)
const BF = BigFloat
const KIND = "numeric, BigFloat 256 bits"

# ======================================================================
# Discs:  X = {x^2 + y^2 <= 4} and Y = {(x - sqrt 15)^2 + y^2 <= 4} in the
# plane L = {(x, y, 0)} of R^3.
# ======================================================================
const R_DISC = BF(2)
const CX = BF[0, 0, 0]
const CY = BF[sqrt(BF(15)), 0, 0]
const ZBAR = BF[sqrt(BF(15)) / 2, BF(1) / 2, 0]      # upper corner of the lens
const ZLOW = BF[sqrt(BF(15)) / 2, -BF(1) / 2, 0]     # lower corner

function proj_disc(z, c)
    w = [z[1], z[2], zero(z[1])]          # onto the plane L first
    d = w .- c; n = norm(d)
    return n <= R_DISC ? w : c .+ (R_DISC / n) .* d
end
PXd(z) = proj_disc(z, CX)
PYd(z) = proj_disc(z, CY)
dXd(z) = norm(z .- PXd(z))
dYd(z) = norm(z .- PYd(z))

"Exact projection onto the lens X ∩ Y (for points of L)."
function proj_lens(z)
    px = PXd(z); dYd(px) == 0 && return px
    py = PYd(z); dXd(py) == 0 && return py
    return norm(z .- ZBAR) <= norm(z .- ZLOW) ? ZBAR : ZLOW
end

function discs()
    Tc, _, _, zC = operators(PXd, PYd)

    println("(1) Table 1: overlapping discs, z0 = (sqrt(15)/2, 4, 1/2)")
    z0 = BF[sqrt(BF(15)) / 2, 4, BF(1) / 2]
    zs = [z0]
    for _ in 1:6
        push!(zs, Tc(zs[end]))
    end
    e = [norm(z .- ZBAR) for z in zs]
    @printf("   %2s %13s %13s %13s %11s\n", "k", "|z^k - zbar|", "|z^k+1 - zbar|",
            "linear ratio", "quad ratio")
    for k in 0:5
        @printf("   %2d %13.4e %13.4e %13.4e %11.5f\n", k, Float64(e[k+1]),
                Float64(e[k+2]), Float64(e[k+2] / e[k+1]), Float64(e[k+2] / e[k+1]^2))
    end
    err_paper  = [3.54, 9.24e-2, 3.70e-3, 7.51e-6, 3.13e-11, 5.45e-22]
    lin_paper  = [2.61e-2, 4.00e-2, 2.03e-3, 4.17e-6, 1.74e-11]
    quad_paper = [0.007, 0.433, 0.549, 0.555, 0.555]
    check("Table 1, error columns: six values agree to 3 significant digits",
          all(agrees(e[k], err_paper[k]) for k in 1:6); kind = KIND)
    check("Table 1, linear-ratio column: five values agree to 3 significant digits",
          all(agrees(e[k+1] / e[k], lin_paper[k]) for k in 1:5); kind = KIND)
    check("Table 1, quadratic-ratio column: five values agree to 3 decimals",
          all(agrees_dec(e[k+1] / e[k]^2, quad_paper[k]) for k in 1:5); kind = KIND)
    check("iterates lie in L from k = 1 on (third coordinate exactly 0)",
          all(z[3] == 0 for z in zs[2:end]); kind = KIND)
    q5 = e[7] / e[6]^2
    q4 = e[6] / e[5]^2
    check("quadratic ratio rounds to 0.5551 for k = 3, 4, 5 and |q_5 - q_4| < 1e-7",
          all(agrees_dec(e[k+1] / e[k]^2, 0.5551; digits = 4) for k in 4:6) &&
          abs(q5 - q4) < BF(10)^-7; kind = KIND,
          detail = @sprintf("q_3 = %.12f, q_4 = %.12f, q_5 = %.12f", Float64(e[5] / e[4]^2), Float64(q4), Float64(q5)))

    println("\n(2) Nearest point, error-bound modulus, rate accounting")
    dl = [norm(z .- proj_lens(z)) for z in zs[2:end]]
    check("dist(z^k, X∩Y) = |z^k - zbar| for k = 1..6 (nearest point is the corner)",
          all(abs(dl[k] - e[k+1]) <= BF(10)^-60 * e[k+1] for k in 1:6); kind = KIND)
    w0 = BF[z0[1], z0[2], 0]                      # P_L(z^0); X∩Y ⊂ L, so Pythagoras applies
    d0 = sqrt(norm(w0 .- proj_lens(w0))^2 + z0[3]^2)
    check("dist(z^0, X∩Y) = |z^0 - zbar| (z^0 lies off the plane L)",
          abs(d0 - e[1]) <= BF(10)^-60; kind = KIND)

    # Ratio quoted in the text of the example: evaluated at one iterate.
    z3 = zs[4]; z4 = zs[5]; c3 = zC(z3); pX = PXd(c3)
    maxd = max(dXd(z4), dYd(z4))
    ratio_iter = maxd / e[5]
    contraction = norm(z4 .- pX) / e[4]
    @printf("   max(dist(z^4,X), dist(z^4,Y)) / |z^3 - zbar|^2 = %.5f\n", Float64(maxd / e[4]^2))
    @printf("   max(dist(z^4,X), dist(z^4,Y)) / |z^4 - zbar|   = %.5f\n", Float64(ratio_iter))
    @printf("   |z^4 - P_X(z_C^3)| / |z^3 - zbar|              = %.5f\n", Float64(contraction))
    check("error-bound ratio along the trajectory, at z^4, rounds to 0.252",
          agrees_dec(ratio_iter, 0.252); kind = KIND)
    check("contraction |T z - P_X(z_C)| / dist at k = 3 rounds to 0.742",
          agrees_dec(contraction, 0.742); kind = KIND)

    # The modulus omega itself is a liminf over ALL z -> zbar, not only over the
    # iterates.  Minimize the ratio on circles of radius rho around zbar.
    println("   modulus omega = liminf max(dist(z,X),dist(z,Y)) / dist(z,X∩Y):")
    nθ = 7200
    mins = BF[]
    for j in (2, 4, 8, 16)
        ρ = BF(10)^(-j); m = BF(Inf)
        for i in 0:nθ-1
            θ = 2 * BF(π) * i / nθ
            z = ZBAR .+ ρ .* BF[cos(θ), sin(θ), 0]
            dI = norm(z .- proj_lens(z))
            dI == 0 && continue
            m = min(m, max(dXd(z), dYd(z)) / dI)
        end
        push!(mins, m)
        @printf("     rho = 1e-%02d: min over %d directions = %.12f\n", j, nθ, Float64(m))
    end
    check("omega = 1/4: the minimum on circles of radius 1e-16 is within 1e-12 of 1/4",
          abs(mins[end] - BF(1) / 4) < BF(10)^-12;
          kind = KIND * "; grid of $nθ directions, 4 radii",
          detail = "exact value sin(half the corner angle) = 1/4, since cos(angle) = 7/8")
    κ = BF(1) / 2
    check("observed constant 0.5551 is below (1/2) kappa / omega = 1",
          q5 < κ / 2 / (BF(1) / 4); kind = KIND)

    println("\n(3) Descent inequality |T z - s|^2 <= |z - s|^2 - (1/8)|z - T z|^2")
    starts = (BF[3, 2, 0], BF[sqrt(BF(15)) / 2, 4, BF(1) / 2], BF[-1, -3, 2], BF[5, 1, -1])
    sols = (BF[sqrt(BF(15)) / 2, 0, 0], ZBAR, ZLOW, BF[sqrt(BF(15)) / 2, BF(1) / 4, 0])
    ok = true; ninst = 0; worst = BF(Inf)
    for z0 in starts, s in sols
        z = z0
        for _ in 1:6
            Tz = Tc(z)
            slack = norm(z .- s)^2 - norm(z .- Tz)^2 / 8 - norm(Tz .- s)^2
            ok &= slack >= -BF(10)^-60; worst = min(worst, slack); ninst += 1
            z = Tz
        end
    end
    check("descent inequality holds on $ninst (z, s) instances (4 starts x 4 solutions x 6 steps)",
          ok; kind = KIND, detail = @sprintf("smallest slack = %.3e", Float64(worst)))

    println("\n(4) Tangent-hyperplane estimate: dist(T z, X) / [(1/2) kappa |T z - P_X(z_C)|^2]")
    rat = BF[]
    for k in 1:6
        c = zC(zs[k]); p = PXd(c)
        push!(rat, dXd(zs[k+1]) / (κ / 2 * norm(zs[k+1] .- p)^2))
        @printf("   k = %d: ratio = %.12f\n", k - 1, Float64(rat[end]))
    end
    check("ratio <= 1 at every step, up to 1e-25 rounding (for a ball the bound has no remainder)",
          all(r -> r <= 1 + BF(10)^-25, rat); kind = KIND)
    check("ratio -> 1: |ratio - 1| < 1e-20 at k = 5 (the factor 1/2 is sharp)",
          abs(rat[end] - 1) < BF(10)^-20; kind = KIND)
end

# ======================================================================
# Epigraph example, beta = 0:  X = {y >= |x|^alpha},  Y = {y <= 0}.
# ======================================================================

"Projection of (px, py) onto X = {y >= |x|^alpha}; safeguarded Newton on the normal equation."
function proj_epi(z, α)
    px, py = z
    py >= abs(px)^α && return copy(z)
    s = px < 0 ? -one(px) : one(px); ax = abs(px)
    ax == 0 && return [zero(px), max(py, zero(py))]
    f(t) = (t - ax) + α * t^(α - 1) * (t^α - py)
    lo = zero(ax); hi = ax          # f(lo) < 0 < f(hi)
    t = ax
    for _ in 1:400
        ft = f(t)
        ft > 0 ? (hi = t) : (lo = t)
        df = 1 + α * (α - 1) * t^(α - 2) * (t^α - py) + α^2 * t^(2α - 2)
        tn = t - ft / df
        abs(tn - t) <= 8 * eps(t) && return [s * tn, tn^α]     # Newton has converged
        (tn <= lo || tn >= hi) && (tn = (lo + hi) / 2)         # safeguard: bisect
        t = tn
    end
    return [s * t, t^α]
end

# The quantities that drive this example (p - a, x - u, ...) are of order
# x^(2 alpha - 1), far below x itself, so the iteration loses about
# (2 alpha - 2) log10(1/x) digits to cancellation.  We therefore run it with
# 2048 bits; 256 bits are not enough for 120 steps.
"Order of magnitude of a BigFloat as text (Float64 would underflow)."
mag(x) = iszero(x) ? "0" : @sprintf("1e%d", floor(Int, log10(abs(x))))

function epigraph()
    println("\n(5) Epigraph example, beta = 0   [BigFloat, 2048 bits]")
    KIND = "numeric, BigFloat 2048 bits"
    proj_Y(z)  = [z[1], min(z[2], zero(z[2]))]      # halfplane {y <= 0}
    proj_Yp(z) = [z[1], zero(z[2])]                 # line {y = 0}

    println("   leading coefficients at x = 1e-8:")
    okc = true; worstc = 0.0
    for α in BF[3//2, 2, 5//2, 3]
        PX(z) = proj_epi(z, α)
        x = BF(10)^-8
        u = PX([x, zero(x)])[1]; v = PX([u, zero(x)])[1]
        a = (u + v) / 2; h = v^α / 2
        p = PX([a, h])[1]
        e = 2α - 1
        coefs = ((x - u) / x^e, (x - v) / x^e, (x - a) / x^e, h / x^α, (x - p) / x^e,
                 (p - a) / x^e, (p^α - h) / x^α)
        target = (α, 2α, 3α / 2, BF(1) / 2, 2α, -α / 2, BF(1) / 2)
        errs = [Float64(abs(c - t)) for (c, t) in zip(coefs, target)]
        worstc = max(worstc, maximum(errs))
        okc &= maximum(errs) < 1e-6
        @printf("     alpha = %.1f: max |coefficient - target| = %.2e\n", Float64(α), maximum(errs))
    end
    check("expansions of u, v, a, h, p, p - a, p^alpha - h: 7 coefficients x 4 exponents within 1e-6",
          okc; kind = KIND * "; alpha in {1.5, 2, 2.5, 3}",
          detail = @sprintf("worst deviation %.2e", worstc))

    println("   full cCRM iteration from z0 = (0.3, 0), 120 steps:")
    for α in BF[3//2, 2, 5//2, 3]
        PX(z) = proj_epi(z, α)
        Tc, _, _, zC = operators(PX, proj_Y)
        Tcp, _, _, _ = operators(PX, proj_Yp)
        z = BF[BF(3) / 10, 0]; zp = copy(z)
        maxy = BF(0); maxdiff = BF(0); maxform = BF(0); ratio = BF(0); xprev = BF(0)
        for _ in 1:120
            # closed formula from the paper: x_{k+1} = p + p^alpha (p^alpha - h)/(p - a)
            c = zC(z); a = c[1]; h = c[2]; p = PX(c)[1]
            xform = p + p^α * (p^α - h) / (p - a)
            zn = Tc(z); zp = Tcp(zp)
            maxy = max(maxy, abs(zn[2]))
            maxform = max(maxform, abs(zn[1] - xform) / abs(zn[1]))
            maxdiff = max(maxdiff, norm(zn .- zp))
            ratio = zn[1] / z[1]; xprev = z[1]; z = zn
        end
        tgt = 1 - 1 / α
        @printf("     alpha = %.1f: x_120/x_119 = %.15f (1 - 1/alpha = %.15f), x_120 = %.2e\n",
                Float64(α), Float64(ratio), Float64(tgt), Float64(z[1]))
        check(@sprintf("alpha = %.1f: iterates stay on {y = 0} and match the closed formula", Float64(α)),
              maxy <= BF(10)^-300 && maxform <= BF(10)^-300; kind = KIND,
              detail = "max |y| ~ " * mag(maxy) * ", max relative formula gap ~ " * mag(maxform))
        check(@sprintf("alpha = %.1f: ratio x_{k+1}/x_k -> 1 - 1/alpha (gap < 1e-30 at k = 119)", Float64(α)),
              abs(ratio - tgt) < BF(10)^-30; kind = KIND,
              detail = "gap ~ " * mag(abs(ratio - tgt)) * ", x_119^(2 alpha - 2) ~ " * mag(xprev^(2α - 2)))
        check(@sprintf("alpha = %.1f: sequences for {X, Y} and {X, Y'} coincide (Y' = line y = 0)", Float64(α)),
              maxdiff == 0; kind = KIND,
              detail = "largest difference over 120 steps: " * mag(maxdiff))
    end
end

function main()
    discs()
    setprecision(BigFloat, 2048) do
        epigraph()
    end
    summary_and_exit()
end

main()
