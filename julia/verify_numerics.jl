# verify_numerics.jl
#
# High-precision checks of the lemmas and worked examples in
#   Y. Bello-Cruz, "Q-Quadratic Convergence of the Centralized
#   Circumcentered-Reflection Method".
#
# BigFloat with 512 bits (about 154 decimal digits) unless stated otherwise.
# Each check prints PASS or FAIL; the script exits with status 1 if any fails.
#
#   (1) Example 5.1, two discs: Table 1, nearest point, error-bound modulus,
#       the three factors in Remark 3.1, constants of Theorem 3.1.
#   (2) Lemma 2.1 (segment property): the four-projection cCRM step equals
#       the five-projection step.
#   (3) Lemma 2.8(a): ||z_C - s|| <= ||w - s|| <= ||z - s||; Lemma 2.8(b): z_C ∈ X ∪ Y
#       implies z_C ∈ X ∩ Y (discs, ellipses, and random balls, boxes and half-spaces).
#   (4) [8, Lemma 2.5] at z_C, and its consequence (Lemma 2.8(c)) ||T z - z_C|| <= dist(z, X ∩ Y).
#   (5) Lemma 2.6 (tangent half-space estimate): exact for balls, limsup <= 1
#       for an ellipse.
#   (6) Lemma 4.1: if Y is affine, T(z) ∈ Y.
#   (7) Example 4.1: curvature of the PSD cone at a rank-(n-1) matrix is 1/λ_2.
#   (8) Curvature of an ellipse: closed form against the defining-function formula.
#   (9) Example 5.2, epigraph with beta = 0: expansions and the rate 1 - 1/alpha
#       (2048 bits), and coincidence of the sequences for the half-plane and the line.
#  (10) Example 5.2 with beta > 0: Q-quadratic rate for the line (Theorem 4.1).
#  (12) Example 4.2 (second-order cone: Hessian, curvature, a cCRM run with exact
#       distances) and Example 4.3(i) (relative curvature for the fixed trace).
#  (13) Problem B of Section 6: the factors of Remark 3.1 along the trajectory.
#  (14) Example 5.2 with beta > 0: the constant κ_X/(2ω) of Theorem 4.1.
#  (11) Concluding remarks: two ellipses in different planes of R^3.
#
# Run:  julia julia/verify_numerics.jl      (about two minutes)

include(joinpath(@__DIR__, "ccrm.jl"))
include(joinpath(@__DIR__, "problems.jl"))
using Random

setprecision(BigFloat, 512)
const BF = BigFloat
const KIND = "numeric, BigFloat 512 bits"

# ======================================================================
# (1) Example 5.1: X = B((0,0), 2), Y = B((sqrt 15, 0), 2) in R^2.
# ======================================================================
const RD = BF(2)
const CX = BF[0, 0]
const CY = BF[sqrt(BF(15)), 0]
const ZB = BF[sqrt(BF(15)) / 2, BF(1) / 2]          # upper corner of the lens
const ZL = BF[sqrt(BF(15)) / 2, -BF(1) / 2]         # lower corner
PXd(z) = proj_ball(z, CX, RD)
PYd(z) = proj_ball(z, CY, RD)
dXd(z) = max(zero(BF), norm(z .- CX) - RD)
dYd(z) = max(zero(BF), norm(z .- CY) - RD)
"Projection onto the lens X ∩ Y: P_X z if in Y, P_Y z if in X, else the nearer corner."
function proj_lens(z)
    (dXd(z) == 0 && dYd(z) == 0) && return copy(z)
    px = PXd(z); dYd(px) == 0 && return px
    py = PYd(z); dXd(py) == 0 && return py
    return norm(z .- ZB) <= norm(z .- ZL) ? ZB : ZL
end
dlens(z) = norm(z .- proj_lens(z))

function discs()
    println("(1) Example 5.1: two discs, z0 = (sqrt(15)/2, 4)")
    z0 = BF[sqrt(BF(15)) / 2, 4]
    zs = [z0]
    for _ in 1:6
        push!(zs, ccrm_step(zs[end], PXd, PYd))
    end
    d = [dlens(z) for z in zs]; e = [norm(z .- ZB) for z in zs]
    @printf("   %2s %13s %13s %13s\n", "k", "d_k", "d_{k+1}/d_k", "d_{k+1}/d_k^2")
    for k in 0:5
        @printf("   %2d %13.4e %13.4e %13.6f\n", k, Float64(d[k+1]), Float64(d[k+2] / d[k+1]), Float64(d[k+2] / d[k+1]^2))
    end
    @printf("   %2d %13.4e\n", 6, Float64(d[7]))
    check("Table 1 distances: 3.50, 9.24e-2, 3.70e-3, 7.51e-6, 3.13e-11, 5.45e-22, 1.65e-43 (3 sig. digits)",
          all(agrees(d[k], v) for (k, v) in enumerate((3.50, 9.24e-2, 3.70e-3, 7.51e-6, 3.13e-11, 5.45e-22, 1.65e-43)));
          kind = KIND)
    q = [d[k+1] / d[k]^2 for k in 1:6]
    check("Table 1 quadratic ratios: 0.0075, 0.433, 0.549, 0.555, 0.555, 0.555",
          agrees_dec(q[1], 0.0075; digits = 4) && all(agrees_dec(q[k], v) for (k, v) in zip(2:6, (0.433, 0.549, 0.555, 0.555, 0.555)));
          kind = KIND, detail = @sprintf("q_5 = %.10f", Float64(q[6])))
    check("dist(z^k, X∩Y) = ||z^k - zbar|| for k = 0..6 (the nearest point is the corner)",
          all(abs(d[k] - e[k]) <= BF(10)^-120 * e[k] for k in 1:7); kind = KIND)

    # factors of Remark 3.1 at k = 3, 4, 5
    println("   factors of the estimate (Remark 3.1):")
    κ = 1 / RD
    okf = true; zCinY = false; okT = true
    for k in 0:5
        z = zs[k+1]; T = zs[k+2]
        x = PXd(z); w = PYd(x); p = PXd(w); zc = (w .+ p) ./ 2; q2 = PYd(zc)
        zCinY |= dYd(zc) == 0
        okT &= norm(T .- zc) <= d[k+1] * (1 + BF(10)^-100)
        k < 3 && continue
        mx = max(dXd(T), dYd(T)); setY = dYd(T) >= dXd(T)
        base = setY ? q2 : p
        f1 = d[k+2] / mx
        f2 = mx / (κ / 2 * norm(T .- base)^2)
        f3 = norm(T .- base) / d[k+1]
        g = norm(T .- zc) / d[k+1]
        @printf("   k=%d: max attained by %s; d/max = %.6f, max/((κ/2)|T-p|^2) = %.10f, |T-p|/d_k = %.6f, |T-z_C|/d_k = %.6f\n",
                k, setY ? "Y" : "X", Float64(f1), Float64(f2), Float64(f3), Float64(g))
        okf &= abs(f2 - 1) < BF(10)^-3
        if k == 5
            summary_disc[] = (f1 = f1, f3 = f3, g = g)
        end
    end
    check("curvature factor max(d_X, d_Y)(T)/((κ/2)||T - p||^2) is within 1e-3 of 1 for k = 3, 4, 5", okf; kind = KIND)
    check("||T(z^k) - z_C^k|| <= dist(z^k, X∩Y) for k = 0..5 (Lemma 2.8(c), from [8, Lemma 2.5])", okT; kind = KIND)
    check("z_C^k ∉ Y for k = 0..5 (consistent with Lemma 2.8(b), since the iterates are not in X ∩ Y)", !zCinY; kind = KIND)

    # error-bound modulus
    νX = ZB ./ RD; νY = (ZB .- CY) ./ RD
    b = normalize(νX .+ νY)
    rb = [begin
              z = ZB .+ t .* b
              max(dXd(z), dYd(z)) / dlens(z)
          end for t in (BF(10)^-10, BF(10)^-20, BF(10)^-40)]
    check("along the bisector of the normals the ratio tends to cos(θ/2) = 1/4, hence ω <= 1/4",
          abs(rb[end] - BF(1) / 4) < BF(10)^-35 && abs(dot(νX, νY) + BF(7) / 8) < BF(10)^-100;
          kind = KIND, detail = @sprintf("<ν_X, ν_Y> = %.6f, ratio at t = 1e-40: %.12f", Float64(dot(νX, νY)), Float64(rb[end])))
    mins = BF[]
    for j in (10, 20, 40)
        ρ = BF(10)^(-j); m = BF(Inf)
        for i in 0:7199
            θ = 2 * BF(π) * i / 7200
            z = ZB .+ ρ .* BF[cos(θ), sin(θ)]
            dI = dlens(z); dI > 0 && (m = min(m, max(dXd(z), dYd(z)) / dI))
        end
        push!(mins, m)
    end
    check("ω = 1/4: the minimum of the ratio on circles of radius 1e-10, 1e-20, 1e-40 tends to 1/4",
          abs(mins[end] - BF(1) / 4) < BF(10)^-30; kind = KIND * "; 7200 directions per circle",
          detail = join([@sprintf("%.14f", Float64(m)) for m in mins], ", "))
    @printf("   theorem constant C = max(κ_X, κ_Y)/(2ω) = %.6f\n", Float64(κ / 2 * 4))
    check("observed constant 0.5551 is below C = κ/(2ω) = 1, smaller by a factor of 1.8", q[6] < 1 && round(1 / Float64(q[6]), digits = 1) == 1.8; kind = KIND)
end
const summary_disc = Ref{Any}(nothing)

# ======================================================================
# (2)-(4) structural lemmas, on random instances (discs and ellipses)
# ======================================================================
function structural()
    println("\n(2)-(4) structural lemmas of Section 2.5 on random instances")
    rng = MersenneTwister(1)
    aX = BF[22//10, 1]; cX = BF[0, 0]; aY = BF[1, 22//10]; cY = BF[3, 0]
    PXe(z) = proj_ellipse(z, cX, aX); PYe(z) = proj_ellipse(z, cY, aY)
    s_ell = [BF[2, 0], BF[22//10 - 1//10^6, 0], BF[2, 1//10]]       # points of X ∩ Y
    s_disc = [BF[sqrt(BF(15)) / 2, 0], ZB, ZL]
    ok2 = true; ok3 = true; ok4 = true; ok4b = true; n = 0; worst3 = BF(Inf); okb = true; nb = 0
    for (PX, PY, ss, dI) in ((PXd, PYd, s_disc, dlens), (PXe, PYe, s_ell, nothing))
        for _ in 1:500
            z = BF.(round.(10 .* rand(rng, 2) .- 4, digits = 4))
            T4 = ccrm_step(z, PX, PY); T5 = ccrm_step5(z, PX, PY)
            ok2 &= norm(T4 .- T5) <= BF(10)^-120 * (1 + norm(T4))
            x = PX(z); w = PY(x); p = PX(w); zc = (w .+ p) ./ 2
            inXc = norm(zc .- PX(zc)) <= BF(10)^-120; inYc = norm(zc .- PY(zc)) <= BF(10)^-120
            okb &= !(inXc || inYc) || (inXc && inYc)
            nb += (inXc || inYc)
            for s in ss
                slack3 = min(norm(w .- s) - norm(zc .- s), norm(z .- s) - norm(w .- s))
                worst3 = min(worst3, slack3); ok3 &= slack3 >= -BF(10)^-120
                ok4 &= norm(T4 .- s)^2 <= norm(zc .- s)^2 - norm(zc .- T4)^2 + BF(10)^-110
            end
            if dI !== nothing
                ok4b &= norm(T4 .- zc) <= dI(z) * (1 + BF(10)^-100) + BF(10)^-120
            end
            n += 1
        end
    end
    check("Lemma 2.1: four-projection step = five-projection step on $n random points", ok2; kind = KIND)
    check("Lemma 2.8(a): ||z_C - s|| <= ||w - s|| <= ||z - s|| on $(3n) (z, s) pairs", ok3; kind = KIND,
          detail = "smallest slack " * mag(worst3))
    check("Lemma 2.8(b): z_C ∈ X ∪ Y implies z_C ∈ X ∩ Y on $n points (discs and ellipses)", okb; kind = KIND,
          detail = "$nb of the points have z_C ∈ X ∪ Y")
    # Lemma 2.8(b) on random pairs of balls, boxes and half-spaces in R^2..R^5 (Float64)
    rngb = MersenneTwister(7); trials = 0; bad = 0; hits = 0
    pball(z, c, r) = (d = z .- c; nd = norm(d); nd <= r ? copy(z) : c .+ r .* d ./ nd)
    pbox(z, lo, hi) = min.(max.(z, lo), hi)
    phalf(z, a, b) = (t = dot(a, z) - b; t <= 0 ? copy(z) : z .- t .* a ./ dot(a, a))
    for _ in 1:400
        m = rand(rngb, 2:5); sets = Any[]
        for kind in rand(rngb, 1:3, 2)
            if kind == 1
                c = randn(rngb, m); r = 0.5 + 1.5rand(rngb); push!(sets, z -> pball(z, c, r))
            elseif kind == 2
                lo = randn(rngb, m) .- 1; hi = lo .+ 0.5 .+ 2.5rand(rngb, m); push!(sets, z -> pbox(z, lo, hi))
            else
                a = randn(rngb, m); b = randn(rngb); push!(sets, z -> phalf(z, a, b))
            end
        end
        PXr, PYr = sets
        z = 3 .* randn(rngb, m)
        for _ in 1:2000; z = PYr(PXr(z)); end
        norm(PXr(z) .- z) > 1e-8 && continue           # (nearly) disjoint pair: skip
        for _ in 1:300
            z = 4 .* randn(rngb, m)
            x = PXr(z); w = PYr(x); p = PXr(w); zc = (w .+ p) ./ 2
            inX = norm(zc .- PXr(zc)) <= 1e-12; inY = norm(zc .- PYr(zc)) <= 1e-12
            trials += 1; hits += (inX || inY); bad += (inX ⊻ inY)
        end
    end
    check("Lemma 2.8(b): no point with z_C in exactly one of X, Y on $trials random (z, X, Y) triples", bad == 0;
          kind = "numeric, Float64, tolerance 1e-12", detail = "$hits triples with z_C ∈ X ∪ Y")
    check("[8, Lemma 2.5] at z_C: ||Tz - s||^2 <= ||z_C - s||^2 - ||z_C - Tz||^2 on $(3n) pairs", ok4; kind = KIND)
    check("Lemma 2.8(c): ||Tz - z_C|| <= dist(z, X∩Y) on 500 random points (discs)", ok4b; kind = KIND)
end

# ======================================================================
# (5) tangent half-space estimate (Lemma 2.6)
# ======================================================================
function tangent_estimate()
    println("\n(5) Lemma 2.6: dist(w, C) <= (κ/2 + η)||w - p||^2 for w in the inner tangent half-space")
    rng = MersenneTwister(2)
    r = BF(3) / 2; c = BF[1, -1, 2]
    okb = true; worst = BF(0)
    for _ in 1:20_000
        ν = normalize(BF.(randn(rng, 3))); p = c .+ r .* ν
        h = BF.(randn(rng, 3)) .* BF(10)^(-rand(rng, 0:6))
        dot(h, ν) > 0 && (h = h .- 2 * dot(h, ν) .* ν)            # inner half-space
        w = p .+ h
        ratio = max(zero(BF), norm(w .- c) - r) / (norm(h)^2 / (2r))
        worst = max(worst, ratio); okb &= ratio <= 1 + BF(10)^-120
    end
    check("ball of radius 3/2 in R^3: ratio <= 1 on 20000 pairs (no remainder term)", okb; kind = KIND,
          detail = @sprintf("largest ratio %.12f", Float64(worst)))
    # ellipse {x^2/a1^2 + y^2/a2^2 <= 1}: curvature varies along the boundary
    a = BF[22//10, 1]; cc = BF[0, 0]
    t0 = BF(7) / 10; zb = BF[a[1] * cos(t0), a[2] * sin(t0)]
    κb = 1 / (a[1]^2 * a[2]^2 * ((zb[1] / a[1]^2)^2 + (zb[2] / a[2]^2)^2)^(3 / 2))
    for δ in (BF(10)^-6, BF(10)^-12)
        m = BF(0)
        for _ in 1:4000
            t = t0 + δ * (2rand(rng) - 1); p = BF[a[1] * cos(t), a[2] * sin(t)]
            ν = normalize(p ./ a .^ 2); τ = BF[-ν[2], ν[1]]
            st = δ * (2rand(rng) - 1)                                  # tangential part
            h = st .* τ .- (κb * st^2 / 2) * rand(rng) .* ν             # inner half-space, outside E
            w = p .+ h
            dw = norm(w .- proj_ellipse(w, cc, a))
            m = max(m, dw / (κb / 2 * norm(h)^2))
        end
        @printf("   ellipse, δ = %s: max ratio dist/((κ(zbar)/2)|w-p|^2) = %.10f\n", mag(δ), Float64(m))
        δ < BF(10)^-10 && check("ellipse: the ratio lies in [0.999, 1 + 1e-9] when |p - zbar|, |w - p| <= 1e-12",
                               m <= 1 + BF(10)^-9 && m >= BF(999) / 1000; kind = KIND * "; 4000 pairs")
    end
end

# ======================================================================
# (6) Lemma 4.1 and (7) PSD curvature, (8) ellipse curvature
# ======================================================================
function affine_and_curvatures()
    println("\n(6) Lemma 4.1: Y affine implies T(z) ∈ Y")
    rng = MersenneTwister(3)
    # ellipsoid in R^3 with rotated axes, and a line through its interior
    Rz(t) = BF[cos(t) -sin(t) 0; sin(t) cos(t) 0; 0 0 1]
    Ry(t) = BF[cos(t) 0 sin(t); 0 1 0; -sin(t) 0 cos(t)]
    Q = Rz(BF(4) / 10) * Ry(-BF(7) / 10); a = BF[1, 2, 3 // 2]; c = BF[1 // 10, 3 // 10, 2 // 5]
    PXq(z) = Q * proj_ellipse(Q' * z, Q' * c, a)
    dirL = normalize(BF[1, 2, -1]); p0 = c .+ BF(1) / 5 .* BF[1, -1, 1]
    PYl(z) = p0 .+ dot(z .- p0, dirL) .* dirL
    ok = true
    for _ in 1:300
        z = BF.(6 .* rand(rng, 3) .- 3)
        T = ccrm_step(z, PXq, PYl)
        ok &= norm(T .- PYl(T)) <= BF(10)^-120 * (1 + norm(T))
    end
    check("ellipsoid in R^3 and a line (codimension 2): T(z) ∈ Y for 300 random z", ok; kind = KIND)
    n = 5
    As = [BF.(round.((B = randn(rng, n, n); (B .+ B') ./ 2), digits = 3)) for _ in 1:3]
    Yp = AffineSym(As, [dot(A, Matrix{BF}(I, n, n)) for A in As])
    ok = true
    for _ in 1:40
        Z = BF.(round.((G = randn(rng, n, n); G .+ G'), digits = 3))
        T = ccrm_step(Z, proj_psd, S -> proj_affine(S, Yp))
        ok &= norm(T .- proj_affine(T, Yp)) <= BF(10)^-110 * (1 + norm(T))
    end
    check("PSD cone of S^5 and an affine subspace of codimension 3: T(Z) ∈ Y for 40 random Z", ok; kind = KIND)

    println("\n(7) Example 4.1: curvature of the PSD cone at a rank-(n-1) matrix")
    λs = BF[0, 3 // 10, 1, 2]; U = Matrix{BF}(I, 4, 4)
    G = BF.(randn(rng, 4, 4)); U = qr(G).Q * Matrix{BF}(I, 4, 4)
    Σ̄ = recompose(λs, U); u = U[:, 1]
    gfun(S) = -first(symeig(S)[1])
    H = (u * U[:, 2]' .+ U[:, 2] * u') ./ sqrt(BF(2))
    t = BF(10)^-30
    fd = (gfun(Σ̄ .+ t .* H) - 2gfun(Σ̄) + gfun(Σ̄ .- t .* H)) / t^2
    check("second difference of -λ_min along H* = (u u_2' + u_2 u')/√2 equals 1/λ_2 = 10/3",
          abs(fd - 1 / λs[2]) < BF(10)^-20; kind = KIND, detail = @sprintf("value %.12f", Float64(fd)))
    mx = BF(0)
    for _ in 1:2000
        Hr = BF.(randn(rng, 4, 4)); Hr = (Hr .+ Hr') ./ 2
        Hr .-= dot(u, Hr * u) .* (u * u')                           # tangent: u' H u = 0
        Hr ./= norm(Hr)
        val = sum(2 * dot(u, Hr * U[:, j])^2 / λs[j] for j in 2:4)
        mx = max(mx, val)
    end
    check("formula 2Σ_j (u'Hu_j)^2/λ_j <= 1/λ_2 on 2000 random unit tangent directions", mx <= 1 / λs[2] + BF(10)^-100;
          kind = KIND, detail = @sprintf("largest value %.6f", Float64(mx)))

    println("\n(8) ellipse curvature: closed form against the defining-function formula")
    a2 = BF[22//10, 1]; okc = true
    for t in range(BF(0), BF(6), length = 25)
        z = BF[a2[1] * cos(t), a2[2] * sin(t)]
        ∇g = 2 .* z ./ a2 .^ 2; v = normalize(BF[-∇g[2], ∇g[1]])
        κg = (2 * (v[1]^2 / a2[1]^2 + v[2]^2 / a2[2]^2)) / norm(∇g)
        κc = a2[1] * a2[2] / (a2[1]^2 * sin(t)^2 + a2[2]^2 * cos(t)^2)^(3 // 2)
        okc &= abs(κg - κc) < BF(10)^-120
    end
    check("ellipse with semi-axes 2.2 and 1: formulas agree at 25 boundary points", okc; kind = KIND)
end

# ======================================================================
# (9) Example 5.2 with beta = 0 (2048 bits) and (10) with beta > 0
# ======================================================================
"Projection onto X = {(x, y) : y >= |x|^α - β}; safeguarded Newton on the normal equation."
function proj_epi(z, α, β)
    px, py = z
    py >= abs(px)^α - β && return copy(z)
    s = px < 0 ? -one(px) : one(px); ax = abs(px)
    ax == 0 && return [zero(px), max(py, -β)]
    f(t) = (t - ax) + α * t^(α - 1) * (t^α - β - py)
    lo = zero(ax); hi = ax
    t = ax
    for _ in 1:2000
        ft = f(t)
        ft > 0 ? (hi = t) : (lo = t)
        df = 1 + α * (α - 1) * t^(α - 2) * (t^α - β - py) + α^2 * t^(2α - 2)
        tn = t - ft / df
        abs(tn - t) <= 8 * eps(t) && return [s * tn, tn^α - β]
        (tn <= lo || tn >= hi) && (tn = (lo + hi) / 2)
        t = tn
    end
    return [s * t, t^α - β]
end

function epigraph_beta0()
    println("\n(9) Example 5.2, beta = 0   [BigFloat, 2048 bits]")
    K = "numeric, BigFloat 2048 bits"
    projY(z) = [z[1], min(z[2], zero(z[2]))]      # half-plane {y <= 0}
    projYp(z) = [z[1], zero(z[2])]                # line {y = 0}
    okc = true; worstc = 0.0
    for α in BF[3 // 2, 2, 5 // 2, 3]
        PX(z) = proj_epi(z, α, zero(BF))
        x = BF(10)^-8
        u = PX([x, zero(x)])[1]; v = PX([u, zero(x)])[1]
        a = (u + v) / 2; h = v^α / 2
        p = PX([a, h])[1]
        e = 2α - 1
        coefs = ((x - u) / x^e, (x - v) / x^e, (x - a) / x^e, h / x^α, (x - p) / x^e, (p - a) / x^e, (p^α - h) / x^α)
        target = (α, 2α, 3α / 2, BF(1) / 2, 2α, -α / 2, BF(1) / 2)
        errs = [Float64(abs(cf - tg)) for (cf, tg) in zip(coefs, target)]
        worstc = max(worstc, maximum(errs)); okc &= maximum(errs) < 1e-6
    end
    check("expansions of u, v, a, h, p, p - a, p^α - h: 7 coefficients x 4 exponents within 1e-6", okc; kind = K,
          detail = @sprintf("worst deviation %.2e", worstc))
    for α in BF[3 // 2, 2, 5 // 2, 3]
        PX(z) = proj_epi(z, α, zero(BF))
        z = BF[BF(3) / 10, 0]; zp = copy(z)
        maxy = BF(0); maxdiff = BF(0); maxform = BF(0); ratio = BF(0)
        for _ in 1:120
            x = PX(z); w = projY(x); pw = PX(w); zc = (w .+ pw) ./ 2
            a = zc[1]; h = zc[2]; p = PX(zc)[1]
            xform = p + p^α * (p^α - h) / (p - a)
            zn = ccrm_step(z, PX, projY); zp = ccrm_step(zp, PX, projYp)
            maxy = max(maxy, abs(zn[2])); maxform = max(maxform, abs(zn[1] - xform) / abs(zn[1]))
            maxdiff = max(maxdiff, norm(zn .- zp)); ratio = zn[1] / z[1]; z = zn
        end
        tgt = 1 - 1 / α
        check(@sprintf("α = %.1f: iterates stay on {y = 0}, match the closed formula, ratio -> 1 - 1/α", Float64(α)),
              maxy <= BF(10)^-300 && maxform <= BF(10)^-300 && abs(ratio - tgt) < BF(10)^-30; kind = K,
              detail = "|ratio - (1 - 1/α)| ~ " * mag(abs(ratio - tgt)) * ", x_120 ~ " * mag(z[1]))
        check(@sprintf("α = %.1f: the sequences for the half-plane and for the line coincide", Float64(α)),
              maxdiff == 0; kind = K)
    end
end

function epigraph_beta_pos()
    println("\n(10) Example 5.2, beta = 1/100 > 0, Y' = {y = 0} (Theorem 4.1)")
    projYp(z) = [z[1], zero(z[2])]
    β = BF(1) / 100
    for α in BF[3 // 2, 2, 3]
        PX(z) = proj_epi(z, α, β)
        corner = BF[β^(1 / α), 0]
        z = BF[BF(3) / 10, 0]; es = [norm(z .- corner)]
        for _ in 1:12
            z = ccrm_step(z, PX, projYp); push!(es, norm(z .- corner))
            es[end] < BF(10)^-140 && break
        end
        qs = [es[k+1] / es[k]^2 for k in 1:length(es)-1 if es[k] > BF(10)^-70]
        @printf("   α = %.1f: ||z^k - zbar|| = %s\n", Float64(α), join([@sprintf("%.2e", Float64(x)) for x in es[1:min(end, 7)]], ", "))
        target = Dict(BF(3 // 2) => 3.62, BF(2) => 4.27, BF(3) => 4.30)[α]   # values printed in Example 5.2
        check(@sprintf("α = %.1f: Q-quadratic, the last two ratios agree to 1e-6 and equal %.2f to two decimals", Float64(α), target),
              length(qs) >= 3 && abs(qs[end] - qs[end-1]) < 1e-6 && round(Float64(qs[end]), digits = 2) == target; kind = KIND,
              detail = "ratios " * join([@sprintf("%.6f", Float64(x)) for x in qs], ", "))
    end
end

# ======================================================================
# (11) two ellipses lying in different planes of R^3
# ======================================================================
function different_planes()
    println("\n(11) Concluding remarks: two plane ellipses in different planes of R^3")
    Rz(t) = BF[cos(t) -sin(t) 0; sin(t) cos(t) 0; 0 0 1]
    Rx(t) = BF[1 0 0; 0 cos(t) -sin(t); 0 sin(t) cos(t)]
    R2 = Rx(BF(6) / 10); n1 = BF[0, 0, 1]; n2 = R2 * n1
    function pe(z, n, c, Qp, a)        # plane through c with normal n, ellipse axes Qp[:,1:2], semi-axes a
        y = z .- dot(z .- c, n) .* n
        t = Qp' * (y .- c)
        tt = proj_ellipse(t[1:2], BF[0, 0], a)
        return c .+ Qp[:, 1:2] * tt
    end
    Q1 = Rz(BF(3) / 10); Q2 = R2 * Rz(-BF(1) / 2)
    PX(z) = pe(z, n1, BF[0, 0, 0], Q1, BF[3 // 2, 4 // 5])
    PY(z) = pe(z, n2, R2 * BF[1 // 2, 1 // 5, 0], Q2, BF[6 // 5, 7 // 10])
    z = BF[-1315 // 1000, -307 // 1000, -29 // 1000]; zs = [z]
    for _ in 1:400
        push!(zs, ccrm_step(zs[end], PX, PY))
        norm(zs[end] .- zs[end-1]) < BF(10)^-150 && break
    end
    zb = zs[end]; e = [norm(x .- zb) for x in zs]
    qs = [e[k+1] / e[k]^2 for k in 2:length(e)-1 if e[k] > BF(10)^-70]
    @printf("   limit (%.5f, %.5f, %.5f); ratios %s\n", zb..., join([@sprintf("%.5f", Float64(x)) for x in qs], ", "))
    check("observed quadratic ratio settles at 0.1471 (aff X ≠ aff Y, neither set affine)",
          abs(qs[end] - BF(0.1471)) < BF(1e-4) && abs(qs[end] - qs[end-1]) < 1e-6; kind = KIND)
    check("iterates z^k, k >= 1, lie in the plane of X", all(abs(dot(x, n1)) < BF(10)^-140 for x in zs[2:end]); kind = KIND)
end

# ======================================================================
# (12) Section 4.2: second-order cone (Example 4.2) and fixed trace (Example 4.3(i))
# ======================================================================
"Projection onto the second-order cone {(t, u) : ||u|| <= t}."
function proj_soc(z)
    t = z[1]; u = z[2:end]; nu = norm(u)
    nu <= t && return copy(z)
    nu <= -t && return zero(z)
    return ((t + nu) / 2) .* vcat(one(t), u ./ nu)
end

"Orthonormal basis (columns) of the orthogonal complement of a in R^n, by Gram-Schmidt."
function complement_basis(a)
    n = length(a); B = Vector{typeof(a)}(); e = a ./ norm(a)
    for i in 1:n
        v = zero(a); v[i] = one(eltype(a))
        v = v .- dot(v, e) .* e
        for b in B; v = v .- dot(v, b) .* b; end
        norm(v) > BF(1) / 10 && push!(B, v ./ norm(v))
        length(B) == n - 1 && break
    end
    return reduce(hcat, B)
end

function conic_spectral()
    println("\n(12) Example 4.2 (second-order cone) and Example 4.3(i) (fixed trace)")
    # --- (a) curvature of K in R^4 at a boundary point, from g(t, u) = ||u|| - t
    ub = BF[6 // 10, -3 // 10, 2 // 10]; zb = vcat(norm(ub), ub)
    g(z) = norm(z[2:end]) - z[1]
    grad(z) = vcat(-one(BF), z[2:end] ./ norm(z[2:end]))
    function hess(z)
        u = z[2:end]; nu = norm(u); H = zeros(BF, 4, 4)
        H[2:4, 2:4] = (Matrix{BF}(I, 3, 3) .- (u * u') ./ nu^2) ./ nu
        return H
    end
    rng = MersenneTwister(12)
    h = BF(10)^-40; okH = true
    for _ in 1:50
        v = BF.(randn(rng, 4)); v ./= norm(v)
        d2 = (g(zb .+ h .* v) - 2g(zb) + g(zb .- h .* v)) / h^2
        okH &= abs(d2 - dot(v, hess(zb) * v)) < BF(10)^-30
    end
    check("Example 4.2: Hessian of ||Ez + e|| - <c, z> - c_0 (E = [0 I]) matches second differences in 50 directions",
          okH; kind = KIND)
    Bt = complement_basis(grad(zb))
    M = Bt' * hess(zb) * Bt ./ norm(grad(zb)); M = (M .+ M') ./ 2
    λM, _ = jacobi_eigen(M)
    κsoc = 1 / (sqrt(BF(2)) * norm(ub))
    check("Example 4.2: κ = max tangent quotient = 1/(√2 ||ū||) = $(round(Float64(κsoc), digits = 6))",
          abs(maximum(λM) - κsoc) < BF(10)^-100; kind = KIND,
          detail = @sprintf("max eigenvalue of the projected Hessian %.12f", Float64(maximum(λM))))
    w0 = vcat(zero(BF), BF[3 // 10, 6 // 10, 0]); w0 = w0 .- dot(w0, vcat(zero(BF), ub ./ norm(ub))) .* vcat(zero(BF), ub ./ norm(ub))
    w0 ./= norm(w0)
    rs = [norm((zb .+ t .* w0) .- proj_soc(zb .+ t .* w0)) / t^2 for t in BF(10) .^ (-(10:10:40))]
    check("Example 4.2: dist(z̄ + t v, K)/t^2 -> κ/2 along the direction of largest curvature",
          abs(rs[end] - κsoc / 2) < BF(10)^-30; kind = KIND,
          detail = "ratios " * join([@sprintf("%.10f", Float64(x)) for x in rs], ", ") *
                   @sprintf("; κ/2 = %.10f", Float64(κsoc / 2)))

    # --- (b) cCRM for K and the plane Y = {t = 1, u_3 = u_1/2 + 1/10} (codimension 2).
    # In Y the constraint ||u|| <= 1 reads (5/4)(u_1 + 1/25)^2 + u_2^2 <= 0.992, and the metric
    # of R^4 restricted to Y is (5/4) du_1^2 + du_2^2; so X ∩ Y is the disc of Y with center
    # c = (1, -1/25, 0, 2/25) and radius R = sqrt(0.992), and dist(z, X ∩ Y) is explicit.
    A = BF[1 0 0 0; 0 -1//2 0 1]; b = BF[1, 1 // 10]
    PY(z) = z .- A' * ((A * A') \ (A * z .- b))
    PX(z) = proj_soc(z)
    cdisc = BF[1, -1 // 25, 0, 2 // 25]; Rdisc = sqrt(BF(992) / 1000)
    distXY(z) = (y = PY(z); sqrt(norm(z .- y)^2 + max(norm(y .- cdisc) - Rdisc, zero(BF))^2))
    okdisc = true
    for _ in 1:200
        y = PY(BF.(3 .* randn(rng, 4)))
        okdisc &= (norm(y[2:end]) <= y[1]) == (norm(y .- cdisc) <= Rdisc)
    end
    check("Example 4.2 instance: in the plane Y, the cone K is the disc of center c and radius sqrt(0.992) (200 points)",
          okdisc; kind = KIND)
    z = BF[1, 3, 2, 16 // 10]; zs = [z]
    for _ in 1:12
        push!(zs, ccrm_step(zs[end], PX, PY))
    end
    zl = zs[end]; d = [distXY(x) for x in zs]
    qs = [d[k+1] / d[k]^2 for k in 1:length(d)-1 if d[k] > BF(10)^-70 && d[k+1] > BF(10)^-140]
    ul = norm(zl[2:end])
    @printf("   limit (%.6f, %.6f, %.6f, %.6f), ||ū|| = %.6f\n   d_k: %s\n   d_{k+1}/d_k^2: %s\n",
            Float64.(zl)..., Float64(ul), join([@sprintf("%.2e", Float64(x)) for x in d[1:7]], ", "),
            join([@sprintf("%.6f", Float64(x)) for x in qs], ", "))
    check("Example 4.2: iterates z^k, k >= 1, lie in Y (Lemma 4.1)",
          all(norm(A * x .- b) < BF(10)^-140 for x in zs[2:end]); kind = KIND)
    check("Example 4.2: the limit lies on the boundary of K away from the apex (g = 0, ||ū|| = 1)",
          abs(g(zl)) < BF(10)^-140 && abs(ul - 1) < BF(10)^-140; kind = KIND)
    check("Example 4.2: quadratic ratios d_{k+1}/d_k^2 settle (last two agree to 1e-6)",
          length(qs) >= 3 && abs(qs[end] - qs[end-1]) < BF(10)^-6; kind = KIND)
    # Error-bound modulus: along each ray z̄ + t v the quotient of (3) tends to a limit that is
    # >= ω; the minimum over sampled rays at t = 1e-40 is therefore an upper estimate ω_est of ω,
    # and κ/(2ω_est) <= κ/(2ω), the constant of Corollary 4.1.
    ωest = BF(Inf); t = BF(10)^-40
    for _ in 1:4000
        v = BF.(randn(rng, 4)); v ./= norm(v); y = zl .+ t .* v
        dxy = distXY(y)
        dxy == 0 && continue
        ωest = min(ωest, max(norm(y .- PX(y)), norm(y .- PY(y))) / dxy)
    end
    κl = 1 / (sqrt(BF(2)) * ul)
    if !isempty(qs)
        check("Example 4.2: observed constant <= κ/(2ω_est) <= κ/(2ω) (ω_est over 4000 rays)",
              qs[end] <= κl / (2ωest); kind = KIND,
              detail = @sprintf("observed %.6f, κ = %.6f, ω_est = %.4f, κ/(2ω_est) = %.4f",
                                Float64(qs[end]), Float64(κl), Float64(ωest), Float64(κl / (2ωest))))
    end

    # --- (c) Example 4.3(i): relative curvature of {λ_max <= a} inside {tr = 1}
    n = 4; μ = BF[35 // 100, 25 // 100, 22 // 100, 18 // 100]; a = μ[1]
    _, Q = jacobi_eigen(BF.(randn(rng, n, n)) .+ BF.(randn(rng, n, n))')   # eigenvectors: a random orthogonal matrix
    Uo = Matrix(Q)
    Sb = Uo * Diagonal(μ) * Uo'; Sb = (Sb .+ Sb') ./ 2
    u1 = Uo[:, 1]; u2 = Uo[:, 2]
    κft = 1 / ((μ[1] - μ[2]) * sqrt(1 - BF(1) / n))
    Hs = (u1 * u2' .+ u2 * u1') ./ sqrt(BF(2))
    distX(S) = norm(S .- proj_lambdamax_trace(S, a))
    rf = [distX(Sb .+ t .* Hs) / t^2 for t in BF(10) .^ (-(10:10:40))]
    check("Example 4.3(i): dist(Σ̄ + tH, X)/t^2 -> κ_X/2 = 1/(2(μ1-μ2)√(1-1/n)) along H = (u1u2'+u2u1')/√2",
          abs(rf[end] - κft / 2) < BF(10)^-25; kind = KIND,
          detail = "ratios " * join([@sprintf("%.10f", Float64(x)) for x in rf], ", ") *
                   @sprintf("; κ_X/2 = %.10f", Float64(κft / 2)))
    mx = BF(0); t = BF(10)^-30
    for _ in 1:300
        H = BF.(randn(rng, n, n)); H = (H .+ H') ./ 2
        H .-= (tr(H) / n) .* Matrix{BF}(I, n, n)                      # trace zero: H ∈ V
        P1 = u1 * u1' .- Matrix{BF}(I, n, n) ./ n
        H .-= (dot(H, P1) / dot(P1, P1)) .* P1                         # <P_V ∇g, H> = 0
        H ./= norm(H)
        mx = max(mx, distX(Sb .+ t .* H) / t^2)
    end
    check("Example 4.3(i): on 300 random unit tangent directions the quotient is <= κ_X/2",
          mx <= κft / 2 * (1 + BF(10)^-20); kind = KIND,
          detail = @sprintf("max %.10f, κ_X/2 = %.10f", Float64(mx), Float64(κft / 2)))
end

# ======================================================================
# (13) Problem B of Section 6: the three factors of Remark 3.1 along the trajectory
# ======================================================================
function problemB_factors()
    println("\n(13) Problem B (Section 6): factors of Remark 3.1")
    root = normpath(joinpath(@__DIR__, ".."))
    rows = [parse.(Float64, split(l)) for l in eachline(joinpath(root, "data", "spectral_instance.txt"))
            if !isempty(strip(l)) && !startswith(l, "#")]
    M = permutedims(reduce(hcat, rows)); Shat = BF.(M[1:8, :]); Z0 = BF.(M[9:16, :])
    C = proj_trace(Shat)
    PX(S) = proj_lambdamax_trace(S, BF(0.35))
    PY(S) = proj_ball_trace(S, C, BF(0.4))
    dist(S) = dist_dykstra(S, PX, PY; reltol = BF(10)^-12, abstol = zero(BF), itmax = 50_000)
    zs = [Z0]
    for _ in 1:7; push!(zs, ccrm_step(zs[end], PX, PY)); end
    λ, U = jacobi_eigen(zs[end]); o = sortperm(λ, rev = true); λ = λ[o]; U = U[:, o]
    κX = 1 / ((λ[1] - λ[2]) * sqrt(BF(7) / 8))
    Hmax = (U[:, 1] * U[:, 2]' .+ U[:, 2] * U[:, 1]') ./ sqrt(BF(2))
    d = [dist(z) for z in zs[1:7]]
    okzc = true; vals = []
    for k in 0:5
        z = zs[k+1]; T = zs[k+2]
        x = PX(z); w = PY(x); p = PX(w); zc = (w .+ p) ./ 2; q = PY(zc)
        okzc &= norm(zc .- p) > BF(10)^-140 && norm(zc .- q) > BF(10)^-140
        k < 3 && continue
        dX = norm(T .- PX(T)); dY = norm(T .- PY(T))
        f1 = d[k+2] / max(dX, dY); keff = 2dX / norm(T .- p)^2
        h = (T .- p) ./ norm(T .- p); comp = abs(dot(h, Hmax)); f3 = norm(T .- p) / d[k+1]
        prod = f1 * keff / 2 * f3^2; qk = d[k+2] / d[k+1]^2
        @printf("   k=%d: dX>dY: %s, d/dX = %.4f, 2dX/|T-p|^2 = %.4e (= %.4f κ_X), component = %.4f, |T-p|/d_k = %.4e, product = %.6f, q_k = %.6f\n",
                k, dX > dY, Float64(f1), Float64(keff), Float64(keff / κX), Float64(comp), Float64(f3), Float64(prod), Float64(qk))
        push!(vals, (dX > dY, f1, keff, comp, f3, prod, qk))
    end
    check("Problem B: z_C^k ∉ X ∪ Y for k = 0..5 (Case 2 of Theorem 3.1 at every step)", okzc; kind = KIND)
    v = vals[end]
    check("Problem B: for k = 3, 4, 5 the larger distance is dist(z^{k+1}, X), d_{k+1}/dist = 1.006 (3 decimals)",
          all(x[1] for x in vals) && all(agrees_dec(x[2], 1.006; digits = 3) for x in vals); kind = KIND)
    check("Problem B: 2 dist(z^{k+1},X)/|z^{k+1}-p^k|^2 = 5.39e4 (about κ_X/82), component 0.111, step ratio 1.35e-3",
          all(agrees(x[3], 5.39e4; sig = 3) && agrees_dec(x[4], 0.111; digits = 3) && agrees(x[5], 1.35e-3; sig = 3) for x in vals) &&
          round(Float64(κX / v[3])) == 82; kind = KIND,
          detail = @sprintf("κ_X = %.4e, κ_X/(2dX/|T-p|^2) = %.2f", Float64(κX), Float64(κX / v[3])))
    check("Problem B: the product of the three factors equals the quotient d_{k+1}/d_k^2 (relative 1e-10)",
          all(abs(x[6] / x[7] - 1) < 1e-10 for x in vals) && agrees_dec(v[7], 0.049; digits = 3); kind = KIND)
end

# ======================================================================
# (14) Example 5.2 with beta = 1/100: the constant κ_X/(2ω) of Theorem 4.1 for X and Y'
# ======================================================================
function epigraph_constants()
    println("\n(14) Example 5.2, beta = 1/100: curvature, error-bound modulus and the constant of Theorem 4.1")
    β = BF(1) / 100; ok = true; out = Float64[]
    target = Dict(BF(3 // 2) => 9.63, BF(2) => 9.56, BF(3) => 9.05)
    observed = Dict(BF(3 // 2) => 3.62, BF(2) => 4.27, BF(3) => 4.30)
    for α in BF[3 // 2, 2, 3]
        xb = β^(1 / α); zb = BF[xb, 0]
        f1 = α * xb^(α - 1); f2 = α * (α - 1) * xb^(α - 2)
        κ = f2 / (1 + f1^2)^(BF(3) / 2)
        PX(z) = proj_epi(z, α, β)
        dXY(z) = (c = clamp(z[1], -xb, xb); sqrt((z[1] - c)^2 + z[2]^2))   # X ∩ Y' is a segment
        ρ = BF(10)^-30; m = BF(Inf)
        for i in 0:7199
            θ = 2 * BF(π) * i / 7200; z = zb .+ ρ .* BF[cos(θ), sin(θ)]
            dd = dXY(z); dd == 0 && continue
            m = min(m, max(norm(z .- PX(z)), abs(z[2])) / dd)
        end
        Cα = κ / (2m)
        @printf("   α = %.1f: κ_X = %.6f, ω (circle 1e-30) = %.6f, C = κ_X/(2ω) = %.4f, observed %.2f\n",
                Float64(α), Float64(κ), Float64(m), Float64(Cα), observed[α])
        ok &= round(Float64(Cα), digits = 2) == target[α] && observed[α] < Cα
    end
    check("Example 5.2: C = 9.63, 9.56, 9.05 for α = 1.5, 2, 3, above the observed 3.62, 4.27, 4.30", ok;
          kind = KIND * ", 7200 directions")
end

function main()
    discs()
    structural()
    tangent_estimate()
    affine_and_curvatures()
    setprecision(BigFloat, 2048) do
        epigraph_beta0()
    end
    epigraph_beta_pos()
    different_planes()
    conic_spectral()
    problemB_factors()
    epigraph_constants()
    summary_and_exit()
end

main()
