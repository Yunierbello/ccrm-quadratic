# run_experiments.jl
#
# Section 6 ("Numerical Experiments") of
#   Y. Bello-Cruz, "Q-Quadratic Convergence of the Centralized
#   Circumcentered-Reflection Method".
#
# Three problems:
#   (A) two ellipses in R^2                                   (Theorem 3.1)
#   (B) fixed-trace spectral feasibility in S^8, inside the
#       hyperplane L = {tr S = 1}               (Remark 3.2, Example 4.3(i))
#   (C) SDP feasibility: PSD cone of S^6 and an affine
#       subspace of codimension 4         (Theorem 4.1, Example 4.1)
#
# For each problem the script
#   1. runs cCRM in BigFloat (512 bits) from the reference starting point and
#      prints dist(z^k, X ∩ Y) with the linear and quadratic ratios;
#   2. runs cCRM, MAP and DR in Float64 from the reference starting point and
#      records the distance against the number of projections (cCRM: 4 per
#      iteration, MAP and DR: 2; for DR the reported point is the shadow P_X z^k);
#   3. repeats 2 from random starting points and reports the number of
#      projections (median and 90th percentile by the nearest-rank rule, maximum)
#      and the wall-clock time needed to reach dist <= 1e-10 (Table 6).
# Every number quoted in Section 6 is compared with the value printed in the
# paper (PASS/FAIL).  Output: results/*.csv and figures/convergence_*.svg.
#
# Run:  julia julia/run_experiments.jl      (about 7 minutes)

include(joinpath(@__DIR__, "ccrm.jl"))
include(joinpath(@__DIR__, "problems.jl"))
using Random
using Statistics

const ROOT = normpath(joinpath(@__DIR__, ".."))
const TOL = 1e-10
const BIGPREC = 512

# ============================================================ (A) ellipses
const aXe = (2.2, 1.0); const cXe = (0.0, 0.0)
const aYe = (1.0, 2.2); const cYe = (3.0, 0.0)

function ellipses(T)
    aX = T[aXe...]; cX = T[cXe...]; aY = T[aYe...]; cY = T[cYe...]
    PX(z) = proj_ellipse(z, cX, aX)
    PY(z) = proj_ellipse(z, cY, aY)
    gX(z) = sum(((z .- cX) ./ aX) .^ 2) - 1
    gY(z) = sum(((z .- cY) ./ aY) .^ 2) - 1
    # the two boundary crossings, by Newton's method
    function corner(z)
        for _ in 1:200
            J = [2(z[1]-cX[1])/aX[1]^2  2(z[2]-cX[2])/aX[2]^2;
                 2(z[1]-cY[1])/aY[1]^2  2(z[2]-cY[2])/aY[2]^2]
            z = z .- J \ [gX(z), gY(z)]
        end
        return z
    end
    up = corner(T[2, 0.4]); lo = corner(T[2, -0.4])
    # exact distance to the lens X ∩ Y (two convex sets in the plane whose
    # boundaries cross at exactly two points): the projection onto the lens is
    # P_X z if it lies in Y, P_Y z if it lies in X, and the nearer crossing otherwise
    function dist(z)
        (gX(z) <= 0 && gY(z) <= 0) && return zero(T)
        px = PX(z); gY(px) <= 0 && return norm(z .- px)
        py = PY(z); gX(py) <= 0 && return norm(z .- py)
        return min(norm(z .- up), norm(z .- lo))
    end
    return (; PX, PY, gX, gY, dist, up, lo, aX, cX, aY, cY, z0 = T[1.5, 3.0])
end

"Curvature of the ellipse sum(((x-c)./a).^2) = 1 at the boundary point z."
ellipse_curvature(z, a, c) =
    1 / (a[1]^2 * a[2]^2 * (((z[1]-c[1]) / a[1]^2)^2 + ((z[2]-c[2]) / a[2]^2)^2)^(3/2))

# ============================================================== (B) spectral
function read_blocks(path, n, nblocks)
    rows = [parse.(Float64, split(l)) for l in eachline(path)
            if !isempty(strip(l)) && !startswith(l, "#")]
    length(rows) == n * nblocks || error("$path: expected $(n*nblocks) rows, found $(length(rows))")
    M = permutedims(reduce(hcat, rows))
    return [M[(i-1)*n+1:i*n, :] for i in 1:nblocks]
end

const SPEC_A = 0.35
const SPEC_R = 0.4
function spectral(T)
    Shat, Z0 = read_blocks(joinpath(ROOT, "data", "spectral_instance.txt"), 8, 2)
    C = proj_trace(T.(Shat))          # center exactly on L in the working precision
    PX(S) = proj_lambdamax_trace(S, T(SPEC_A))
    PY(S) = proj_ball_trace(S, C, T(SPEC_R))
    reltol = T === Float64 ? 1e-13 : T(10)^-12
    dist(S) = dist_dykstra(S, PX, PY; reltol = reltol, abstol = T === Float64 ? 1e-17 : zero(T), itmax = 50_000)
    return (; PX, PY, dist, C, z0 = T.(Z0), n = 8)
end

# =================================================================== (C) SDP
function sdp(T)
    blocks = read_blocks(joinpath(ROOT, "data", "sdp_instance.txt"), 6, 5)
    As = [T.(B) for B in blocks[1:4]]
    Id = Matrix{T}(I, 6, 6)
    Y = AffineSym(As, [dot(A, Id) for A in As])
    PX(S) = proj_psd(S)
    PY(S) = proj_affine(S, Y)
    reltol = T === Float64 ? 1e-13 : T(10)^-12
    dist(S) = dist_dykstra(S, PX, PY; reltol = reltol, abstol = T === Float64 ? 1e-17 : zero(T), itmax = 50_000)
    return (; PX, PY, dist, Y, z0 = T.(blocks[5]), n = 6)
end

# ================================================================== helpers
"cCRM iterates in high precision; returns iterates and distances."
function ccrm_history(P, steps; stop = 1e-120)
    zs = [copy(P.z0)]; ds = [P.dist(P.z0)]
    for _ in 1:steps
        push!(zs, ccrm_step(zs[end], P.PX, P.PY)); push!(ds, P.dist(zs[end]))
        ds[end] < stop && break
    end
    return zs, ds
end

function print_ratio_table(ds; floor = 1e-140)
    @printf("  %3s %14s %14s %14s\n", "k", "dist(z^k)", "d_{k+1}/d_k", "d_{k+1}/d_k^2")
    for k in 0:length(ds)-1
        d = ds[k+1]
        if k + 2 <= length(ds) && d > 0 && ds[k+2] > floor
            @printf("  %3d %14.4e %14.4e %14.6f\n", k, Float64(d), Float64(ds[k+2] / d), Float64(ds[k+2] / d^2))
        else
            @printf("  %3d %14.4e\n", k, Float64(d))
        end
    end
end

"Number of projections needed to reach tol (or nothing)."
function proj_to_tol(projs, ds, tol)
    i = findfirst(<=(tol), ds)
    return i === nothing ? nothing : projs[i]
end

"Wall-clock time (seconds) of `iters` iterations of `method`, best of `reps` runs."
function time_iters(method, z0, PX, PY, iters; reps = 5)
    best = Inf
    for _ in 1:reps
        t = @elapsed begin
            z = copy(z0)
            for _ in 1:iters
                if method === :ccrm
                    z = ccrm_step(z, PX, PY)
                elseif method === :map
                    z = map_step(z, PX, PY)
                else
                    z = first(dr_step(z, PX, PY))
                end
            end
        end
        best = min(best, t)
    end
    return best
end

iters_from_proj(method, p) = method === :ccrm ? p ÷ 4 : (method === :dr ? (p + 1) ÷ 2 : p ÷ 2)

function write_csv(path, hist)
    open(path, "w") do io
        println(io, "method,projections,dist")
        for (name, (ps, ds)) in hist, (p, d) in zip(ps, ds)
            @printf(io, "%s,%d,%.6e\n", name, p, d)
        end
    end
end

# ----------------------------------------------------------------- SVG plot
const STYLES = Dict("cCRM" => ("#2a78d6", "", :circle),
                    "MAP" => ("#eb6834", "7,4", :square),
                    "DR" => ("#1baa7c", "2,4", :triangle))
const FLOOR = 1e-17

function marker(io, kind, x, y, color)
    if kind === :circle
        @printf(io, "<circle cx='%.2f' cy='%.2f' r='4.5' fill='%s' stroke='#fff' stroke-width='1.5'/>\n", x, y, color)
    elseif kind === :square
        @printf(io, "<rect x='%.2f' y='%.2f' width='8' height='8' fill='%s' stroke='#fff' stroke-width='1.5'/>\n", x - 4, y - 4, color)
    else
        @printf(io, "<path d='M%.2f %.2f L%.2f %.2f L%.2f %.2f Z' fill='%s' stroke='#fff' stroke-width='1.5'/>\n",
                x, y - 5.5, x - 5, y + 4, x + 5, y + 4, color)
    end
end

function write_svg(path, hist; W = 640, H = 440, xmax = nothing)
    L, Rm, Tm, B = 80, 20, 44, 56
    pw = W - L - Rm; ph = H - Tm - B
    K = xmax === nothing ? maximum(maximum(first(v)) for (_, v) in hist) : xmax
    vals = [max(d, FLOOR) for (_, (ps, ds)) in hist for (p, d) in zip(ps, ds) if p <= K]
    ylo = floor(Int, log10(minimum(vals))) - 1; yhi = ceil(Int, log10(maximum(vals)))
    X(p) = L + pw * p / K
    Ylog(e) = Tm + ph * (yhi - e) / (yhi - ylo)
    Y(v) = Ylog(log10(max(v, FLOOR)))
    ink = "#222"; soft = "#666"; grid = "#e3e3e3"
    open(path, "w") do io
        @printf(io, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d' width='%d' height='%d' font-family='Helvetica, Arial, sans-serif' font-size='14'>\n", W, H, W, H)
        @printf(io, "<rect width='%d' height='%d' fill='#fff'/>\n", W, H)
        ystep = (yhi - ylo) > 12 ? 3 : 2
        for e in yhi:-ystep:ylo
            y = Ylog(e)
            @printf(io, "<line x1='%d' y1='%.2f' x2='%d' y2='%.2f' stroke='%s'/>\n", L, y, L + pw, y, grid)
            @printf(io, "<text x='%d' y='%.2f' text-anchor='end' fill='%s'>10</text>\n", L - 26, y + 5, soft)
            @printf(io, "<text x='%d' y='%.2f' font-size='10.5' fill='%s'>%s</text>\n", L - 25, y - 2, soft, replace(string(e), "-" => "−"))
        end
        xstep = K <= 20 ? 2 : (K <= 50 ? 5 : (K <= 100 ? 10 : 20))
        for k in 0:xstep:K
            @printf(io, "<line x1='%.2f' y1='%d' x2='%.2f' y2='%d' stroke='%s'/>\n", X(k), Tm, X(k), Tm + ph, grid)
            @printf(io, "<text x='%.2f' y='%d' text-anchor='middle' fill='%s'>%d</text>\n", X(k), Tm + ph + 18, soft, k)
        end
        @printf(io, "<rect x='%d' y='%d' width='%d' height='%d' fill='none' stroke='%s'/>\n", L, Tm, pw, ph, soft)
        @printf(io, "<text x='%.1f' y='%d' text-anchor='middle' fill='%s'>number of projections</text>\n", L + pw / 2, H - 14, ink)
        @printf(io, "<text transform='translate(20 %.1f) rotate(-90)' text-anchor='middle' font-family='DejaVu Sans' font-size='13' fill='%s'>distance to X ∩ Y</text>\n", Tm + ph / 2, ink)
        for (i, name) in enumerate(("cCRM", "MAP", "DR"))
            ps, ds = hist[name]
            color, dash, mk = STYLES[name]
            keep = [j for j in eachindex(ps) if ps[j] <= K]
            pts = join([@sprintf("%.2f,%.2f", X(ps[j]), Y(ds[j])) for j in keep], " ")
            @printf(io, "<polyline points='%s' fill='none' stroke='%s' stroke-width='2' stroke-linejoin='round'%s/>\n",
                    pts, color, isempty(dash) ? "" : " stroke-dasharray='$dash'")
            for j in keep
                marker(io, mk, X(ps[j]), Y(ds[j]), color)
            end
            lx = L + 8 + (i - 1) * 130; ly = Tm - 18
            @printf(io, "<line x1='%d' y1='%d' x2='%d' y2='%d' stroke='%s' stroke-width='2'%s/>\n",
                    lx, ly, lx + 34, ly, color, isempty(dash) ? "" : " stroke-dasharray='$dash'")
            marker(io, mk, lx + 17, ly, color)
            @printf(io, "<text x='%d' y='%d' fill='%s'>%s</text>\n", lx + 42, ly + 5, ink, name == "DR" ? "DR (shadow)" : name)
        end
        println(io, "</svg>")
    end
end

# --------------------------------------------------------- one comparison
function compare_methods(P; maxproj = 2000)
    hist = Dict{String,Tuple{Vector{Int},Vector{Float64}}}()
    for (name, m) in (("cCRM", :ccrm), ("MAP", :map), ("DR", :dr))
        ps, ds = run_method(m, P.z0, P.PX, P.PY, P.dist; maxproj = maxproj, tol = TOL)
        hist[name] = (ps, Float64.(ds))
    end
    return hist
end

"""
    first_hit(method, z0, PX, PY, dist; tol, maxproj)

Projections needed by `method` until the reported point is within `tol` of
X ∩ Y.  Since dist(z, X ∩ Y) >= max(dist(z, X), dist(z, Y)), the (expensive)
distance to the intersection is evaluated only when this lower bound is <= tol;
the test is therefore the same as evaluating the distance at every iterate.
"""
function first_hit(method, z0, PX, PY, dist; tol = TOL, maxproj = 2000)
    cnt = Counter(); PXc = counted(PX, cnt); PYc = counted(PY, cnt)
    lower(z) = max(norm(z .- PX(z)), norm(z .- PY(z)))      # not counted: evaluation only
    hit(z) = lower(z) <= tol && dist(z) <= tol
    z = copy(z0)
    if method === :dr
        while cnt.n < maxproj
            znext, x = dr_step(z, PXc, PYc)
            hit(x) && return cnt.n - 1
            z = znext
        end
        return nothing
    end
    hit(z) && return 0
    while cnt.n < maxproj
        z = method === :ccrm ? ccrm_step(z, PXc, PYc) : map_step(z, PXc, PYc)
        hit(z) && return cnt.n
    end
    return nothing
end

function random_runs(P, starts; maxproj = 2000, reps = 3)
    out = Dict(name => (Int[], Float64[]) for name in ("cCRM", "MAP", "DR"))
    fails = Dict(name => 0 for name in ("cCRM", "MAP", "DR"))
    for z0 in starts
        for (name, m) in (("cCRM", :ccrm), ("MAP", :map), ("DR", :dr))
            p = first_hit(m, z0, P.PX, P.PY, P.dist; tol = TOL, maxproj = maxproj)
            if p === nothing
                fails[name] += 1
                continue
            end
            t = time_iters(m, z0, P.PX, P.PY, max(iters_from_proj(m, p), 1); reps = reps)
            push!(out[name][1], p); push!(out[name][2], t)
        end
    end
    return out, fails
end

function print_stats(label, out, fails, nstarts)
    println("  ", label, "  (", nstarts, " starting points)")
    @printf("    %-6s %9s %9s %9s %9s %12s\n", "method", "median", "90%", "max", "fails", "median time")
    stats = Dict{String,NTuple{5,Float64}}()
    for name in ("cCRM", "MAP", "DR")
        p, t = out[name]
        if isempty(p)
            @printf("    %-6s %9s\n", name, "none")
            continue
        end
        # nearest-rank percentiles, so that every entry is an observed projection count
        nr(v, α) = sort(v)[ceil(Int, α * length(v))]
        q = (nr(p, 0.5), nr(p, 0.9), maximum(p), fails[name], median(t) * 1e6)
        stats[name] = q
        @printf("    %-6s %9d %9d %9d %9d %10.1f µs\n", name, Int(q[1]), Int(q[2]), Int(q[3]), Int(q[4]), q[5])
    end
    return stats
end

# ===================================================================== main
function main()
    Base.flush(stdout)
    mkpath(joinpath(ROOT, "results")); mkpath(joinpath(ROOT, "figures"))
    setprecision(BigFloat, BIGPREC)
    KB = "numeric, BigFloat $BIGPREC bits"; KF = "numeric, Float64"
    summary = Dict{String,Any}()

    # ------------------------------------------------------------- (A)
    println("="^72, "\n(A) Two ellipses in R^2, z0 = (1.5, 3.0)\n", "="^72)
    E = ellipses(BigFloat)
    zs, ds = ccrm_history(E, 8)
    print_ratio_table(ds)
    zbar = E.up
    κX = ellipse_curvature(zbar, E.aX, E.cX); κY = ellipse_curvature(zbar, E.aY, E.cY)
    nX = normalize((zbar .- E.cX) ./ E.aX .^ 2); nY = normalize((zbar .- E.cY) ./ E.aY .^ 2)
    cosθ = dot(nX, nY); ωwedge = sqrt((1 + cosθ) / 2)
    # numerical modulus on a small circle around zbar
    ρ = BigFloat(10)^-30; mω = BigFloat(Inf)
    for i in 0:7199
        θ = 2 * BigFloat(π) * i / 7200
        z = zbar .+ ρ .* [cos(θ), sin(θ)]
        dI = E.dist(z)
        dI > 0 && (mω = min(mω, max(norm(z .- E.PX(z)), norm(z .- E.PY(z))) / dI))
    end
    inY = [E.gY(((w = E.PY(E.PX(z))); (w .+ E.PX(w)) ./ 2)) <= 0 for z in zs[1:end-1]]
    @printf("  limit = (%.6f, %.6f), kappa_X = %.6f, kappa_Y = %.6f\n", zbar[1], zbar[2], κX, κY)
    @printf("  cos(angle between outward normals) = %.6f, cos(theta/2) = %.6f, min ratio on circle 1e-30 = %.6f\n",
            cosθ, ωwedge, mω)
    C = max(κX / 2, 2κY / 3) / ωwedge; C0 = max(κX, κY) / (2ωwedge)
    @printf("  bound C = max(kX/2, 2kY/3)/omega = %.4f;  C0 = max(kX,kY)/(2 omega) = %.4f;  z_C in Y at some step: %s\n",
            C, C0, any(inY))
    q = [ds[k+2] / ds[k+1]^2 for k in 0:length(ds)-2 if ds[k+2] > 1e-140]
    check("(A) iterates converge to the upper crossing (2.017, 0.400)",
          norm(zs[end] .- zbar) < BigFloat(10)^-100 && agrees_dec(zbar[1], 2.017) && agrees_dec(zbar[2], 0.400); kind = KB)
    check("(A) kappa_X = 1.074, kappa_Y = 0.215 at the limit (3 decimals)",
          agrees_dec(κX, 1.074) && agrees_dec(κY, 0.215); kind = KB)
    check("(A) omega: cos(theta/2) = 0.4116 and the minimum on a circle of radius 1e-30 is within 1e-4 of it",
          agrees_dec(ωwedge, 0.4116; digits = 4) && abs(mω - ωwedge) < BigFloat(10)^-4; kind = KB * ", 7200 directions")
    check("(A) quadratic ratios: q_2 = 0.0945, q_3 = q_4 = q_5 = 0.0942 (4 decimals), |q_5 - q_4| < 1e-6",
          agrees_dec(q[3], 0.0945; digits = 4) && all(agrees_dec(q[k+1], 0.0942; digits = 4) for k in 3:5) &&
          abs(q[6] - q[5]) < 1e-6; kind = KB,
          detail = "q_1..q_5 = " * join([@sprintf("%.6f", Float64(q[k+1])) for k in 1:5], ", "))
    check("(A) z_C^k never lies in Y along the trajectory (improved constant C0 applies)", !any(inY); kind = KB)
    check("(A) observed ratio is below C0", maximum(q[3:end]) < C0; kind = KB,
          detail = @sprintf("C0 = %.4f", Float64(C0)))
    summary["A"] = (ds = Float64.(ds), κX = κX, κY = κY, ω = mω, C = C, C0 = C0)

    Ef = ellipses(Float64)
    hA = compare_methods(Ef)
    for name in ("cCRM", "MAP", "DR")
        ps, dd = hA[name]
        @printf("  %-5s projections to 1e-10: %s   (final dist %.2e)\n", name, string(proj_to_tol(ps, dd, TOL)), dd[end])
    end
    check("(A) cCRM reaches 1e-10 after 12 projections (3 iterations)", proj_to_tol(hA["cCRM"]..., TOL) == 12; kind = KF)
    check("(A) the DR shadow lies in X ∩ Y after 5 projections", proj_to_tol(hA["DR"]..., TOL) == 5 && hA["DR"][2][end] == 0; kind = KF)
    check("(A) MAP needs 54 projections", proj_to_tol(hA["MAP"]..., TOL) == 54; kind = KF)
    write_csv(joinpath(ROOT, "results", "history_ellipses.csv"), hA)
    write_svg(joinpath(ROOT, "figures", "convergence_ellipses.svg"), hA; xmax = 60)

    rng = MersenneTwister(20261201)
    startsA = Vector{Vector{Float64}}()
    while length(startsA) < 1000
        z = [9rand(rng) - 3, 8rand(rng) - 4]
        Ef.dist(z) > 0 && push!(startsA, z)
    end
    outA, failsA = random_runs(Ef, startsA; reps = 5)
    sA = print_stats("(A) random starts in [-3,6] x [-4,4] outside X ∩ Y", outA, failsA, length(startsA))
    summary["A_stats"] = sA

    # ------------------------------------------------------------- (B)
    println("\n", "="^72, "\n(B) Fixed-trace spectral feasibility in S^8\n", "="^72)
    S = spectral(BigFloat)
    zsB, dsB = ccrm_history(S, 7; stop = 1e-140)
    print_ratio_table(dsB)
    Σ = zsB[end]; λ, V = symeig(Σ)
    gap = λ[end] - λ[end-1]
    κXs = 1 / (gap * sqrt(1 - BigFloat(1) / 8)); κYs = 1 / BigFloat(SPEC_R)
    @printf("  limit: top eigenvalues %.6f, %.6f (a = %.2f), ||S - C||_F = %.6f (r = %.2f)\n",
            λ[end], λ[end-1], SPEC_A, norm(Σ .- S.C), SPEC_R)
    @printf("  kappa_X = %.4f, kappa_Y = %.4f\n", κXs, κYs)
    qB = [dsB[k+2] / dsB[k+1]^2 for k in 0:length(dsB)-2 if dsB[k+2] > 1e-140]
    check("(B) starting distance 11.92 (4 significant digits)", agrees(dsB[1], 11.92; sig = 4); kind = KB)
    check("(B) at the limit lambda_max = a is simple (gap 2.4e-7) and the ball constraint is active",
          abs(λ[end] - BigFloat(SPEC_A)) < BigFloat(10)^-90 && agrees(gap, 2.425e-7; sig = 4) &&
          abs(norm(Σ .- S.C) - BigFloat(SPEC_R)) < BigFloat(10)^-90; kind = KB,
          detail = @sprintf("gap lambda_1 - lambda_2 = %.4e", Float64(gap)))
    check("(B) quadratic ratios settle: |q_k - q_{k-1}| < 1e-6 for the last two available k",
          length(qB) >= 4 && abs(qB[end] - qB[end-1]) < 1e-6 && abs(qB[end-1] - qB[end-2]) < 1e-4; kind = KB,
          detail = "q = " * join([@sprintf("%.6f", Float64(x)) for x in qB], ", "))
    summary["B"] = (ds = Float64.(dsB), κX = κXs, κY = κYs, gap = gap)

    Sf = spectral(Float64)
    hB = compare_methods(Sf)
    for name in ("cCRM", "MAP", "DR")
        ps, dd = hB[name]
        @printf("  %-5s projections to 1e-10: %s   (final dist %.2e)\n", name, string(proj_to_tol(ps, dd, TOL)), dd[end])
    end
    write_csv(joinpath(ROOT, "results", "history_spectral.csv"), hB)
    write_svg(joinpath(ROOT, "figures", "convergence_spectral.svg"), hB; xmax = 40)
    rngB = MersenneTwister(20261202)
    startsB = [proj_trace((G = randn(rngB, 8, 8); G .+ G')) for _ in 1:100]
    outB, failsB = random_runs(Sf, startsB; reps = 3)
    sB = print_stats("(B) random starts P_L(G + G'), G with N(0,1) entries", outB, failsB, length(startsB))
    summary["B_stats"] = sB

    # ------------------------------------------------------------- (C)
    println("\n", "="^72, "\n(C) SDP feasibility: PSD cone of S^6 and {<A_i,S> = <A_i,I>, i = 1..4}\n", "="^72)
    D = sdp(BigFloat)
    zsC, dsC = ccrm_history(D, 7; stop = 1e-140)
    print_ratio_table(dsC)
    ΣC = zsC[end]; λC, _ = symeig(ΣC)
    @printf("  limit eigenvalues: %s\n", join([@sprintf("%.4f", Float64(x)) for x in λC], ", "))
    κXc = 1 / λC[2]
    @printf("  kappa_X = 1/lambda_2 = %.4f\n", κXc)
    qC = [dsC[k+2] / dsC[k+1]^2 for k in 0:length(dsC)-2 if dsC[k+2] > 1e-140]
    check("(C) the limit has rank n - 1 = 5 (smallest eigenvalue 0, second one positive)",
          abs(λC[1]) < BigFloat(10)^-90 && λC[2] > BigFloat(0.01); kind = KB,
          detail = @sprintf("lambda_2 = %.4f", Float64(λC[2])))
    check("(C) iterates z^k, k >= 1, lie in the affine subspace Y (Lemma 4.1)",
          all(norm(z .- D.PY(z)) < BigFloat(10)^-140 for z in zsC[2:end]); kind = KB)
    check("(C) quadratic ratios settle: |q_k - q_{k-1}| < 1e-6 for the last two available k",
          length(qC) >= 4 && abs(qC[end] - qC[end-1]) < 1e-6; kind = KB,
          detail = "q = " * join([@sprintf("%.6f", Float64(x)) for x in qC], ", "))
    summary["C"] = (ds = Float64.(dsC), κX = κXc, λ = λC)

    Df = sdp(Float64)
    hC = compare_methods(Df)
    for name in ("cCRM", "MAP", "DR")
        ps, dd = hC[name]
        @printf("  %-5s projections to 1e-10: %s   (final dist %.2e)\n", name, string(proj_to_tol(ps, dd, TOL)), dd[end])
    end
    write_csv(joinpath(ROOT, "results", "history_sdp.csv"), hC)
    write_svg(joinpath(ROOT, "figures", "convergence_sdp.svg"), hC; xmax = 60)
    rngC = MersenneTwister(20261203)
    startsC = [(G = randn(rngC, 6, 6); G .+ G') for _ in 1:100]
    outC, failsC = random_runs(Df, startsC; reps = 3)
    sC = print_stats("(C) random starts G + G', G with N(0,1) entries", outC, failsC, length(startsC))
    summary["C_stats"] = sC

    # ------------------------------------------------------- summary CSV
    open(joinpath(ROOT, "results", "cost_summary.csv"), "w") do io
        println(io, "problem,method,proj_per_iter,median_proj,p90_proj,max_proj,fails,median_time_us")
        for (prob, key) in (("ellipses", "A_stats"), ("spectral", "B_stats"), ("sdp", "C_stats"))
            for name in ("cCRM", "MAP", "DR")
                haskey(summary[key], name) || continue
                s = summary[key][name]
                @printf(io, "%s,%s,%d,%.1f,%.1f,%d,%d,%.1f\n", prob, name, name == "cCRM" ? 4 : 2,
                        s[1], s[2], Int(s[3]), Int(s[4]), s[5])
            end
        end
    end
    println("\nwrote results/*.csv and figures/convergence_{ellipses,spectral,sdp}.svg")
    summary_and_exit()
end

main()
