# run_experiments.jl
#
# Numerical experiments of Section 5 ("Numerical experiments") of
#   Y. Bello-Cruz, "Q-quadratic convergence of the centralized
#   circumcentered-reflection method under a relative interior condition".
#
# Runs cCRM, MAP, and DR on
#   (A) two ellipses in R^2 (the equality-constrained ellipsoidal problem,
#       reduced to its affine hull), and
#   (B) fixed-trace spectral feasibility in S^8,
# prints the distance histories, compares them with the numbers quoted in the
# paper (PASS/FAIL), and writes
#   ../results/history_<problem>.csv      distance histories of the three methods
#   ../figures/convergence_<problem>.svg  the convergence plots.
#
# Float64 throughout.  dist(z, X∩Y) is evaluated by projecting z onto X∩Y with
# Dykstra's algorithm, so reported distances below about 1e-14 are at the
# accuracy floor of that evaluation and their ratios carry no information.
#
# Standard library only.  Run:  julia run_experiments.jl

include(joinpath(@__DIR__, "ccrm.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const KIND = "numeric, Float64"

# ---------------------------------------------------------------- projections
"Projection onto {z : |M (z - center)| <= radius}; Newton on the secular equation."
function proj_ellipsoid(z, M, center, radius; tol = 1e-15, itmax = 200)
    norm(M * (z .- center)) <= radius && return copy(z)
    F = eigen(Symmetric(Matrix(M' * M)))
    w = F.values; V = F.vectors
    t = V' * (z .- center)
    λ = 0.0
    for _ in 1:itmax
        den = 1 .+ λ .* w
        f  = sum(w .* t .^ 2 ./ den .^ 2) - radius^2
        df = sum(-2 .* w .^ 2 .* t .^ 2 ./ den .^ 3)
        λn = λ - f / df
        λn < 0 && (λn = λ / 2)
        done = abs(λn - λ) <= tol * (1 + abs(λ))
        λ = λn
        done && break
    end
    return center .+ V * (t ./ (1 .+ λ .* w))
end

function proj_lambda_max(S, a)
    F = eigen(Symmetric((S .+ S') ./ 2))
    return F.vectors * Diagonal(min.(F.values, a)) * F.vectors'
end

proj_ball(S, C, r) = (d = S .- C; n = norm(d); n <= r ? copy(S) : C .+ (r / n) .* d)

# ------------------------------------------------------------------ Problem A
function ellipsoid_problem()
    aX = [2.2, 1.0]; cX = [0.0, 0.0]
    aY = [1.0, 2.2]; cY = [3.0, 0.0]
    MX = Diagonal(1 ./ aX); MY = Diagonal(1 ./ aY)
    PX(z) = proj_ellipsoid(z, MX, cX, 1.0)
    PY(z) = proj_ellipsoid(z, MY, cY, 1.0)
    return PX, PY, [1.5, 3.0], (aX, cX, aY, cY)
end

"Curvature of the ellipse ((x - c1)/a1)^2 + ((y - c2)/a2)^2 = 1 at the boundary point z."
function ellipse_curvature(z, a, c)
    x = z[1] - c[1]; y = z[2] - c[2]
    return 1 / (a[1]^2 * a[2]^2 * (x^2 / a[1]^4 + y^2 / a[2]^4)^1.5)
end

"Upper crossing of the two boundary ellipses, by Newton's method from `z`."
function boundary_crossing(z, aX, cX, aY, cY)
    g(z) = [((z[1] - cX[1]) / aX[1])^2 + ((z[2] - cX[2]) / aX[2])^2 - 1,
            ((z[1] - cY[1]) / aY[1])^2 + ((z[2] - cY[2]) / aY[2])^2 - 1]
    J(z) = [2(z[1]-cX[1])/aX[1]^2  2(z[2]-cX[2])/aX[2]^2;
            2(z[1]-cY[1])/aY[1]^2  2(z[2]-cY[2])/aY[2]^2]
    for _ in 1:50
        z = z .- J(z) \ g(z)
    end
    return z
end

# ------------------------------------------------------------------ Problem B
"Read the two 8x8 blocks (ball center, starting point) of data/spectral_instance.txt."
function read_spectral_instance(path, n = 8)
    rows = [parse.(Float64, split(l)) for l in eachline(path)
            if !isempty(strip(l)) && !startswith(l, "#")]
    length(rows) == 2n || error("expected $(2n) data rows in $path")
    M = permutedims(reduce(hcat, rows))
    return M[1:n, :], M[n+1:2n, :]
end

function spectral_problem()
    n = 8; a = 0.35; r = 0.4
    Shat, Z0 = read_spectral_instance(joinpath(ROOT, "data", "spectral_instance.txt"), n)
    Id = Matrix{Float64}(I, n, n)
    proj_trace(S) = S .- ((tr(S) - 1) / n) .* Id
    inner(S, pA) = dykstra(S, pA, proj_trace; itmax = 3000, tol = 1e-15)
    PX(S) = inner(S, M -> proj_lambda_max(M, a))
    PY(S) = inner(S, M -> proj_ball(M, Shat, r))
    return PX, PY, Z0
end

# --------------------------------------------------------------------- output
function print_history(name, ds; quad = false)
    println(name)
    @printf("  %3s %13s %13s%s\n", "k", "dist", "linear ratio", quad ? "    quad ratio" : "")
    for k in 1:length(ds)
        lin = k < length(ds) && ds[k] > 0 ? @sprintf("%13.4e", ds[k+1] / ds[k]) : @sprintf("%13s", "---")
        # the quadratic ratio is meaningful only while dist^2 is above the 1e-14 floor
        qd = !quad ? "" : (k < length(ds) && ds[k] > 1e-7 ?
                           @sprintf("%14.4f", ds[k+1] / ds[k]^2) : @sprintf("%14s", "---"))
        @printf("  %3d %13.4e %s%s\n", k - 1, ds[k], lin, qd)
    end
end

function write_csv(path, hist)
    names = first.(hist); K = maximum(length.(last.(hist)))
    open(path, "w") do io
        println(io, "k,", join(names, ","))
        for k in 1:K
            vals = [k <= length(d) ? @sprintf("%.6e", d[k]) : "" for (_, d) in hist]
            println(io, k - 1, ",", join(vals, ","))
        end
    end
end

"First index k with dist(z^k) <= level, or `nothing`."
first_below(ds, level) = (i = findfirst(<=(level), ds); i === nothing ? nothing : i - 1)

# Minimal SVG writer for a semilog-y convergence plot (no plotting package).
# Colors validated for color-vision deficiency; each series also has its own
# marker and dash pattern, so the plot survives grayscale printing.
const STYLES = (("#2a78d6", "", :circle), ("#eb6834", "7,4", :square), ("#1baa7c", "2,4", :triangle))
const FLOOR = 1e-16      # values below this are drawn at the floor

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

function write_svg(path, hist; W = 640, H = 460)
    L, Rm, Tm, B = 78, 20, 44, 56                   # margins
    pw = W - L - Rm; ph = H - Tm - B
    K = maximum(length.(last.(hist))) - 1
    vals = [max(v, FLOOR) for (_, d) in hist for v in d]
    ylo = floor(Int, log10(minimum(vals))) - 1; yhi = ceil(Int, log10(maximum(vals)))
    X(k) = L + pw * k / K
    Ylog(e) = Tm + ph * (yhi - e) / (yhi - ylo)          # e = log10 of the value
    Y(v) = Ylog(log10(max(v, FLOOR)))
    ink = "#222"; soft = "#666"; grid = "#e3e3e3"
    open(path, "w") do io
        @printf(io, "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d' width='%d' height='%d' font-family='Helvetica, Arial, sans-serif' font-size='13'>\n", W, H, W, H)
        @printf(io, "<rect width='%d' height='%d' fill='#fff'/>\n", W, H)
        ystep = (yhi - ylo) > 12 ? 3 : 2
        for e in yhi:-ystep:ylo
            y = Ylog(e)
            @printf(io, "<line x1='%d' y1='%.2f' x2='%d' y2='%.2f' stroke='%s'/>\n", L, y, L + pw, y, grid)
            @printf(io, "<text x='%d' y='%.2f' text-anchor='end' fill='%s'>10</text>\n", L - 26, y + 5, soft)
            @printf(io, "<text x='%d' y='%.2f' font-size='10' fill='%s'>%s</text>\n", L - 25, y - 2, soft, replace(string(e), "-" => "−"))
        end
        xstep = K <= 10 ? 1 : (K <= 20 ? 2 : 5)
        for k in 0:xstep:K
            @printf(io, "<line x1='%.2f' y1='%d' x2='%.2f' y2='%d' stroke='%s'/>\n", X(k), Tm, X(k), Tm + ph, grid)
            @printf(io, "<text x='%.2f' y='%d' text-anchor='middle' fill='%s'>%d</text>\n", X(k), Tm + ph + 18, soft, k)
        end
        @printf(io, "<rect x='%d' y='%d' width='%d' height='%d' fill='none' stroke='%s'/>\n", L, Tm, pw, ph, soft)
        @printf(io, "<text x='%.1f' y='%d' text-anchor='middle' fill='%s'>iteration k</text>\n", L + pw / 2, H - 14, ink)
        @printf(io, "<text transform='translate(20 %.1f) rotate(-90)' text-anchor='middle' fill='%s'>distance to the intersection of X and Y</text>\n", Tm + ph / 2, ink)
        for (i, (name, d)) in enumerate(hist)
            color, dash, mk = STYLES[i]
            pts = join([@sprintf("%.2f,%.2f", X(k - 1), Y(d[k])) for k in 1:length(d)], " ")
            @printf(io, "<polyline points='%s' fill='none' stroke='%s' stroke-width='2' stroke-linejoin='round'%s/>\n",
                    pts, color, isempty(dash) ? "" : " stroke-dasharray='$dash'")
            for k in 1:length(d)
                marker(io, mk, X(k - 1), Y(d[k]), color)
            end
            lx = L + 8 + (i - 1) * 110; ly = Tm - 18       # legend row above the plot
            @printf(io, "<line x1='%d' y1='%d' x2='%d' y2='%d' stroke='%s' stroke-width='2'%s/>\n",
                    lx, ly, lx + 34, ly, color, isempty(dash) ? "" : " stroke-dasharray='$dash'")
            marker(io, mk, lx + 17, ly, color)
            @printf(io, "<text x='%d' y='%d' fill='%s'>%s</text>\n", lx + 42, ly + 4, ink, name)
        end
        println(io, "</svg>")
    end
end

function run_all(PX, PY, z0; steps)
    Tc, Tm, Td, _ = operators(PX, PY)
    dist(z) = dist_to_inter(z, PX, PY)
    return [("cCRM", run_iter(Tc, z0, dist; steps = steps)),
            ("MAP",  run_iter(Tm, z0, dist; steps = steps)),
            ("DR",   run_iter(Td, z0, dist; steps = steps))], Tc
end

# ----------------------------------------------------------------------- main
function main()
    mkpath(joinpath(ROOT, "results")); mkpath(joinpath(ROOT, "figures"))

    println("="^72, "\n(A) Two ellipses in R^2, z0 = (1.5, 3.0)\n", "="^72)
    PX, PY, z0, (aX, cX, aY, cY) = ellipsoid_problem()
    histA, Tc = run_all(PX, PY, z0; steps = 25)
    for (name, d) in histA
        print_history(name, d; quad = name == "cCRM")
    end
    c, m, dr = last.(histA)
    z = copy(z0)
    for _ in 1:6
        z = Tc(z)
    end
    zbar = boundary_crossing(z, aX, cX, aY, cY)
    κX = ellipse_curvature(zbar, aX, cX); κY = ellipse_curvature(zbar, aY, cY)
    @printf("  limit zbar = (%.6f, %.6f), |z^6 - zbar| = %.1e, kappa_X = %.6f, kappa_Y = %.6f\n",
            zbar[1], zbar[2], norm(z .- zbar), κX, κY)
    check("(A) limit is the upper boundary crossing, (2.017, 0.400) to 3 decimals",
          norm(z .- zbar) < 1e-12 && agrees_dec(zbar[1], 2.017) && agrees_dec(zbar[2], 0.400); kind = KIND)
    check("(A) curvatures at the limit: kappa_X = 1.074, kappa_Y = 0.215 to 3 decimals",
          agrees_dec(κX, 1.074) && agrees_dec(κY, 0.215); kind = KIND)
    check("(A) Table: dist(z^k, X∩Y) = 2.65, 1.74e-2, 3.01e-5, 8.59e-11 for k = 0..3 (3 sig. digits)",
          all(agrees(c[k], v) for (k, v) in enumerate((2.65, 1.74e-2, 3.01e-5, 8.59e-11))); kind = KIND)
    check("(A) Table: linear ratios 6.55e-3, 1.74e-3, 2.85e-6 for k = 0..2 (3 sig. digits)",
          all(agrees(c[k+1] / c[k], v) for (k, v) in enumerate((6.55e-3, 1.74e-3, 2.85e-6))); kind = KIND)
    check("(A) Table: quadratic ratios 0.0025, 0.1000, 0.0945 for k = 0..2 (4 decimals)",
          all(agrees_dec(c[k+1] / c[k]^2, v; digits = 4) for (k, v) in enumerate((0.0025, 0.1000, 0.0945))); kind = KIND)
    check("(A) quadratic ratio 0.0945 is below (1/2) max(kappa_X, kappa_Y) = 0.537 (uses omega <= 1)",
          c[3] / c[2]^2 < max(κX, κY) / 2 && agrees_dec(max(κX, κY) / 2, 0.537); kind = KIND)
    check("(A) cCRM is below 1e-10 after three steps",
          first_below(c, 1e-10) == 3; kind = KIND)
    check("(A) MAP is still above 1e-10 after 25 steps",
          length(m) == 26 && m[end] > 1e-10; kind = KIND, detail = @sprintf("dist(z^25) = %.2e", m[end]))
    @printf("  DR first reaches 1e-10 at k = %s (last value %.1e)\n", first_below(dr, 1e-10), dr[end])
    write_csv(joinpath(ROOT, "results", "history_ellipsoid.csv"), histA)
    write_svg(joinpath(ROOT, "figures", "convergence_ellipsoid.svg"), histA)

    println("\n", "="^72, "\n(B) Fixed-trace spectral feasibility in S^8\n", "="^72)
    PX, PY, Z0 = spectral_problem()
    histB, _ = run_all(PX, PY, Z0; steps = 40)
    for (name, d) in histB
        print_history(name, d; quad = name == "cCRM")
    end
    c, m, dr = last.(histB)
    check("(B) starting distance is 11.9 (3 sig. digits)", agrees(c[1], 11.9); kind = KIND,
          detail = @sprintf("dist(z^0) = %.4f", c[1]))
    check("(B) quadratic ratio rounds to 0.17 at k = 1",
          agrees_dec(c[3] / c[2]^2, 0.17; digits = 2); kind = KIND,
          detail = @sprintf("ratio = %.4f", c[3] / c[2]^2))
    check("(B) cCRM is below 1e-13 after three steps", c[4] < 1e-13; kind = KIND,
          detail = @sprintf("dist(z^3) = %.2e", c[4]))
    check("(B) MAP first drops below 1e-10 at k = 9", first_below(m, 1e-10) == 9; kind = KIND)
    kdr = first_below(dr, 1e-10)
    check("(B) DR needs more steps than MAP to reach 1e-10", kdr === nothing || kdr > 9; kind = KIND,
          detail = "DR reaches 1e-10 at k = $kdr")
    write_csv(joinpath(ROOT, "results", "history_spectral.csv"), histB)
    write_svg(joinpath(ROOT, "figures", "convergence_spectral.svg"), histB)

    println("\nwrote results/history_{ellipsoid,spectral}.csv and figures/convergence_{ellipsoid,spectral}.svg")
    summary_and_exit()
end

main()
