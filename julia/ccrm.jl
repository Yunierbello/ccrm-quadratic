# ccrm.jl
#
# Shared building blocks: circumcenter, the cCRM / MAP / DR iterations with a
# projection counter, Dykstra's algorithm for dist(z, X ∩ Y), and a small
# PASS/FAIL ledger.  Standard library only.  Works for any real type (Float64,
# BigFloat) and for vectors or matrices (inner product = dot, Frobenius norm).

using LinearAlgebra
using Printf

# ------------------------------------------------------------- circumcenter
"""
    circumcenter(a, b, c)

Point of aff{a,b,c} equidistant from a, b, c.  Coincident points are handled
explicitly (b == a gives the midpoint of a and c, and so on).  The collinearity
test is scale invariant: det2 = |u|^2|v|^2 - <u,v>^2 is compared with
|u|^2|v|^2, that is, sin^2 of the angle between u = b - a and v = c - a.
"""
function circumcenter(a, b, c)
    u = b .- a
    v = c .- a
    uu = dot(u, u); vv = dot(v, v); uv = dot(u, v)
    iszero(uu) && return a .+ v ./ 2
    iszero(vv) && return a .+ u ./ 2
    det2 = uu * vv - uv^2
    if det2 <= eps(typeof(det2)) * uu * vv
        w = u .- v
        dot(w, w) <= eps(typeof(det2)) * uu && return a .+ u ./ 2   # b == c
        # three numerically coincident points (iteration at the accuracy floor)
        tiny = (1000 * eps(typeof(det2)) * (1 + norm(a)))^2
        max(uu, vv) <= tiny && return copy(a)
        error("circumcenter: three distinct collinear points")
    end
    α = vv * (uu - uv) / (2 * det2)
    β = uu * (vv - uv) / (2 * det2)
    return a .+ α .* u .+ β .* v
end

# ------------------------------------------------- iterations with a counter
"""
    Counter()

Counts calls to the projectors.  `counted(P, cnt)` wraps a projector so that
every evaluation increments `cnt.n`.
"""
mutable struct Counter
    n::Int
end
Counter() = Counter(0)
counted(P, cnt::Counter) = z -> (cnt.n += 1; P(z))

"""
    ccrm_step(z, PX, PY)

One cCRM step with four projections:
    x = P_X z,  w = P_Y x,  p = P_X w,  z_C = (w + p)/2,  q = P_Y z_C,
    T z = circ{z_C, 2p - z_C, 2q - z_C}.
P_X(z_C) = p because z_C lies on the segment [w, P_X w] (Lemma 2.1 of the
paper), so the reflection R_X(z_C) = 2p - z_C needs no fifth projection.
"""
function ccrm_step(z, PX, PY)
    x = PX(z)
    w = PY(x)
    p = PX(w)
    zc = (w .+ p) ./ 2
    q = PY(zc)
    return circumcenter(zc, 2 .* p .- zc, 2 .* q .- zc)
end

"Reference cCRM step with five projections (recomputes P_X(z_C)); used only in checks."
function ccrm_step5(z, PX, PY)
    w = PY(PX(z))
    zc = (w .+ PX(w)) ./ 2
    return circumcenter(zc, 2 .* PX(zc) .- zc, 2 .* PY(zc) .- zc)
end

"MAP step z -> P_Y P_X z (two projections)."
map_step(z, PX, PY) = PY(PX(z))

"DR step on the governing sequence (two projections); returns (z_next, P_X z)."
function dr_step(z, PX, PY)
    x = PX(z)
    return z .+ PY(2 .* x .- z) .- x, x
end

"""
    run_method(method, z0, PX, PY, dist; maxproj, tol)

Runs `method` ∈ (:ccrm, :map, :dr) from z0.  Returns the vectors
(projections used so far, distance of the reported point to X ∩ Y).  The
reported point is z^k for cCRM, P_Y P_X-iterate for MAP and the shadow P_X z^k
for DR.  Stops when the distance is <= tol or the projection budget is spent.
"""
function run_method(method, z0, PX, PY, dist; maxproj = 2000, tol = 1e-10)
    cnt = Counter()
    PXc = counted(PX, cnt); PYc = counted(PY, cnt)
    projs = Int[]; ds = typeof(norm(z0))[]
    z = copy(z0)
    if method === :dr
        # report the shadow P_X z^k; computing it is part of the DR step
        while true
            znext, x = dr_step(z, PXc, PYc)
            push!(projs, cnt.n); push!(ds, dist(x))
            (ds[end] <= tol || cnt.n >= maxproj) && break
            z = znext
        end
        # the first shadow is available after one projection; record that cost
        projs .-= 1
        return projs, ds
    end
    push!(projs, 0); push!(ds, dist(z))
    while ds[end] > tol && cnt.n < maxproj
        z = method === :ccrm ? ccrm_step(z, PXc, PYc) : map_step(z, PXc, PYc)
        push!(projs, cnt.n); push!(ds, dist(z))
    end
    return projs, ds
end

# ------------------------------------------------------------------ Dykstra
"""
    dykstra(z, PA, PB; itmax, reltol)

Projection of z onto A ∩ B by Dykstra's algorithm.  Stops when the step is
below reltol times the current distance to z (the iteration converges
linearly near the solutions used here, so this gives a relative accuracy of
the order of reltol).
"""
function dykstra(z, PA, PB; itmax = 20_000, reltol = 1e-13, abstol = 0)
    x = copy(z); p = zero(z); q = zero(z)
    for _ in 1:itmax
        y  = PA(x .+ p); p = x .+ p .- y
        xn = PB(y .+ q); q = y .+ q .- xn
        step = norm(xn .- x)
        x = xn
        step <= max(reltol * norm(z .- x), abstol) && break
    end
    return x
end

dist_dykstra(z, PX, PY; kw...) = norm(z .- dykstra(z, PX, PY; kw...))

# --------------------------------------------------------- PASS/FAIL ledger
const LEDGER = Tuple{String,Bool}[]

"Record and print one check.  `kind` states how the claim was tested."
function check(label::AbstractString, ok::Bool; kind = "numeric", detail = "")
    push!(LEDGER, (String(label), ok))
    @printf("  [%s] %s\n         (%s)%s\n", ok ? "PASS" : "FAIL", label, kind,
            isempty(detail) ? "" : "  " * detail)
    return ok
end

"Does x agree with a value printed in the paper to `sig` significant digits?"
agrees(x, printed; sig = 3) =
    isapprox(round(Float64(x); sigdigits = sig), printed; rtol = 1e-9)

"Does x agree with a value printed in the paper to `digits` decimals?"
agrees_dec(x, printed; digits = 3) =
    isapprox(round(Float64(x); digits = digits), printed; atol = 1e-9)

"Order of magnitude of a (Big)Float as text."
mag(x) = iszero(x) ? "0" : @sprintf("1e%d", floor(Int, log10(abs(x))))

function summary_and_exit()
    npass = count(last, LEDGER); nfail = length(LEDGER) - npass
    println("-"^72)
    @printf("%d checks: %d PASS, %d FAIL\n", length(LEDGER), npass, nfail)
    for (label, ok) in LEDGER
        ok || println("  FAILED: ", label)
    end
    nfail == 0 || exit(1)
end

# kept for the exploratory scripts
function operators(PX, PY)
    Tccrm(z) = ccrm_step(z, PX, PY)
    Tmap(z) = map_step(z, PX, PY)
    Tdr(z) = first(dr_step(z, PX, PY))
    centralized(z) = (w = PY(PX(z)); (w .+ PX(w)) ./ 2)
    return Tccrm, Tmap, Tdr, centralized
end
