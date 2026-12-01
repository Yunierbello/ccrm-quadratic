# ccrm.jl
#
# Shared building blocks for the cCRM experiments: circumcenter, the cCRM / MAP /
# DR operators, Dykstra's algorithm, and a small PASS/FAIL bookkeeping layer.
# Standard library only.  Works for any real type (Float64, BigFloat) and for
# vectors or matrices (inner product = dot, norm = Euclidean/Frobenius).

using LinearAlgebra
using Printf

# ------------------------------------------------------------- circumcenter
"""
    circumcenter(a, b, c)

Point of aff{a,b,c} equidistant from a, b, c.  Coincident points are handled
explicitly (b == a gives the midpoint of a and c, and so on).  The collinearity
test is scale invariant: it compares det2 = |u|^2|v|^2 - <u,v>^2 with |u|^2|v|^2,
that is, sin^2 of the angle between u = b - a and v = c - a.

(Version 1.0 compared det2 with |u|^2|v|^2 + eps().  Near the solution both
|u| and |v| are tiny, the absolute eps() swamps the product, and the routine
fell back to the centroid; that capped the attainable accuracy near 1e-11.)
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
        error("circumcenter: three distinct collinear points")
    end
    α = vv * (uu - uv) / (2 * det2)
    β = uu * (vv - uv) / (2 * det2)
    return a .+ α .* u .+ β .* v
end

# ------------------------------------------------------- cCRM / MAP / DR
"""
    operators(PX, PY) -> (Tccrm, Tmap, Tdr, centralized)

cCRM:  T(z) = circ{z_C, R_X(z_C), R_Y(z_C)},  z_C = (P_Y P_X z + P_X P_Y P_X z)/2.
MAP:   z -> P_Y P_X z.
DR:    z -> z + P_Y(R_X z) - P_X z   (the governing sequence is the one reported).
"""
function operators(PX, PY)
    RX(z) = 2 .* PX(z) .- z
    RY(z) = 2 .* PY(z) .- z
    centralized(z) = (w = PY(PX(z)); (w .+ PX(w)) ./ 2)
    Tccrm(z) = (zc = centralized(z); circumcenter(zc, RX(zc), RY(zc)))
    Tmap(z) = PY(PX(z))
    Tdr(z) = z .+ PY(RX(z)) .- PX(z)
    return Tccrm, Tmap, Tdr, centralized
end

# ------------------------------------------------------------------ Dykstra
"Projection of z onto A ∩ B by Dykstra's algorithm (PA, PB are the projectors)."
function dykstra(z, PA, PB; itmax = 4000, tol = 1e-15)
    x = copy(z); p = zero(z); q = zero(z)
    for _ in 1:itmax
        y  = PA(x .+ p); p = x .+ p .- y
        xn = PB(y .+ q); q = y .+ q .- xn
        done = norm(xn .- x) <= tol * (1 + norm(xn))
        x = xn
        done && break
    end
    return x
end

dist_to_inter(z, PX, PY; kw...) = norm(z .- dykstra(z, PX, PY; kw...))

"Distance history dist(z^k, X∩Y), k = 0, 1, ..., stopping once it drops to `tol`."
function run_iter(T, z0, dist; steps = 30, tol = 1e-14)
    z = copy(z0); ds = [dist(z)]
    for _ in 1:steps
        ds[end] <= tol && break
        z = T(z); push!(ds, dist(z))
    end
    return ds
end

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

function summary_and_exit()
    npass = count(last, LEDGER); nfail = length(LEDGER) - npass
    println("-"^72)
    @printf("%d checks: %d PASS, %d FAIL\n", length(LEDGER), npass, nfail)
    for (label, ok) in LEDGER
        ok || println("  FAILED: ", label)
    end
    nfail == 0 || exit(1)
end
