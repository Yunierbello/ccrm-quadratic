# Problem C (Section 6): second smallest eigenvalue of the cCRM limit from the
# 100 random starting points of Table 6, and the choice of the starting matrix z^0
# stored in data/sdp_instance.txt.
#
#   julia julia/problem_c_limits.jl
#
# Each run performs 40 cCRM iterations in double precision; the distance to X ∩ Y
# is then below 1e-12 for every start, so the eigenvalues below are accurate to
# far more digits than printed.
include(joinpath(@__DIR__, "ccrm.jl"))
include(joinpath(@__DIR__, "problems.jl"))
using Random, Statistics, Printf, LinearAlgebra

const ROOT = normpath(joinpath(@__DIR__, ".."))

function read_blocks(path, n, nb)
    rows = [parse.(Float64, split(l)) for l in eachline(path) if !isempty(strip(l)) && !startswith(l, "#")]
    M = permutedims(reduce(hcat, rows))
    return [M[(i-1)*n+1:i*n, :] for i in 1:nb]
end

blocks = read_blocks(joinpath(ROOT, "data", "sdp_instance.txt"), 6, 5)
As = blocks[1:4]
Y = AffineSym(As, [dot(A, Matrix(1.0I, 6, 6)) for A in As])
PX(S) = proj_psd(S)
PY(S) = proj_affine(S, Y)

function limit_lambda2(z0)
    z = copy(z0)
    for _ in 1:40
        z = ccrm_step(z, PX, PY)
    end
    λ = eigvals(Symmetric(z))
    return λ[1], λ[2]
end

rng = MersenneTwister(20261203)                     # same seed as run_experiments.jl
starts = [(G = randn(rng, 6, 6); G .+ G') for _ in 1:100]
l2 = [limit_lambda2(z)[2] for z in starts]
@printf("lambda_2 of the limit over %d random starts: min %.3g, median %.3g, max %.3g\n",
        length(l2), minimum(l2), median(l2), maximum(l2))
@printf("starts with lambda_2 < 1e-3: %d\n", count(<(1e-3), l2))

# z^0: the start, rounded to three decimals, whose limit has lambda_2 closest to the
# median over the rounded starts
l2r = [limit_lambda2(round.(z, digits = 3))[2] for z in starts]
i = argmin(abs.(l2r .- median(l2r)))
@printf("chosen start: no. %d, lambda_2 of its limit = %.4f (median over rounded starts %.4f)\n",
        i, l2r[i], median(l2r))
Z0 = blocks[5]
ok = Z0 == round.(starts[i], digits = 3)
println(ok ? "[PASS] data/sdp_instance.txt contains this start as z^0" :
             "[FAIL] data/sdp_instance.txt does not contain this start as z^0")
λ1, λ2 = limit_lambda2(Z0)
@printf("limit from z^0: lambda_1 = %.2e, lambda_2 = %.4f, kappa_X = 1/lambda_2 = %.4f\n", λ1, λ2, 1 / λ2)
ok || exit(1)
