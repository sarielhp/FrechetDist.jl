#! julia

# Approximations of the Fréchet distance of two curve files (frechet_c_approx with
# ratios 4, 1.1 and 1.01), with the curves, their simplifications and the morphing
# drawn (output/approx_A_*, approx_B_*, approx_C_*).
#
# Usage: julia --project=examples examples/demos/approx.jl A.txt B.txt

push!(LOAD_PATH, pwd()*"/src/")

# Files this script writes go to output/ at the root of the repository.
const OUTPUT = mkpath(joinpath(dirname(dirname(@__DIR__)), "output"))

using FrechetDist
using BasicCompGeometry
import BasicCompGeometry: cardin
import FrechetDist: read_file
using Profile
using InteractiveUtils
using Plots, Printf;

include("../common/graphics.jl")

######################################################################

function frechet_comp(
    P::PntSeq{D,T},
    Q::PntSeq{D,T},
    approx::Float64,
    prefix,
)::Int64 where {D,T}
    println("|P|:", cardin(P), "  |Q| :", cardin(Q))

    m_a = frechet_c_approx(P, Q, approx)
    println("F dist in range: ", m_a.lower_bound, " ... ", m_a.leash)
    println("Ratio: ", m_a.ratio)

    PS, QS = simplify_morphing_sensitive(m_a, 1.0)

    println(length(PS), " = ", length(P))
    output_polygons_to_file([P, PS], prefix*"curves_P.pdf", true)
    output_polygons_to_file([Q, QS], prefix*"curves_Q.pdf", true)
    output_polygons_to_file([P, Q, PS, QS], prefix*"together.pdf", true)

    output_polygons_to_file([P, Q], prefix*"original.png", false)
    output_polygons_to_file([P, PS], prefix*"curves_P.png", false)
    output_polygons_to_file([Q, QS], prefix*"curves_Q.png", false)
    output_polygons_to_file([P, Q, PS, QS], prefix*"together.png", false)

    n = 100
    X_A, Y_A = morphing_profile(m_a, n)

    str = @sprintf("%0.2f", m_a.ratio)
    plt = plot(
        X_A,
        [Y_A],
        dpi = 800,
        lw = 4,
        labels = "Profile",
        title = str * " Approximation",
    )
    #println( Y_A );
    println(maximum(Y_A))
    hline!(plt, [m_a.lower_bound], linestyle = :dash, labels = "Lower bound")
    savefig(plt, prefix * "P_profile.png")

    return 0
end


function test_files(fl_a, fl_b)
    println("---------------------------------------------")
    println(fl_a)
    println(fl_b)
    println("---------------------------------------------")
    P = read_file(fl_a)
    Q = read_file(fl_b)

    frechet_comp(P, Q, 4.0, joinpath(OUTPUT, "approx_A_"))
    frechet_comp(P, Q, 1.1, joinpath(OUTPUT, "approx_B_"))
    frechet_comp(P, Q, 1.01, joinpath(OUTPUT, "approx_C_"))

    println("Done...")
end



num_args = length(ARGS);


if num_args == 2
    test_files(ARGS[1], ARGS[2])
    exit(0)
end

println("compare_two_curves.jl [file1] [file2]");
