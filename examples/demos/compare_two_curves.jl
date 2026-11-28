#! julia

# Two curve files under the continuous Fréchet distance (frechet_c_compute, and by
# refinement), the VE-retractable distance (frechet_ve_r_compute, and its range) and
# FEVER_compute, with their times.
#
# Usage: julia --project=examples examples/demos/compare_two_curves.jl A.txt B.txt

push!(LOAD_PATH, pwd()*"/src/")

using FrechetDist
using BasicCompGeometry
import FrechetDist: read_file
import BasicCompGeometry: cardin
using Profile
using InteractiveUtils

######################################################################

function frechet_comp(P::PntSeq{D,T}, Q::PntSeq{D,T})::Int64 where {D,T}
    ratio::Float64 = 5.0

    #println( P );
    #println( Q );
    println("|P|:", cardin(P), "  |Q| :", cardin(Q))

    l_min_a, l_max_a = FEVER_compute_range(deepcopy(P), deepcopy(Q), 10000000.0)
    println("FEVER A: ", l_min_a, "...", l_max_a)
    println("frechet_compute_range...")
    @time l_min_r, l_max_r = frechet_ve_r_compute_range(P, Q, 100000000.0)
    println("f_e_r  : ", l_min_r, "...", l_max_r)

    #=
    m = frechet_mono_via_refinement( P, Q, 1.00001 )[1];
    m_d = frechet_c_compute( P, Q );
    =#
    @time m_d_x = frechet_c_compute(P, Q)
    println("\n" * "Frechet c compute: ")
    @time m_d_x = frechet_c_compute(P, Q)
    println("frechet_c_compute: ", m_d_x.leash)
    l_min_d, l_max_d = FEVER_compute_range(deepcopy(P), deepcopy(Q), 10000000.0)
    println("FEVER d: ", l_min_d, "...", l_max_d)

    #println( l_min_a, "...", l_min_b );
    m = frechet_mono_via_refinement(P, Q, 1.00001)[1]
    m_d = frechet_c_compute(P, Q)
    m_d_b = frechet_c_compute(P, Q)

    @time m = frechet_mono_via_refinement(P, Q, 1.00001)[1]
    @time m_d = frechet_c_compute(P, Q)
    @time m_d = frechet_c_compute(P, Q)

    println("frechet_compute...")

    m_reg = frechet_ve_r_compute(P, Q)
    m_reg_2 = FEVER_compute(P, Q)

    println("\n" * "frechet_ve_r_compute: ")
    @time m_reg = frechet_ve_r_compute(P, Q)

    println("\n" * "FEVER_compute: ")
    @time m_reg_2 = FEVER_compute(P, Q)

    println("\n")
    println(l_min_r, "...", l_max_r)
    #
    println("\nFEVER_compute range...")
    @time l_min_b, l_max_b = FEVER_compute_range(P, Q, 10000000.0)

    println("FEVER A: ", l_min_a, "...", l_max_a)
    println("FEVER B: ", l_min_b, "...", l_max_b)
    println("m_reg  : ", m_reg.leash)
    println("m_reg_2: ", m_reg_2.leash)
    println("Real distnace :", m_d.leash)

    #=
    println( "FEVER_compute range..." );
    @time FEVER_compute_range( P, Q, 10000000.0 );
    println( "FEVER_compute range..." );
    @time FEVER_compute_range( P, Q, 10000000.0 );
    println( m.leash );
    println( m_d.leash );
    =#
    exit(0)

    for i in 1:10
        println("approx( #", cardin(P), ", ", cardin(Q), ")   approx: ", ratio)
        m = frechet_c_approx(P, Q, ratio)
        exit(-1)
        if (m.ratio == 1.0)
            return 0
        end
        lb = m.leash / m.ratio

        #println( "m.leash: ", m.leash );
        ratio = (ratio - 1.0) / 6.0 + 1.0 # min( m.ratio, 1.01 );
        ratio = min(ratio, 1.1)
        #        println( "ratio: ", ratio );
        if (ratio <= 11.0)
            println("frechet_c_compute...")
            m = frechet_c_compute(P, Q)
            #            println( "... done" );
            println("----------------------------------------------")
            println("DISTANCE: ", m.leash)
            return 0
        end
        #        if  i > 2
        #            println( "RATIO  ", i, " : ", ratio );
        #        end
    end
    println("UNDECIDED")

    return 0
end


function test_files(fl_a, fl_b)
    println("---------------------------------------------")
    println(fl_a)
    println(fl_b)
    println("---------------------------------------------")
    P = read_file(fl_a)
    Q = read_file(fl_b)

    #@profile
    #@code_warntype
    #print( @report_opt frechet_comp( P, Q ) );
    #frechet_ve_r_compute_mono_dist( P, Q );

    frechet_comp(P, Q)
    #Profile.print();

    println("Done...")
    #println( "Sign: ", sgn, "\n\n\n\n\n\n" );
end



num_args = length(ARGS);


if num_args == 2
    test_files(ARGS[1], ARGS[2])
    exit(0)
end

println("compare_two_curves.jl [file1] [file2]");
