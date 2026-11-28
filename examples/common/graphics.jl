# The drawing code of the demos and the web page (included by them): curves and
# morphings to PDF/PNG with Cairo, and HTML helpers.

include("tmp_space.jl")

using Parameters
using Distributions;
using Cairo
using LinearAlgebra
using Printf
using Plots
using PrettyTables
using Dates

using BasicCompGeometry
import BasicCompGeometry: width, cardin, prefix_lengths, height, bound!, push_distinct!, at

VecFloat = Vector{Float64};
VecVecFloat = Vector{VecFloat};


function draw_disks(cr, disks)
    for d in disks
        cen = Point2F(d[1], d[2])
        r = d[3]
        arc(cr, cen[1], cen[2], r, 0.0, 2.0 * pi)
        stroke_preserve(cr)
        Cairo.fill(cr)
    end
end

function draw_circles(cr, disks)
    for d in disks
        cen = Point2F(d[1], d[2])
        r = d[3]
        arc(cr, cen[1], cen[2], r, 0.0, 2.0 * pi)

        # Apply the stroke to the path (the circle drawn with arc)
        Cairo.stroke(cr)
    end
end

function draw_hippodrome(cr, p::Point2F, q::Point2F, r::Float64)
    r = r * 4.0

    arc(cr, p[1], p[2], r, 0.0, 2.0 * pi)
    fill_preserve(cr)
    arc(cr, q[1], q[2], r, 0.0, 2.0 * pi)
    fill_preserve(cr)

    v = (p - q) / dist(p, q)
    u = point(-v[2], v[1])
    px = p - r * u
    qx = q - r * u
    qy = q + r * u
    py = p + r * u

    move_to(cr, px[1], px[2])
    line_to(cr, qx[1], qx[2])
    line_to(cr, qy[1], qy[2])
    line_to(cr, py[1], py[2])
    line_to(cr, px[1], px[2])
    close_path(cr)
    stroke_preserve(cr)
    Cairo.fill(cr)
    Cairo.stroke(cr)
end

function draw_polygon_w_offs(cr, P::PntSeq2F, offs::VecFloat)
    nv::Int64 = cardin(P)
    for i in 2:nv
        p = P.pnts[i-1]
        #p = po.x;
        q = P.pnts[i]
        #q = qo.x;

        r = max(offs[i-1], offs[i])
        #println( " r: ", r );

        get_color_rgbsource_rgb(cr, 1.0, 0.0, 0.8)
        #arc( cr, p[1], p[2], r, 0.0, 2.0 * pi );
        #fill_preserve( cr );

        draw_hippodrome(cr, p, q, r)

        #Cairo.stroke( cr );
        #cr->set_source_rgba(0.0, 0.0, 0.8, 1.0);
        #move_to( cr,  p[1], p[2] )
        #line_to( cr, q[1], q[2] );
        #println( q[1], " ", q[2] );
        Cairo.stroke(cr)
    end
end


function draw_segments(cr, segs)
    for s in segs
        p = s.p
        q = s.q
        move_to(cr, p[1], p[2])
        line_to(cr, q[1], q[2])
        Cairo.stroke(cr)
    end
end


function draw_polygon(cr, P, f_close::Bool = false)
    nv::Int64 = cardin(P)
    for i in 2:nv
        p = P.pnts[i-1]
        #p = po.x;
        q = P.pnts[i]
        #q = qo.x;
        move_to(cr, p[1], p[2])
        line_to(cr, q[1], q[2])
        #println( q[1], " ", q[2] );
    end
    if (nv > 0) && (f_close)
        q = P.pnts[1]
        line_to(cr, q[1], q[2])
    end
    Cairo.stroke(cr)
end


function draw_points(cr, P::Vector{Point2F}, rad::Float64 = 0.005)
    nv::Int64 = length(P)
    #rad::Float64 = 0.005
    #println( "nv:", nv );
    for i in 1:nv
        p = P[i]
        move_to(cr, p[1] - rad, p[2])

        arc(cr, p[1], p[2], rad, 0.0, 2 * 3.1415)
        stroke_preserve(cr)
        fill(cr)
    end
    Cairo.stroke(cr)
end

function draw_polygon_vertices(cr, P, r::Float64)
    nv::Int64 = cardin(P)
    #r = total_length( P ) / (100.0*cardin( P ));
    for i in 1:nv
        p = P.pnts[i]
        #        set_line_width(cr, 2.00);
        #        Cairo.set_source_rgb( cr, 0, 0, 0);
        #        println( "RRR = ", r );
        Cairo.arc(cr, p[1], p[2], r, 0.0, 2 * pi)
        Cairo.fill(cr)
        #        Cairo.arc( cr, p[1], p[2], r, 0.0, 2 * pi);
        #        Cairo.set_source_rgb( cr, 1.0, 1.0, 0);
    end
    Cairo.stroke(cr)
end

function draw_bbox(cr, bb, scale)
    pa = bottom_left(bb)
    pc = top_right(bb)

    pb = point(pc[1], pa[2])
    pd = point(pa[1], pc[2])

    pa = pa * scale
    pb = pb * scale
    pc = pc * scale
    pd = pd * scale

    move_to(cr, pa[1], pa[2])
    line_to(cr, pb[1], pb[2])
    line_to(cr, pc[1], pc[2])
    line_to(cr, pd[1], pd[2])
    line_to(cr, pa[1], pa[2])

    Cairo.stroke(cr)
end

function fill_bbox(cr, bb, scale)
    pa = bottom_left(bb)
    pc = top_right(bb)

    pb = point(pc[1], pa[2])
    pd = point(pa[1], pc[2])

    pa = pa * scale
    pb = pb * scale
    pc = pc * scale
    pd = pd * scale

    move_to(cr, pa[1], pa[2])
    line_to(cr, pb[1], pb[2])
    line_to(cr, pc[1], pc[2])
    line_to(cr, pd[1], pd[2])
    line_to(cr, pa[1], pa[2])
    close_path(cr)

    Cairo.fill(cr)
end

function draw_bboxes(cr, boxes, scale = 1.0)
    for bb in boxes
        draw_bbox(cr, bb, scale)
    end
end
function fill_bboxes(cr, boxes, scale = 1.0)
    for bb in boxes
        fill_bbox(cr, bb, scale)
    end
end
function fill_bboxes_cycle_colors(cr, boxes, α = 1.0, scale = 1.0)
    count = 0
    for bb in boxes
        count += 1
        set_source_rgba(cr, get_color_rgb(count)..., α)

        fill_bbox(cr, bb, scale)
    end
end

function get_color_rgb(i::Int64)
    @assert(i > 0)
    colors = [
        0.0 0.0 0.0;
        1.0 0.0 0.0;
        0.0 1.0 0.0;
        0.0 0.0 1.0;
        0.0 0.5 0.0;
        1.0 0.0 1.0;
        0.0 1.0 1.0;
        1.0 1.0 0.0;
        0.5 0.5 1.0;
        0.5 1.0 0.5;
        0.3 0.5 0.7;
        0.7 0.2 0.4;
        0.5 0.1 0.5
    ]
    ind = 1 + ((i - 1) % size(colors, 1))
    #println( ind, " ::: ", size(colors,1) );
    return colors[ind, :]
end


function compute_bounding_boxes(list::Vector{PntSeq2F})
    bb::BBox2F = BBox2F()

    bound!(bb, list)
    bbo::BBox2F = deepcopy(bb)

    return bb, bbo
end

function get_image_dims(bbo)

    width::Float64 = 1024.0
    theight::Float64 = 0.0

    while (true)
        theight = width * BasicCompGeometry.width(bbo, 2) / BasicCompGeometry.width(bbo, 1)
        if theight < 2048.0
            break
        end

        width = width / 2.0
    end

    iheight::Int64 = convert(Int64, 16 * ceil(theight / 16))
    iwidth::Int64 = convert(Int64, 16 * ceil(width / 16))

    return iheight, iwidth
end

function set_transform(cr, iwidth::Int64, iheight::Int64, bbo::BBox2F)
    xcal = convert(Float64, iwidth) / BasicCompGeometry.width(bbo, 1)

    #        ycal = convert( Float64, iheight) / BasicCompGeometry.width( bbo, 2 );
    #    if  ( ( (xcal / 5.0 ) < ycal ) && ( ycal <= (xcal * 5.0 ) ) )
    #        ycal = xcal;
    #    end

    Cairo.scale(cr, xcal, xcal)
    bl = bottom_left(bbo)
    Cairo.translate(cr, -bl[1], -bl[2])
end

function cairo_setup(filename::String, list::Vector{PntSeq2F}, f_pdf::Bool = true)
    bb, bbo = compute_bounding_boxes(list)
    iheight, iwidth = get_image_dims(bbo)

    #    set_transform( cr, iwidth, bbo );

    local c
    if (f_pdf)
        c = Cairo.CairoPDFSurface(filename, iwidth, iheight)
    else
        c = CairoRGBSurface(iwidth, iheight)
    end
    cr = CairoContext(c)

    set_transform(cr, iwidth, iheight, bbo)

    if (! f_pdf)
        set_source_rgb(cr, 1, 1, 1)
        paint(cr)
    end

    return c, cr, bb
end

function cairo_setup(filename::String, top_right::Point2F, f_pdf::Bool = true)
    P = PntSeq2F()
    push!(P, Point2F(0.0, 0.0))
    push!(P, top_right)

    return cairo_setup(filename, [P], f_pdf)

end

function output_polygons(
    cr,
    bb::BBox2F,
    list::Vector{PntSeq2F},
    f_draw_vertices::Bool = false,
    f_matching::Bool = false,
    u_width::Float64 = 3.0,
    caption = "",
)
    set_source_rgb(cr, 0.9, 0.9, 0.9)    # light gray
    set_source_rgba(cr, 1, 0.2, 0.2, 0.6)

    len = length(list)
    count::Int64 = 0
    for poly in list
        count = count + 1
        #println( count, " ", len );
        set_line_width(cr, u_width)
        #if  len == 2  &&  count == 2
        #    set_source_rgb(cr, 0.0, 0.0, 1.0 );
        #else
        set_source_rgb(cr, get_color_rgb(count)...)

        draw_polygon(cr, poly)
    end

    if (f_matching) && (cardin(list[1]) == cardin(list[2]))
        P = list[1]
        Q = list[2]
        set_line_width(cr, 0.5*u_width)
        set_source_rgb(cr, 1.0, 0.0, 1.0)
        for i in 1:cardin(P)
            p = P[i]
            q = Q[i]

            move_to(cr, p[1], p[2])
            line_to(cr, q[1], q[2])
            Cairo.stroke(cr)
        end
    end

    if (f_draw_vertices)
        set_line_width(cr, 0.9*u_width)
        set_source_rgb(cr, 1.0, 0.0, 0.0)
        for poly in list
            draw_polygon_vertices(cr, poly, BasicCompGeometry.width(bb) / 200)
        end
    end

    if length(caption) > 0
        # Set font
        font_face::String = "Sans" #
        Cairo.select_font_face(
            cr,
            font_face,
            Cairo.FONT_SLANT_NORMAL,
            Cairo.FONT_WEIGHT_NORMAL,
        )
        w = BasicCompGeometry.width(bb)
        font_size = w/40
        Cairo.set_font_size(cr, font_size)

        # Move to the position where text will be drawn
        pc = bottom_left(bb)
        Cairo.move_to(cr, pc[1] + font_size, pc[2] + font_size)

        # Show the text
        Cairo.set_source_rgb(cr, 0, 0.3, 0.3)
        Cairo.show_text(cr, caption)
    end
end


function output_polygons_to_file(
    list::Vector{PntSeq2F},
    filename,
    f_pdf::Bool,
    f_draw_vertices::Bool = false,
    f_matching::Bool = false;
    u_width::Float64 = 3.0,
    caption = "",
)
    c, cr, bb = cairo_setup(filename, list, f_pdf)


    set_source_rgb(cr, 0.9, 0.9, 0.9)    # light gray
    set_source_rgba(cr, 1, 0.2, 0.2, 0.6)

    len = length(list)
    count::Int64 = 0
    for poly in list
        count = count + 1
        #println( count, " ", len );
        set_line_width(cr, u_width)
        #if  len == 2  &&  count == 2
        #    set_source_rgb(cr, 0.0, 0.0, 1.0 );
        #else
        set_source_rgb(cr, get_color_rgb(count)...)

        draw_polygon(cr, poly)
    end

    if (f_matching) && (cardin(list[1]) == cardin(list[2]))
        P = list[1]
        Q = list[2]
        set_line_width(cr, 0.5*u_width)
        set_source_rgb(cr, 1.0, 0.0, 1.0)
        for i in 1:cardin(P)
            p = P[i]
            q = Q[i]

            move_to(cr, p[1], p[2])
            line_to(cr, q[1], q[2])
            Cairo.stroke(cr)
        end
    end

    if (f_draw_vertices)
        set_line_width(cr, 0.9*u_width)
        set_source_rgb(cr, 1.0, 0.0, 0.0)
        for poly in list
            draw_polygon_vertices(cr, poly, BasicCompGeometry.width(bb) / 200)
        end
    end

    if length(caption) > 0
        # Set font
        Cairo.select_font_face(
            ctx,
            font_face,
            Cairo.FONT_SLANT_NORMAL,
            Cairo.FONT_WEIGHT_NORMAL,
        )
        Cairo.set_font_size(ctx, 16)

        # Move to the position where text will be drawn
        Cairo.move_to(cr, 0, 20)

        # Show the text
        Cairo.show_text(cr, caption)
    end

    if (! f_pdf)
        Cairo.write_to_png(c, filename)
    end
    Cairo.finish(c)
end


function output_polygons_to_file_with_offsets(
    list::Vector{PntSeq2F},
    loffs::VecVecFloat,
    filename,
    f_pdf::Bool,
    f_draw_vertices::Bool = false,
    f_matching::Bool = false,
)

    c, cr, bb = cairo_setup(filename, list, f_pdf)

    u_width::Float64 = 1024.0 * (BasicCompGeometry.width(bb) / 4500.0)

    println(bb)
    set_source_rgb(cr, 0.9, 0.9, 0.9)    # light gray
    #    set_line_width(cr, 10.0);
    set_source_rgba(cr, 1, 0.2, 0.2, 0.6)

    len = length(list)
    count::Int64 = 0
    off::VecFloat = VecFloat()
    for i in eachindex(list)
        poly = list[i]
        f_off::Bool = false
        if (i <= length(loffs))
            f_off = true
            off = loffs[i]
        end
        count = count + 1
        #println( count, " ", len );
        set_line_width(cr, u_width)
        if len == 2 && count == 2
            set_source_rgb(cr, 0.0, 0.0, 1.0)
        else
            set_source_rgb(cr, 0.0, 1.0, 0.0)
        end

        if (f_off)
            draw_polygon_w_offs(cr, poly, off)
        else
            draw_polygon(cr, poly)
        end
    end

    if (f_matching) && (cardin(list[1]) == cardin(list[2]))
        P = list[1]
        Q = list[2]
        set_line_width(cr, 1.5*u_width)
        set_source_rgb(cr, 1.0, 0.0, 1.0)
        for i in 1:cardin(P)
            p = P[i]
            q = Q[i]

            move_to(cr, p[1], p[2])
            line_to(cr, q[1], q[2])
            Cairo.stroke(cr)
        end
    end

    if (f_draw_vertices)
        set_line_width(cr, 2.0*u_width)
        set_source_rgb(cr, 1.0, 0.0, 0.0)
        for poly in list
            draw_polygon_vertices(cr, poly, BasicCompGeometry.width(bb) / 200)
        end
    end


    if (! f_pdf)
        Cairo.write_to_png(c, filename)
    end
    Cairo.finish(c)
end





#----------------------------------------------------------------
# Output the morphing to a pdf file
function output_morphing(m::Morphing{N,T}, filename) where {N,T}
    c, cr, bb = cairo_setup(filename, [m.P, m.Q], true)

    set_source_rgb(cr, 0.9, 0.9, 0.9)    # light gray
    set_line_width(cr, 1.0)
    set_source_rgba(cr, 1, 0.2, 0.2, 0.6)

    P = m.P
    Q = m.Q
    PS, QS = Morphing_as_polygons(m)

    set_line_width(cr, 0.5)
    set_source_rgb(cr, 1.0, 0.0, 0.0)

    nv::Int64 = cardin(PS)
    for i in 1:nv
        #loc::Point2I  = sol.pnts[ i ];

        po::Point{N,T} = PS[i]
        qo::Point{N,T} = QS[i]

        #        println( loc.x[ 1 ], ", ", loc.x[ 2] );

        move_to(cr, po[1], po[2])
        line_to(cr, qo[1], qo[2])
        Cairo.stroke(cr)
    end

    set_line_width(cr, 1.0)
    set_source_rgb(cr, 0.0, 1.0, 0.0)
    draw_polygon(cr, P)
    set_source_rgb(cr, 0.0, 0.0, 1.0)
    draw_polygon(cr, Q)

    set_source_rgb(cr, 1, 0, 0)

    Cairo.finish(c)
end


function get_diagram_locs(PE::Vector{EventPoint{N,T}}, P::PntSeq{N,T}) where {N,T}

    prefixes::Vector{Float64} = prefix_lengths(P)

    pout = Vector{T}()

    len = length(PE)
    push!(pout, 0)

    i = 2
    while (i <= len)
        ep = PE[i]
        if ep.type == PT_VERTEX
            push!(pout, prefixes[ep.i])
            i = i + 1
            continue
        end

        loc = ep.i
        edge_length = prefixes[loc+1] - prefixes[loc]
        push!(pout, prefixes[loc] + ep.t * edge_length)

        i = i + 1
    end

    return pout
end

#P::Polygon{N,T}, Q::Polygon{N,T}, Pe, Qe,
function output_frechet_diagram(m::Morphing{N,T}, filename) where {N,T}

    P_coords::Vector{T} = get_diagram_locs(m.pes, m.P)
    Q_coords::Vector{T} = get_diagram_locs(m.qes, m.Q)

    len = length(P_coords)
    poly = PntSeq2F()
    for i in 1:len
        push_distinct!(poly, point(P_coords[i], Q_coords[i]))
    end

    psum::Vector{Float64} = prefix_lengths(m.P)
    qsum::Vector{Float64} = prefix_lengths(m.Q)

    c, cr, bb = cairo_setup(filename, [poly], true)

    set_source_rgb(cr, 0.9, 0.0, 0.0)
    set_line_width(cr, 1.0)
    set_source_rgba(cr, 1, 0.2, 0.2, 0.6)

    plen = cardin(m.P)
    qlen = cardin(m.Q)
    ymax = last(qsum)
    xmax = last(psum)

    for i in 1:plen
        move_to(cr, psum[i], 0)
        line_to(cr, psum[i], ymax)
        Cairo.stroke(cr)
    end

    for i in 1:qlen
        move_to(cr, 0, qsum[i])
        line_to(cr, xmax, qsum[i])
        Cairo.stroke(cr)
    end
    set_line_width(cr, 1.00)
    set_source_rgb(cr, 0.0, 1.0, 0.0)
    draw_polygon(cr, poly)
    Cairo.finish(c)
end


function flip_y_axis(ctx::CairoContext, height::Real)
    # Scale the y-axis by -1.
    # This flips the y-axis, but also mirrors the content.
    Cairo.scale(ctx, 1.0, -1.0)

    # Translate the context back.
    # The negative height is needed to move the drawing back into view.
    Cairo.translate(ctx, -0.0, -height + 0.01)
end



# ????
# End of the frechet distance computation part
#################################################################
#################################################################
#################################################################
