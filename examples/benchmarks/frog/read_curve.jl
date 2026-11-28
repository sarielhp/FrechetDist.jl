# Reads a curve of whitespace-separated "x y" lines (repeated consecutive points dropped).
using BasicCompGeometry
function read_curve(f)
    pts = Point2F[]
    for l in eachline(f)
        t = split(l)
        length(t) >= 2 || continue
        p = Point2F(parse(Float64, t[1]), parse(Float64, t[2]))
        (isempty(pts) || pts[end] != p) && push!(pts, p)
    end
    return PntSeq(pts)
end
