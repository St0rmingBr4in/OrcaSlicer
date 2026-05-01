#include "../libslic3r.h"
#include "../Model.hpp"
#include "../TriangleMesh.hpp"

#include "svg.hpp"
#include "nanosvg/nanosvg.h"

#include <map>
#include <set>
#include <string>

#include <boost/log/trivial.hpp>
#include "../ClipperUtils.hpp"

#include "BRepBuilderAPI_MakeWire.hxx"
#include "BRepBuilderAPI_MakeEdge.hxx"
#include "BRepBuilderAPI_MakeFace.hxx"
#include "BRepPrimAPI_MakePrism.hxx"
#include "BRepBuilderAPI_Transform.hxx"
#include "BRepMesh_IncrementalMesh.hxx"
#include "TopoDS_Face.hxx"
#include "TopExp_Explorer.hxx"
#include "TopoDS.hxx"
#include "BRepExtrema_SelfIntersection.hxx"
#include "clipper/clipper.hpp"

using namespace ClipperLib;

namespace Slic3r {
const double STEP_TRANS_CHORD_ERROR = 0.005;
const double STEP_TRANS_ANGLE_RES   = 1;

// Global: maximum number of distinct fill colors allowed at the same Z-height.
// Set by the GUI before calling load_svg (default 4).
int    g_svg_max_concurrent_colors = 4;
// Base extrusion height (mm) for the first color layer (default 10 mm).
double g_svg_base_height           = 10.0;
// Z increment (mm) between stacked color layers (default 0.2 mm).
double g_svg_z_step                = 0.2;

struct Element_Info
{
    std::string  name;
    unsigned int color;
    bool         has_fill; // true if fill.type == NSVG_PAINT_COLOR
    TopoDS_Shape shape;
};

bool is_same_points(gp_Pnt pt1, gp_Pnt pt2) {
    return abs(pt1.X() - pt2.X()) < 0.001
        && abs(pt1.Y() - pt2.Y()) < 0.001
        && abs(pt1.Z() - pt2.Z()) < 0.001;
}

struct Point_2D
{
    Point_2D(float in_x, float in_y) : x(in_x), y(in_y) {}
    float x;
    float y;
};

void interp_v2_v2v2(float r[2], const float a[2], const float b[2], const float t)
{
    const float s = 1.0f - t;

    r[0] = s * a[0] + t * b[0];
    r[1] = s * a[1] + t * b[1];
}

void interp_v2_v2v2v2v2_cubic(float p[2], const float v1[2], const float v2[2], const float v3[2], const float v4[2], const float u)
{
    float q0[2], q1[2], q2[2], r0[2], r1[2];

    interp_v2_v2v2(q0, v1, v2, u);
    interp_v2_v2v2(q1, v2, v3, u);
    interp_v2_v2v2(q2, v3, v4, u);

    interp_v2_v2v2(r0, q0, q1, u);
    interp_v2_v2v2(r1, q1, q2, u);

    interp_v2_v2v2(p, r0, r1, u);
}

bool is_two_lines_interaction(gp_Pnt pL1, gp_Pnt pL2, gp_Pnt pR1, gp_Pnt pR2) {
    Vec3d point1(pL1.X(), pL1.Y(), 0);
    Vec3d point2(pL2.X(), pL2.Y(), 0);
    Vec3d point3(pR1.X(), pR1.Y(), 0);
    Vec3d point4(pR2.X(), pR2.Y(), 0);
  
    Vec3d line1 = point2 - point1;
    Vec3d line2 = point4 - point3;

    Vec3d line_pos1 = point1 - point3;
    Vec3d line_pos2 = point2 - point3;
    
    Vec3d line_pos3 = point3 - point1;
    Vec3d line_pos4 = point4 - point1;
    
    Vec3d cross_1 = line2.cross(line_pos1);
    Vec3d cross_2 = line2.cross(line_pos2);

    Vec3d cross_3 = line1.cross(line_pos3);
    Vec3d cross_4 = line1.cross(line_pos4);

    return (cross_1.dot(cross_2) < 0) && (cross_3.dot(cross_4) < 0);
}

bool is_profile_self_interaction(std::vector<std::pair<gp_Pnt, gp_Pnt>> profile_line_points)
{ 
    for (int i = 0; i < profile_line_points.size(); ++i) {
        for (int j = i + 2; j < profile_line_points.size(); ++j)
            if (is_two_lines_interaction(profile_line_points[i].first, profile_line_points[i].second, profile_line_points[j].first, profile_line_points[j].second))
                return true;
    }

    return false;
}

double get_profile_area(std::vector<std::pair<gp_Pnt, gp_Pnt>> profile_line_points)
{
    double min_x = 0;
    for (auto line_points : profile_line_points) {
        if (line_points.first.X() < min_x) min_x = line_points.first.X();
    }

    double area = 0;
    for (auto line_points : profile_line_points) {
        bool flag = true;
        if (line_points.second.Y() < line_points.first.Y()) flag = false;

        area += (line_points.second.X() + line_points.first.X() - 2 * min_x) * (line_points.second.Y() - line_points.first.Y()) / 2;
    }

    return abs(area);
}

bool get_svg_profile(const char *path, std::vector<Element_Info> &element_infos,
                     std::string &message, LoadSvgProgressFn progress)
{
    NSVGimage *svg_data = nullptr;
    svg_data            = nsvgParseFromFile(path, "mm", 96.0f);
    if (svg_data == nullptr) {
        message = "import svg failed: could not open svg.";
        return false;
    }
    if (svg_data->shapes == nullptr) {
        message = "import svg failed: could not parse imported svg data.";
        return false;
    }

    // Count shapes upfront so the progress callback can report 0..total.
    int total_shapes = 0;
    for (NSVGshape *s = svg_data->shapes; s; s = s->next) ++total_shapes;
    int shape_idx = 0;

    int name_index = 1;
    // Per-shape 2D footprints (Slic3r::Polygons, scaled coords) and assigned
    // extrusion heights, used to determine the height of each subsequent shape.
    std::vector<Slic3r::Polygons>     processed_footprints;
    std::vector<Slic3r::BoundingBox>  processed_bboxes;   // cached for fast pre-filtering
    std::vector<double>               processed_heights;
    // Tracks which color keys are present at each height level.
    // Used to enforce g_svg_max_concurrent_colors across all shapes.
    const int MAX_CONCURRENT_COLORS = g_svg_max_concurrent_colors;
    std::map<double, std::set<unsigned int>> height_to_colors;

    for (NSVGshape *shape = svg_data->shapes; shape; shape = shape->next) {
        // Report progress and honour cancellation before each shape.
        if (progress) {
            bool cancel = false;
            progress(++shape_idx, total_shapes, cancel);
            if (cancel) {
                nsvgDelete(svg_data);
                return false;
            }
        }

        char *      id     = shape->id;

        // Determine which paint types this shape has.
        const bool has_solid_fill    = (shape->fill.type   == NSVG_PAINT_COLOR);
        const bool has_gradient_fill = (shape->fill.gradient != nullptr);
        const bool has_solid_stroke  = (shape->stroke.type == NSVG_PAINT_COLOR
                                        && shape->strokeWidth > 0.001f);
        // Skip invisible shapes (no fill, no stroke).
        if (!has_solid_fill && !has_gradient_fill && !has_solid_stroke)
            continue;

        // Color key for concurrent-color tracking: must match what load_svg uses for grouping.
        // Gradient fills and no-color shapes share a sentinel; everything else uses the raw color.
        constexpr unsigned int NO_COLOR_SENTINEL = 0xFFFFFFFEu;
        const unsigned int fill_ckey =
            has_solid_fill   ? (shape->fill.color  & 0x00FFFFFFu) :
            has_solid_stroke ? (shape->stroke.color & 0x00FFFFFFu) :
                               NO_COLOR_SENTINEL;

        int interpolation_precision = 10;  // Number of interpolation points
        float step = 1.0f / float(interpolation_precision - 1);

        // get the path point
        std::vector<std::vector<std::vector<Point_2D>>> all_path_points;  // paths<profiles<curves<points>>>
        for (NSVGpath *path = shape->paths; path; path = path->next) {
            std::vector<std::vector<Point_2D>> profile_points;
            int index = 0;
            for (int i = 0; i < path->npts - 1; i += 3) {
                float *            p = &path->pts[i * 2];
                float              a = 0.0f;
                std::vector<Point_2D> curve_points;  // points on a curve
                for (int v = 0; v < interpolation_precision; v++) {
                    float pt[2];

                    // get interpolation points of Bezier curve
                    interp_v2_v2v2v2v2_cubic(pt, &p[0], &p[2], &p[4], &p[6], a);

                    Point_2D point(pt[0], -pt[1]);
                    curve_points.push_back(point);
                    a += step;
                }

                profile_points.push_back(curve_points);   

                // keep the adjacent curves end-to-end
                if (profile_points.size() > 1) {
                    profile_points[index - 1].back() = profile_points[index].front();
                }

                index++;
            }

            if (!profile_points.empty())
                all_path_points.push_back(profile_points);
        }

        // remove duplicate points and ensure the profile is closed
        std::vector<std::vector<std::pair<gp_Pnt, gp_Pnt>>> path_line_points;
        for (auto profile_points : all_path_points) {
            std::vector<std::pair<gp_Pnt, gp_Pnt>> profile_line_points;
            for (int i = 0; i < profile_points.size(); ++i) {
                for (int j = 0; j + 1 < profile_points[i].size(); j++) {
                    gp_Pnt pt1(profile_points[i][j].x, profile_points[i][j].y, 0);
                    gp_Pnt pt2(profile_points[i][j + 1].x, profile_points[i][j + 1].y, 0);
                    if (is_same_points(pt1, pt2))
                        continue;

                    profile_line_points.push_back({pt1, pt2});
                }
            }

            if (profile_line_points.empty())
                continue;

            // Close the profile for any filled shape (solid or gradient) so the
            // polygon is properly connected before OCCT face creation.
            // For open paths we add a new closing segment rather than stretching
            // the last segment's endpoint (which distorts the polygon shape).
            if (has_solid_fill || has_gradient_fill) {
                gp_Pnt last_pt  = profile_line_points.back().second;
                gp_Pnt first_pt = profile_line_points.front().first;
                if (!is_same_points(last_pt, first_pt))
                    profile_line_points.push_back({last_pt, first_pt});
            }
            
            if (is_profile_self_interaction(profile_line_points))
                BOOST_LOG_TRIVIAL(warning) << "the profile is self interaction.";

            path_line_points.push_back(profile_line_points);
        }

        // Save the raw (un-offset) path_line_points so the stroke band can be
        // built from the original outline after the fill volume is created.
        auto raw_path_line_points = path_line_points;

        // For solid-fill shapes, normalize the polygon through ClipperLib union_()
        // to remove self-intersections and ensure consistent winding before OCCT.
        // Raw bezier-interpolated paths can have tiny artefacts that cause OCCT to hang.
        if (has_solid_fill) {
            const double scale_s = 1e6;
            Polygons polys;
            for (const auto &profile : path_line_points) {
                ClipperLib::Path pt;
                for (const auto &lp : profile)
                    pt.push_back(IntPoint((cInt)(lp.first.X() * scale_s),
                                          (cInt)(lp.first.Y() * scale_s)));
                pt.push_back(IntPoint((cInt)(profile.back().second.X() * scale_s),
                                       (cInt)(profile.back().second.Y() * scale_s)));
                polys.emplace_back(Polygon(pt));
            }
            polys = union_(polys);

            std::vector<std::vector<std::pair<gp_Pnt, gp_Pnt>>> new_plp;
            for (const auto &poly : polys) {
                std::vector<std::pair<gp_Pnt, gp_Pnt>> pll;
                for (int i = 0; i + 1 < (int) poly.size(); ++i) {
                    gp_Pnt p1(poly[i][0]   / scale_s, poly[i][1]   / scale_s, 0);
                    gp_Pnt p2(poly[i+1][0] / scale_s, poly[i+1][1] / scale_s, 0);
                    pll.push_back({p1, p2});
                }
                pll.push_back({ {poly.back()[0]  / scale_s, poly.back()[1]  / scale_s, 0},
                                 {poly.front()[0] / scale_s, poly.front()[1] / scale_s, 0} });
                new_plp.push_back(std::move(pll));
            }
            if (!new_plp.empty())
                path_line_points = std::move(new_plp);
        }

        // ClipperOffset is only needed for stroke-only shapes: it converts the
        // skeletal path into a solid band with width = strokeWidth.
        // Solid-fill shapes use the normalized polygon above (no offset).
        if (!has_solid_fill && shape->fill.gradient == nullptr) {
            double scale_size = 1e6;
            std::vector<std::vector<std::pair<gp_Pnt, gp_Pnt>>> new_path_line_points;
            float stroke_width = shape->strokeWidth * scale_size;
            Polygons polygons;
            bool close_polygon = false;
            for (int i = 0; i < path_line_points.size(); ++i) {
                ClipperLib::Path pt_path;
                for (auto line_point : path_line_points[i]) { 
                    pt_path.push_back(IntPoint(line_point.first.X() * scale_size, line_point.first.Y() * scale_size));
                }
                pt_path.push_back(IntPoint(path_line_points[i].back().second.X() * scale_size, path_line_points[i].back().second.Y() * scale_size));

                ClipperLib::Paths         out_paths;
                ClipperLib::ClipperOffset co;
                if (pt_path.front() == pt_path.back()) {
                    co.AddPath(pt_path, ClipperLib::jtMiter, ClipperLib::etClosedLine);
                    close_polygon = true;
                } else {
                    co.AddPath(pt_path, ClipperLib::jtMiter, ClipperLib::etOpenSquare);
                    close_polygon = false;
                }
                co.Execute(out_paths, stroke_width / 2);

                for (auto out_path : out_paths) {
                    polygons.emplace_back(Polygon(out_path));
                }
            }

            if (!close_polygon)
                polygons = union_(polygons);

            std::vector<std::pair<gp_Pnt, gp_Pnt>> profile_line_points;
            for (auto polygon : polygons) {
                profile_line_points.clear();
                for (int i = 0; i < polygon.size() - 1; ++i) {
                    gp_Pnt pt1(double(polygon[i][0] / scale_size), double(polygon[i][1] / scale_size), 0);
                    gp_Pnt pt2(double(polygon[i + 1][0] / scale_size), double(polygon[i + 1][1] / scale_size), 0);
                    profile_line_points.push_back({pt1, pt2});
                }
                gp_Pnt pt1(double(polygon.back()[0] / scale_size), double(polygon.back()[1] / scale_size), 0);
                gp_Pnt pt2(double(polygon.front()[0] / scale_size), double(polygon.front()[1] / scale_size), 0);
                profile_line_points.push_back({pt1, pt2});

                new_path_line_points.push_back(profile_line_points);
            }

            path_line_points = new_path_line_points;
        }

        // generate all profile curves
        std::vector<TopoDS_Wire> wires;
        int index = 0;
        double                   max_area = 0;
        for (int i = 0; i < path_line_points.size(); ++i) {
            BRepBuilderAPI_MakeWire wire_build;
            for (auto point_item : path_line_points[i]) {
                TopoDS_Edge edge_build = BRepBuilderAPI_MakeEdge(point_item.first, point_item.second);
                wire_build.Add(edge_build);
            }
            TopoDS_Wire wire = wire_build.Wire();
            double profile_area = get_profile_area(path_line_points[i]);
            if (profile_area > max_area) {
                max_area = profile_area;
                index = i;
            }
            wires.emplace_back(wire);
        }

        if (wires.empty())
            continue;

        // Build exact 2D polygon footprint from path_line_points for precise
        // intersection detection against earlier shapes (lower SVG paint order).
        Slic3r::Polygons current_footprint;
        for (const auto &profile : path_line_points) {
            if (profile.size() < 3) continue;
            Slic3r::Polygon poly;
            for (const auto &pt_pair : profile)
                poly.points.push_back(
                    Slic3r::Point::new_scale(pt_pair.first.X(), pt_pair.first.Y()));
            current_footprint.push_back(std::move(poly));
        }

        // Compute bounding box for this footprint (used as fast pre-filter below).
        Slic3r::BoundingBox curr_bbox;
        for (const auto &poly : current_footprint) curr_bbox.merge(poly.bounding_box());

        const double base_height = g_svg_base_height;
        const double z_step      = g_svg_z_step;
        double height = base_height;
        for (size_t j = 0; j < processed_footprints.size(); ++j) {
            // Skip the expensive exact intersection if bounding boxes don't overlap.
            if (!curr_bbox.overlap(processed_bboxes[j]))
                continue;
            if (!Slic3r::intersection(current_footprint, processed_footprints[j]).empty())
                height = std::max(height, processed_heights[j] + z_step);
        }

        // Enforce the concurrent color limit: if adding this shape's color at the
        // computed height would exceed MAX_CONCURRENT_COLORS distinct colors at that
        // height, bump up by z_step until there is room (or the color is already there).
        while (true) {
            auto &slot = height_to_colors[height];
            if (slot.count(fill_ckey) > 0 || (int) slot.size() < MAX_CONCURRENT_COLORS)
                break;
            height += z_step;
        }
        height_to_colors[height].insert(fill_ckey);

        processed_footprints.push_back(std::move(current_footprint));
        processed_bboxes.push_back(curr_bbox);
        processed_heights.push_back(height);

        gp_Vec      dir(0, 0, height);
        BRepBuilderAPI_MakeFace face_make(wires[index]);
        for (int i = 0; i < wires.size(); ++i) {
            if (index == i)
                continue;
            face_make.Add(wires[i]);
        }

        TopoDS_Face face = face_make.Face();
        TopoDS_Shape element_shape = BRepPrimAPI_MakePrism(face, dir, false, false).Shape();

        Element_Info element_info;
        element_info.name     = "part_" + std::to_string(name_index);
        // Use fill color when available; fall back to stroke color for stroke-only paths.
        if (shape->fill.type == NSVG_PAINT_COLOR) {
            element_info.has_fill = true;
            element_info.color    = shape->fill.color;
        } else if (shape->stroke.type == NSVG_PAINT_COLOR) {
            element_info.has_fill = true;
            element_info.color    = shape->stroke.color;
        } else {
            element_info.has_fill = false;
            element_info.color    = 0u;
        }
        element_info.shape    = element_shape;
        element_infos.push_back(element_info);

        // Create an additional stroke-outline volume when the shape has both a
        // solid fill and a visible stroke with a different color.  The outline
        // band is built from raw_path_line_points (before the fill's offset),
        // and extruded one z_step higher so it prints on top of the fill.
        if (shape->fill.type   == NSVG_PAINT_COLOR
         && shape->stroke.type == NSVG_PAINT_COLOR
         && shape->strokeWidth > 0.001f
         && (shape->stroke.color & 0x00FFFFFFu) != (shape->fill.color & 0x00FFFFFFu))
        {
            const double scale_s = 1e6;
            const float  sw      = shape->strokeWidth * (float) scale_s;

            Polygons stroke_polys;
            bool     any_closed = false;
            for (const auto &profile : raw_path_line_points) {
                ClipperLib::Path pt_path;
                for (const auto &lp : profile)
                    pt_path.push_back(IntPoint((cInt)(lp.first.X()  * scale_s),
                                               (cInt)(lp.first.Y()  * scale_s)));
                pt_path.push_back(IntPoint((cInt)(profile.back().second.X() * scale_s),
                                           (cInt)(profile.back().second.Y() * scale_s)));

                ClipperLib::Paths out;
                ClipperLib::ClipperOffset co;
                if (pt_path.front() == pt_path.back()) {
                    co.AddPath(pt_path, ClipperLib::jtRound, ClipperLib::etClosedLine);
                    any_closed = true;
                } else {
                    co.AddPath(pt_path, ClipperLib::jtRound, ClipperLib::etOpenRound);
                }
                co.Execute(out, sw / 2.0);
                for (auto &p : out) stroke_polys.emplace_back(Polygon(p));
            }
            if (!any_closed)
                stroke_polys = union_(stroke_polys);

            // Convert offset polygons back to path_line_points for OCCT wires.
            std::vector<std::vector<std::pair<gp_Pnt, gp_Pnt>>> stroke_lp;
            for (const auto &poly : stroke_polys) {
                std::vector<std::pair<gp_Pnt, gp_Pnt>> pll;
                for (int i = 0; i + 1 < (int) poly.size(); ++i) {
                    gp_Pnt p1(poly[i][0]   / scale_s, poly[i][1]   / scale_s, 0);
                    gp_Pnt p2(poly[i+1][0] / scale_s, poly[i+1][1] / scale_s, 0);
                    pll.push_back({p1, p2});
                }
                pll.push_back({ {poly.back()[0]  / scale_s, poly.back()[1]  / scale_s, 0},
                                 {poly.front()[0] / scale_s, poly.front()[1] / scale_s, 0} });
                stroke_lp.push_back(std::move(pll));
            }

            if (!stroke_lp.empty()) {
                std::vector<TopoDS_Wire> s_wires;
                double s_max = 0;
                int    s_idx = 0;
                for (int i = 0; i < (int) stroke_lp.size(); ++i) {
                    BRepBuilderAPI_MakeWire wb;
                    for (const auto &lp : stroke_lp[i])
                        wb.Add(BRepBuilderAPI_MakeEdge(lp.first, lp.second));
                    if (!wb.IsDone()) continue;
                    double a = get_profile_area(stroke_lp[i]);
                    if (a > s_max) { s_max = a; s_idx = (int) s_wires.size(); }
                    s_wires.emplace_back(wb.Wire());
                }

                if (!s_wires.empty()) {
                    BRepBuilderAPI_MakeFace s_fm(s_wires[s_idx]);
                    for (int i = 0; i < (int) s_wires.size(); ++i)
                        if (i != s_idx) s_fm.Add(s_wires[i]);

                    if (s_fm.IsDone()) {
                        // Find the lowest height >= height+z_step where the stroke
                        // color still fits within the concurrent color limit.
                        double stroke_band_height = height + z_step;
                        const unsigned int stroke_ckey = shape->stroke.color & 0x00FFFFFFu;
                        while (true) {
                            auto &slot = height_to_colors[stroke_band_height];
                            if (slot.count(stroke_ckey) > 0 || (int) slot.size() < MAX_CONCURRENT_COLORS)
                                break;
                            stroke_band_height += z_step;
                        }
                        height_to_colors[stroke_band_height].insert(stroke_ckey);

                        TopoDS_Shape s_shape =
                            BRepPrimAPI_MakePrism(s_fm.Face(), gp_Vec(0, 0, stroke_band_height),
                                                  false, false).Shape();
                        Element_Info s_info;
                        s_info.name     = "stroke_" + std::to_string(name_index);
                        s_info.has_fill = true;
                        s_info.color    = shape->stroke.color;
                        s_info.shape    = std::move(s_shape);
                        element_infos.push_back(std::move(s_info));
                    }
                }
            }
        }

        name_index++;
    }

    nsvgDelete(svg_data);
    return true;
}

// Quick pre-scan: parse the SVG and collect unique fill/stroke colors as "#RRGGBB" hex strings,
// in document order. No geometry is built. Used to populate the import dialog before loading.
std::vector<std::string> svg_collect_unique_colors(const char *path)
{
    NSVGimage *svg_data = nsvgParseFromFile(path, "mm", 96.0f);
    if (!svg_data) return {};

    constexpr unsigned int NO_COLOR_SENTINEL = 0xFFFFFFFEu;
    std::vector<std::string> result;
    std::set<unsigned int>   seen;

    for (NSVGshape *shape = svg_data->shapes; shape; shape = shape->next) {
        const bool has_solid_fill   = (shape->fill.type   == NSVG_PAINT_COLOR);
        const bool has_solid_stroke = (shape->stroke.type == NSVG_PAINT_COLOR
                                       && shape->strokeWidth > 0.001f);
        if (!has_solid_fill && shape->fill.gradient == nullptr && !has_solid_stroke)
            continue;

        unsigned int key = has_solid_fill   ? (shape->fill.color   & 0x00FFFFFFu) :
                           has_solid_stroke  ? (shape->stroke.color & 0x00FFFFFFu) :
                                               NO_COLOR_SENTINEL;
        if (key == NO_COLOR_SENTINEL) continue;
        if (!seen.insert(key).second)  continue;

        // NanoSVG: R|(G<<8)|(B<<16)
        unsigned int r = (key >>  0) & 0xFF;
        unsigned int g = (key >>  8) & 0xFF;
        unsigned int b = (key >> 16) & 0xFF;
        char buf[8];
        std::snprintf(buf, sizeof(buf), "#%02X%02X%02X", r, g, b);
        result.push_back(buf);
    }

    nsvgDelete(svg_data);
    return result;
}

bool load_svg(const char *path, Model *model, std::string &message, LoadSvgProgressFn progress)
{
    std::vector<Element_Info> namedSolids;
    if (!get_svg_profile(path, namedSolids, message, progress))
        return false;

    std::vector<stl_file> stl;
    stl.resize(namedSolids.size());
    // todo: zhimin, Can be accelerated in parallel with tbb 
    for (size_t i = 0 ; i < namedSolids.size(); i++) {
        BRepMesh_IncrementalMesh mesh(namedSolids[i].shape, STEP_TRANS_CHORD_ERROR, false, STEP_TRANS_ANGLE_RES, true);
        // BBS: calculate total number of the nodes and triangles
        int aNbNodes     = 0;
        int aNbTriangles = 0;
        for (TopExp_Explorer anExpSF(namedSolids[i].shape, TopAbs_FACE); anExpSF.More(); anExpSF.Next()) {
            TopLoc_Location aLoc;
            Handle(Poly_Triangulation) aTriangulation = BRep_Tool::Triangulation(TopoDS::Face(anExpSF.Current()), aLoc);
            if (!aTriangulation.IsNull()) {
                aNbNodes += aTriangulation->NbNodes();
                aNbTriangles += aTriangulation->NbTriangles();
            }
        }

        if (aNbTriangles == 0 || aNbNodes == 0)
            // BBS: No triangulation on the shape.
            continue;

        stl[i].stats.type                = inmemory;
        stl[i].stats.number_of_facets    = (uint32_t) aNbTriangles;
        stl[i].stats.original_num_facets = stl[i].stats.number_of_facets;
        stl_allocate(&stl[i]);

        std::vector<Vec3f> points;
        points.reserve(aNbNodes);
        // BBS: count faces missing triangulation
        Standard_Integer aNbFacesNoTri = 0;
        // BBS: fill temporary triangulation
        Standard_Integer aNodeOffset    = 0;
        Standard_Integer aTriangleOffet = 0;
        for (TopExp_Explorer anExpSF(namedSolids[i].shape, TopAbs_FACE); anExpSF.More(); anExpSF.Next()) {
            const TopoDS_Shape &aFace = anExpSF.Current();
            TopLoc_Location     aLoc;
            Handle(Poly_Triangulation) aTriangulation = BRep_Tool::Triangulation(TopoDS::Face(aFace), aLoc);
            if (aTriangulation.IsNull()) {
                ++aNbFacesNoTri;
                continue;
            }
            // BBS: copy nodes
            gp_Trsf aTrsf = aLoc.Transformation();
            for (Standard_Integer aNodeIter = 1; aNodeIter <= aTriangulation->NbNodes(); ++aNodeIter) {
                gp_Pnt aPnt = aTriangulation->Node(aNodeIter);
                aPnt.Transform(aTrsf);
                points.emplace_back(std::move(Vec3f(aPnt.X(), aPnt.Y(), aPnt.Z())));
            }
            // BBS: copy triangles
            const TopAbs_Orientation anOrientation = anExpSF.Current().Orientation();
            Standard_Integer         anId[3];
            for (Standard_Integer aTriIter = 1; aTriIter <= aTriangulation->NbTriangles(); ++aTriIter) {
                Poly_Triangle aTri = aTriangulation->Triangle(aTriIter);

                aTri.Get(anId[0], anId[1], anId[2]);
                if (anOrientation == TopAbs_REVERSED) std::swap(anId[1], anId[2]);
                // BBS: save triangles facets
                stl_facet facet;
                facet.vertex[0] = points[anId[0] + aNodeOffset - 1].cast<float>();
                facet.vertex[1] = points[anId[1] + aNodeOffset - 1].cast<float>();
                facet.vertex[2] = points[anId[2] + aNodeOffset - 1].cast<float>();
                facet.extra[0]  = 0;
                facet.extra[1]  = 0;
                stl_normal normal;
                stl_calculate_normal(normal, &facet);
                stl_normalize_vector(normal);
                facet.normal                                      = normal;
                stl[i].facet_start[aTriangleOffet + aTriIter - 1] = facet;
            }

            aNodeOffset += aTriangulation->NbNodes();
            aTriangleOffet += aTriangulation->NbTriangles();
        }
    }

    // Group tessellated meshes by fill color, preserving first-appearance order.
    // Shapes without a solid fill (gradients, no fill) share a sentinel key.
    constexpr unsigned int NO_FILL_SENTINEL = 0xFFFFFFFFu;
    std::vector<unsigned int> color_order;
    std::map<unsigned int, std::vector<size_t>> color_to_indices;
    for (size_t i = 0; i < namedSolids.size(); i++) {
        if (stl[i].stats.number_of_facets == 0)
            continue;
        unsigned int key = namedSolids[i].has_fill ? (namedSolids[i].color & 0x00FFFFFFu) : NO_FILL_SENTINEL;
        if (color_to_indices.find(key) == color_to_indices.end())
            color_order.push_back(key);
        color_to_indices[key].push_back(i);
    }

    if (color_order.empty())
        return false;

    ModelObject *new_object = model->add_object();
    new_object->input_file  = path;

    int extruder_id = 1;
    for (unsigned int key : color_order) {
        TriangleMesh group_mesh;
        for (size_t idx : color_to_indices[key]) {
            TriangleMesh part_mesh;
            part_mesh.from_stl(stl[idx]);
            if (group_mesh.empty())
                group_mesh = std::move(part_mesh);
            else
                group_mesh.merge(part_mesh);
        }
        if (group_mesh.empty())
            continue;

        std::string vol_name;
        if (key == NO_FILL_SENTINEL) {
            vol_name = "no_fill";
        } else {
            // NanoSVG stores color as R|(G<<8)|(B<<16), so extract bytes in order
            unsigned int r = (key >>  0) & 0xFF;
            unsigned int g = (key >>  8) & 0xFF;
            unsigned int b = (key >> 16) & 0xFF;
            char buf[16];
            std::snprintf(buf, sizeof(buf), "#%02X%02X%02X", r, g, b);
            vol_name = buf;
        }

        ModelVolume *new_volume       = new_object->add_volume(std::move(group_mesh));
        new_volume->name              = vol_name;
        new_volume->source.input_file = path;
        new_volume->source.object_idx = (int) model->objects.size() - 1;
        new_volume->source.volume_idx = (int) new_object->volumes.size() - 1;
        new_volume->config.set("extruder", extruder_id++);
    }

    return true;
}
} // namespace Slic3r
