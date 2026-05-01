#pragma once
#include <functional>
#include <string>
#include <vector>

namespace Slic3r {
class Model;

// Progress callback: (current_shape, total_shapes, cancel_flag).
// Set cancel = true to abort the import early.
using LoadSvgProgressFn = std::function<void(int current, int total, bool &cancel)>;

// Maximum number of distinct fill colors allowed at the same Z-height.
// Set this before calling load_svg to control color stacking behavior (default 4).
extern int    g_svg_max_concurrent_colors;
// Base extrusion height (mm) for the first color layer (default 10 mm).
extern double g_svg_base_height;
// Z increment (mm) between stacked color layers (default 0.2 mm).
extern double g_svg_z_step;

// Quick pre-scan: returns unique fill/stroke colors as "#RRGGBB" strings, in document order.
// No geometry is built — use this to populate the import dialog before calling load_svg.
extern std::vector<std::string> svg_collect_unique_colors(const char *path);

extern bool load_svg(const char *path, Model *model, std::string &message,
                     LoadSvgProgressFn progress = nullptr);

}; // namespace Slic3r
