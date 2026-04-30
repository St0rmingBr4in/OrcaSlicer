#pragma once
#include <functional>
#include <string>

namespace Slic3r {
class Model;

// Progress callback: (current_shape, total_shapes, cancel_flag).
// Set cancel = true to abort the import early.
using LoadSvgProgressFn = std::function<void(int current, int total, bool &cancel)>;

extern bool load_svg(const char *path, Model *model, std::string &message,
                     LoadSvgProgressFn progress = nullptr);

}; // namespace Slic3r
