#ifndef ZCY_UTIL_TOOLS_HPP
#define ZCY_UTIL_TOOLS_HPP

#include <Eigen/Core>
#include <Eigen/Sparse>
#include <span>
#include <stddef.h>
#include <memory>
#include <vector>

namespace zcy {
//
bool have_intersection(const std::span<const size_t>& range1, const std::span<const size_t>& range2);

template <typename derived, typename base>
auto static_vector_of_pointer_cast(std::vector<std::shared_ptr<base>>&& vs)
{
    std::vector<std::shared_ptr<derived>> vs_out(vs.size());
    for (size_t i = 0; i < vs.size(); ++i) {
        vs_out[i] = std::static_pointer_cast<derived>(vs[i]);
    }
    return vs_out;
}

}

#endif
