#include "tools.hpp"

namespace zcy {

bool have_intersection(const std::span<const size_t>& range1, const std::span<const size_t>& range2)
{
    auto it1 = range1.begin();
    auto it2 = range2.begin();
    while (it1 != range1.end() && it2 != range2.end()) {
        if (*it1 < *it2) {
            ++it1;
        } else if (*it2 < *it1) {
            ++it2;
        } else {
            return true; // Found common element
        }
    }
    return false;
}

}
