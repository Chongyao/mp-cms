#include "cms_io.hpp"
#include "eig.hpp"
#include <iostream>
#include <vector>
#include <filesystem>
#include <cmath>
#include <spdlog/spdlog.h>
#include <Eigen/Core>
#include <fmt/ostream.h>

namespace fs = std::filesystem;

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <interior_modes_dir>" << std::endl;
        return 1;
    }
    
    std::string modes_dir = argv[1];
    
    std::vector<zcy::Modes> modes = zcy::read_all_modes(modes_dir);
    
    if (modes.empty()) {
        spdlog::error("No modes found in {}", modes_dir);
        return 1;
    }
    
    spdlog::info("Loaded {} modes files.", modes.size());
    
    const zcy::Modes* ref_mode = nullptr;
    int ref_idx = -1;
    
    for(size_t i=0; i<modes.size(); ++i) {
        if (modes[i].vals.size() > 0) {
            ref_mode = &modes[i];
            ref_idx = i;
            break;
        }
    }
    
    if (!ref_mode) {
        spdlog::error("All modes are empty!");
        return 1;
    }
    
    spdlog::info("Using mode {} as reference.", ref_idx);
    std::cout << "Reference Eigenvalues (head 5):\n" << ref_mode->vals.head(5).transpose() << std::endl;
    
    double max_diff_total = 0.0;
    int identical_count = 0;
    
    for (size_t i = 0; i < modes.size(); ++i) {
        if (i == ref_idx) {
            identical_count++;
            continue;
        }
        if (modes[i].vals.size() == 0) continue;
        
        if (modes[i].vals.size() != ref_mode->vals.size()) {
            spdlog::warn("Mode {} has different size ({}) than reference ({})", i, modes[i].vals.size(), ref_mode->vals.size());
            continue;
        }
        
        double diff = (modes[i].vals - ref_mode->vals).cwiseAbs().maxCoeff();
        double max_val = ref_mode->vals.cwiseAbs().maxCoeff();
        double rel_diff = (max_val > 1e-10) ? diff / max_val : diff;
        
        if (rel_diff < 1e-5) {
            spdlog::info("Mode {} matches reference (diff: {:.2e})", i, diff);
            identical_count++;
        } else {
            spdlog::warn("Mode {} differs from reference (diff: {:.2e}, rel: {:.2e})", i, diff, rel_diff);
            std::cout << "  Vals: " << modes[i].vals.head(5).transpose() << std::endl;
        }
        max_diff_total = std::max(max_diff_total, diff);
    }
    
    if (identical_count == modes.size()) {
        spdlog::info("SUCCESS: All {} substructures have identical eigenvalues! (Max diff: {:.2e})", identical_count, max_diff_total);
    } else {
        spdlog::warn("WARNING: Only {}/{} substructures are identical.", identical_count, modes.size());
    }
    
    return 0;
}
