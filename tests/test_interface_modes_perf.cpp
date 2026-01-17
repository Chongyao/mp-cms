#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "interface_modes.hpp"
#include "save_spm.hpp"
#include "timer.hpp"
#include <spdlog/spdlog.h>
#include <iostream>
#include <vector>
#include <filesystem>
#include <numeric>

using namespace zcy;

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <matrix_dir> <partition_dir> <interior_modes_dir>" << std::endl;
        return 1;
    }

    std::string matrix_dir = argv[1];
    std::string part_dir = argv[2];
    std::string interior_dir = argv[3];

    // 1. Load Matrix
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K;
    try {
        zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>((matrix_dir + "/K_ele.csc").c_str(), K);
    } catch (const std::exception& e) {
        spdlog::error("Failed to load matrix: {}", e.what());
        return 1;
    }
    spdlog::info("Loaded K: {} x {}, nnz: {}", K.rows(), K.cols(), K.nonZeros());

    // 2. Load Partitions
    // Assuming Partition_1_4_1_p.partition exists as per previous run
    std::string primal_path = part_dir + "/Partition_1_4_1_p.partition";
    std::string dual_path = part_dir + "/Partition_1_4_1_d.partition";
    
    if (!std::filesystem::exists(primal_path) || !std::filesystem::exists(dual_path)) {
        spdlog::error("Partition files not found. Expected 1_4_1.");
        return 1;
    }

    cms_partition primal_part = read_partition(primal_path);
    cms_partition dual_part = read_partition(dual_path);
    
    primal_part.set_blockwise_boundary(K);
    dual_part.set_blockwise_boundary(K);

    // 3. Load Interior Modes
    auto interior_modes = read_all_modes(interior_dir);
    spdlog::info("Loaded {} interior modes", interior_modes.size());

    // 4. Generate Interface Inputs
    auto iMs = generate_interface_modes_input({primal_part, dual_part}, interior_modes);
    spdlog::info("Generated {} interface mode tasks", iMs.size());

    // 5. Benchmark Loop - Original
    auto iMs_orig = iMs; // Copy for original benchmark
    zcy::TIMING::TIC("solve_boundary_modes_orig");
    double total_norm_orig = 0.0;
    
    #pragma omp parallel for reduction(+:total_norm_orig)
    for (size_t i = 0; i < iMs_orig.size(); ++i) {
        auto& input = iMs_orig[i];
        input.bnd_field_ = solve_boundary_modes(input.inner_ids_, input.boundary_ids_, K, input.bnd_field_);
        total_norm_orig += input.bnd_field_.norm();
    }
    
    double elapsed_orig = zcy::TIMING::TOC("solve_boundary_modes_orig");
    spdlog::info("Original Time: {} s", elapsed_orig);
    spdlog::info("Original CheckSum: {:.10f}", total_norm_orig);

    // 6. Benchmark Loop - Grouped
    auto iMs_grouped = iMs; // Copy for grouped benchmark
    zcy::TIMING::TIC("solve_boundary_modes_grouped");
    
    solve_boundary_modes_grouped(iMs_grouped, K);
    
    double elapsed_grouped = zcy::TIMING::TOC("solve_boundary_modes_grouped");
    
    double total_norm_grouped = 0.0;
    for(const auto& input : iMs_grouped) {
        total_norm_grouped += input.bnd_field_.norm();
    }

    spdlog::info("Grouped Time: {} s", elapsed_grouped);
    spdlog::info("Grouped CheckSum: {:.10f}", total_norm_grouped);
    
    if (std::abs(total_norm_orig - total_norm_grouped) > 1e-6) {
        spdlog::error("Checksum mismatch (grouped)!");
        return 1;
    }
    spdlog::info("Speedup (Grouped): {:.2f}x", elapsed_orig / elapsed_grouped);

    // 7. Benchmark Loop - Grouped + Chunked Solve
    auto iMs_chunked = iMs; // Copy for chunked benchmark
    zcy::TIMING::TIC("solve_boundary_modes_chunked");
    
    solve_boundary_modes_grouped_chunked(iMs_chunked, K, 8); // Use 8 chunks as determined optimal in test_batch_solve_perf
    
    double elapsed_chunked = zcy::TIMING::TOC("solve_boundary_modes_chunked");
    
    double total_norm_chunked = 0.0;
    for(const auto& input : iMs_chunked) {
        total_norm_chunked += input.bnd_field_.norm();
    }

    spdlog::info("Chunked Time: {} s", elapsed_chunked);
    spdlog::info("Chunked CheckSum: {:.10f}", total_norm_chunked);
    
    if (std::abs(total_norm_orig - total_norm_chunked) > 1e-6) {
        spdlog::error("Checksum mismatch (chunked)!");
        return 1;
    }
    spdlog::info("Speedup (Chunked): {:.2f}x", elapsed_orig / elapsed_chunked);

    return 0;
}
