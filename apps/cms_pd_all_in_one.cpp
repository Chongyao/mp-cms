#include "STKS_local_update.hpp"
#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "eig.hpp"
#include "interface_modes.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "mesh_topo.hpp"
#include "partition_topology_check.hpp"
#include "save_spm.hpp"
//#include "laplace_3d.h"
#include "Eigen_ext.hpp"
#include "boost_program_options_helper.hpp"
#include "timer.hpp"
#include "vtk.h"
#include <boost/program_options.hpp>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fmt/ranges.h>
#include <set>
#include <spdlog/spdlog.h>
#include <tuple>
#include <unordered_map>

using namespace zcy;
namespace po = boost::program_options;

template <size_t NumVerts>
std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, NumVerts, Eigen::Dynamic>> read_mesh_impl(const std::string& filename)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, NumVerts, Eigen::Dynamic> cells;
    mesh_read_from_vtk<NumVerts, 3>(filename.c_str(), nods, cells, nullptr);
    spdlog::info("nods size: {} x {}", nods.rows(), nods.cols());
    spdlog::info("cells size: {} x {}", cells.rows(), cells.cols());
    return { nods, cells.template cast<size_t>() };
}

std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic>> read_mesh(const std::string& filename, VTK_CELL_TYPE cell_type)
{
    switch (cell_type) {
    case VTK_CELL_TYPE::TRIANGLE: {
        auto [nods, cells] = read_mesh_impl<3>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic };
    }
    case VTK_CELL_TYPE::TETRA: {
        auto [nods, cells] = read_mesh_impl<4>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic };
    }
    case VTK_CELL_TYPE::HEXAHEDRON: {
        auto [nods, cells] = read_mesh_impl<8>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic };
    }
    default:
        spdlog::error("Unsupported cell type: {}", cell_type_2_str(cell_type));
        throw std::runtime_error("Unsupported cell type");
    }
}

void compute_interior_modes(const cms_partition& part, const arg_eigen_solver_options& eigen_opts, const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, std::vector<Modes>& modes, bool parallel = false)
{
    size_t num_substructures = part.offset.size() - 2;
    size_t start_idx = modes.size();
    modes.resize(start_idx + num_substructures);

    if (parallel && num_substructures > 1) {
        spdlog::info("Parallel interior modes computation enabled ({} substructures)", num_substructures);
#pragma omp parallel for schedule(dynamic)
        for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
            std::span<const size_t> substructure(part.order.data() + part.offset[sub_id], part.offset[sub_id + 1] - part.offset[sub_id]);
            Modes m;
            Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
            Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);
            solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
            m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
            modes[start_idx + sub_id] = std::move(m);
        }
    } else {
        for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
            zcy::TIMING::TIC(fmt::format("interior modes of sub {}", sub_id), true);
            std::span<const size_t> substructure(part.order.data() + part.offset[sub_id], part.offset[sub_id + 1] - part.offset[sub_id]);
            Modes m;
            Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
            Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);
            solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
            m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
            modes[start_idx + sub_id] = std::move(m);
            zcy::TIMING::TOC(fmt::format("interior modes of sub {}", sub_id), true);
        }
    }
    for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
        spdlog::info("top 20 eig values of {}", sub_id);
        std::cout << modes[start_idx + sub_id].vals.transpose() << "\n";
    }
}

void write_eigenvectors_to_vtk(
    const Eigen::MatrixXd& eig_vecs,
    const Eigen::VectorXd& eig_vals,
    const std::vector<Modes>& modes,
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& nodes,
    const Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic>& cells,
    const Eigen::SparseMatrix<double>& K,
    VTK_CELL_TYPE cell_type,
    const std::string& output_path,
    const std::string& filename = "eigenvectors.vtk",
    size_t num_eigs_to_write = 10)
{
    spdlog::info("Writing eigenvectors to VTK file...");
    size_t num_nodes = nodes.cols();
    num_eigs_to_write = std::min(static_cast<size_t>(eig_vecs.cols()), num_eigs_to_write);

    // Determine if this is a scalar field (1 DOF per node) or vector field (3 DOFs per node)
    size_t total_dofs = K.rows();
    size_t dofs_per_node = total_dofs / num_nodes;
    bool is_vector_field = (dofs_per_node == 3);

    // Get number of vertices per cell from cell type
    size_t num_verts_per_cell = cells.rows();
    spdlog::info("Mesh type: {} vertices per cell, cell type: {}", num_verts_per_cell, cell_type_2_str(cell_type));

    // Open single VTK file for all eigenvectors
    std::string vtk_filename = fmt::format("{}/{}", output_path, filename);
    std::ofstream ofs(vtk_filename);
    if (!ofs.is_open()) {
        spdlog::error("Failed to open file: {}", vtk_filename);
        return;
    }

    // Write mesh topology once
    elements2vtk(ofs, nodes.data(), nodes.cols(), cells.data(), cells.cols(), num_verts_per_cell, static_cast<size_t>(cell_type));

    // Write all eigenvectors as separate fields in the same file
    for (size_t eig_id = 0; eig_id < num_eigs_to_write; ++eig_id) {
        // Reconstruct full eigenvector from reduced eigenvector using modes
        Eigen::VectorXd full_eig_vec = Eigen::VectorXd::Zero(total_dofs);
        Eigen::VectorXd reduced_eig_vec = eig_vecs.col(eig_id);

        size_t offset = 0;
        for (const auto& mode : modes) {
            size_t mode_size = mode.modes.cols();
            Eigen::VectorXd mode_coeffs = reduced_eig_vec.segment(offset, mode_size);
            Eigen::VectorXd local_contribution = mode.modes * mode_coeffs;

            for (size_t i = 0; i < mode.ids.size(); ++i) {
                full_eig_vec(mode.ids[i]) += local_contribution(i);
            }
            offset += mode_size;
        }

        // Write eigenvector data
        bool is_append = (eig_id != 0); // First field needs POINT_DATA header
        if (is_vector_field) {
            Eigen::VectorXd vec_field(3 * num_nodes);
            for (size_t i = 0; i < num_nodes; ++i) {
                vec_field(3 * i + 0) = full_eig_vec(i * 3 + 0);
                vec_field(3 * i + 1) = full_eig_vec(i * 3 + 1);
                vec_field(3 * i + 2) = full_eig_vec(i * 3 + 2);
            }
            point_data_vector(is_append, ofs, vec_field.data(), num_nodes, fmt::format("eigenmode_{}", eig_id).c_str());
        } else {
            point_data_scalar(is_append, ofs, full_eig_vec.data(), num_nodes, fmt::format("eigenmode_{}", eig_id).c_str());
        }
    }

    ofs.close();
    spdlog::info("Written {} eigenvectors to {} ({})", num_eigs_to_write, vtk_filename, is_vector_field ? "vector field" : "scalar field");
}

// Write substructure modes to VTK files
// Each substructure gets its own VTK file with its mesh and mode shapes
void write_substructure_modes_to_vtk(
    const std::vector<Modes>& modes,
    const std::vector<cms_partition>& partitions,
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& nodes,
    const Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic>& cells,
    const Eigen::SparseMatrix<double>& K,
    VTK_CELL_TYPE cell_type,
    const std::string& output_dir,
    const std::string& prefix = "substructure_modes",
    size_t num_modes_to_write = 5)
{
    namespace fs = std::filesystem;
    fs::create_directories(output_dir);

    size_t num_nodes = nodes.cols();
    size_t total_dofs = K.rows();
    size_t dofs_per_node = total_dofs / num_nodes;
    bool is_vector_field = (dofs_per_node == 3);
    size_t num_verts_per_cell = cells.rows();

    spdlog::info("Writing substructure modes to VTK files...");
    spdlog::info("  DOFs per node: {}, is_vector_field: {}", dofs_per_node, is_vector_field);

    for (size_t mode_idx = 0; mode_idx < modes.size(); ++mode_idx) {
        const auto& mode = modes[mode_idx];
        if (mode.ids.empty() || mode.modes.cols() == 0)
            continue;

        // Determine which partition and substructure this mode belongs to
        std::string part_name;
        size_t sub_id = 0;
        size_t current_offset = 0;
        for (size_t p = 0; p < partitions.size(); ++p) {
            size_t num_subs = partitions[p].offset.size() - 2;
            if (mode_idx < current_offset + num_subs) {
                part_name = (p == 0) ? "primal" : "dual";
                sub_id = mode_idx - current_offset;
                break;
            }
            current_offset += num_subs;
        }

        // Find nodes that belong to this substructure
        std::set<size_t> node_set;
        for (size_t dof : mode.ids) {
            node_set.insert(dof / dofs_per_node);
        }
        std::vector<size_t> sub_nodes(node_set.begin(), node_set.end());

        // Create node index mapping: global -> local
        std::unordered_map<size_t, size_t> node_g2l;
        for (size_t i = 0; i < sub_nodes.size(); ++i) {
            node_g2l[sub_nodes[i]] = i;
        }

        // Extract cells that have all vertices in this substructure
        std::vector<std::vector<size_t>> sub_cells;
        for (Eigen::Index c = 0; c < cells.cols(); ++c) {
            bool all_in_sub = true;
            for (size_t v = 0; v < num_verts_per_cell; ++v) {
                if (node_g2l.find(cells(v, c)) == node_g2l.end()) {
                    all_in_sub = false;
                    break;
                }
            }
            if (all_in_sub) {
                std::vector<size_t> cell_local(num_verts_per_cell);
                for (size_t v = 0; v < num_verts_per_cell; ++v) {
                    cell_local[v] = node_g2l[cells(v, c)];
                }
                sub_cells.push_back(cell_local);
            }
        }

        if (sub_cells.empty())
            continue;

        // Create local nodes matrix
        Eigen::Matrix<double, 3, Eigen::Dynamic> local_nodes(3, sub_nodes.size());
        for (size_t i = 0; i < sub_nodes.size(); ++i) {
            local_nodes.col(i) = nodes.col(sub_nodes[i]);
        }

        // Create local cells matrix
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> local_cells(num_verts_per_cell, sub_cells.size());
        for (size_t c = 0; c < sub_cells.size(); ++c) {
            for (size_t v = 0; v < num_verts_per_cell; ++v) {
                local_cells(v, c) = sub_cells[c][v];
            }
        }

        // Write VTK file for this substructure
        std::string vtk_filename = fmt::format("{}/{}_{}_sub{}.vtk", output_dir, prefix, part_name, sub_id);
        std::ofstream ofs(vtk_filename);
        if (!ofs.is_open()) {
            spdlog::error("Failed to open file: {}", vtk_filename);
            continue;
        }

        elements2vtk(ofs, local_nodes.data(), local_nodes.cols(), local_cells.data(), local_cells.cols(), num_verts_per_cell, static_cast<size_t>(cell_type));

        // Write modes as point data
        size_t modes_to_write = std::min(num_modes_to_write, static_cast<size_t>(mode.modes.cols()));
        for (size_t m = 0; m < modes_to_write; ++m) {
            // Expand mode to full DOF space then extract for this substructure
            Eigen::VectorXd mode_vec = mode.modes.col(m);

            // Create DOF-to-local-index mapping
            std::unordered_map<size_t, size_t> dof_to_local;
            for (size_t i = 0; i < mode.ids.size(); ++i) {
                dof_to_local[mode.ids[i]] = i;
            }

            bool is_append = (m > 0);
            if (is_vector_field) {
                Eigen::VectorXd vec_field(3 * sub_nodes.size());
                vec_field.setZero();
                for (size_t i = 0; i < sub_nodes.size(); ++i) {
                    size_t global_node = sub_nodes[i];
                    for (size_t d = 0; d < 3; ++d) {
                        size_t global_dof = global_node * 3 + d;
                        auto it = dof_to_local.find(global_dof);
                        if (it != dof_to_local.end()) {
                            vec_field(3 * i + d) = mode_vec(it->second);
                        }
                    }
                }
                point_data_vector(is_append, ofs, vec_field.data(), sub_nodes.size(), fmt::format("mode_{}", m).c_str());
            } else {
                Eigen::VectorXd scalar_field(sub_nodes.size());
                scalar_field.setZero();
                for (size_t i = 0; i < sub_nodes.size(); ++i) {
                    size_t global_node = sub_nodes[i];
                    auto it = dof_to_local.find(global_node);
                    if (it != dof_to_local.end()) {
                        scalar_field(i) = mode_vec(it->second);
                    }
                }
                point_data_scalar(is_append, ofs, scalar_field.data(), sub_nodes.size(), fmt::format("mode_{}", m).c_str());
            }
        }

        ofs.close();
        spdlog::info("Written {} modes for {} sub {} to {}", modes_to_write, part_name, sub_id, vtk_filename);
    }
}

struct arg_options {
    std::string mesh_path;
    std::string primal_partition_path;
    std::string dual_partition_path;
    std::string interior_modes_dir;
    std::string interface_modes_dir;
    std::string reduced_mat_path;
    std::string matrix_path;
    std::string cell_type_str;
    std::string vtk_output_dir;
    arg_eigen_solver_options eigen_opts;
    size_t nep = 0;
    unsigned int num_zero_eigs = 0;
    bool write_substructure_modes = false;
    double mu = 0.0;
    double sigma = 0.0;

    arg_options(int argc, char** argv)
    {
        po::options_description desc("Allowed options");
        desc.add_options()("mesh", po::value<std::string>(&mesh_path)->required(), "path of mesh")("primal-partition", po::value<std::string>(&primal_partition_path)->required(), "path of primal partition")("dual-partition", po::value<std::string>(&dual_partition_path)->required(), "path of dual partition")("interface-modes-dir", po::value<std::string>(&interface_modes_dir)->required(), "path of interface modes")("interior-modes-dir", po::value<std::string>(&interior_modes_dir)->required(), "path of interior modes")("nep", po::value<size_t>(&nep)->required(), "number of eigen modes of each substructure")("reduced-mat", po::value<std::string>(&reduced_mat_path)->required(), "path of reduced matrix")("matrix-path", po::value<std::string>(&matrix_path)->required(), "path of matrix pencil")("cell-type", po::value<std::string>(&cell_type_str)->required(), "cell type: TRIANGLE, TETRA, or HEXAHEDRON")("vtk-output-dir", po::value<std::string>(&vtk_output_dir)->default_value("."), "output directory for VTK files")("num-zero-eigs", po::value<unsigned int>(&num_zero_eigs), "number of zero eigen values, default to 0.")("write-sub-modes", po::bool_switch(&write_substructure_modes), "write substructure modes to VTK files")("mu", po::value<double>(&mu)->default_value(0.0), "regularization parameter mu for K (default: 0)")("sigma", po::value<double>(&sigma)->default_value(0.0), "regularization parameter sigma for M (default: 0)");
        add_options(desc, eigen_opts);
        auto vm = gen_vm(argc, argv, desc);
        parse_vm(vm, eigen_opts);

        // for (int i = 0; argc; i++) {
        //     std::cout << argv[i] << " ";
        // }
        // std::cout << "\n";
    }
};
int main(int argc, char** argv)
{
    arg_options args(argc, argv);

    // Parse cell type first as it's needed for mesh reading
    VTK_CELL_TYPE cell_type = string_2_cell_type(args.cell_type_str);

    auto [nodes, cells] = read_mesh(args.mesh_path, cell_type);
    cms_partition primal_part = read_partition(args.primal_partition_path),
                  dual_part = read_partition(args.dual_partition_path);

    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/K_ele.csc", args.matrix_path).c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/M_ele.csc", args.matrix_path).c_str(), M);
    // Eigen::SparseMatrix<double> K, M;
    // LaplaceBeltrami3DTriangleMesh<Eigen::ColMajor>(nodes, cells.cast<int>(), K, M);

    primal_part.set_blockwise_boundary(K);
    dual_part.set_blockwise_boundary(K);

    spdlog::info("Checking partition topology...");
    int fd = (cell_type == VTK_CELL_TYPE::TRIANGLE || cell_type == VTK_CELL_TYPE::TETRA || cell_type == VTK_CELL_TYPE::HEXAHEDRON) ? 3 : 1;

    auto primal_topo_result = (fd == 3)
        ? check_partition_connectivity<3>(K, primal_part.order, primal_part.offset)
        : check_partition_connectivity<1>(K, primal_part.order, primal_part.offset);

    auto dual_topo_result = (fd == 3)
        ? check_partition_connectivity<3>(K, dual_part.order, dual_part.offset)
        : check_partition_connectivity<1>(K, dual_part.order, dual_part.offset);

    if (!primal_topo_result.all_connected) {
        spdlog::error("Primal partition has disconnected substructures!");
        spdlog::error("This indicates the partition cut created isolated regions within substructures.");
        spdlog::error("Consider adjusting partition parameters or using a different algorithm.");
        return 1;
    }

    if (!dual_topo_result.all_connected) {
        spdlog::error("Dual partition has disconnected substructures!");
        spdlog::error("This indicates the partition cut created isolated regions within substructures.");
        spdlog::error("Consider adjusting partition parameters or using a different algorithm.");
        return 1;
    }

    spdlog::info("Partition topology check passed: all substructures are connected.");

    // compute all the interior modes and save
    std::vector<Modes> interior_modes;
    zcy::TIMING::TIC("compute_interior_modes", true);
    auto eigen_opts = args.eigen_opts;
    eigen_opts.neig = args.nep;

    // Check environment variable for parallel substructure eigensolve
    bool parallel_sub_eig = false;
    if (const char* env = std::getenv("CMS_PARALLEL_SUB_EIG")) {
        parallel_sub_eig = (std::string(env) == "1");
    }

    compute_interior_modes(primal_part, eigen_opts, K, M, interior_modes, parallel_sub_eig);
    compute_interior_modes(dual_part, eigen_opts, K, M, interior_modes, parallel_sub_eig);
    zcy::TIMING::TOC("compute_interior_modes", true);

    spdlog::info("Computed {} interior modes.", interior_modes.size());
    write_all_modes(args.interior_modes_dir, interior_modes);

    // SE free modes
    zcy::TIMING::TIC("compute_interface_modes", true);
    auto iMs = generate_interface_modes_input(std::vector<cms_partition> { primal_part, dual_part }, interior_modes);
#pragma omp parallel for
    for (auto& input : iMs) {
        input.bnd_field_ = solve_boundary_modes(input.inner_ids_, input.boundary_ids_, K, input.bnd_field_);
    }
    auto interface_modes = couple_interface_mdoes(iMs);
    zcy::TIMING::TOC("compute_interface_modes", true);
    write_all_interface_modes(args.interface_modes_dir, iMs);

    // STKS
    std::vector<Modes> modes;
    {
        // write_modes_to_vtk("gt-interior", interior_modes, nodes, cells);
        // write_modes_to_vtk("gt-interface", interface_modes, nodes, cells);

        modes.reserve(interior_modes.size() + interface_modes.size());
        modes.insert(modes.end(), interior_modes.begin(), interior_modes.end());
        modes.insert(modes.end(), interface_modes.begin(), interface_modes.end());
    }

    zcy::TIMING::TIC("compute reduced STKS", true);
    ReducedMatrixUpdater redMat;
    std::vector<bool> is_dirty(modes.size(), false);
    auto [reduced_K, reduced_M] = redMat.compute(K, M, modes, is_dirty);
    // auto [reduced_K, reduced_M] = computeReduceMatrixByBlockMatrix(K, M, modes, 1e-12);
    zcy::TIMING::TOC("compute reduced STKS", true);
    // std::cout << Eigen::MatrixXd(reduced_K) << "\n";

    // save reduced matrices
    redMat.save(args.reduced_mat_path);

    // solve reduced eigen value problem
    Eigen::MatrixXd eig_vecs;
    Eigen::VectorXd eig_vals;
    zcy::TIMING::TIC("solve reduced eigenvalue problem", true);
    double t_solve = 0, mu = args.mu, sigma = args.sigma;
    solve_reduced_system_with_regularization_opt(reduced_K, reduced_M, args.eigen_opts.neig, args.eigen_opts.threshold, eig_vals, eig_vecs, t_solve, mu, sigma, args.num_zero_eigs, 1000);

    zcy::TIMING::TOC("solve reduced eigenvalue problem", true);

    std::cout << eig_vals.transpose() << "\n";

    // Write eigenvectors to VTK
    std::filesystem::create_directories(args.vtk_output_dir);
    write_eigenvectors_to_vtk(eig_vecs, eig_vals, modes, nodes, cells, K, cell_type, args.vtk_output_dir);

    // Optionally write substructure modes to VTK
    if (args.write_substructure_modes) {
        std::vector<cms_partition> partitions = { primal_part, dual_part };
        write_substructure_modes_to_vtk(interior_modes, partitions, nodes, cells, K, cell_type, args.vtk_output_dir, "interior_modes", 20);
        write_substructure_modes_to_vtk(interface_modes, partitions, nodes, cells, K, cell_type, args.vtk_output_dir, "interface_modes", 20);
    }

    zcy::TIMING::print();
    spdlog::info("Total time cost: {} seconds.", zcy::TIMING::total_time_cost());

    return 0;
}
