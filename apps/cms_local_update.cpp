#include "STKS_local_update.hpp"
#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "eig.hpp"
#include "interface_modes.hpp"
#include "local_update.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "mesh_topo.hpp"
// #include "eigen_io.hpp"
#include "save_spm.hpp"
#include "Eigen_ext.hpp"
#include "boost_program_options_helper.hpp"
#include "timer.hpp"
#include "vtk.h"
#include <boost/program_options.hpp>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fmt/ranges.h>
#include <spdlog/spdlog.h>
#define CHECK 0

namespace po = boost::program_options;
using namespace zcy;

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

std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic>> read_mesh_by_cell_type(const std::string& filename, VTK_CELL_TYPE cell_type)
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

void compute_interior_modes(const cms_partition& part, const arg_eigen_solver_options& eigen_opts, const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, std::vector<Modes>& modes)
{
    size_t num_substructures = part.offset.size() - 2;
    for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
        std::span<const size_t> substructure(part.order.data() + part.offset[sub_id], part.offset[sub_id + 1] - part.offset[sub_id]);
        Modes m;
        Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
        Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);
        solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
        // double t_solve = 0, mu = 0, sigma = 0;
        // solve_reduced_system_with_regularization_opt<Eigen::SparseMatrix<double>>(Kii, Mii, eigen_opts.neig, eigen_opts.threshold, m.vals, m.modes, t_solve, mu, sigma);
        // std::cout << m.vals.topRows(10).transpose() << "\n";
        m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
        modes.push_back(std::move(m));
    }
}
std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, 3, Eigen::Dynamic>, Eigen::VectorXi> read_mesh_with_origin_ids(const std::string& filename)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, 3, Eigen::Dynamic> cells;
    Eigen::VectorXi point_ids;
    mesh_read_from_vtk<3, 3>(filename.c_str(), nods, cells, &point_ids);
    spdlog::info("nods size: {} x {}", nods.rows(), nods.cols());
    spdlog::info("cells size: {} x {}", cells.rows(), cells.cols());
    spdlog::info("point_ids size: {}", point_ids.size());
    spdlog::info("max point id {}", point_ids.maxCoeff());
    return { nods, cells.cast<size_t>(), point_ids };
}

template <size_t NumVerts>
std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, NumVerts, Eigen::Dynamic>, Eigen::VectorXi> read_mesh_with_origin_ids_impl(const std::string& filename)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, NumVerts, Eigen::Dynamic> cells;
    Eigen::VectorXi point_ids;
    mesh_read_from_vtk<NumVerts, 3>(filename.c_str(), nods, cells, &point_ids);
    spdlog::info("nods size: {} x {}", nods.rows(), nods.cols());
    spdlog::info("cells size: {} x {}", cells.rows(), cells.cols());
    spdlog::info("point_ids size: {}", point_ids.size());
    spdlog::info("max point id {}", point_ids.maxCoeff());
    return { nods, cells.template cast<size_t>(), point_ids };
}

std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic>, Eigen::VectorXi> read_mesh_with_origin_ids_by_cell_type(const std::string& filename, VTK_CELL_TYPE cell_type)
{
    switch (cell_type) {
    case VTK_CELL_TYPE::TRIANGLE: {
        auto [nods, cells, point_ids] = read_mesh_with_origin_ids_impl<3>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic, point_ids };
    }
    case VTK_CELL_TYPE::TETRA: {
        auto [nods, cells, point_ids] = read_mesh_with_origin_ids_impl<4>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic, point_ids };
    }
    case VTK_CELL_TYPE::HEXAHEDRON: {
        auto [nods, cells, point_ids] = read_mesh_with_origin_ids_impl<8>(filename);
        Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> cells_dynamic = cells;
        return { nods, cells_dynamic, point_ids };
    }
    default:
        spdlog::error("Unsupported cell type: {}", cell_type_2_str(cell_type));
        throw std::runtime_error("Unsupported cell type");
    }
}

std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, 3, Eigen::Dynamic>> read_mesh(const std::string& filename)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, 3, Eigen::Dynamic> cells;
    mesh_read_from_vtk<3, 3>(filename.c_str(), nods, cells, nullptr);
    spdlog::info("nods size: {} x {}", nods.rows(), nods.cols());
    spdlog::info("cells size: {} x {}", cells.rows(), cells.cols());
    return { nods, cells.cast<size_t>() };
}

std::vector<bool> get_interface_modes_to_be_updated(const std::vector<interfaceModes>& all_tasks, const std::vector<size_t>& primal_sub4up_ids, const std::vector<size_t>& dual_sub4up_ids)
{

    std::vector<bool> needs_update(all_tasks.size(), false);
    auto is_dirty = [&](size_t part_id, size_t sub_id) {
        const auto& ids = (part_id == 0) ? primal_sub4up_ids : dual_sub4up_ids;
        if (part_id > 1)
            spdlog::error("number of partitions more than two.");
        return std::find(ids.begin(), ids.end(), sub_id) != ids.end();
    };

    for (size_t i = 0; i < all_tasks.size(); ++i) {
        const auto& task = all_tasks[i];
        if (is_dirty(task.excitation_partition_id_, task.excitation_substructure_id_) || is_dirty(task.response_partition_id, task.response_substructure_id)) {
            needs_update[i] = true;
        }
    }
    return needs_update;
}

void update_interior_modes(
    std::vector<Modes>& interior_modes,
    const std::vector<size_t>& primal_sub4up_ids,
    const std::vector<size_t>& dual_sub4up_ids,
    const std::vector<cms_res_map>& primal_submaps,
    const std::vector<cms_res_map>& dual_submaps,
    const cms_partition& new_primal_part,
    const cms_partition& new_dual_part,
    const arg_eigen_solver_options& eigen_opts,
    const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& M)
{
    size_t num_primal_sub4up = primal_sub4up_ids.size();
    size_t num_dual_sub4up = dual_sub4up_ids.size();
    size_t total_num_sub4up = num_primal_sub4up + num_dual_sub4up;
    spdlog::info("Total number of substructures to be updated: {}", total_num_sub4up);
    // deal with substructures only needs to change order of dofs
    auto change_order_of_DoFs = [](Modes* sub_modes,
                                    const std::vector<cms_res_map>& submaps, const cms_partition& new_part) {
        for (const auto& submap : submaps) {

            Modes& m = sub_modes[submap.old_sub_id];
            m.ids = std::vector<size_t>(new_part.order.begin() + new_part.offset[submap.new_sub_id], new_part.order.begin() + new_part.offset[submap.new_sub_id + 1]);
            if (submap.direct_copy) {
                spdlog::info("origin sub {} direct copy to new sub.", submap.old_sub_id, submap.new_sub_id);
            } else {
                m.modes = m.modes(submap.idmap, Eigen::all).eval();
            }
        }
    };

    size_t num_primal_subs = new_primal_part.offset.size() - 2;
    change_order_of_DoFs(interior_modes.data(), primal_submaps, new_primal_part);
    change_order_of_DoFs(interior_modes.data() + num_primal_subs, dual_submaps, new_dual_part);
    // deal with substructures needs to solve eigen value problem
    // Collect all substructures to update into a single list for potential parallel processing
    struct SubTask {
        Modes* sub_modes;
        size_t sub_id;
        const cms_partition* part;
    };
    std::vector<SubTask> all_tasks;
    for (auto sub_id : primal_sub4up_ids) {
        all_tasks.push_back({interior_modes.data(), sub_id, &new_primal_part});
    }
    for (auto sub_id : dual_sub4up_ids) {
        all_tasks.push_back({interior_modes.data() + num_primal_subs, sub_id, &new_dual_part});
    }

    // Enable parallel substructure eigensolve by default (can be disabled via CMS_PARALLEL_SUB_EIG=0)
    bool parallel_sub_eig = true;
    if (const char* env = std::getenv("CMS_PARALLEL_SUB_EIG")) {
        parallel_sub_eig = (std::string(env) != "0");
    }

    if (parallel_sub_eig && all_tasks.size() > 1) {
        spdlog::info("Parallel substructure eigensolve enabled ({} tasks)", all_tasks.size());
        #pragma omp parallel for schedule(dynamic) num_threads(all_tasks.size())
        for (size_t i = 0; i < all_tasks.size(); ++i) {
            const auto& task = all_tasks[i];
            Modes& m = task.sub_modes[task.sub_id];
            spdlog::info("sub id {} (parallel)", task.sub_id);
            std::span<const size_t> substructure(task.part->order.data() + task.part->offset[task.sub_id],
                                                  task.part->offset[task.sub_id + 1] - task.part->offset[task.sub_id]);
            Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
            Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);

            solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
            m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
            spdlog::info("Updated substructure {} with {} modes (parallel).", task.sub_id, m.modes.cols());
        }
    } else {
        // Sequential processing (original behavior)
        for (const auto& task : all_tasks) {
            zcy::TIMING::TIC(fmt::format("interior modes of sub {}", task.sub_id), true);

            Modes& m = task.sub_modes[task.sub_id];
            spdlog::info("sub id {}", task.sub_id);
            std::span<const size_t> substructure(task.part->order.data() + task.part->offset[task.sub_id],
                                                  task.part->offset[task.sub_id + 1] - task.part->offset[task.sub_id]);
            Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
            Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);

            solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
            m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
            spdlog::info("Updated substructure {} with {} modes.", task.sub_id, m.modes.cols());

            zcy::TIMING::TOC(fmt::format("interior modes of sub {}", task.sub_id), true);
        }
    }
}

struct arg_options {
    std::string origin_mesh_path;
    std::string new_mesh_path;
    std::string origin_primal_partition_path;
    std::string origin_dual_partition_path;
    std::string new_primal_partition_path;
    std::string new_dual_partition_path;
    std::string interface_modes_dir;

    std::string interior_modes_dir;
    std::string reduced_mat_path;
    int num_zero_eigs = 0;

    arg_eigen_solver_options eigen_opts;
    std::string matrix_path;
    std::string cell_type_str;
    std::string vtk_output_dir;

    double mu = 0.0;
    double sigma = 0.0;

    arg_options(int argc, char** argv)
    {
        po::options_description desc("Allowed options");
        desc.add_options()("origin-mesh", po::value<std::string>(&origin_mesh_path)->required(), "path of origin mesh")("new-mesh", po::value<std::string>(&new_mesh_path)->required(), "path of new mesh")("origin-primal-partition", po::value<std::string>(&origin_primal_partition_path)->required(), "path of origin primal partition")("origin-dual-partition", po::value<std::string>(&origin_dual_partition_path)->required(), "path of origin dual partition")("new-primal-partition", po::value<std::string>(&new_primal_partition_path)->required(), "path of new primal partition")("new-dual-partition", po::value<std::string>(&new_dual_partition_path)->required(), "path of new dual partition")("interface-modes-dir", po::value<std::string>(&interface_modes_dir)->required(), "path of interface modes")("reduced-mat", po::value<std::string>(&reduced_mat_path)->required(), "path of reduced matrix")("interior-modes-dir", po::value<std::string>(&interior_modes_dir)->required(), "path of interior modes")("num-zero-eigs", po::value<int>(&num_zero_eigs)->default_value(0), "number of zero eigen values.")("matrix-path", po::value<std::string>(&matrix_path)->required(), "path of matrix pencil")("cell-type", po::value<std::string>(&cell_type_str)->required(), "cell type: TRIANGLE, TETRA, or HEXAHEDRON")("vtk-output-dir", po::value<std::string>(&vtk_output_dir)->default_value("."), "output directory for VTK files")("mu", po::value<double>(&mu)->default_value(0.0), "regularization parameter mu for K (default: 0)")("sigma", po::value<double>(&sigma)->default_value(0.0), "regularization parameter sigma for M (default: 0)");
        add_options(desc, eigen_opts);
        auto vm = gen_vm(argc, argv, desc);
        parse_vm(vm, eigen_opts);
    }
};

int main(int argc, char** argv)
{
    arg_options args(argc, argv);

    std::map<std::string, double> time_cost;

    // Parse cell type first as it's needed for mesh reading
    VTK_CELL_TYPE cell_type = string_2_cell_type(args.cell_type_str);

    zcy::TIMING::TIC("read_meshes", true);
    auto [nodes_origin, cells_origin] = read_mesh_by_cell_type(args.origin_mesh_path, cell_type);
    auto [nods_new, cells_new, point_ids] = read_mesh_with_origin_ids_by_cell_type(args.new_mesh_path, cell_type);
    time_cost["read_meshes"] = zcy::TIMING::TOC("read_meshes", true);

    zcy::TIMING::TIC("read_partitions", true);
    cms_partition origin_primal_part = read_partition(args.origin_primal_partition_path),
                  origin_dual_part = read_partition(args.origin_dual_partition_path),
                  new_primal_part = read_partition(args.new_primal_partition_path),
                  new_dual_part = read_partition(args.new_dual_partition_path);
    time_cost["read_partitions"] = zcy::TIMING::TOC("read_partitions", true);

    zcy::TIMING::TIC("read_matrices", true);
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/K_ele.csc", args.matrix_path).c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/M_ele.csc", args.matrix_path).c_str(), M);
    time_cost["read_matrices"] = zcy::TIMING::TOC("read_matrices", true);

    int fd = K.rows() / nods_new.cols();

    zcy::TIMING::TIC("set_blockwise_boundary", true);
    // LaplaceBeltrami3DTriangleMesh<Eigen::ColMajor>(nods_new, cells_new.cast<int>(), K, M);
    new_dual_part.set_blockwise_boundary(K);
    new_primal_part.set_blockwise_boundary(K);
    time_cost["set_blockwise_boundary"] = zcy::TIMING::TOC("set_blockwise_boundary", true);

    std::vector<cms_res_map> primal_submaps, dual_submaps;
    std::vector<size_t> primal_sub4up_ids, dual_sub4up_ids;
    zcy::TIMING::TIC("preprocess_update_interior_mode", true);
    find_sub_4_update(
        origin_primal_part.order, origin_primal_part.offset,
        new_primal_part.order, new_primal_part.offset,
        std::vector<int>(point_ids.data(), point_ids.data() + point_ids.size()),
        primal_submaps, primal_sub4up_ids);
    find_sub_4_update(
        origin_dual_part.order, origin_dual_part.offset,
        new_dual_part.order, new_dual_part.offset,
        std::vector<int>(point_ids.data(), point_ids.data() + point_ids.size()),
        dual_submaps, dual_sub4up_ids);
    time_cost["preprocess_update_interior_mode"] = zcy::TIMING::TOC("preprocess_update_interior_mode", true);

    spdlog::info("Primal substructures to update: {}", primal_sub4up_ids);
    spdlog::info("Dual substructures to update: {}", dual_sub4up_ids);

    // load modes from files
    zcy::TIMING::TIC("read_interior_modes", true);
    auto interior_modes = read_all_modes(args.interior_modes_dir); // first primal then dual
    time_cost["read_interior_modes"] = zcy::TIMING::TOC("read_interior_modes", true);
    if (interior_modes.size() != (origin_primal_part.offset.size() - 2 + origin_dual_part.offset.size() - 2)) {
        spdlog::error("number of loaded substructure modes {} does not match the number of substructures in partitions {}.", interior_modes.size(), (origin_primal_part.offset.size() - 2 + origin_dual_part.offset.size() - 2));
        return -1;
    }
    zcy::TIMING::TIC("update interior modes", true);

    auto eigen_opts = args.eigen_opts;
    eigen_opts.neig = interior_modes[0].modes.cols();
    update_interior_modes(interior_modes, primal_sub4up_ids, dual_sub4up_ids, primal_submaps, dual_submaps, new_primal_part, new_dual_part, eigen_opts, K, M);
    time_cost["update interior modes"] = zcy::TIMING::TOC("update interior modes", true);

    // SE-free interface modes
    zcy::TIMING::TIC("read_interface_modes", true);
    auto iMs = read_all_interface_modes(args.interface_modes_dir); // iMs input
    time_cost["read_interface_modes"] = zcy::TIMING::TOC("read_interface_modes", true);
    std::vector<size_t> iMs_4up_ids;
    zcy::TIMING::TIC("update interface modes", true);
    zcy::TIMING::TIC("find_interface_modes_4_update", true);
    find_interface_modes_4_update_and_reorder(iMs, std::vector<int>(point_ids.data(), point_ids.data() + point_ids.size()), primal_sub4up_ids, dual_sub4up_ids, iMs_4up_ids, fd);
    zcy::TIMING::TOC("find_interface_modes_4_update", true);
    spdlog::info("Interface modes to update: {} / {}", iMs_4up_ids.size(), iMs.size());
    // assume partitions and substructures ids are not changed (only content/topology updated)
    zcy::TIMING::TIC("update_interface_modes_solve", true);
    update_interface_modes(iMs_4up_ids, iMs, new_primal_part, new_dual_part, interior_modes, K);
    zcy::TIMING::TOC("update_interface_modes_solve", true);
    zcy::TIMING::TIC("couple_interface_modes", true);
    auto interface_modes = couple_interface_modes_mark_dirty(iMs, std::nullopt, iMs_4up_ids);
    zcy::TIMING::TOC("couple_interface_modes", true);
    time_cost["update interface modes"] = zcy::TIMING::TOC("update interface modes", true);
#if CHECK
    {
        zcy::TIMING::TIC("compute_interface_modes", true);
        auto iMs_gt = generate_interface_modes_input(std::vector<cms_partition> { new_primal_part, new_dual_part }, interior_modes);
#pragma omp parallel for
        for (auto& input : iMs_gt) {
            input.bnd_field_ = solve_boundary_modes(input.inner_ids_, input.boundary_ids_, K, input.bnd_field_);
        }
        for (size_t i = 0; i < iMs_gt.size(); ++i) {
            spdlog::info("error of bnd modes {}", (iMs_gt[i].bnd_field_ - iMs[i].bnd_field_).norm());
        }

        auto interface_modes_gt = couple_interface_mdoes(iMs_gt);
        spdlog::info("interface modes size {} {}", interface_modes_gt.size(), interface_modes.size());
        for (size_t i = 0; i < interface_modes_gt.size(); ++i) {
            spdlog::info("error of interface modes {}: {}", i, (interface_modes[i].modes - interface_modes_gt[i].modes).norm());
        }

        interface_modes = interface_modes_gt;
    }
#endif

    std::vector<Modes> modes;
    {
        modes.reserve(interior_modes.size() + interface_modes.size());
        modes.insert(modes.end(), interior_modes.begin(), interior_modes.end());
        modes.insert(modes.end(), interface_modes.begin(), interface_modes.end());
    }

    zcy::TIMING::TIC("load_reduced_matrix", true);
    ReducedMatrixUpdater redMat;
    redMat.load(args.reduced_mat_path);
    time_cost["load_reduced_matrix"] = zcy::TIMING::TOC("load_reduced_matrix", true);

    zcy::TIMING::TIC("compute reduced STKS new", true);
    std::vector<bool> is_dirty(modes.size(), false);
    if (true) {
        size_t offset = 0;
        for (auto id : primal_sub4up_ids) {
            is_dirty[id] = true;
        }
        offset += new_primal_part.offset.size() - 2;
        for (auto id : dual_sub4up_ids) {
            is_dirty[offset + id] = true;
        }
        offset += new_dual_part.offset.size() - 2;
        for (auto id : iMs_4up_ids) {
            // for(size_t id = 0; id< interface_modes.size(); ++id){
            is_dirty[offset + id] = true;
        }
        offset += interface_modes.size();
    }
    spdlog::info("is dirty: {}", is_dirty);

    auto [reduced_K, reduced_M] = redMat.compute(K, M, modes, is_dirty);
    time_cost["compute reduced STKS"] = zcy::TIMING::TOC("compute reduced STKS new", true);

    // solve reduced eigen value problem
    Eigen::MatrixXd eig_vecs;
    Eigen::VectorXd eig_vals;
    zcy::TIMING::TIC("solve reduced eigenvalue problem", true);
    double t_solve = 0, mu = args.mu, sigma = args.sigma;
    solve_reduced_system_with_regularization_opt(reduced_K, reduced_M, args.eigen_opts.neig, args.eigen_opts.threshold, eig_vals, eig_vecs, t_solve, mu, sigma, args.num_zero_eigs);
    time_cost["solve_reduced_system"] = zcy::TIMING::TOC("solve reduced eigenvalue problem", true);

    std::cout << eig_vals.transpose() << "\n";
    spdlog::info("Summary: {}", time_cost);
    spdlog::info("Total time cost: {} seconds.", zcy::TIMING::total_time_cost());

    // Write eigenvectors to VTK
    std::filesystem::create_directories(args.vtk_output_dir);
    write_eigenvectors_to_vtk(eig_vecs, eig_vals, modes, nods_new, cells_new, K, cell_type, args.vtk_output_dir, "eigenvectors_local_update.vtk");

    return 0;
}
