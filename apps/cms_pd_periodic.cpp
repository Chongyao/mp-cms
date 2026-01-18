#include "STKS_local_update.hpp"
#include "cms_components.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "eig.hpp"
#include "interface_modes.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "read_multi_fields.hpp"
#include "partition_from_fields.hpp"
#include "mesh_topo.hpp"
#include "partition_topology_check.hpp"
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
#include <set>
#include <spdlog/spdlog.h>
#include <tuple>
#include <unordered_map>
#include <numeric>
#include <cmath>
#include <Eigen/Dense>
#include <Eigen/Geometry>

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
        return { nods, cells };
    }
    case VTK_CELL_TYPE::TETRA: {
        auto [nods, cells] = read_mesh_impl<4>(filename);
        return { nods, cells };
    }
    case VTK_CELL_TYPE::HEXAHEDRON: {
        auto [nods, cells] = read_mesh_impl<8>(filename);
        return { nods, cells };
    }
    default:
        spdlog::error("Unsupported cell type: {}", cell_type_2_str(cell_type));
        throw std::runtime_error("Unsupported cell type");
    }
}

std::tuple<Eigen::Matrix3d, Eigen::Vector3d> compute_rigid_transform(
    const std::vector<Eigen::Vector3d>& p_from, 
    const std::vector<Eigen::Vector3d>& p_to)
{
    size_t n = p_from.size();
    if (n < 3) return {Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero()};
    
    Eigen::Vector3d c_from = Eigen::Vector3d::Zero();
    Eigen::Vector3d c_to = Eigen::Vector3d::Zero();
    
    for(size_t i=0; i<n; ++i) {
        c_from += p_from[i];
        c_to += p_to[i];
    }
    c_from /= n;
    c_to /= n;
    
    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    for(size_t i=0; i<n; ++i) {
        H += (p_from[i] - c_from) * (p_to[i] - c_to).transpose();
    }
    
    Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d R = svd.matrixV() * svd.matrixU().transpose();
    
    if (R.determinant() < 0) {
        Eigen::Matrix3d V = svd.matrixV();
        V.col(2) *= -1;
        R = V * svd.matrixU().transpose();
    }
    
    Eigen::Vector3d T = c_to - R * c_from;
    return {R, T};
}

class GridIndex {
    Eigen::Vector3d min_pt, inv_cell_size;
    Eigen::Vector3i dims;
    std::vector<std::vector<size_t>> cells;
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& nodes;
    const std::vector<size_t>& subset_dofs;

public:
    GridIndex(const Eigen::Matrix<double, 3, Eigen::Dynamic>& all_nodes, const std::vector<size_t>& dofs)
        : nodes(all_nodes), subset_dofs(dofs) {
        
        Eigen::Vector3d max_pt;
        min_pt.setConstant(1e30);
        max_pt.setConstant(-1e30);
        
        size_t n_nodes = dofs.size() / 3;
        if (n_nodes == 0) return;

        for(size_t i=0; i<dofs.size(); i+=3) {
            size_t node_idx = dofs[i] / 3;
            min_pt = min_pt.cwiseMin(nodes.col(node_idx));
            max_pt = max_pt.cwiseMax(nodes.col(node_idx));
        }
        
        // Add small padding
        min_pt.array() -= 1e-3;
        max_pt.array() += 1e-3;
        
        Eigen::Vector3d extent = max_pt - min_pt;
        // Heuristic cell size: average distance approx
        double vol = extent.prod();
        double char_len = std::pow(vol / n_nodes, 1.0/3.0);
        double cell_len = std::max(char_len * 2.0, 1e-2); // Ensure not too small
        
        dims = (extent / cell_len).cast<int>().cwiseMax(1);
        inv_cell_size = dims.cast<double>().cwiseQuotient(extent);
        
        cells.resize(dims.prod());
        
        for(size_t i=0; i<dofs.size(); i+=3) {
            size_t node_idx = dofs[i] / 3;
            Eigen::Vector3i idx = ((nodes.col(node_idx) - min_pt).cwiseProduct(inv_cell_size)).cast<int>();
            idx = idx.cwiseMin(dims - Eigen::Vector3i::Ones()).cwiseMax(Eigen::Vector3i::Zero());
            
            int linear = idx.z() * dims.y() * dims.x() + idx.y() * dims.x() + idx.x();
            cells[linear].push_back(i); 
        }
    }
    
    // Returns local index i (start of triplet in subset_dofs) or -1
    size_t query_nearest(const Eigen::Vector3d& p, double max_dist_sq = 1e-4) {
        if (cells.empty()) return -1;

        Eigen::Vector3i center = ((p - min_pt).cwiseProduct(inv_cell_size)).cast<int>();
        
        double min_d2 = 1e30;
        size_t best_idx = -1;
        
        // Clamp center for safe range check
        center = center.cwiseMin(dims - Eigen::Vector3i::Ones()).cwiseMax(Eigen::Vector3i::Zero());

        // Search 3x3x3 neighborhood
        for(int dz=-1; dz<=1; ++dz) {
            for(int dy=-1; dy<=1; ++dy) {
                for(int dx=-1; dx<=1; ++dx) {
                    Eigen::Vector3i idx = center + Eigen::Vector3i(dx, dy, dz);
                    if((idx.array() >= 0).all() && (idx.array() < dims.array()).all()) {
                        int linear = idx.z() * dims.y() * dims.x() + idx.y() * dims.x() + idx.x();
                        for(size_t local_idx : cells[linear]) {
                            size_t node_idx = subset_dofs[local_idx] / 3;
                            double d2 = (nodes.col(node_idx) - p).squaredNorm();
                            if(d2 < min_d2) {
                                min_d2 = d2;
                                best_idx = local_idx;
                            }
                        }
                    }
                }
            }
        }
        
        if (min_d2 > max_dist_sq) return -1;
        return best_idx;
    }
};

void compute_interior_modes(
    const cms_partition& part,
    const arg_eigen_solver_options& eigen_opts,
    const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& M,
    std::vector<Modes>& modes,
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& nodes,
    const Eigen::VectorXi& cell_dof_ids,
    bool parallel_sub_eig = false,
    bool enable_mapping = false)
{
    size_t num_substructures = part.offset.size() - 2;
    size_t start_idx = modes.size();
    modes.resize(start_idx + num_substructures);

    int rep_sub_idx = 0; 

    // Helper: Solve one substructure (Full Calculation)
    auto solve_sub = [&](size_t sub_id) {
        std::span<const size_t> substructure(part.order.data() + part.offset[sub_id], part.offset[sub_id + 1] - part.offset[sub_id]);
        Modes m;
        Eigen::SparseMatrix<double> Kii = indexingSparseMatrix(K, substructure);
        Eigen::SparseMatrix<double> Mii = indexingSparseMatrix(M, substructure);
        solve_minimal_eig_sparseB(Kii, Mii, eigen_opts.neig, m.vals, m.modes, eigen_opts.shift, 10000, eigen_opts.threshold);
        m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
        modes[start_idx + sub_id] = std::move(m);
    };

    if (enable_mapping) {
        // 1. Solve Reference Substructure (Sector 0)
        zcy::TIMING::TIC(fmt::format("interior modes of sub {} (SOLVE)", rep_sub_idx), true);
        solve_sub(rep_sub_idx);
        zcy::TIMING::TOC(fmt::format("interior modes of sub {} (SOLVE)", rep_sub_idx), true);

        const Modes& rep_modes = modes[start_idx + rep_sub_idx];
        std::span<const size_t> rep_substructure(part.order.data() + part.offset[rep_sub_idx], part.offset[rep_sub_idx + 1] - part.offset[rep_sub_idx]);
        
        // 2. Build ID Map for Reference Substructure: CellDofId -> Local Index
        // Since we verify Internal Nodes have unique IDs, we can use a direct map.
        std::unordered_map<int, size_t> rep_id_map;
        rep_id_map.reserve(rep_substructure.size() / 3);
        
        for(size_t i=0; i<rep_substructure.size(); i+=3) {
            size_t global_node = rep_substructure[i] / 3;
            int cid = cell_dof_ids(global_node);
            if (cid != -1) { // Should be true for all internal nodes
                rep_id_map[cid] = i;
            }
        }
        
        // 3. Compute Rigid Transform (SVD) for alignment
        // We need this to rotate the mode vectors (u vector), even if we use ID for mapping.
        // We pick the first valid matching node to determine rotation is risky if that node is origin.
        // So we still compute robust R.
        // Actually, for periodic structure, we KNOW the rotation is +/- 60 deg * k. 
        // But computing it from data is safer.
        
        #pragma omp parallel for schedule(dynamic)
        for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
            if (sub_id == (size_t)rep_sub_idx) continue;
            
            zcy::TIMING::TIC(fmt::format("interior modes of sub {} (MAP)", sub_id), true);
            std::span<const size_t> substructure(part.order.data() + part.offset[sub_id], part.offset[sub_id + 1] - part.offset[sub_id]);
            
            Modes m;
            m.ids = std::vector<size_t>(substructure.begin(), substructure.end());
            m.vals = rep_modes.vals;
            m.modes.resize(substructure.size(), rep_modes.modes.cols());
            m.modes.setZero();
            
            // A. Compute Rotation Matrix R
            std::vector<Eigen::Vector3d> p_rep_samples, p_sub_samples;
            int sample_count = 0;
            
            for(size_t i=0; i<substructure.size(); i+=3) {
                size_t node_global = substructure[i] / 3;
                int cid = cell_dof_ids(node_global);
                
                auto it = rep_id_map.find(cid);
                if (it != rep_id_map.end()) {
                    size_t rep_local_idx = it->second;
                    size_t rep_global_node = rep_modes.ids[rep_local_idx] / 3;
                    
                    p_rep_samples.push_back(nodes.col(rep_global_node));
                    p_sub_samples.push_back(nodes.col(node_global));
                    sample_count++;
                    if (sample_count > 100) break; // 100 points enough for R
                }
            }
            
            auto [R, T] = compute_rigid_transform(p_rep_samples, p_sub_samples);
            
            // B. Map Modes using ID Match + Rotation
            size_t mapped_count = 0;
            size_t missing_count = 0;
            
            for(size_t i=0; i<substructure.size(); i+=3) {
                size_t node_global = substructure[i] / 3;
                int cid = cell_dof_ids(node_global);
                
                auto it = rep_id_map.find(cid);
                if (it != rep_id_map.end()) {
                    size_t rep_local_idx = it->second;
                    
                    for(int k=0; k<rep_modes.modes.cols(); ++k) {
                        // Get mode vector from Ref (u_rep)
                        Eigen::Vector3d u_rep;
                        u_rep(0) = rep_modes.modes(rep_local_idx+0, k);
                        u_rep(1) = rep_modes.modes(rep_local_idx+1, k);
                        u_rep(2) = rep_modes.modes(rep_local_idx+2, k);
                        
                        // Rotate vector: u_sub = R * u_rep
                        Eigen::Vector3d u_sub = R * u_rep;
                        
                        m.modes(i+0, k) = u_sub(0);
                        m.modes(i+1, k) = u_sub(1);
                        m.modes(i+2, k) = u_sub(2);
                    }
                    mapped_count++;
                } else {
                    missing_count++;
                    // For valid internal nodes, this should not happen given our analysis.
                }
            }
            
            if (missing_count > 0) {
                 spdlog::warn("Sub {}: {} nodes missing ID match. Mapped {}/{}.", 
                     sub_id, missing_count, mapped_count, substructure.size()/3);
            }

            #pragma omp critical
            {
                modes[start_idx + sub_id] = std::move(m);
            }
            zcy::TIMING::TOC(fmt::format("interior modes of sub {} (MAP)", sub_id), true);
        }

    } else {
        if (parallel_sub_eig) spdlog::info("Parallel interior modes computation enabled");
        #pragma omp parallel for schedule(dynamic) if(parallel_sub_eig)
        for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
            zcy::TIMING::TIC(fmt::format("interior modes of sub {}", sub_id), true);
            solve_sub(sub_id);
            zcy::TIMING::TOC(fmt::format("interior modes of sub {}", sub_id), true);
        }
    }

    for (size_t sub_id = 0; sub_id < num_substructures; ++sub_id) {
        spdlog::info("top 20 eig values of {}", sub_id);
        std::cout << modes[start_idx + sub_id].vals.transpose() << "\n";
    }
}

struct arg_options {
    std::string mesh_path;
    std::string primal_field_name;
    std::string dual_field_name;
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
        desc.add_options()
            ("mesh", po::value<std::string>(&mesh_path)->required(), "path of mesh")
            ("primal-field", po::value<std::string>(&primal_field_name)->default_value("SectorIndex"), "Primal partition field name")
            ("dual-field", po::value<std::string>(&dual_field_name)->default_value("DualSectorIndex"), "Dual partition field name")
            ("interface-modes-dir", po::value<std::string>(&interface_modes_dir)->required(), "path of interface modes")
            ("interior-modes-dir", po::value<std::string>(&interior_modes_dir)->required(), "path of interior modes")
            ("nep", po::value<size_t>(&nep)->required(), "number of eigen modes of each substructure")
            ("reduced-mat", po::value<std::string>(&reduced_mat_path)->required(), "path of reduced matrix")
            ("matrix-path", po::value<std::string>(&matrix_path)->required(), "path of matrix pencil")
            ("cell-type", po::value<std::string>(&cell_type_str)->required(), "cell type: TRIANGLE, TETRA, or HEXAHEDRON")
            ("vtk-output-dir", po::value<std::string>(&vtk_output_dir)->default_value("."), "output directory for VTK files")
            ("num-zero-eigs", po::value<unsigned int>(&num_zero_eigs), "number of zero eigen values, default to 0.")
            ("write-sub-modes", po::bool_switch(&write_substructure_modes), "write substructure modes to VTK files")
            ("mu", po::value<double>(&mu)->default_value(0.0), "regularization parameter mu for K (default: 0)")
            ("sigma", po::value<double>(&sigma)->default_value(0.0), "regularization parameter sigma for M (default: 0)");
        add_options(desc, eigen_opts);
        auto vm = gen_vm(argc, argv, desc);
        parse_vm(vm, eigen_opts);
    }
};

int main(int argc, char** argv)
{
    arg_options args(argc, argv);

    VTK_CELL_TYPE cell_type = string_2_cell_type(args.cell_type_str);
    int fd = (cell_type == VTK_CELL_TYPE::TRIANGLE || cell_type == VTK_CELL_TYPE::TETRA || cell_type == VTK_CELL_TYPE::HEXAHEDRON) ? 3 : 1;

    spdlog::info("Reading mesh...");
    auto [nodes, cells] = read_mesh(args.mesh_path, cell_type);

    std::map<std::string, Eigen::VectorXi> fields;
    fields[args.primal_field_name] = Eigen::VectorXi();
    fields[args.dual_field_name] = Eigen::VectorXi();
    fields["CellDofId"] = Eigen::VectorXi();
    fields["DualCellDofId"] = Eigen::VectorXi();
    
    spdlog::info("Reading partition fields from VTK: {}, {}, CellDofId", args.primal_field_name, args.dual_field_name);
    zcy::read_vtk_point_data_fields(args.mesh_path, fields);
    
    if (fields[args.primal_field_name].size() == 0 || fields[args.dual_field_name].size() == 0) {
        spdlog::error("Could not read partition fields!");
        return 1;
    }

    spdlog::info("Creating partitions from fields...");
    cms_partition primal_part = zcy::create_partition_from_field(fields[args.primal_field_name], fd);
    cms_partition dual_part = zcy::create_partition_from_field(fields[args.dual_field_name], fd);

    spdlog::info("Loading matrices...");
    Eigen::SparseMatrix<double, Eigen::ColMajor, std::ptrdiff_t> K, M;
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/K_ele.csc", args.matrix_path).c_str(), K);
    zcy::io::read_spm<Eigen::ColMajor, std::ptrdiff_t>(fmt::format("{}/M_ele.csc", args.matrix_path).c_str(), M);

    primal_part.set_blockwise_boundary(K);
    dual_part.set_blockwise_boundary(K);

    spdlog::info("Checking partition topology...");
    auto primal_topo_result = (fd == 3)
        ? check_partition_connectivity<3>(K, primal_part.order, primal_part.offset)
        : check_partition_connectivity<1>(K, primal_part.order, primal_part.offset);

    auto dual_topo_result = (fd == 3)
        ? check_partition_connectivity<3>(K, dual_part.order, dual_part.offset)
        : check_partition_connectivity<1>(K, dual_part.order, dual_part.offset);

    if (!primal_topo_result.all_connected) {
        spdlog::warn("Primal partition has disconnected substructures!");
    }
    if (!dual_topo_result.all_connected) {
        spdlog::warn("Dual partition has disconnected substructures!");
    }

    std::vector<Modes> interior_modes;
    zcy::TIMING::TIC("compute_interior_modes", true);
    auto eigen_opts = args.eigen_opts;
    eigen_opts.neig = args.nep;
    
    bool parallel_sub_eig = false;
    if (const char* env = std::getenv("CMS_PARALLEL_SUB_EIG")) {
        parallel_sub_eig = (std::string(env) == "1");
    }

    compute_interior_modes(primal_part, eigen_opts, K, M, interior_modes, nodes, fields["CellDofId"], parallel_sub_eig, true);
    compute_interior_modes(dual_part, eigen_opts, K, M, interior_modes, nodes, fields["DualCellDofId"], parallel_sub_eig, true);
    zcy::TIMING::TOC("compute_interior_modes", true);

    spdlog::info("Computed {} interior modes.", interior_modes.size());
    zcy::write_all_modes(args.interior_modes_dir, interior_modes);
    
    zcy::TIMING::TIC("compute_interface_modes", true);
    auto iMs = generate_interface_modes_input(std::vector<cms_partition> { primal_part, dual_part }, interior_modes);
    solve_boundary_modes_grouped(iMs, K);
    auto interface_modes = couple_interface_mdoes(iMs);
    zcy::TIMING::TOC("compute_interface_modes", true);

    std::vector<Modes> modes;
    modes.reserve(interior_modes.size() + interface_modes.size() + 1);
    modes.insert(modes.end(), interior_modes.begin(), interior_modes.end());
    modes.insert(modes.end(), interface_modes.begin(), interface_modes.end());

    {
        Modes rb_modes;
        size_t num_dofs = K.rows();
        rb_modes.ids.resize(num_dofs);
        std::iota(rb_modes.ids.begin(), rb_modes.ids.end(), 0);
        
        rb_modes.modes.resize(num_dofs, 6);
        rb_modes.modes.setZero();
        
        for (size_t i = 0; i < nodes.cols(); ++i) {
            double x = nodes(0, i);
            double y = nodes(1, i);
            double z = nodes(2, i);
            
            rb_modes.modes(3*i + 0, 0) = 1.0;
            rb_modes.modes(3*i + 1, 1) = 1.0;
            rb_modes.modes(3*i + 2, 2) = 1.0;
            
            rb_modes.modes(3*i + 1, 3) = -z;
            rb_modes.modes(3*i + 2, 3) =  y;
            
            rb_modes.modes(3*i + 0, 4) =  z;
            rb_modes.modes(3*i + 2, 4) = -x;
            
            rb_modes.modes(3*i + 0, 5) = -y;
            rb_modes.modes(3*i + 1, 5) =  x;
        }
        
        modes.push_back(std::move(rb_modes));
        spdlog::info("Added 6 rigid body modes.");
    }

    zcy::TIMING::TIC("compute reduced STKS", true);
    ReducedMatrixUpdater redMat;
    std::vector<bool> is_dirty(modes.size(), false);
    auto [reduced_K, reduced_M] = redMat.compute(K, M, modes, is_dirty);
    zcy::TIMING::TOC("compute reduced STKS", true);

    redMat.save(args.reduced_mat_path);

    Eigen::MatrixXd eig_vecs;
    Eigen::VectorXd eig_vals;
    zcy::TIMING::TIC("solve reduced eigenvalue problem", true);
    double t_solve = 0, mu = args.mu, sigma = args.sigma;
    solve_reduced_system_with_regularization_opt(reduced_K, reduced_M, args.eigen_opts.neig, args.eigen_opts.threshold, eig_vals, eig_vecs, t_solve, mu, sigma, args.num_zero_eigs, 1000);
    zcy::TIMING::TOC("solve reduced eigenvalue problem", true);

    std::cout << eig_vals.transpose() << "\n";
    
    zcy::TIMING::print();
    spdlog::info("Total time cost: {} seconds.", zcy::TIMING::total_time_cost());

    return 0;
}
