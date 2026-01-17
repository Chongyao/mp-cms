#include "read_mesh_with_origin_ids.hpp"
#include "read_multi_fields.hpp"
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <iostream>
#include <vector>
#include <map>
#include <numeric>
#include <spdlog/spdlog.h>
#include <spdlog/fmt/ostr.h>

using namespace zcy;

template <size_t NumVerts>
std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, NumVerts, Eigen::Dynamic>> read_mesh_impl(const std::string& filename) {
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, NumVerts, Eigen::Dynamic> cells;
    mesh_read_from_vtk<NumVerts, 3>(filename.c_str(), nods, cells, nullptr);
    return { nods, cells.template cast<size_t>() };
}

void analyze_partition(
    const std::string& name,
    const Eigen::VectorXi& part_indices,
    const Eigen::VectorXi& cell_dof_id,
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& nodes) 
{
    spdlog::info("Analyzing Partition: {}", name);
    
    std::map<int, std::vector<size_t>> sub_nodes;
    for(int i=0; i<part_indices.size(); ++i) {
        int pid = part_indices(i);
        if (pid >= 0) sub_nodes[pid].push_back(i);
    }
    
    int num_subs = sub_nodes.size();
    if (num_subs < 2) {
        spdlog::warn("Not enough substructures found (found {}).", num_subs);
        return;
    }
    
    if (sub_nodes.find(0) == sub_nodes.end()) {
        spdlog::error("Substructure 0 not found!");
        return;
    }
    
    const auto& ref_indices = sub_nodes[0];
    std::map<int, size_t> ref_map;
    for(size_t idx : ref_indices) {
        ref_map[cell_dof_id(idx)] = idx;
    }
    
    for(auto const& [sub_id, indices] : sub_nodes) {
        if (sub_id == 0) continue;
        
        std::vector<Eigen::Vector3d> p_ref, p_sub;
        
        for(size_t idx : indices) {
            int cid = cell_dof_id(idx);
            if (ref_map.count(cid)) {
                p_ref.push_back(nodes.col(ref_map[cid]));
                p_sub.push_back(nodes.col(idx));
            }
        }
        
        size_t n_pairs = p_ref.size();
        if (n_pairs < 3) {
            spdlog::warn("Sub {}: Too few corresponding points ({}) to compute transform.", sub_id, n_pairs);
            continue;
        }
        
        Eigen::Vector3d c_ref = Eigen::Vector3d::Zero();
        Eigen::Vector3d c_sub = Eigen::Vector3d::Zero();
        
        for(size_t i=0; i<n_pairs; ++i) {
            c_ref += p_ref[i];
            c_sub += p_sub[i];
        }
        c_ref /= n_pairs;
        c_sub /= n_pairs;
        
        Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
        for(size_t i=0; i<n_pairs; ++i) {
            H += (p_ref[i] - c_ref) * (p_sub[i] - c_sub).transpose();
        }
        
        Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Eigen::Matrix3d R = svd.matrixV() * svd.matrixU().transpose();
        
        if (R.determinant() < 0) {
            Eigen::Matrix3d V = svd.matrixV();
            V.col(2) *= -1;
            R = V * svd.matrixU().transpose();
        }
        
        Eigen::Vector3d T = c_sub - R * c_ref;
        
        double err_sq_sum = 0;
        for(size_t i=0; i<n_pairs; ++i) {
            Eigen::Vector3d diff = p_sub[i] - (R * p_ref[i] + T);
            err_sq_sum += diff.squaredNorm();
        }
        double rmse = std::sqrt(err_sq_sum / n_pairs);
        
        Eigen::AngleAxisd aa(R);
        
        spdlog::info("Sub {} -> Sub {}: Pairs={}", 0, sub_id, n_pairs);
        spdlog::info("  RMSE: {:.2e}", rmse);
        spdlog::info("  Translation: [{:.4f}, {:.4f}, {:.4f}]", T.x(), T.y(), T.z());
        spdlog::info("  Rotation Axis: [{:.4f}, {:.4f}, {:.4f}]", aa.axis().x(), aa.axis().y(), aa.axis().z());
        spdlog::info("  Rotation Angle: {:.4f} deg", aa.angle() * 180.0 / M_PI);
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <mesh_path>" << std::endl;
        return 1;
    }
    
    std::string mesh_path = argv[1];
    
    spdlog::info("Reading mesh...");
    auto [nodes, cells] = read_mesh_impl<4>(mesh_path);
    
    std::map<std::string, Eigen::VectorXi> fields;
    fields["SectorIndex"] = Eigen::VectorXi();
    fields["DualSectorIndex"] = Eigen::VectorXi();
    fields["CellDofId"] = Eigen::VectorXi();
    
    spdlog::info("Reading fields...");
    read_vtk_point_data_fields(mesh_path, fields);
    
    if (fields["SectorIndex"].size() > 0)
        analyze_partition("Primal (SectorIndex)", fields["SectorIndex"], fields["CellDofId"], nodes);
        
    if (fields["DualSectorIndex"].size() > 0)
        analyze_partition("Dual (DualSectorIndex)", fields["DualSectorIndex"], fields["CellDofId"], nodes);
        
    return 0;
}
