#include "cms_io.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "read_multi_fields.hpp"
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <iostream>
#include <vector>
#include <map>
#include <numeric>
#include <string>
#include <spdlog/spdlog.h>

using namespace zcy;

template <size_t NumVerts>
std::tuple<Eigen::Matrix<double, 3, Eigen::Dynamic>, Eigen::Matrix<size_t, NumVerts, Eigen::Dynamic>> read_mesh_impl(const std::string& filename) {
    Eigen::Matrix<double, 3, Eigen::Dynamic> nods;
    Eigen::Matrix<int, NumVerts, Eigen::Dynamic> cells;
    mesh_read_from_vtk<NumVerts, 3>(filename.c_str(), nods, cells, nullptr);
    return { nods, cells.template cast<size_t>() };
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <mesh_path> <modes_dir> <primal_field>" << std::endl;
        return 1;
    }
    
    std::string mesh_path = argv[1];
    std::string modes_dir = argv[2];
    std::string primal_field_name = argv[3];
    
    spdlog::info("Reading mesh...");
    auto [nodes, cells] = read_mesh_impl<4>(mesh_path);
    
    std::map<std::string, Eigen::VectorXi> fields;
    fields[primal_field_name] = Eigen::VectorXi();
    fields["CellDofId"] = Eigen::VectorXi();
    
    spdlog::info("Reading fields...");
    read_vtk_point_data_fields(mesh_path, fields);
    
    const auto& sector_idx = fields[primal_field_name];
    const auto& cell_dof_id = fields["CellDofId"];
    
    if (sector_idx.size() == 0 || cell_dof_id.size() == 0) {
        spdlog::error("Fields not found!");
        return 1;
    }
    
    std::vector<size_t> nodes_0, nodes_1;
    std::map<int, size_t> map_0;
    
    for (int i = 0; i < sector_idx.size(); ++i) {
        if (sector_idx(i) == 0) {
            nodes_0.push_back(i);
            map_0[cell_dof_id(i)] = i;
        } else if (sector_idx(i) == 1) {
            nodes_1.push_back(i);
        }
    }
    
    spdlog::info("Sub 0 nodes: {}, Sub 1 nodes: {}", nodes_0.size(), nodes_1.size());
    
    if (nodes_0.size() != nodes_1.size()) {
        spdlog::error("Substructure sizes differ!");
        return 1;
    }
    
    Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    bool R_computed = false;
    
    auto all_modes = read_all_modes(modes_dir);
    if (all_modes.size() < 2) {
        spdlog::error("Need at least 2 mode files");
        return 1;
    }
    
    int idx0 = (argc > 4) ? std::stoi(argv[4]) : 0;
    int idx1 = (argc > 5) ? std::stoi(argv[5]) : 1;
    
    const auto& m0 = all_modes[idx0];
    const auto& m1 = all_modes[idx1];
    
    std::map<size_t, size_t> m0_global_to_local;
    for(size_t i=0; i<m0.ids.size(); ++i) m0_global_to_local[m0.ids[i]] = i;
    
    for (size_t n1_global : m1.ids) {
        size_t node1 = n1_global / 3;
        int dof_comp = n1_global % 3;
        
        int cid = cell_dof_id(node1);
        if (map_0.count(cid)) {
            size_t node0 = map_0[cid];
            
            if (!R_computed && dof_comp == 0) {
                Eigen::Vector3d p0 = nodes.col(node0);
                Eigen::Vector3d p1 = nodes.col(node1);
                
                double th0 = std::atan2(p0.y(), p0.x());
                double th1 = std::atan2(p1.y(), p1.x());
                double dth = th1 - th0;
                
                R = Eigen::AngleAxisd(dth, Eigen::Vector3d::UnitZ()).toRotationMatrix();
                spdlog::info("Computed rotation angle: {} degrees", dth * 180.0 / M_PI);
                R_computed = true;
            }
        }
    }
    
    int num_modes = m0.vals.size();
    spdlog::info("Comparing {} modes...", num_modes);
    
    for (int k = 0; k < num_modes; ++k) {
        Eigen::VectorXd pred_vec = Eigen::VectorXd::Zero(m1.modes.rows());
        Eigen::VectorXd act_vec = m1.modes.col(k);
        
        for (size_t i1 = 0; i1 < m1.ids.size(); i1 += 3) {
            size_t node1 = m1.ids[i1] / 3;
            int cid = cell_dof_id(node1);
            
            if (map_0.count(cid)) {
                size_t node0 = map_0[cid];
                
                size_t i0_start = m0_global_to_local[node0 * 3];
                
                Eigen::Vector3d u0;
                u0(0) = m0.modes(i0_start + 0, k);
                u0(1) = m0.modes(i0_start + 1, k);
                u0(2) = m0.modes(i0_start + 2, k);
                
                Eigen::Vector3d u1_pred = R * u0;
                
                pred_vec(i1 + 0) = u1_pred(0);
                pred_vec(i1 + 1) = u1_pred(1);
                pred_vec(i1 + 2) = u1_pred(2);
            }
        }
        
        double dot = pred_vec.dot(act_vec);
        double mac = (dot * dot) / (pred_vec.squaredNorm() * act_vec.squaredNorm());
        
        if (mac > 0.9) {
            spdlog::info("Mode {}: MAC = {:.4f} (Good)", k, mac);
        } else {
            spdlog::warn("Mode {}: MAC = {:.4f} (Low - possible mode mixing)", k, mac);
        }
    }
    
    return 0;
}
