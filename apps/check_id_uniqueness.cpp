#include "read_mesh_with_origin_ids.hpp"
#include "read_multi_fields.hpp"
#include <iostream>
#include <map>
#include <vector>
#include <set>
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
    if (argc < 2) return 1;
    std::string mesh_path = argv[1];
    
    std::map<std::string, Eigen::VectorXi> fields;
    fields["SectorIndex"] = Eigen::VectorXi();
    fields["CellDofId"] = Eigen::VectorXi();
    read_vtk_point_data_fields(mesh_path, fields);
    
    const auto& sector_idx = fields["SectorIndex"];
    const auto& cell_dof_id = fields["CellDofId"];
    
    std::map<int, std::vector<int>> sector_nodes;
    for(int i=0; i<sector_idx.size(); ++i) {
        int s = sector_idx(i);
        if(s >= 0) sector_nodes[s].push_back(i);
    }
    
    for(auto const& [sector, nodes] : sector_nodes) {
        std::set<int> ids;
        int dup_count = 0;
        for(int idx : nodes) {
            int cid = cell_dof_id(idx);
            if (ids.count(cid)) {
                dup_count++;
            }
            ids.insert(cid);
        }
        if (dup_count > 0) {
            spdlog::error("Sector {}: Found {} duplicate CellDofIds!", sector, dup_count);
        } else {
            spdlog::info("Sector {}: IDs are unique.", sector);
        }
    }
    return 0;
}
