#include "mesh_topo.hpp"
#include "macro.h"
#include <algorithm>
namespace zcy {
hybrid_mesh_topo::hybrid_mesh_topo(const std::vector<size_t>& cells,
    const std::vector<size_t>& offset,
    const std::vector<size_t>& nv,
    const std::vector<VTK_CELL_TYPE>& types)
    : cells_(cells)
    , offset_(offset)
    , nv_(nv)
    , types_(types)
{
}
Eigen::VectorX<size_t> hybrid_mesh_topo::get_cell(size_t i) const
{
    return Eigen::Map<const Eigen::VectorX<size_t>>(&cells_[offset_[i]], nv_[i]);
}
size_t hybrid_mesh_topo::get_nv_of_cell(size_t i) const
{
    return nv_[i];
}

size_t hybrid_mesh_topo::num() const
{
    return nv_.size();
}

size_t hybrid_mesh_topo::cells_size() const
{
    return cells_.size();
}
VTK_CELL_TYPE hybrid_mesh_topo::get_cell_type(size_t i) const
{
    return types_[i];
}
//============================pure mesh topo runtime ====================
pure_mesh_topo_runtime::pure_mesh_topo_runtime(const Eigen::MatrixX<size_t>& cells, VTK_CELL_TYPE type)
    : cells_(cells)
    , type_(type)

{
}
Eigen::VectorX<size_t> pure_mesh_topo_runtime::get_cell(size_t i) const
{
    return cells_.col(i);
}
size_t pure_mesh_topo_runtime::get_nv_of_cell(size_t i) const
{
    return cells_.rows();
}

size_t pure_mesh_topo_runtime::num() const
{
    return cells_.cols();
}

size_t pure_mesh_topo_runtime::cells_size() const
{
    return cells_.size();
}
VTK_CELL_TYPE pure_mesh_topo_runtime::get_cell_type(size_t i) const
{
    return type_;
}
const Eigen::MatrixX<size_t>& pure_mesh_topo_runtime::get_cells() const
{
    return cells_;
}
const Eigen::Matrix<size_t, 3, Eigen::Dynamic> get_triangle_cells(const std::shared_ptr<mesh_topo>& topo)
{
    return std::static_pointer_cast<pure_mesh_topo<VTK_CELL_TYPE::TRIANGLE>>(topo)->get_cells();
}

VTK_CELL_TYPE nv_2_cell_type(int nv)
{
    switch (nv) {
    case 3:
        return VTK_CELL_TYPE::TRIANGLE;
    case 8:
        return VTK_CELL_TYPE::HEXAHEDRON;
    }
}
Eigen::MatrixX<size_t> get_cells_runtime(const std::shared_ptr<mesh_topo>& topo)
{
    Eigen::MatrixX<size_t> cells;
    if (dynamic_pointer_cast<pure_mesh_topo<VTK_CELL_TYPE::TRIANGLE>>(topo)) {
        cells = static_pointer_cast<pure_mesh_topo<VTK_CELL_TYPE::TRIANGLE>>(topo)->get_cells();
    }
    if (dynamic_pointer_cast<pure_mesh_topo<VTK_CELL_TYPE::HEXAHEDRON>>(topo)) {

        cells = static_pointer_cast<pure_mesh_topo<VTK_CELL_TYPE::HEXAHEDRON>>(topo)->get_cells();
    }
    if (dynamic_pointer_cast<pure_mesh_topo_runtime>(topo)) {
        cells = static_pointer_cast<pure_mesh_topo_runtime>(topo)->get_cells();
    }
    return cells;
}
//============================composite mesh topo =========================//
composite_mesh_topo::composite_mesh_topo(const std::vector<std::shared_ptr<mesh_topo>>& topos)
    : topos_(topos)
    , offset_(topos.size() + 1)
{
    offset_[0] = 0;
    for (size_t i = 0; i < topos.size(); ++i) {
        offset_[i + 1] = offset_[i] + topos[i]->num();
        std::cout << offset_[i + 1] << std::endl;
    }
}
size_t composite_mesh_topo::find_topo(size_t cell_id) const
{
    for (size_t i = 1; i < offset_.size(); ++i) {
        if (cell_id < offset_[i]) {
            return i - 1;
        }
    }
}
Eigen::VectorX<size_t> composite_mesh_topo::get_cell(size_t cell_id) const
{
    size_t topo_id = find_topo(cell_id);
    return topos_[topo_id]->get_cell(cell_id - offset_[topo_id]);
}
size_t composite_mesh_topo::get_nv_of_cell(size_t cell_id) const
{
    size_t topo_id = find_topo(cell_id);
    // std::cout << cell_id << " " << topo_id << " " << topos_[topo_id]->get_nv_of_cell(cell_id - offset_[topo_id]) << std::endl;
    return topos_[topo_id]->get_nv_of_cell(cell_id - offset_[topo_id]);
}
size_t composite_mesh_topo::num() const
{
    return offset_.back();
}
size_t composite_mesh_topo::cells_size() const
{
    size_t size = 0;
    for (const auto& topo : topos_) {
        size += topo->cells_size();
    }
    return size;
}
VTK_CELL_TYPE composite_mesh_topo::get_cell_type(size_t cell_id) const
{
    size_t topo_id = find_topo(cell_id);
    return topos_[topo_id]->get_cell_type(cell_id - offset_[topo_id]);
}
VTK_CELL_TYPE string_2_cell_type(const std::string& type)
{
    if (type == "hex" || type == "HEXAHEDRON") {
        return VTK_CELL_TYPE::HEXAHEDRON;
    } else if (type == "tet" || type == "TETRA") {
        return VTK_CELL_TYPE::TETRA;
    } else if (type == "tri" || type == "TRIANGLE") {
        return VTK_CELL_TYPE::TRIANGLE;
    } else if (type == "quad" || type == "QUAD") {
        return VTK_CELL_TYPE::QUAD;
    } else {
        std::cerr << "unsupported mesh type " << type << std::endl;
        throw -1;
    }
}
std::string cell_type_2_str(VTK_CELL_TYPE type)
{
    if (type == VTK_CELL_TYPE::HEXAHEDRON) {
        return "hex";
    } else if (type == VTK_CELL_TYPE::TETRA) {
        return "tet";
    } else if (type == VTK_CELL_TYPE::TRIANGLE) {
        return "tri";
    } else if (type == VTK_CELL_TYPE::QUAD) {
        return "quad";
    } else {
        std::cerr << "unsupported mesh type from " << __FILE__ << std::endl;
        throw -1;
    }
}
}
