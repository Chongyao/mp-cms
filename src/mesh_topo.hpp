#pragma once
#include <Eigen/Core>
#include <memory>
#include <vector>
namespace zcy {
enum class VTK_CELL_TYPE {
    VERTEX = 1,
    POLY_VERTEX = 2,
    LINE = 3,
    POLY_LINE = 4,
    TRIANGLE = 5,
    TRIANGLE_STRIP = 6,
    POLYGON = 7,
    PIXEL = 8,
    QUAD = 9,
    TETRA = 10,
    VOXEL = 11,
    HEXAHEDRON = 12,
    WEDGE = 13,
    PYRAMID = 14,
    UNKNOWN
};

std::string cell_type_2_str(VTK_CELL_TYPE type);

VTK_CELL_TYPE string_2_cell_type(const std::string& type);
template <VTK_CELL_TYPE type, typename INT = size_t>
constexpr INT cell_type_2_nv()
{
    switch (type) {
    case VTK_CELL_TYPE::LINE:
        return 2;
    case VTK_CELL_TYPE::TRIANGLE:
        return 3;
    case VTK_CELL_TYPE::HEXAHEDRON:
        return 8;
    case VTK_CELL_TYPE::QUAD:
        return 4;
    case VTK_CELL_TYPE::TETRA:
        return 4;
    case VTK_CELL_TYPE::VERTEX:
        return 1;
    case VTK_CELL_TYPE::WEDGE:
        return 6;
    }
};

template <VTK_CELL_TYPE type, typename INT = size_t>
constexpr INT cell_type_2_dim()
{
    switch (type) {
    case VTK_CELL_TYPE::LINE:
        return 1;
    case VTK_CELL_TYPE::TRIANGLE:
        return 2;
    case VTK_CELL_TYPE::HEXAHEDRON:
        return 3;
    case VTK_CELL_TYPE::QUAD:
        return 2;
    case VTK_CELL_TYPE::TETRA:
        return 3;
    }
}

VTK_CELL_TYPE nv_2_cell_type(int nv);

class mesh_topo {
public:
    virtual ~mesh_topo() = default;
    virtual Eigen::VectorX<size_t> get_cell(size_t) const = 0;
    virtual size_t get_nv_of_cell(size_t) const = 0;
    virtual size_t num() const = 0;
    virtual size_t cells_size() const = 0;
    virtual VTK_CELL_TYPE get_cell_type(size_t) const = 0;
};
namespace meshType {

}
class hybrid_mesh_topo : public mesh_topo {
public:
    hybrid_mesh_topo(
        const std::vector<size_t>& cells,
        const std::vector<size_t>& offset,
        const std::vector<size_t>& nv,
        const std::vector<VTK_CELL_TYPE>& types);

    Eigen::VectorX<size_t> get_cell(size_t) const override;
    size_t get_nv_of_cell(size_t) const override;
    size_t num() const override;
    size_t cells_size() const override;
    VTK_CELL_TYPE get_cell_type(size_t) const override;

private:
    std::vector<size_t> cells_;

    std::vector<size_t> offset_;
    std::vector<size_t> nv_;
    std::vector<VTK_CELL_TYPE> types_;
};

template <VTK_CELL_TYPE type>
class pure_mesh_topo : public mesh_topo {
    static constexpr size_t nv { cell_type_2_nv<type>() };

public:
    using MatrixNvXul = Eigen::Matrix<size_t, nv, Eigen::Dynamic>;
    pure_mesh_topo(const MatrixNvXul& cells)
        : cells_(cells)
    {
    }

    Eigen::VectorX<size_t> get_cell(size_t i) const override
    {
        return cells_.col(i);
    }

    size_t get_nv_of_cell(size_t) const override
    {
        return nv;
    };
    size_t num() const override
    {
        return cells_.cols();
    }
    size_t cells_size() const override
    {
        return cells_.size();
    }

    VTK_CELL_TYPE get_cell_type(size_t) const override
    {
        return type;
    }
    const MatrixNvXul& get_cells() const
    {
        return cells_;
    }

private:
    const MatrixNvXul cells_;
};

template <VTK_CELL_TYPE type>
std::shared_ptr<pure_mesh_topo<type>> hybrid2pure_mesh_topo(const hybrid_mesh_topo& topo)
{

    typename pure_mesh_topo<type>::MatrixNvXul cells(cell_type_2_nv<type>(), topo.num());
    for (size_t i = 0; i < topo.num(); ++i) {
        if (topo.get_cell_type(i) != type || topo.get_nv_of_cell(i) != cell_type_2_nv<type>()) {
            throw std::runtime_error("cell type or nv not match");
        }
        cells.col(i) = topo.get_cell(i);
    }
    return std::make_shared<pure_mesh_topo<type>>(cells);
}

class pure_mesh_topo_runtime : public mesh_topo {
public:
    pure_mesh_topo_runtime(const Eigen::MatrixX<size_t>& cells, VTK_CELL_TYPE type = VTK_CELL_TYPE::UNKNOWN);
    Eigen::VectorX<size_t> get_cell(size_t) const override;
    size_t get_nv_of_cell(size_t) const override;
    size_t num() const override;
    size_t cells_size() const override;
    VTK_CELL_TYPE get_cell_type(size_t) const override;
    const Eigen::MatrixX<size_t>& get_cells() const;

private:
    const Eigen::MatrixX<size_t> cells_;
    const VTK_CELL_TYPE type_;
};

const Eigen::Matrix<size_t, 3, Eigen::Dynamic> get_triangle_cells(const std::shared_ptr<mesh_topo>& topo);

template <VTK_CELL_TYPE type>
Eigen::Matrix<size_t, cell_type_2_nv<type>(), Eigen::Dynamic> get_cells(const std::shared_ptr<mesh_topo> topo)
{
    return std::static_pointer_cast<pure_mesh_topo<type>>(topo)->get_cells();
}

Eigen::MatrixX<size_t> get_cells_runtime(const std::shared_ptr<mesh_topo>& topo);

class composite_mesh_topo : public mesh_topo {
public:
    composite_mesh_topo(const std::vector<std::shared_ptr<mesh_topo>>& topos);

    Eigen::VectorX<size_t> get_cell(size_t) const override;
    size_t get_nv_of_cell(size_t) const override;
    size_t num() const override;
    size_t cells_size() const override;
    VTK_CELL_TYPE get_cell_type(size_t) const override;

private:
    size_t find_topo(size_t i) const;
    std::vector<std::shared_ptr<mesh_topo>> topos_;
    std::vector<size_t> offset_;
};

}
