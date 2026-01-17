
#pragma once
#include <Eigen/Core>
#include <numeric> // For std::partial_sum
#include <vector>

namespace zcy {
/**
 * @class vertex_based_topo
 * @brief Efficiently stores and queries vertex-to-cell topology.
 *
 * This class builds a mapping from a vertex index to all the cells (e.g., triangles, tetrahedra)
 * that contain that vertex. It uses a Compressed Row Storage (CRS) format for memory efficiency
 * and fast lookups.
 */
class vertex_based_topo {
public:
    vertex_based_topo() = default;

    /**
     * @brief Gets a view of the cell indices associated with a given vertex.
     * @param i The index of the vertex.
     * @return An Eigen::Map (a non-owning view) of the cell indices.
     * @note This is a zero-copy operation.
     */
    Eigen::Map<const Eigen::VectorX<size_t>> getCellsOfVertex(size_t i) const
    {
        // Assert for safety in debug builds
        assert(i + 1 < offset_.size() && "Vertex index is out of bounds.");
        const size_t start = offset_[i];
        const size_t count = offset_[i + 1] - start;
        return Eigen::Map<const Eigen::VectorX<size_t>>(vert2cell_.data() + start, count);
    }

    /**
     * @brief Builds the vertex-to-cell topology from a cell matrix.
     * @tparam INT The integer type of the vertex indices.
     * @tparam nv The number of vertices per cell (e.g., 3 for triangles).
     * @param cells A matrix where each column is a cell and rows are its vertex indices.
     */
    template <typename INT, int nv>
    void set_topo(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& cells)
    {
        // 1. Determine the number of vertices. This is the highest vertex index + 1.
        // The original `cells.rows()` was incorrect; it's the number of vertices *per cell*.
        if (cells.size() == 0) {
            vert2cell_.clear();
            offset_ = { 0 };
            return;
        }
        const size_t num_vertices = cells.maxCoeff() + 1;

        // 2. First pass: Count how many cells each vertex belongs to.
        std::vector<size_t> counts(num_vertices, 0);
        for (Eigen::Index i = 0; i < cells.cols(); ++i) {
            for (Eigen::Index j = 0; j < cells.rows(); ++j) {
                counts[cells(j, i)]++;
            }
        }

        // 3. Build the offset array using a cumulative sum of counts.
        // This is much more efficient than push_back in a loop.
        offset_.resize(num_vertices + 1);
        offset_[0] = 0;
        std::partial_sum(counts.begin(), counts.end(), offset_.begin() + 1);

        // 4. Second pass: Populate the vert2cell_ data vector.
        // We pre-allocate the exact memory needed, avoiding reallocations.
        vert2cell_.resize(cells.size());
        // Use a copy of counts to track the current insertion position for each vertex.
        std::vector<size_t> current_pos = counts;
        for (Eigen::Index i = 0; i < cells.cols(); ++i) {
            for (Eigen::Index j = 0; j < cells.rows(); ++j) {
                const size_t vertex_idx = cells(j, i);
                const size_t cell_idx = i;
                // Calculate the correct position in vert2cell_ and place the cell index.
                // The `offset_` marks the beginning of the block for this vertex,
                // and `current_pos` tells us how many we've already placed in that block.
                vert2cell_[offset_[vertex_idx] + counts[vertex_idx] - current_pos[vertex_idx]] = cell_idx;
                current_pos[vertex_idx]--;
            }
        }
    }

private:
    /// @brief A flattened list of all cell indices, grouped by vertex.
    std::vector<size_t> vert2cell_;
    /// @brief Stores the starting index in `vert2cell_` for each vertex's list of cells.
    /// `offset_[i+1] - offset_[i]` gives the number of cells for vertex `i`.
    std::vector<size_t> offset_;
};
} // namespace zcy
