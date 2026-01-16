#pragma once
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <cstddef>
#include <iostream>
#include <span>
#include <unordered_set>
#include <vector>

namespace zcy {
struct cms_partition {
    cms_partition() = default;
    cms_partition(const std::tuple<std::vector<size_t>, std::vector<size_t>>& order_offset);
    cms_partition(const std::vector<size_t>& order, const std::vector<size_t>& offset);

    std::vector<size_t> order;
    std::vector<size_t> offset;

    std::vector<std::vector<size_t>> blkwise_bd;

    // template <typename INT, int nv, int dim>
    //     void set_blockwise_boundary(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& cells)
    //     {
    //         size_t num_blocks = offset.size() - 2;
    //         std::unordered_set<size_t> bd_pools_set(order.begin() + offset[num_blocks], order.end());

    //         std::vector<int> tag(order.size(), -1);
    //         for (size_t pi = 0; pi < num_blocks; ++pi) {
    //             for (size_t i = offset[pi]; i < offset[pi + 1]; ++i) {
    //                 tag[order[i]] = pi;
    //             }
    //         }

    //         std::unordered_map<size_t, std::vector<size_t>> dof2cells;
    //         for (size_t ci = 0; ci < cells.cols(); ++ci) {
    //             for (size_t ri = 0; ri < nv; ++ri) {
    //                 INT vId = cells(ri, ci);
    //                 for (INT di = 0; di < dim; ++di) {
    //                     INT dof = (vId * dim) + di;
    //                     if (bd_pools_set.contains(dof)) {
    //                         dof2cells[dof].push_back(ci);
    //                     }
    //                 }
    //             }
    //         }

    //         blkwise_bd.resize(num_blocks);
    //         for (const auto& [dof, cell_ids] : dof2cells) {
    //             for (auto cell_id : cell_ids) {
    //                 for (size_t ri = 0; ri < nv; ++ri) {
    //                     INT vId = cells(ri, cell_id);
    //                     if (vId == -1) {
    //                         continue;
    //                     }
    //                     for (INT di = 0; di < dim; ++di) {
    //                         INT dof = (vId * dim) + di;
    //                         if (tag[dof] != -1) {
    //                             blkwise_bd[tag[vId]].push_back(dof);
    //                         }
    //                     }
    //                 }
    //             }
    //         }
    //         for (auto& bd : blkwise_bd) {
    //             std::sort(bd.begin(), bd.end());
    //         }
    //     }
    // get topo from K
    void set_blockwise_boundary(const Eigen::SparseMatrix<double>& K)
    {
        size_t num_blocks = offset.size() - 2;

        std::vector<int> tag(order.size(), -1);
        for (size_t pi = 0; pi < num_blocks; ++pi) {
            for (size_t i = offset[pi]; i < offset[pi + 1]; ++i) {
                tag[order[i]] = pi;
            }
        }

        // loop through boundary
        blkwise_bd.resize(num_blocks);
        std::span<const size_t> bd_span(order.begin() + offset[num_blocks], order.end());
        for (size_t i = 0; i < bd_span.size(); ++i) {
            size_t bd_dof = bd_span[i];
            for (Eigen::SparseMatrix<double>::InnerIterator it(K, bd_dof); it; ++it) {
                size_t nz_dof = it.index();
                if (tag[nz_dof] != -1) {
                    blkwise_bd[tag[nz_dof]].push_back(bd_dof);
                }
            }
        }

        for (auto& bd : blkwise_bd) {
            std::sort(bd.begin(), bd.end());
        }
    }

    size_t num_block() const;
};

struct cms_res {
    cms_res() { }
    cms_res(const std::vector<Eigen::MatrixXd>& phi, const std::vector<Eigen::VectorXd>& evalue);
    std::vector<Eigen::MatrixXd> phi;
    std::vector<Eigen::VectorXd> evalue;
    Eigen::MatrixXd phi_bd;
    Eigen::VectorXd evalue_bd;
    std::vector<Eigen::MatrixXd> M_red_blk;
    Eigen::MatrixXd K_red_blk;
    double memory_cost_in_mb() const;
    double memory_cost_of_bb_in_mb() const;
    double memory_cost_of_eig_substructure() const;
    bool null_eigen_values() const
    {
        bool equal_to_negative_one = true;
        for (const auto& ev : evalue) {
            if ((ev.array() != -1).any()) {
                equal_to_negative_one = false;
                break;
            }
        }
        return equal_to_negative_one;
    }
};

}
