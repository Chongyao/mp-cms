#pragma once
#include "macro.h"
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fmt/ranges.h>
#include <map>
#include <metis.h>
#include <numeric>
#include <set>
#include <spdlog/spdlog.h>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace zcy {

template <int nv, int dim, int fd = dim>
std::tuple<std::vector<size_t>, std::vector<size_t>>
unstructured_mesh_partition_element_single(const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t kx, size_t ky, size_t kz,
    bool shift_x = false, bool shift_y = false, bool shift_z = false)
{
    static_assert(fd > 0, "fd must be positive");
    ENSURE_INPUT(kx > 0 && ky > 0 && kz > 0);
    Eigen::Matrix<double, 3, 2> bd_box;
    bd_box.setZero();

    for (int d = 0; d < std::min(3, dim); ++d) {
        bd_box(d, 0) = verts.row(d).minCoeff();
        bd_box(d, 1) = verts.row(d).maxCoeff();
    }

    Eigen::Vector3d step;
    step(0) = (bd_box(0, 1) - bd_box(0, 0)) / kx;
    step(1) = (bd_box(1, 1) - bd_box(1, 0)) / ky;
    step(2) = (bd_box(2, 1) - bd_box(2, 0)) / kz;

    auto set_node = [](size_t k, bool shift, double s, double low) {
        Eigen::VectorXd node(k + shift);
        node(0) = low;
        size_t offset = 1;
        if (shift) {
            node(1) = low + s / 2.0;
            ++offset;
        }
        for (size_t i = 0; i < k - 1; ++i) {
            node(offset) = node(offset - 1) + s;
            ++offset;
        }
        return node;
    };
    std::array<Eigen::VectorXd, 3> nodes;
    nodes[0] = set_node(kx, shift_x, step(0), bd_box(0, 0));
    nodes[1] = set_node(ky, shift_y, step(1), bd_box(1, 0));
    nodes[2] = set_node(kz, shift_z, step(2), bd_box(2, 0));

    auto get_dir_coor = [](const Eigen::VectorXd& node, double v) -> int {
        int coor = 0;
        for (int i = static_cast<int>(node.size()) - 1; i >= 0; --i) {
            if (v > node(i)) {
                coor = i;
                break;
            }
        }
        return coor;
    };

    std::vector<Eigen::Vector4<size_t>> cell_coor(verts.cols());
#pragma omp parallel for
    for (size_t i = 0; i < verts.cols(); ++i) {

        for (int d = 0; d < 3; ++d) {
            double coord = 0.0;
            if (d < dim)
                coord = verts(d, i);
            cell_coor[i](d) = get_dir_coor(nodes[d], coord);
        }
        cell_coor[i](3) = i;
    }

    std::vector<bool> is_boundary(verts.cols(), false);
    for (int ec = 0; ec < eles.cols(); ++ec) {
        Eigen::Vector3<size_t> first_cc = cell_coor[eles(0, ec)].template topRows<3>();
        bool spans = false;
        for (int lv = 1; lv < nv; ++lv) {
            if (cell_coor[eles(lv, ec)].template topRows<3>() != first_cc) {
                spans = true;
                break;
            }
        }
        if (!spans)
            continue;

        std::vector<Eigen::Vector3<size_t>> group_cc;
        std::vector<std::vector<size_t>> group_vids;
        group_cc.reserve(nv);
        group_vids.reserve(nv);
        for (int lv = 0; lv < nv; ++lv) {
            size_t vid = eles(lv, ec);
            Eigen::Vector3<size_t> cc = cell_coor[vid].template topRows<3>();
            int gi = -1;
            for (int g = 0; g < (int)group_cc.size(); ++g) {
                if (group_cc[g] == cc) {
                    gi = g;
                    break;
                }
            }
            if (gi == -1) {
                group_cc.push_back(cc);
                group_vids.emplace_back();
                gi = (int)group_cc.size() - 1;
            }
            group_vids[gi].push_back(vid);
        }

        if (group_cc.size() > 1) {
            Eigen::Vector3<size_t> min_cc = group_cc[0];
            for (size_t g = 1; g < group_cc.size(); ++g)
                for (int d = 0; d < 3; ++d)
                    min_cc(d) = std::min(min_cc(d), group_cc[g](d));

            auto better = [&](size_t a, size_t b) {
                Eigen::Vector3<size_t> oa = group_cc[a] - min_cc;
                Eigen::Vector3<size_t> ob = group_cc[b] - min_cc;
                size_t sa = oa(0) + oa(1) + oa(2);
                size_t sb = ob(0) + ob(1) + ob(2);
                if (sa != sb)
                    return sa > sb;
                return false;
            };
            size_t best = 0;
            for (size_t g = 1; g < group_cc.size(); ++g)
                if (better(g, best))
                    best = g;

            for (size_t g = 0; g < group_cc.size(); ++g) {
                if (g == best)
                    continue;
                for (auto vid : group_vids[g])
                    is_boundary[vid] = true;
            }
        }
    }

    auto compare_cell = [](const Eigen::Vector4<size_t>& a, const Eigen::Vector4<size_t>& b) {
        if (a(0) != b(0))
            return a(0) < b(0);
        if (a(1) != b(1))
            return a(1) < b(1);
        return a(2) < b(2);
    };
    std::sort(cell_coor.begin(), cell_coor.end(), compare_cell);

    
    kx = kx + (shift_x ? 1 : 0);
    ky = ky + (shift_y ? 1 : 0);
    kz = kz + (shift_z ? 1 : 0);

    auto make_key = [](size_t x, size_t y, size_t z) {
        std::string key;
        key.reserve(64);
        key.append(std::to_string(x)).push_back(',');
        key.append(std::to_string(y)).push_back(',');
        key.append(std::to_string(z));
        return key;
    };
    const size_t total_cells = kx * ky * kz;
    std::unordered_map<std::string, std::vector<size_t>> cell_vertices;
    cell_vertices.reserve(total_cells);

    for (const auto& cc : cell_coor) {
        if (is_boundary[cc(3)])
            continue;
        cell_vertices[make_key(cc(0), cc(1), cc(2))].push_back(cc(3));
    }

    std::vector<size_t> order;
    std::vector<size_t> offset;
    order.reserve(verts.cols() * fd);
    offset.reserve(total_cells + 2);
    offset.push_back(0);

    for (size_t x = 0; x < kx; ++x) {       // 使用 nkx
        for (size_t y = 0; y < ky; ++y) {   // 使用 nky
            for (size_t z = 0; z < kz; ++z) { // 使用 nkz
                auto it = cell_vertices.find(make_key(x, y, z));
                if (it != cell_vertices.end()) {
                    for (size_t vid : it->second) {
                        for (int d = 0; d < fd; ++d)
                            order.push_back(vid * fd + d);
                    }
                }
                offset.push_back(order.size());
            }
        }
    }

    size_t interior_dofs = order.size();
    for (const auto& cc : cell_coor) {
        size_t vid = cc(3);
        if (is_boundary[vid]) {
            for (int d = 0; d < fd; ++d)
                order.push_back(vid * fd + d);
        }
    }
    offset.push_back(order.size());

    if (order.size() != verts.cols() * (size_t)fd) {
        spdlog::error("DOF count mismatch: got {}, expected {}", order.size(), verts.cols() * (size_t)fd);
        throw std::runtime_error("DOF count mismatch");
    }

    spdlog::info("Partition(element single) interior blocks: {}, vertices: {}, fd: {}, interior dofs: {}, boundary dofs: {}",
        offset.size() - 2, verts.cols(), fd, interior_dofs, order.size() - interior_dofs);

    for (size_t i = 0; i < offset.size() - 1; ++i) {
        auto block_start = order.begin() + offset[i];
        auto block_end = order.begin() + offset[i + 1];

        // Use std::sort on the sub-range.
        std::sort(block_start, block_end);
    }

    return { order, offset };
}

template <int nv, int dim, int fd = dim>
std::tuple<std::vector<size_t>, std::vector<size_t>>
unstructured_mesh_partition_metis(const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    int num_partitions, int seed = -1)
{
    if (num_partitions <= 1) {
        std::vector<size_t> order(verts.cols() * fd);
        std::iota(order.begin(), order.end(), 0);
        return { order, { 0, order.size() } };
    }

    idx_t ne = eles.cols();
    idx_t nn = verts.cols();

    std::vector<idx_t> eptr(ne + 1);
    std::vector<idx_t> eind(ne * nv);

    eptr[0] = 0;
    for (idx_t i = 0; i < ne; ++i) {
        for (idx_t j = 0; j < nv; ++j) {
            eind[i * nv + j] = eles(j, i);
        }
        eptr[i + 1] = (i + 1) * nv;
    }

    idx_t nparts = num_partitions;
    idx_t objval;
    std::vector<idx_t> epart(ne);
    std::vector<idx_t> npart(nn);

    idx_t options[METIS_NOPTIONS];
    options[METIS_OPTION_SEED] = seed;
    METIS_SetDefaultOptions(options);
    options[METIS_OPTION_NUMBERING] = 0; // C-style numbering

    int ret = METIS_PartMeshNodal(&ne, &nn, eptr.data(), eind.data(),
        NULL, NULL, &nparts, NULL, options, &objval, epart.data(), npart.data());

    if (ret != METIS_OK) {
        throw std::runtime_error("METIS_PartMeshNodal failed with error code: " + std::to_string(ret));
    }

    std::vector<bool> is_boundary(nn, false);
    for (idx_t i = 0; i < ne; ++i) {
        std::map<idx_t, std::vector<idx_t>> partition_groups;
        for (idx_t j = 0; j < nv; ++j) {
            idx_t vertex_id = eles(j, i);
            partition_groups[npart[vertex_id]].push_back(vertex_id);
        }

        if (partition_groups.size() > 1) {
            // The last key in a std::map is the largest.
            idx_t max_part_id = partition_groups.rbegin()->first;

            // Mark all vertices as boundary, except for those in the largest partition
            for (auto const& [part_id, v_ids] : partition_groups) {
                if (part_id != max_part_id) {
                    for (const auto& v_id : v_ids) {
                        is_boundary[v_id] = true;
                    }
                }
            }
        }
    }

    std::vector<std::vector<size_t>> partitioned_dofs(nparts);
    std::vector<size_t> boundary_dofs;
    for (idx_t i = 0; i < nn; ++i) {
        if (is_boundary[i]) {
            for (int d = 0; d < fd; ++d) {
                boundary_dofs.push_back(i * fd + d);
            }
        } else {
            for (int d = 0; d < fd; ++d) {
                partitioned_dofs[npart[i]].push_back(i * fd + d);
            }
        }
    }

    std::vector<size_t> order;
    order.reserve(nn * fd);
    std::vector<size_t> offset;
    offset.push_back(0);

    size_t interior_dofs_count = 0;
    for (const auto& part_dofs : partitioned_dofs) {
        order.insert(order.end(), part_dofs.begin(), part_dofs.end());
        offset.push_back(order.size());
        interior_dofs_count += part_dofs.size();
    }

    order.insert(order.end(), boundary_dofs.begin(), boundary_dofs.end());
    offset.push_back(order.size());

    for (size_t i = 0; i < offset.size() - 1; ++i) {
        std::sort(order.begin() + offset[i], order.begin() + offset[i + 1]);
    }

    spdlog::info("Partition(metis) interior blocks: {}, vertices: {}, fd: {}, interior dofs: {}, boundary dofs: {}",
        nparts, verts.cols(), fd, interior_dofs_count, boundary_dofs.size());

    return { order, offset };
}

using Partition = std::tuple<std::vector<size_t>, std::vector<size_t>>;
template <int nv, int dim, int fd = dim>
std::tuple<Partition, Partition>
unstructured_mesh_partition_metis_pd(const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    int num_partitions, int seed = -1)
{

    auto [order_p, offset_p] = unstructured_mesh_partition_metis<nv, dim, fd>(verts, eles, num_partitions, seed);

    std::unordered_set<idx_t> boundary_verts_p;
    if (offset_p.size() > 1) {
        size_t last_block_start_idx = offset_p[offset_p.size() - 2];
        for (size_t i = last_block_start_idx; i < offset_p.back(); ++i) {
            boundary_verts_p.insert(order_p[i] / fd);
        }
    }

    idx_t ne = eles.cols();
    idx_t nn = verts.cols();

    std::vector<idx_t> eptr(ne + 1);
    std::vector<idx_t> eind(ne * nv);
    eptr[0] = 0;
    for (idx_t i = 0; i < ne; ++i) {
        for (idx_t j = 0; j < nv; ++j) {
            eind[i * nv + j] = eles(j, i);
        }
        eptr[i + 1] = (i + 1) * nv;
    }

    // Assign very high weights to the primal boundary vertices.
    std::vector<idx_t> vwgt(nn);
    const idx_t high_weight = 5; // large weight and keep node blance
    for (idx_t i = 0; i < nn; ++i) {
        if (boundary_verts_p.count(i)) {
            vwgt[i] = high_weight;
        } else {
            vwgt[i] = 1;
        }
    }

    idx_t nparts = num_partitions;
    idx_t objval;
    std::vector<idx_t> epart(ne);
    std::vector<idx_t> npart(nn);

    idx_t options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    options[METIS_OPTION_NUMBERING] = 0; // C-style numbering
    options[METIS_OPTION_SEED] = seed;
    options[METIS_OPTION_OBJTYPE] = METIS_OBJTYPE_VOL;

    int ret = METIS_PartMeshNodal(&ne, &nn, eptr.data(), eind.data(),
        vwgt.data(), vwgt.data(), &nparts, NULL, options, &objval, epart.data(), npart.data());

    if (ret != METIS_OK) {
        throw std::runtime_error("METIS_PartMeshNodal failed for dual partition with error code: " + std::to_string(ret));
    }

    // Construct the dual partition (order_d, offset_d) based on the new partitioning.
    std::vector<bool> is_boundary_d(nn, false);
    for (idx_t i = 0; i < ne; ++i) {
        std::map<idx_t, std::vector<idx_t>> partition_groups;
        for (idx_t j = 0; j < nv; ++j) {
            idx_t vertex_id = eles(j, i);
            partition_groups[npart[vertex_id]].push_back(vertex_id);
        }

        if (partition_groups.size() > 1) {
            idx_t max_part_id = partition_groups.rbegin()->first;
            for (auto const& [part_id, v_ids] : partition_groups) {
                if (part_id != max_part_id) {
                    for (const auto& v_id : v_ids) {
                        is_boundary_d[v_id] = true;
                    }
                }
            }
        }
    }

    std::vector<std::vector<size_t>> partitioned_dofs_d(nparts);
    std::vector<size_t> boundary_dofs_d;
    for (idx_t i = 0; i < nn; ++i) {
        if (is_boundary_d[i]) {
            for (int d = 0; d < fd; ++d) {
                boundary_dofs_d.push_back(i * fd + d);
            }
        } else {
            for (int d = 0; d < fd; ++d) {
                partitioned_dofs_d[npart[i]].push_back(i * fd + d);
            }
        }
    }

    std::vector<size_t> order_d;
    order_d.reserve(nn * fd);
    std::vector<size_t> offset_d;
    offset_d.push_back(0);

    for (const auto& part_dofs : partitioned_dofs_d) {
        order_d.insert(order_d.end(), part_dofs.begin(), part_dofs.end());
        offset_d.push_back(order_d.size());
    }

    order_d.insert(order_d.end(), boundary_dofs_d.begin(), boundary_dofs_d.end());
    offset_d.push_back(order_d.size());

    for (size_t i = 0; i < offset_d.size() - 1; ++i) {
        std::sort(order_d.begin() + offset_d[i], order_d.begin() + offset_d[i + 1]);
    }

    return std::make_tuple(Partition(order_p, offset_p), Partition(order_d, offset_d));
}
template <int nv>
std::tuple<std::vector<size_t>, std::vector<size_t>> unstructured_mesh_partition(const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts, const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles, size_t kx, size_t ky, size_t kz, bool shift_x = false, bool shift_y = false, bool shift_z = false)
{
    ENSURE_INPUT(kx > 0 && ky > 0 && kz > 0);
    Eigen::Matrix<double, 3, 2> bd_box;
    bd_box.col(0) = verts.rowwise().minCoeff();
    bd_box.col(1) = verts.rowwise().maxCoeff();
    Eigen::Vector3d step;
    step(0) = (bd_box(0, 1) - bd_box(0, 0)) / kx;
    step(1) = (bd_box(1, 1) - bd_box(1, 0)) / ky;
    step(2) = (bd_box(2, 1) - bd_box(2, 0)) / kz;
    auto set_node = [](size_t k, bool shift, double step, double low) {
        Eigen::VectorXd node(k + shift);
        node(0) = low;
        size_t offset = 1;
        if (shift) {
            node(1) = step / 2;
            ++offset;
        }
        for (size_t i = 0; i < k - 1; ++i) {
            node(offset) = node(offset - 1) + step;
            ++offset;
        }
        return node;
    };
    std::array<Eigen::VectorXd, 3> nodes;
    nodes[0] = set_node(kx, shift_x, step(0), bd_box(0, 0));
    nodes[1] = set_node(ky, shift_y, step(1), bd_box(1, 0));
    nodes[2] = set_node(kz, shift_z, step(2), bd_box(2, 0));

    Eigen::Vector3d k(kx, ky, kz);
    std::vector<Eigen::Vector4<size_t>> cell_coor(verts.cols());
    auto get_dir_coor = [](const Eigen::VectorXd& node, double cartesian_coor) -> int {
        int coor = 0;
        for (int i = node.size() - 1; i >= 0; --i) {
            if (cartesian_coor > node(i)) {
                coor = i;
                break;
            }
        }
        return coor;
    };
#pragma omp parallel for
    for (size_t i = 0; i < verts.cols(); ++i) {
        Eigen::Vector3d coor = verts.col(i);
        for (size_t j = 0; j < 3; ++j) {
            cell_coor[i](j) = get_dir_coor(nodes[j], coor(j));
            // auto coor_test = get_dir_coor(nodes[j], coor(j));
            // cell_coor[i](j) = floor((coor(j) - bd_box(j, 0)) / step(j));
            // if (cell_coor[i](j) == k(j)) {
            //     cell_coor[i](j) = k(j) - 1;
            // }
            // if (coor_test != cell_coor[i](j)) {
            //     getchar();
            // }
        }
        cell_coor[i](3) = i;
    }

    std::vector<bool> vert_at_boundary(verts.cols(), false);
    // extract boundary first
    for (const auto& ele : eles.colwise()) {
        Eigen::Vector3<size_t> cell_coor_0 = cell_coor[ele(0)].template topRows<3>();
        bool ele_at_boundary = false;
        for (size_t i = 1; i < ele.size(); ++i) {
            Eigen::Vector3<size_t> cell_coor_i = cell_coor[ele(i)].template topRows<3>();
            if (cell_coor_i != cell_coor_0) {
                ele_at_boundary = true;
                break;
            }
        }
        if (ele_at_boundary) {
            for (size_t i = 0; i < ele.size(); ++i) {
                vert_at_boundary[ele(i)] = true;
            }
        }
    }
    auto compare_cell_coor = [](const Eigen::Vector4<size_t>& a, const Eigen::Vector4<size_t>& b) -> bool {
        if (a(0) != b(0)) {
            return a(0) < b(0);
        } else if (a(1) != b(1)) {
            return a(1) < b(1);
        } else {
            return a(2) < b(2);
        }
    };

    std::sort(cell_coor.data(), cell_coor.data() + cell_coor.size(), compare_cell_coor);

    std::vector<size_t> order, offset, boundary;
    offset.emplace_back(0);
    Eigen::Vector3<size_t> cell_coor_now = cell_coor[0].topRows<3>();
    for (size_t i = 0; i < cell_coor.size(); ++i) {
        const auto& cell_coor_i = cell_coor[i];
        if (vert_at_boundary[cell_coor_i(3)]) {
            boundary.push_back(cell_coor_i(3));
            continue; // skip boundary cells
        }
        order.push_back(cell_coor_i(3));
        if (cell_coor_i.topRows<3>() != cell_coor_now) {
            offset.push_back(order.size());
            cell_coor_now = cell_coor_i.topRows<3>();
        }
    }
    offset.push_back(order.size());
    spdlog::info("offset {}", offset);

    order.insert(order.end(), boundary.begin(), boundary.end());
    offset.push_back(order.size());

    return { order, offset };
}

// Currently, this function only works under cube mesh without reporting an error.
/*
 * dim is spacial dimension for the mesh,
 * fd is the dimension of the solution field, Laplacian: 1, Elasticity: 3
 */
template <int nv, int dim, int fd = dim>
std::tuple<std::vector<size_t>, std::vector<size_t>> unstructured_mesh_partition_single(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    size_t nseg_x, size_t nseg_y, size_t nseg_z, double eps)
{
    using namespace std;
    vector<size_t> order;
    vector<size_t> offset;

    Eigen::Vector3d min_corner = verts.rowwise().minCoeff();
    Eigen::Vector3d max_corner = verts.rowwise().maxCoeff();

    std::vector<double> x_cuts(nseg_x + 1);
    std::vector<double> y_cuts(nseg_y + 1);
    std::vector<double> z_cuts(nseg_z + 1);

    double dx = (max_corner[0] - min_corner[0]) / nseg_x;
    double dy = (max_corner[1] - min_corner[1]) / nseg_y;
    double dz = (max_corner[2] - min_corner[2]) / nseg_z;

    for (size_t i = 0; i <= nseg_x; ++i)
        x_cuts[i] = min_corner[0] + i * dx;
    for (size_t i = 0; i <= nseg_y; ++i)
        y_cuts[i] = min_corner[1] + i * dy;
    for (size_t i = 0; i <= nseg_z; ++i)
        z_cuts[i] = min_corner[2] + i * dz;

    size_t num_partition = nseg_x * nseg_y * nseg_z;
    std::vector<std::vector<size_t>> vert_group(num_partition);

    size_t nverts = verts.cols();
    for (size_t i = 0; i < nverts; ++i) {
        Eigen::Vector3d v = verts.col(i);

        size_t ix = std::min(static_cast<size_t>((v[0] - min_corner[0]) / dx), nseg_x - 1);
        size_t iy = std::min(static_cast<size_t>((v[1] - min_corner[1]) / dy), nseg_y - 1);
        size_t iz = std::min(static_cast<size_t>((v[2] - min_corner[2]) / dz), nseg_z - 1);

        size_t voxel_id = ix + nseg_x * (iy + nseg_y * iz);

        vert_group[voxel_id].push_back(i);
    }

    std::unordered_set<size_t> boundary_set;
    for (size_t i = 0; i < nverts; ++i) {
        Eigen::Vector3d v = verts.col(i);
        bool on_boundary = false;
        for (size_t xi = 1; xi < nseg_x; ++xi) {
            if (std::abs(v[0] - x_cuts[xi]) < eps && v[0] >= x_cuts[xi]) {
                on_boundary = true;
                break;
            }
        }
        if (!on_boundary) {
            for (size_t yi = 1; yi < nseg_y; ++yi) {
                if (std::abs(v[1] - y_cuts[yi]) < eps && v[1] >= y_cuts[yi]) {
                    on_boundary = true;
                    break;
                }
            }
        }
        if (!on_boundary) {
            for (size_t zi = 1; zi < nseg_z; ++zi) {
                if (std::abs(v[2] - z_cuts[zi]) < eps && v[2] >= z_cuts[zi]) {
                    on_boundary = true;
                    break;
                }
            }
        }

        if (on_boundary)
            boundary_set.insert(i);
    }

    offset.reserve(num_partition + 1);
    offset.push_back(0);
    for (size_t par = 0; par < num_partition; ++par) {
        for (auto vid : vert_group[par]) {
            if (boundary_set.find(vid) == boundary_set.end()) { // 跳过边界自由度
                for (int d = 0; d < fd; d++) {
                    order.push_back(vid * fd + d);
                }
            }
        }
        offset.push_back(order.size());
    }

    for (auto vid : boundary_set) {
        for (int d = 0; d < fd; d++) {
            order.push_back(vid * fd + d);
        }
    }
    offset.push_back(order.size());
    // print information of order and offset
    spdlog::info("Order size: {}, Offset size: {}, Boundary size: {}", order.size(), offset.size(), boundary_set.size());
    for (size_t i = 0; i < offset.size() - 1; ++i) {
        auto block_start = order.begin() + offset[i];
        auto block_end = order.begin() + offset[i + 1];

        // Use std::sort on the sub-range.
        std::sort(block_start, block_end);
    }
    if (order.size() != verts.cols() * fd) {
        spdlog::error("Partition size mismatch: order size {} does not match verts.cols() * fd = {}", order.size(), verts.cols() * fd);
        throw std::runtime_error("Partition size mismatch");
    }

    return { order, offset };
}

template <int nv, int dim>
Eigen::VectorXi unstructured_mesh_partition_field(
    const Eigen::Matrix<double, dim, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& eles,
    const std::vector<size_t>& order,
    const std::vector<size_t>& offset, size_t fd = 1)
{
    ENSURE_INPUT(verts.cols() == eles.maxCoeff() + 1);
    Eigen::VectorXi partition_field(verts.cols() * fd);
    partition_field.setConstant(-1);

    for (int g = 0; g < offset.size() - 1; ++g) {
        for (size_t i = offset[g]; i < offset[g + 1]; ++i) {
            partition_field(order[i]) = g;
        }
    }

    return partition_field;
}
}
