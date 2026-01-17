#pragma once
#include "vertex_based_topo.hpp"
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <fmt/ranges.h>
#include <iostream>
#include <set>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <unordered_set>
namespace zcy {
struct impact_zone {
    std::vector<size_t> gl_eleIds, gl_vertIds;
    std::vector<size_t> lc_bdIds;
};

Eigen::MatrixXi impact_zone_field(const impact_zone& iz, size_t num_verts);

template <int nv, typename INT>
std::tuple<std::vector<size_t>, std::vector<size_t>>
get_one_ring_eles_and_verts_of_verts(
    const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    const std::vector<size_t>& vIds,
    const vertex_based_topo& vbt)
{
    std::unordered_set<size_t> one_ring_eles;
    std::unordered_set<size_t> one_ring_verts;

    for (const size_t vId : vIds) {
        auto adjacent_eles = vbt.getCellsOfVertex(vId);

        for (const size_t ele_id : adjacent_eles) {
            one_ring_eles.insert(ele_id);
            const auto& ele_verts = eles.col(ele_id);
            one_ring_verts.insert(ele_verts.begin(), ele_verts.end());
        }
    }

    std::vector<size_t> eles_vec(one_ring_eles.begin(), one_ring_eles.end());
    std::vector<size_t> verts_vec(one_ring_verts.begin(), one_ring_verts.end());

    return { eles_vec, verts_vec };
}
// Optimized version without vertex_based_topo - uses hash maps for better performance
template <int nv, typename INT>
std::tuple<std::vector<size_t>, std::vector<size_t>> get_one_ring_eles_and_verts_of_verts(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles, const std::vector<size_t>& vIds)
{
    std::unordered_set<size_t> one_ring_eles, one_ring_verts;
    std::unordered_set<size_t> target_vIds(vIds.begin(), vIds.end());

    // Reasonable pre-allocation based on typical mesh connectivity
    one_ring_eles.reserve(vIds.size() * 6);
    one_ring_verts.reserve(vIds.size() * 12);

    // Step 1: Find all elements that contain any of the target vertices
    for (size_t ele_id = 0; ele_id < eles.cols(); ++ele_id) {
        const auto ele = eles.col(ele_id);
        bool contains_target_vertex = false;

        // Check if any vertex in this element is in our target set
        for (int i = 0; i < nv; ++i) {
            if (target_vIds.count(ele[i])) {
                contains_target_vertex = true;
                break;
            }
        }

        if (contains_target_vertex) {
            one_ring_eles.insert(ele_id);
        }
    }

    // Step 2: Collect ALL vertices from the found elements
    for (const size_t ele_id : one_ring_eles) {
        const auto ele = eles.col(ele_id);
        for (int i = 0; i < nv; ++i) {
            one_ring_verts.insert(ele[i]);
        }
    }

    std::vector<size_t> eles_vec(one_ring_eles.begin(), one_ring_eles.end());
    std::vector<size_t> verts_vec(one_ring_verts.begin(), one_ring_verts.end());
    return { eles_vec, verts_vec };
}

// Optimized version that preserves the original working logic
template <int nv, typename INT>
std::tuple<std::set<size_t>, std::set<size_t>> get_n_rings_verts_of_verts(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles, const std::vector<size_t>& vIds, size_t n)
{
    vertex_based_topo vbt;
    vbt.set_topo(eles);

    // Use unordered_set for faster insertion and lookup, convert to set at the end
    std::unordered_set<size_t> one_ring_eles, one_ring_verts;
    std::vector<size_t> current_vIds = vIds;

    // Reasonable pre-allocation
    one_ring_eles.reserve(vIds.size() * 6 * n);
    one_ring_verts.reserve(vIds.size() * 12 * n);

    for (size_t i = 0; i < n; ++i) {
        auto [eles_vec, verts_vec] = get_one_ring_eles_and_verts_of_verts(eles, current_vIds, vbt);
        one_ring_eles.insert(eles_vec.begin(), eles_vec.end());
        one_ring_verts.insert(verts_vec.begin(), verts_vec.end());
        current_vIds = verts_vec;

        // Early termination if no new vertices found
        if (current_vIds.empty()) {
            break;
        }
    }

    // Convert to sets for interface compatibility
    std::set<size_t> result_eles(one_ring_eles.begin(), one_ring_eles.end());
    std::set<size_t> result_verts(one_ring_verts.begin(), one_ring_verts.end());

    return { result_eles, result_verts };
}

// used for scalar
template <int nv, typename INT>
std::vector<size_t> get_n_rings_of_vert_until_maxDof(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles, size_t vId, size_t max_dof, const vertex_based_topo& vbt)
{
    std::unordered_set<size_t> verts_set { vId }, new_verts;
    std::vector<size_t> current_boundary { vId };

    while (verts_set.size() < max_dof) {
        for (auto& p : current_boundary) {
            for (auto cell_id : vbt.getCellsOfVertex(p)) {
                for (auto new_p : eles.col(cell_id)) {
                    if (!verts_set.contains(new_p)) {
                        new_verts.insert(new_p);
                    }
                }
            }
        }
        if (new_verts.empty()) {
            break; // No new vertices found, exit early
        }
        verts_set.insert(new_verts.begin(), new_verts.end());
        current_boundary.clear();
        current_boundary.insert(current_boundary.end(), new_verts.begin(), new_verts.end());
        new_verts.clear();
    }

    std::vector<size_t> result_verts(verts_set.begin(), verts_set.end());
    std::sort(result_verts.begin(), result_verts.end());
    return result_verts;
}
template <int nv, typename INT>
std::vector<size_t> get_n_rings_of_vert(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles, size_t vId, size_t n, const vertex_based_topo& vbt)
{
    std::unordered_set<size_t> verts_set { vId }, new_verts;
    std::vector<size_t> current_boundary { vId };

    for (size_t i = 0; i < n; ++i) {
        for (auto& p : current_boundary) {
            for (auto cell_id : vbt.getCellsOfVertex(p)) {
                for (auto new_p : eles.col(cell_id)) {
                    if (!verts_set.contains(new_p)) {
                        new_verts.insert(new_p);
                    }
                }
            }
        }
        if (new_verts.empty()) {
            break; // No new vertices found, exit early
        }
        verts_set.insert(new_verts.begin(), new_verts.end());
        current_boundary.clear();
        current_boundary.insert(current_boundary.end(), new_verts.begin(), new_verts.end());
        new_verts.clear();
    }

    std::vector<size_t> result_verts(verts_set.begin(), verts_set.end());
    std::sort(result_verts.begin(), result_verts.end());
    return result_verts;
}

// this only use for scalar
template <int nv, typename INT>
std::vector<std::tuple<std::vector<size_t>, std::vector<size_t>>> getOrderAndOffsetOfImpactZoneOverlap(
    const std::vector<size_t>& orderA, const std::vector<size_t>& offsetA,
    const std::vector<size_t>& orderB, const std::vector<size_t>& offsetB,
    std::vector<size_t> dirchlet_bd,
    std::vector<int> dof_from_before_to_after,
    const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    size_t max_dofs_or_radius, size_t ndofs, bool use_radius, bool use_merge)
{
    std::vector<std::vector<size_t>> bds;
    {
        std::vector<size_t> SA_bd(offsetA.back() - offsetA[offsetA.size() - 2]), SB_bd(offsetB.back() - offsetB[offsetB.size() - 2]);
        std::copy(orderA.begin() + offsetA[offsetA.size() - 2], orderA.end(), SA_bd.begin());
        std::copy(orderB.begin() + offsetB[offsetB.size() - 2], orderB.end(), SB_bd.begin());
        std::sort(dirchlet_bd.begin(), dirchlet_bd.end());
        std::sort(SA_bd.begin(), SA_bd.end());
        std::sort(SB_bd.begin(), SB_bd.end());
        std::vector<size_t> SA_bd_remove_dirchlet, SB_bd_remove_dirchlet;
        SA_bd_remove_dirchlet.reserve(SA_bd.size());
        SB_bd_remove_dirchlet.reserve(SB_bd.size());
        std::set_difference(SA_bd.begin(), SA_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SA_bd_remove_dirchlet));
        std::set_difference(SB_bd.begin(), SB_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SB_bd_remove_dirchlet));
        bds.push_back(SA_bd_remove_dirchlet);
        bds.push_back(SB_bd_remove_dirchlet);
    }
    spdlog::info("get boundary");

    // FIND CROSS ID
    for (auto& bdIds : bds) {
        std::sort(bdIds.begin(), bdIds.end());
    }
    std::vector<size_t> cross_ids;
    for (size_t pi = 0; pi < bds.size() - 1; ++pi) {
        for (size_t pj = pi + 1; pj < bds.size(); ++pj) {
            std::set_intersection(
                bds[pi].begin(),
                bds[pi].end(),
                bds[pj].begin(),
                bds[pj].end(),
                std::back_inserter(cross_ids));
        }
    }
    // remove duplicate
    std::sort(cross_ids.begin(), cross_ids.end());
    cross_ids.erase(std::unique(cross_ids.begin(), cross_ids.end()), cross_ids.end());
    spdlog::info("get cross_ids , cross partition number: {}", cross_ids.size());

    std::vector<std::tuple<std::vector<size_t>, std::vector<size_t>>> result;
    std::vector<bool> is_contained(cross_ids.size(), false);

    vertex_based_topo vbt;
    vbt.set_topo(eles);
    for (size_t idx = 0; idx < cross_ids.size(); ++idx) {
        // Skip if this cross_id is already contained in a previous result
        if (is_contained[idx] && use_merge) {
            spdlog::info("Skipping cross_id {} at index {} as it's already contained", cross_ids[idx], idx);
            continue;
        }

        const auto& cross_id = cross_ids[idx];
        std::vector<size_t> order(ndofs);
        std::vector<size_t> offset(3, 0);
        std::vector<bool> is_perm(ndofs, false);

        std::vector<size_t> verts_vec = use_radius ? get_n_rings_of_vert(eles, cross_id, max_dofs_or_radius, vbt) : get_n_rings_of_vert_until_maxDof(eles, cross_id, max_dofs_or_radius, vbt);

        // // Check if any remaining cross_ids are contained in this result
        if(use_merge){
            for (size_t j = idx + 1; j < cross_ids.size(); ++j) {
                if (!is_contained[j] && std::count(verts_vec.begin(), verts_vec.end(), cross_ids[j])) {
                    is_contained[j] = true;
                    spdlog::info("Cross_id {} at index {} is contained in result of cross_id {}", cross_ids[j], j, cross_id);
                }
            }
        }


        int i = 0;
        for (auto v : verts_vec) {
            order[i++] = v;
            // check v is contained
            is_perm[v] = true;
        }
        offset[1] = i;
        for (int j = 0; j < ndofs; j++) {
            if (!is_perm[j]) {
                order[i++] = j;
            }
        }

        offset[2] = ndofs;

        result.push_back({ order, offset });
    }

    return result;
}

template <int nv, typename INT>
std::vector<std::tuple<std::vector<size_t>, std::vector<size_t>>> getOrderAndOffsetOfImpactZoneOverlap(
    const std::vector<size_t>& orderA, const std::vector<size_t>& offsetA,
    const std::vector<size_t>& orderB, const std::vector<size_t>& offsetB,
    std::vector<size_t> dirchlet_bd,
    std::vector<int> dof_from_before_to_after,
    const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    size_t radius, size_t ndofs)
{

    std::vector<std::vector<size_t>> bds;
    {
        std::vector<size_t> SA_bd(offsetA.back() - offsetA[offsetA.size() - 2]), SB_bd(offsetB.back() - offsetB[offsetB.size() - 2]);
        std::copy(orderA.begin() + offsetA[offsetA.size() - 2], orderA.end(), SA_bd.begin());
        std::copy(orderB.begin() + offsetB[offsetB.size() - 2], orderB.end(), SB_bd.begin());
        std::sort(dirchlet_bd.begin(), dirchlet_bd.end());
        std::sort(SA_bd.begin(), SA_bd.end());
        std::sort(SB_bd.begin(), SB_bd.end());
        std::vector<size_t> SA_bd_remove_dirchlet, SB_bd_remove_dirchlet;
        SA_bd_remove_dirchlet.reserve(SA_bd.size());
        SB_bd_remove_dirchlet.reserve(SB_bd.size());
        std::set_difference(SA_bd.begin(), SA_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SA_bd_remove_dirchlet));
        std::set_difference(SB_bd.begin(), SB_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SB_bd_remove_dirchlet));
        bds.push_back(SA_bd_remove_dirchlet);
        bds.push_back(SB_bd_remove_dirchlet);
    }
    spdlog::info("get boundary");

    // FIND CROSS ID
    for (auto& bdIds : bds) {
        std::sort(bdIds.begin(), bdIds.end());
    }
    std::vector<size_t> cross_ids;
    for (size_t pi = 0; pi < bds.size() - 1; ++pi) {
        for (size_t pj = pi + 1; pj < bds.size(); ++pj) {
            std::set_intersection(
                bds[pi].begin(),
                bds[pi].end(),
                bds[pj].begin(),
                bds[pj].end(),
                std::back_inserter(cross_ids));
        }
    }
    // remove duplicate
    std::sort(cross_ids.begin(), cross_ids.end());
    cross_ids.erase(std::unique(cross_ids.begin(), cross_ids.end()), cross_ids.end());
    spdlog::info("get cross_ids , cross partition number: {}", cross_ids.size());

    std::vector<std::tuple<std::vector<size_t>, std::vector<size_t>>> result;

    for (const auto& cross_id : cross_ids) {
        std::vector<size_t> cross_id_vec { cross_id };
        std::vector<size_t> order(ndofs);
        std::vector<size_t> offset(3, 0);
        std::vector<bool> is_perm(ndofs, false);
        auto [eles_vec, verts_vec] = get_n_rings_verts_of_verts(eles, cross_id_vec, radius);
        int i = 0;
        for (auto v : verts_vec) {
            order[i++] = v;
            is_perm[v] = true;
        }
        offset[1] = i;
        for (int j = 0; j < ndofs; j++) {
            if (!is_perm[j]) {
                order[i++] = j;
            }
        }

        offset[2] = ndofs;

        result.push_back({ order, offset });
    }

    return result;
}

template <int nv, typename INT>
std::tuple<std::vector<size_t>, std::vector<size_t>> getOrderAndOffsetOfImpactZone(
    const std::vector<size_t>& orderA, const std::vector<size_t>& offsetA,
    const std::vector<size_t>& orderB, const std::vector<size_t>& offsetB,
    std::vector<size_t> dirchlet_bd,
    std::vector<int> dof_from_before_to_after,
    const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    size_t radius, size_t ndofs)
{

    std::vector<std::vector<size_t>> bds;
    {
        std::vector<size_t> SA_bd(offsetA.back() - offsetA[offsetA.size() - 2]), SB_bd(offsetB.back() - offsetB[offsetB.size() - 2]);
        std::copy(orderA.begin() + offsetA[offsetA.size() - 2], orderA.end(), SA_bd.begin());
        std::copy(orderB.begin() + offsetB[offsetB.size() - 2], orderB.end(), SB_bd.begin());
        std::sort(dirchlet_bd.begin(), dirchlet_bd.end());
        std::sort(SA_bd.begin(), SA_bd.end());
        std::sort(SB_bd.begin(), SB_bd.end());
        std::vector<size_t> SA_bd_remove_dirchlet, SB_bd_remove_dirchlet;
        SA_bd_remove_dirchlet.reserve(SA_bd.size());
        SB_bd_remove_dirchlet.reserve(SB_bd.size());
        std::set_difference(SA_bd.begin(), SA_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SA_bd_remove_dirchlet));
        std::set_difference(SB_bd.begin(), SB_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SB_bd_remove_dirchlet));
        bds.push_back(SA_bd_remove_dirchlet);
        bds.push_back(SB_bd_remove_dirchlet);
    }
    spdlog::info("get boundary");

    // FIND CROSS ID
    for (auto& bdIds : bds) {
        std::sort(bdIds.begin(), bdIds.end());
    }
    std::vector<size_t> cross_ids;
    for (size_t pi = 0; pi < bds.size() - 1; ++pi) {
        for (size_t pj = pi + 1; pj < bds.size(); ++pj) {
            std::set_intersection(
                bds[pi].begin(),
                bds[pi].end(),
                bds[pj].begin(),
                bds[pj].end(),
                std::back_inserter(cross_ids));
        }
    }
    // remove duplicate
    std::sort(cross_ids.begin(), cross_ids.end());
    cross_ids.erase(std::unique(cross_ids.begin(), cross_ids.end()), cross_ids.end());
    spdlog::info("get cross_ids");
    std::vector<size_t> order(ndofs);
    std::vector<size_t> offset(cross_ids.size() + 2, 0); //

    std::vector<size_t> impact_order;
    size_t group = 0;
    for (const auto& cross_id : cross_ids) {
        std::vector<size_t> cross_id_vec { cross_id };
        // spdlog::info("start:get cross_id of group {}, cross_id is {}", group, cross_id);
        auto [eles_vec, verts_vec] = get_n_rings_verts_of_verts(eles, cross_id_vec, radius);
        // spdlog::info("end:get cross_id of group {}", group);
        // check neighbour overlap
        for (const auto& vert : verts_vec) {
            if (std::find(impact_order.begin(), impact_order.end(), vert) != impact_order.end()) {
                throw std::runtime_error(fmt::format(
                    "neighbour overlap detected for vertex {}. Consider reducing the radius.", vert));
            }
        }
        impact_order.insert(impact_order.end(), verts_vec.begin(), verts_vec.end());
        spdlog::info("impact_order size: {}", impact_order.size());
        offset[group + 1] = impact_order.size();
        group++;
    }
    offset[group + 1] = ndofs;
    std::vector<bool> is_perm(ndofs, false);
    for (size_t i = 0; i < impact_order.size(); ++i) {
        order[i] = impact_order[i];
        is_perm[impact_order[i]] = true;
    }
    size_t idx = impact_order.size();
    for (size_t i = 0; i < ndofs; ++i) {
        if (!is_perm[i]) {
            order[idx++] = i;
        }
    }
    // check this function
    if (idx != order.size()) {
        throw std::runtime_error(fmt::format(
            "the function get_order_and_offset_of_impact_zone is wrong."));
    }

    return { order, offset };
}

/*     key function     */
template <int nv, typename INT>
impact_zone get_combined_impact_zone_of_cross(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    std::vector<std::vector<size_t>> bdIds_of_partitions, // 每一个partition的boundary
    size_t num_neighbour)
{
    // get cross
    for (auto& bdIds : bdIds_of_partitions) {
        std::sort(bdIds.begin(), bdIds.end());
    }
    std::vector<size_t> cross_ids;
    for (size_t pi = 0; pi < bdIds_of_partitions.size() - 1; ++pi) {
        for (size_t pj = pi + 1; pj < bdIds_of_partitions.size(); ++pj) {
            std::set_intersection(
                bdIds_of_partitions[pi].begin(),
                bdIds_of_partitions[pi].end(),
                bdIds_of_partitions[pj].begin(),
                bdIds_of_partitions[pj].end(),
                std::back_inserter(cross_ids));
        }
    }
    // remove duplicate
    std::sort(cross_ids.begin(), cross_ids.end());
    cross_ids.erase(std::unique(cross_ids.begin(), cross_ids.end()), cross_ids.end());
    // get impact zone
    impact_zone impact_zone;
    std::set<size_t> gl_eleIds, gl_vertIds;
    for (const auto& cross_id : cross_ids) {
        std::vector<size_t> cross_id_vec { cross_id };
        // auto [eles_vec, verts_vec] = get_n_rings_verts_of_verts<INT>(eles, cross_id_vec, num_neighbour);
        auto [eles_vec, verts_vec] = get_n_rings_verts_of_verts(eles, cross_id_vec, num_neighbour);
        /* verts_vec is the neighbour node of */
        gl_eleIds.insert(eles_vec.begin(), eles_vec.end());
        gl_vertIds.insert(verts_vec.begin(), verts_vec.end());
    }
    impact_zone.gl_eleIds = std::vector<size_t>(gl_eleIds.begin(), gl_eleIds.end());
    impact_zone.gl_vertIds = std::vector<size_t>(gl_vertIds.begin(), gl_vertIds.end());
    // set boundary ids
    std::set<size_t> bdIds_all;
    for (const auto& bdIds : bdIds_of_partitions) {
        bdIds_all.insert(bdIds.begin(), bdIds.end());
    }
    impact_zone.lc_bdIds.clear();
    impact_zone.lc_bdIds.reserve(bdIds_all.size());
    size_t lc_vid = 0;
    for (auto v : impact_zone.gl_vertIds) {
        if (bdIds_all.contains(v)) {
            impact_zone.lc_bdIds.push_back(lc_vid);
        }
        lc_vid++;
    }

    return impact_zone;
}

template <int nv, typename INT>
int get_impact_zone_of_cross(const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles, std::vector<std::vector<size_t>> bdIds_of_partitions, size_t num_neighbour)
{
    // get cross
    for (auto& bdIds : bdIds_of_partitions) {
        std::sort(bdIds.begin(), bdIds.end());
    }
    std::vector<size_t> cross_ids;
    for (size_t pi = 0; pi < bdIds_of_partitions.size() - 1; ++pi) {
        for (size_t pj = pi + 1; pj < bdIds_of_partitions.size(); ++pj) {
            std::set_intersection(
                bdIds_of_partitions[pi].begin(),
                bdIds_of_partitions[pi].end(),
                bdIds_of_partitions[pj].begin(),
                bdIds_of_partitions[pj].end(),
                std::back_inserter(cross_ids));
        }
    }
    // remove duplicate
    std::sort(cross_ids.begin(), cross_ids.end());
    cross_ids.erase(std::unique(cross_ids.begin(), cross_ids.end()), cross_ids.end());
    // get impact zone
    std::vector<impact_zone> impact_zones;
    for (const auto& cross_id : cross_ids) {
        impact_zone zone;
        std::vector<size_t> cross_id_vec { cross_id };
        auto [eles_vec, verts_vec] = get_n_rings_eles_and_verts_of_verts<INT>(eles, cross_id_vec, num_neighbour);
        zone.gl_eleIds = eles_vec.begin();
        zone.gl_vertIds = verts_vec;
        std::sort(verts_vec.begin(), verts_vec.end());
    }
    throw std::runtime_error("not completete.");
    return 0;
}

Eigen::SparseMatrix<double> get_modes_of_impact_zone(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M, const impact_zone& iz, int neig);

template <int nv, typename INT>
Eigen::SparseMatrix<double> get_modes_of_impact_zone_from_partition(
    const std::vector<size_t>& orderA, const std::vector<size_t>& offsetA,
    const std::vector<size_t>& orderB, const std::vector<size_t>& offsetB,
    std::vector<size_t> dirchlet_bd,
    std::vector<int> dof_from_before_to_after,
    const Eigen::Matrix<INT, nv, Eigen::Dynamic>& eles,
    size_t radius, size_t neig,
    const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& M,
    impact_zone& zone_A_B)
{
    std::vector<std::vector<size_t>> bds;
    {
        std::vector<size_t> SA_bd(offsetA.back() - offsetA[offsetA.size() - 2]), SB_bd(offsetB.back() - offsetB[offsetB.size() - 2]);
        std::copy(orderA.begin() + offsetA[offsetA.size() - 2], orderA.end(), SA_bd.begin());
        std::copy(orderB.begin() + offsetB[offsetB.size() - 2], orderB.end(), SB_bd.begin());
        // bds.push_back(SA_bd);
        // bds.push_back(SB_bd);
        std::sort(dirchlet_bd.begin(), dirchlet_bd.end());
        std::sort(SA_bd.begin(), SA_bd.end());
        std::sort(SB_bd.begin(), SB_bd.end());
        std::vector<size_t> SA_bd_remove_dirchlet, SB_bd_remove_dirchlet;
        SA_bd_remove_dirchlet.reserve(SA_bd.size());
        SB_bd_remove_dirchlet.reserve(SB_bd.size());
        std::set_difference(SA_bd.begin(), SA_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SA_bd_remove_dirchlet));
        std::set_difference(SB_bd.begin(), SB_bd.end(), dirchlet_bd.begin(), dirchlet_bd.end(), std::back_inserter(SB_bd_remove_dirchlet));
        bds.push_back(SA_bd_remove_dirchlet);
        bds.push_back(SB_bd_remove_dirchlet);
    }
    zone_A_B = get_combined_impact_zone_of_cross(eles, bds, radius);
    for (auto& v : zone_A_B.gl_vertIds) {
        v = dof_from_before_to_after[v];
    }
    auto S_cross_A_B = get_modes_of_impact_zone(K, M, zone_A_B, neig);
    return S_cross_A_B;
}

}
