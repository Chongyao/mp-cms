#include "cms_cross_boundary_modes.hpp"
#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "get_optimal_bdbox.hpp"
#include "mesh_topo.hpp"
#include "unstructured_mesh_partition.hpp"
#include "read_mesh_with_origin_ids.hpp"
#include "vtk.h"
#include <Eigen/Core>
#include <boost/program_options.hpp>
#include <fmt/core.h>
#include <fstream>
#include <iostream>
using namespace std;
namespace po = boost::program_options;

template <int nv>
void write_mesh(const std::string& output_path,
    const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts,
    const Eigen::Matrix<size_t, nv, Eigen::Dynamic>& ele,
    // const std::vector<size_t>& boundary_vertices,
    const Eigen::MatrixXi& partition_field)
{
    using namespace zcy;
    ofstream ofs(output_path);

    if constexpr (nv == 8) {
        elements2vtk(ofs, verts.data(), verts.cols(), ele.data(), ele.cols(), 8, static_cast<size_t>(VTK_CELL_TYPE::HEXAHEDRON));
    } else if constexpr (nv == 4) {
        elements2vtk(ofs, verts.data(), verts.cols(), ele.data(), ele.cols(), 4, static_cast<size_t>(VTK_CELL_TYPE::TETRA));
    } else if constexpr (nv == 3) {
        elements2vtk(ofs, verts.data(), verts.cols(), ele.data(), ele.cols(), 3, static_cast<size_t>(VTK_CELL_TYPE::TRIANGLE));
    }

    std::vector<int> fixed(verts.cols(), 0);
    // for (auto id : boundary_vertices) {
    //     fixed[id] = 1;
    // }

    point_data_scalar(false, ofs, fixed.data(), fixed.size(), "fixed");
    for (size_t i = 0; i < partition_field.cols(); ++i) {
        point_data_scalar(true, ofs, partition_field.col(i).data(), verts.cols(), ("partition_" + std::to_string(i)).c_str());
    }

    ofs.close();
}

void expand_order_offset_to_vector_field(std::vector<size_t>& order, std::vector<size_t>& offset)
{
    size_t original_size = order.size();
    size_t fd = 3; // 3 for elasticity
    order.resize(original_size * fd);
    for (size_t i = original_size; i > 0; i--) {
        // Save original node id before overwriting
        size_t node_id = order[i - 1];
        for (size_t d = 0; d < fd; ++d) {
            order[((i - 1) * fd) + d] = (node_id * fd) + d;
        }
    }
    for (auto& v : offset) {
        v *= fd;
    }
}

template <int nv>
void process_mesh_partition(const std::string& out_path,
    const std::string& vtk_path,
    size_t nx,
    size_t ny,
    size_t nz,
    size_t np,
    const std::string& part_alg,
    const std::string& problem_type,
    bool use_cross, bool use_merge, bool disable_rotate)
{
    Eigen::Matrix<double, 3, Eigen::Dynamic> verts;
    Eigen::Matrix<size_t, nv, Eigen::Dynamic> ele;

    Eigen::Matrix<int, nv, Eigen::Dynamic> ele_int;
    if constexpr (nv == 8 || nv == 4 || nv == 3) {
        mesh_read_from_vtk<nv>(vtk_path.c_str(), verts, ele_int);
        ele = ele_int.template cast<size_t>();
    } else {
        throw std::runtime_error("Unsupported element type with " + std::to_string(nv) + " vertices.");
    }

    Eigen::Matrix<double, 3, Eigen::Dynamic> rotated_verts;
    // Determine if rotation should be applied
    // Original logic implied rotation is coupled with auto-detection (np != 0), 
    // but if disable_rotate is set, we must not rotate.
    if (!disable_rotate && np != 0) {
        rotated_verts = zcy::rotate_to_axis_aligned(verts);
    } else {
        rotated_verts = verts;
    }

    if (np != 0) {
        Eigen::Vector3d min_coords = rotated_verts.rowwise().minCoeff();
        Eigen::Vector3d max_coords = rotated_verts.rowwise().maxCoeff();
        Eigen::Vector3d extent = max_coords - min_coords;
        Eigen::Index longest_axis = 0;
        extent.maxCoeff(&longest_axis);
        std::cout << "Bounding box: " << min_coords.transpose() << " to " << max_coords.transpose() << "\n";
        std::cout << "Extent: " << extent.transpose() << "\n";
        std::cout << "Longest axis: " << longest_axis << "\n";
        
        if (longest_axis == 0) {
            nx = np;
            ny = 1; nz = 1;
        } else if (longest_axis == 1) {
            ny = np;
            nx = 1; nz = 1;
        } else {
            nz = np;
            nx = 1; ny = 1;
        }
    }

    std::vector<zcy::cms_partition> partitions;
    std::vector<std::string> part_names;
    Eigen::MatrixXi part_field;

    if (part_alg == "normal-pd") {
        std::cout << "==================" << "Partition using " << part_alg << " algorithm" << " nx:" << nx << " ny:" << ny << " nz:" << nz << "================\n";
        std::tuple<std::vector<size_t>, std::vector<size_t>> partition_p, partition_d;
        partition_p = zcy::unstructured_mesh_partition_element_single<nv, 3, 1>(rotated_verts, ele, nx, ny, nz, false, false, false);
        bool shift_axis[3] = { false, false, false };
        if (nx > 1) {
            shift_axis[0] = true;
        }
        if (ny > 1) {
            shift_axis[1] = true;
        }
        if (nz > 1) {
            shift_axis[2] = true;
        }
        partition_d = zcy::unstructured_mesh_partition_element_single<nv, 3, 1>(rotated_verts, ele, nx, ny, nz, shift_axis[0], shift_axis[1], shift_axis[2]);
        std::cout << "rotated_verts size:" << rotated_verts.cols() << "\n";
        auto& [order_p, offset_p] = partition_p;
        auto& [order_d, offset_d] = partition_d;
        partitions.emplace_back(partition_p);
        part_names.emplace_back(fmt::format("Partition_{}_{}_{}_p", nx, ny, nz));
        partitions.emplace_back(partition_d);
        part_names.emplace_back(fmt::format("Partition_{}_{}_{}_d", nx, ny, nz));

        part_field.resize(rotated_verts.cols(), 2);

        part_field.col(0) = zcy::unstructured_mesh_partition_field<nv, 3>(rotated_verts, ele, order_p, offset_p);
        part_field.col(1) = zcy::unstructured_mesh_partition_field<nv, 3>(rotated_verts, ele, order_d, offset_d);

    } else {
        throw std::runtime_error("Unsupported partition algorithm: " + part_alg + ". Only 'normal-pd' is supported.");
    }
    if (problem_type != "lap") {
        for (auto& p : partitions) {
            expand_order_offset_to_vector_field(p.order, p.offset);
        }
    }
    for (size_t i = 0; i < partitions.size(); ++i) {
        zcy::write_partition(fmt::format("{}/{}.partition", out_path, part_names[i]), partitions[i]);
        cout << "Finished writing partition file: " << out_path << "/" << part_names[i] << ".partition\n";
    }
    std::string pname = fmt::format("Partition_Summary_{}_{}_{}_{}", part_alg, nx, ny, nz);
    write_mesh<nv>(fmt::format("{}/{}.vtk", out_path, pname), verts, ele, part_field);
}

int main(int argc, char** argv)
{
    po::options_description desc("Mesh Partitioning - Allowed options");
    desc.add_options()("help,h", "produce help message")("use-merge", po::bool_switch()->default_value(false), "merge complement partition")("out-dir,o", po::value<std::string>()->required(), "set output directory")("vtk-dir", po::value<std::string>()->required(), "set input *.vtk path")("type,t", po::value<std::string>()->required(), "set element type: hex, tet, or tri")("part-alg,a", po::value<std::string>()->default_value("normal-pd"), "set partition algorithm: normal-pd")("problem-type,p", po::value<std::string>()->default_value("elas"), "set problem type: elas or lap")("use-cross", po::bool_switch()->default_value(false), "use cross mode for metis-pd")("nx", po::value<size_t>()->default_value(1), "set the number of partition of x-axis.")("ny", po::value<size_t>()->default_value(1), "set the number of partition of y-axis.")("nz", po::value<size_t>()->default_value(1), "set the number of partition of z-axis.")("np", po::value<size_t>()->default_value(0), "auto select the partition axis (always select the longest-axis of bounding box)")("disable-rotate,d", po::bool_switch()->default_value(false), "rotate model");

    po::variables_map vm;
    try {
        po::store(po::parse_command_line(argc, argv, desc), vm);
        if (vm.count("help")) {
            std::cout << desc << "\n";
            return 0;
        }
        po::notify(vm);
    } catch (const po::error& e) {
        std::cerr << "Error: " << e.what() << "\n";
        std::cerr << desc << "\n";
        return 1;
    }

    string out_path = vm["out-dir"].as<string>();
    string vtk_path = vm["vtk-dir"].as<string>();
    size_t nx = vm["nx"].as<size_t>();
    size_t ny = vm["ny"].as<size_t>();
    size_t nz = vm["nz"].as<size_t>();
    string type = vm["type"].as<string>();
    string part_alg = vm["part-alg"].as<string>();
    string problem_type = vm["problem-type"].as<string>();
    bool use_cross = vm["use-cross"].as<bool>();
    bool use_merge = vm["use-merge"].as<bool>();
    bool disable_rotate = vm["disable-rotate"].as<bool>();

    if (type != "hex" && type != "tet" && type != "tri") {
        throw std::runtime_error("only support hex, tet or tri.");
    }
    if (part_alg != "normal-pd") {
        throw std::runtime_error("only support normal-pd.");
    }
    if (problem_type != "elas" && problem_type != "lap") {
        throw std::runtime_error("only support elas or lap.");
    }

    std::cout << "Partitioning mesh from VTK file: " << vtk_path << "\n";
    std::cout << "Element type: " << type << "\n";
    std::cout << "Problem type: " << problem_type << "\n";
    std::cout << "Partition dimensions: nx=" << nx << ", ny=" << ny << ", nz=" << nz << "\n";
    std::cout << "Partition algorithm: " << part_alg << "\n";
    std::cout << "Output directory: " << out_path << "\n\n";

    if (type == "hex") {
        process_mesh_partition<8>(out_path, vtk_path, nx, ny, nz, vm["np"].as<size_t>(), part_alg, problem_type, use_cross, use_merge, disable_rotate);
    } else if (type == "tet") {
        process_mesh_partition<4>(out_path, vtk_path, nx, ny, nz, vm["np"].as<size_t>(), part_alg, problem_type, use_cross, use_merge, disable_rotate);
    } else if (type == "tri") {
        process_mesh_partition<3>(out_path, vtk_path, nx, ny, nz, vm["np"].as<size_t>(), part_alg, problem_type, use_cross, use_merge, disable_rotate);
    }

    std::cout << "Mesh partitioning completed successfully!\n";
    return 0;
}
