#include "cms_io.hpp"
#include "cms_partition.hpp"
#include "mesh_topo.hpp"
#include "vtk.h"
#include <algorithm>
#include <filesystem>
#include <fmt/core.h>
#include <fstream>
#include <iomanip> // for std::setw, std::setfill
#include <spdlog/spdlog.h>
#include <sstream>

namespace zcy {
using namespace std;
void write_partition(const std::string& out_path, const cms_partition& part)
{
    // ofstream part_ofs(fmt::format("{}/{}.partition", out_path, part_name));
    ofstream part_ofs(out_path);
    part_ofs << part.order.size() << " " << part.offset.size() - 2 << "\n";
    for (auto o : part.order) {
        part_ofs << o << "\n";
    }
    for (auto o : part.offset) {
        part_ofs << o << "\n";
    }
    part_ofs.close();
}
cms_partition read_partition(const std::string& filename)
{
    std::ifstream ifs(filename, std::ios::in);
    if (!ifs) {
        std::cerr << "Failed to open file for reading: " << filename << '\n';
        throw std::runtime_error("Failed to open partition file");
    }

    size_t nrows, npart;
    ifs >> nrows >> npart;
    if (!ifs) {
        std::cerr << "Failed to read nrows or npart from: " << filename << '\n';
        throw std::runtime_error("Failed to read nrows or npart from partition file");
    }

    vector<size_t> order(nrows), offset(npart + 2);
    for (size_t i = 0; i < nrows; ++i) {
        ifs >> order[i];
    }
    for (size_t i = 0; i < npart + 2; ++i) {
        ifs >> offset[i];
    }

    return cms_partition(order, offset);
}
tuple<Eigen::MatrixXd, Eigen::VectorXd> readSubstructureEV(const std::string& filename, int nrows, int nconv)
{
    // new implementation: read (nconv, eigenvalues[nconv], eigenvectors[nrows*nconv]) and return
    std::ifstream ifs(filename, std::ios::binary);
    if (!ifs) {
        std::cerr << "Failed to open file for reading: " << filename << '\n';
        nconv = 0;
        return { Eigen::MatrixXd(), Eigen::VectorXd() };
    }
    std::cout << "open file: " << filename << "\n";

    ifs.read(reinterpret_cast<char*>(&nconv), sizeof(int));
    if (!ifs) {
        std::cerr << "Failed to read nconv from: " << filename << '\n';
        nconv = 0;
        return { Eigen::MatrixXd(), Eigen::VectorXd() };
    }
    if (nconv < 0) {
        std::cerr << "Invalid nconv in file: " << filename << '\n';
        nconv = 0;
        return { Eigen::MatrixXd(), Eigen::VectorXd() };
    }

    Eigen::VectorXd eigenvalues = Eigen::VectorXd::Zero(nconv);
    if (nconv > 0) {
        ifs.read(reinterpret_cast<char*>(eigenvalues.data()), sizeof(double) * static_cast<size_t>(nconv));
        if (!ifs) {
            std::cerr << "Failed to read eigenvalues from: " << filename << '\n';
            nconv = 0;
            return { Eigen::MatrixXd(), Eigen::VectorXd() };
        }
    }

    const size_t count = static_cast<size_t>(nrows) * static_cast<size_t>(nconv);
    Eigen::MatrixXd eigenvectors;
    if (count > 0) {
        eigenvectors.resize(nrows, nconv);
        ifs.read(reinterpret_cast<char*>(eigenvectors.data()), sizeof(double) * count);
        if (!ifs) {
            std::cerr << "Failed to read eigenvectors from: " << filename << '\n';
            nconv = 0;
            return { Eigen::MatrixXd(), Eigen::VectorXd() };
        }
    } else {
        eigenvectors.resize(nrows, 0);
    }

    ifs.close();
    return { eigenvectors, eigenvalues };
}
cms_res readCmsResults(const std::string& input_path, const std::string& partition_name, const cms_partition& part)
{
    std::vector<Eigen::MatrixXd> phi;
    std::vector<Eigen::VectorXd> evalue;

    size_t ngroup = part.offset.size() - 2;
    for (size_t g = 0; g < ngroup; g++) {
        int nconv = 0;
        int nrows = part.offset[g + 1] - part.offset[g];
        std::string ev_file = fmt::format("{}/{}_Substructure_{}.ev", input_path, partition_name, g);
        auto [phi_i, evalue_i] = readSubstructureEV(ev_file, nrows, nconv);
        phi.push_back(phi_i);
        evalue.push_back(evalue_i);
    }
    return cms_res(phi, evalue);
}
void writeSubstructureEV(const std::string& filename, const Eigen::MatrixXd& eigenvectors, const Eigen::VectorXd& eigenvalues)
{
    ofstream ofs(filename, std::ios::binary);
    if (!ofs) {
        std::cerr << "Failed to open file for writing: " << filename << "\n";
        return;
    }
    int nconv = static_cast<int>(eigenvalues.size());
    ofs.write(reinterpret_cast<const char*>(&nconv), sizeof(int));
    ofs.write(reinterpret_cast<const char*>(eigenvalues.data()), nconv * sizeof(double));
    ofs.write(reinterpret_cast<const char*>(eigenvectors.data()), eigenvectors.size() * sizeof(double));
    ofs.close();
}
void writeCmsResults(const std::string& output_path, const std::string& partition_name, const cms_partition& part, const cms_res& result)
{
    size_t ngroup = part.offset.size() - 2;
    if (result.phi.size() != ngroup || result.evalue.size() != ngroup) {
        std::cerr << "Error: number of groups in partition and result do not match for partition " << partition_name << "\n";
        throw std::runtime_error("number of groups in partition and result do not match");
    }
    for (size_t g = 0; g < ngroup; g++) {
        std::string ev_file = fmt::format("{}/{}_Substructure_{}.ev", output_path, partition_name, g);
        spdlog::info(fmt::format("Writing eigenvalues and eigenvectors to: {}, nconv: {}, nrow: {}", ev_file, result.evalue[g].size(), result.phi[g].rows()));
        writeSubstructureEV(ev_file, result.phi[g], result.evalue[g]);
    }
}

std::string getPartitionName(const std::string& path)
{
    const std::string suf = ".partition";
    size_t posSlash = path.find_last_of('/');
    size_t start = (posSlash == std::string::npos) ? 0 : posSlash + 1;

    size_t end = path.rfind(suf);
    if (end == std::string::npos || end < start) {
        end = path.size();
    }
    return path.substr(start, end - start);
}
std::vector<cms_partition> read_cms_partitions(const std::vector<std::string>& part_paths, size_t num_partition, const std::string& output_path)
{
    if (part_paths.size() != num_partition) {
        std::cerr << "Error: --num-partitions=" << num_partition
                  << " but got " << part_paths.size() << " --part-path values.\n";
        throw std::runtime_error("partition size does not match");
    }

    vector<cms_partition> partitions;
    vector<cms_res> results;
    partitions.reserve(num_partition);
    results.reserve(num_partition);
    std::vector<std::vector<size_t>> orders(num_partition), offsets(num_partition);

    for (size_t i = 0; i < num_partition; ++i) {
        partitions.push_back(read_partition(part_paths[i]));
    }

    return partitions;
}
std::tuple<std::vector<cms_partition>, std::vector<cms_res>> read_cms_partitions_and_res(const std::vector<std::string>& part_paths, size_t num_partition, const std::string& output_path)
{
    if (part_paths.size() != num_partition) {
        std::cerr << "Error: --num-partitions=" << num_partition
                  << " but got " << part_paths.size() << " --part-path values.\n";
        throw std::runtime_error("partition size does not match");
    }

    vector<cms_partition> partitions;
    vector<cms_res> results;
    partitions.reserve(num_partition);
    results.reserve(num_partition);
    std::vector<std::vector<size_t>> orders(num_partition), offsets(num_partition);

    for (size_t i = 0; i < num_partition; ++i) {
        partitions.push_back(read_partition(part_paths[i]));
    }

    for (int p = 0; p < num_partition; p++) {
        results.push_back(readCmsResults(output_path, getPartitionName(part_paths[p]), partitions[p]));
    }
    return { partitions, results };
}
void write_cms_partitions_and_res(const std::vector<cms_partition>& parts, const std::vector<cms_res>& ress, const std::string& output_path, const std::vector<std::string>& part_paths)
{
    if (parts.size() != ress.size()) {
        std::cerr << "Error: number of partitions and results do not match.\n";
        throw std::runtime_error("number of partitions and results do not match");
    }
    if (part_paths.size() != ress.size()) {
        std::cerr << "Warning: number of part_paths and results do not match. Using default partition names.\n";
        throw std::runtime_error("number of part_paths and results do not match");
    }

    size_t num_partition = parts.size();
    for (size_t i = 0; i < num_partition; ++i) {
        write_partition(part_paths[i], parts[i]);
        writeCmsResults(output_path, getPartitionName(part_paths[i]), parts[i], ress[i]);
    }
}

void write_interface_modes(const std::string& output_path, const std::string& mode_name, const interfaceModes& iM)
{
    // 拼接文件名，假设 output_path 是目录，如果不是可以根据需求调整
    std::string full_path = output_path;
    if (!full_path.empty() && full_path.back() != '/' && full_path.back() != '\\') {
        full_path += "/";
    }
    full_path += mode_name + ".bin"; // 推荐使用 .bin 后缀

    std::ofstream out(full_path, std::ios::binary | std::ios::out);
    if (!out.is_open()) {
        std::cerr << "[Error] Failed to open file for writing: " << full_path << std::endl;
        return;
    }

    // 1. 写入 vector
    io_utils::write_vector(out, iM.inner_ids_);
    io_utils::write_vector(out, iM.boundary_ids_);

    // 2. 写入 Eigen Matrix
    io_utils::write_eigen_matrix(out, iM.bnd_field_);

    // 3. 写入其余标量
    io_utils::write_pod(out, iM.excitation_partition_id_);
    io_utils::write_pod(out, iM.excitation_substructure_id_);
    io_utils::write_pod(out, iM.response_partition_id);
    io_utils::write_pod(out, iM.response_substructure_id);

    out.close();
    // std::cout << "Successfully wrote interface modes to " << full_path << std::endl;
}

interfaceModes read_interface_modes(const std::string& filename)
{
    interfaceModes iM;
    std::ifstream in(filename, std::ios::binary | std::ios::in);

    if (!in.is_open()) {
        std::cerr << "[Error] Failed to open file for reading: " << filename << std::endl;
        // 返回空对象或抛出异常，视项目规范而定
        return iM;
    }

    // 必须按照写入的顺序读取
    // 1. 读取 vector
    io_utils::read_vector(in, iM.inner_ids_);
    io_utils::read_vector(in, iM.boundary_ids_);

    // 2. 读取 Eigen Matrix
    io_utils::read_eigen_matrix(in, iM.bnd_field_);

    // 3. 读取其余标量
    io_utils::read_pod(in, iM.excitation_partition_id_);
    io_utils::read_pod(in, iM.excitation_substructure_id_);
    io_utils::read_pod(in, iM.response_partition_id);
    io_utils::read_pod(in, iM.response_substructure_id);

    in.close();
    return iM;
}

std::vector<interfaceModes> read_all_interface_modes(const std::string& interface_modes_dir)
{
    namespace fs = std::filesystem;
    std::vector<interfaceModes> result;
    std::vector<fs::path> file_paths;

    // 1. 检查目录是否存在
    if (!fs::exists(interface_modes_dir) || !fs::is_directory(interface_modes_dir)) {
        std::cerr << "[Error] Directory not found or invalid: " << interface_modes_dir << std::endl;
        return result;
    }

    // 2. 遍历目录并收集 .bin 文件
    try {
        for (const auto& entry : fs::directory_iterator(interface_modes_dir)) {
            if (entry.is_regular_file() && entry.path().extension() == ".bin") {
                file_paths.push_back(entry.path());
            }
        }
    } catch (const fs::filesystem_error& e) {
        std::cerr << "[Error] Filesystem error: " << e.what() << std::endl;
        return result;
    }

    // 3. 排序文件路径 (Crucial!)
    // 文件系统迭代的顺序通常是不确定的 (undefined/random)。
    // 必须排序以确保每次运行程序时，interfaceModes 加载到 vector 中的顺序一致。
    // 这里使用默认的字典序 (alphabetical sort)。
    // 如果文件名是 "mode_1.bin", "mode_10.bin", "mode_2.bin"，字典序会导致 "10" 在 "2" 之前。
    // 如果需要严格的数字顺序，需要写自定义 comparator。通常生成的序列文件名会有前导零 (mode_001.bin) 则无需担心。
    std::sort(file_paths.begin(), file_paths.end());

    // 4. 预分配内存并读取
    result.reserve(file_paths.size()); // count files done by vector size

    for (const auto& path : file_paths) {
        // 调用读取单个文件的函数
        result.push_back(read_interface_modes(path.string()));
    }

    return result;
}

void write_all_interface_modes(const std::string& interface_modes_dir, const std::vector<interfaceModes>& iMs)
{
    namespace fs = std::filesystem;

    // 1. 确保输出目录存在
    try {
        if (!fs::exists(interface_modes_dir)) {
            fs::create_directories(interface_modes_dir);
        }
    } catch (const fs::filesystem_error& e) {
        std::cerr << "[Error] Failed to create directory " << interface_modes_dir << ": " << e.what() << std::endl;
        return;
    }

    // 2. 遍历并写入
    // 建议清空目录吗？通常为了安全起见，这里只负责写覆盖，不负责清空旧文件。
    // 如果需要清空，可以使用 fs::remove_all 然后再 create_directories。

    for (size_t i = 0; i < iMs.size(); ++i) {
        std::ostringstream oss;
        // 使用前导零格式化文件名，例如: mode_0000.bin, mode_0001.bin
        // 这样 std::sort 读取时顺序才不会乱 (防止 mode_10 排在 mode_2 前面)
        oss << "mode_" << std::setw(6) << std::setfill('0') << i;

        // 调用单个写入函数
        // 注意：这里的 oss.str() 是文件名（不含扩展名），因为之前的 write_single 内部加了 .bin
        // 如果你的 write_single 不加后缀，这里需要写成 oss << ".bin"
        write_interface_modes(interface_modes_dir, oss.str(), iMs[i]);
    }

    std::cout << "[Info] Successfully wrote " << iMs.size() << " interface modes to " << interface_modes_dir << std::endl;
}

void write_modes(const std::string& path, const Modes& modes)
{
    std::ofstream out(path, std::ios::binary | std::ios::out);
    if (!out.is_open()) {
        std::cerr << "[Error] Failed to open file for writing: " << path << std::endl;
        return;
    }

    // 1. ids
    io_utils::write_vector(out, modes.ids);
    // 2. modes matrix
    io_utils::write_eigen_matrix(out, modes.modes);
    // 3. vals vector
    io_utils::write_eigen_vector(out, modes.vals);

    out.close();
}

Modes read_modes(const std::string& path)
{
    Modes m;
    std::ifstream in(path, std::ios::binary | std::ios::in);
    if (!in.is_open()) {
        std::cerr << "[Error] Failed to open file for reading: " << path << std::endl;
        return m;
    }

    // 1. ids
    io_utils::read_vector(in, m.ids);
    // 2. modes matrix
    io_utils::read_eigen_matrix(in, m.modes);
    // 3. vals vector
    io_utils::read_eigen_vector(in, m.vals);

    in.close();
    return m;
}

// --------------------------------------------------------------------------
// 批量 Modes 对象的 IO (目录操作)
// --------------------------------------------------------------------------

void write_all_modes(const std::string& modes_dir, const std::vector<Modes>& modes)
{
    namespace fs = std::filesystem;
    try {
        if (!fs::exists(modes_dir)) {
            fs::create_directories(modes_dir);
        }
    } catch (const fs::filesystem_error& e) {
        std::cerr << "[Error] Filesystem error: " << e.what() << std::endl;
        return;
    }

    for (size_t i = 0; i < modes.size(); ++i) {
        std::ostringstream oss;
        // 使用 6 位前导零 (mode_000000.bin) 确保排序正确
        oss << "mode_" << std::setw(6) << std::setfill('0') << i << ".bin";
        fs::path full_path = fs::path(modes_dir) / oss.str();
        write_modes(full_path.string(), modes[i]);
    }
    // std::cout << "[Info] Wrote " << modes.size() << " modes to " << modes_dir << std::endl;
}

std::vector<Modes> read_all_modes(const std::string& modes_dir)
{
    namespace fs = std::filesystem;
    std::vector<Modes> result;
    std::vector<fs::path> file_paths;

    if (!fs::exists(modes_dir) || !fs::is_directory(modes_dir)) {
        std::cerr << "[Error] Directory not found: " << modes_dir << "\n";
        return result;
    }

    // 1. 收集文件
    try {
        for (const auto& entry : fs::directory_iterator(modes_dir)) {
            if (entry.is_regular_file() && entry.path().extension() == ".bin") {
                file_paths.push_back(entry.path());
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "[Error] Failed to iterate directory: " << e.what() << std::endl;
        return result;
    }

    // 2. 排序 (确保读取顺序与写入顺序一致)
    std::sort(file_paths.begin(), file_paths.end());

    // 3. 读取
    result.reserve(file_paths.size());
    for (const auto& path : file_paths) {
        result.push_back(read_modes(path.string()));
    }

    return result;
}
void write_modes_to_vtk(const std::string& path, std::vector<Modes>& modes, const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts, const Eigen::Matrix<size_t, 3, Eigen::Dynamic>& tris)
{
    for (size_t mode_id = 0; mode_id < modes.size(); ++mode_id) {
        std::ofstream ofs(fmt::format("./{}_{}.vtk", path, mode_id));
        if (!ofs.is_open()) {
            std::cout << "open fail.\n";
        }

        elements2vtk(ofs, verts.data(), verts.cols(), tris.data(), tris.cols(), 3, static_cast<size_t>(zcy::VTK_CELL_TYPE::TRIANGLE));

        Eigen::MatrixXd full_mode(verts.cols(), modes[mode_id].modes.cols());
        full_mode.setZero();
        full_mode(modes[mode_id].ids, Eigen::all) = modes[mode_id].modes;

        for (size_t i = 0; i < full_mode.cols(); ++i) {
            point_data_scalar(i, ofs, full_mode.col(i).data(), verts.cols(), ("mode_" + std::to_string(i)).c_str());
        }
        ofs.close();
        spdlog::info("write modes to {}", fmt::format("{}_{}.vtk", path, mode_id));
    }
}
}
