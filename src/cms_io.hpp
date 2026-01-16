#pragma once
#include "cms_partition.hpp"
#include "interface_modes.hpp"
#include <fstream>
#include <tuple>
namespace zcy {

// io of partition
void write_partition(const std::string& path, const cms_partition& part);
cms_partition read_partition(const std::string& filename);
std::vector<cms_partition> read_cms_partitions(const std::vector<std::string>& part_paths, size_t num_partition, const std::string& output_path);
std::string getPartitionName(const std::string& path);

// io of eigen vectors of substructures
std::tuple<Eigen::MatrixXd, Eigen::VectorXd> readSubstructureEV(const std::string& filename, int nrows, int nconv);
void writeSubstructureEV(const std::string& filename, const Eigen::MatrixXd& eigenvectors, const Eigen::VectorXd& eigenvalues);
cms_res readCmsResults(const std::string& input_path, const std::string& partition_name, const cms_partition& part);
void writeCmsResults(const std::string& output_path, const std::string& partition_name, const cms_partition& part, const cms_res& result);

std::tuple<std::vector<cms_partition>, std::vector<cms_res>> read_cms_partitions_and_res(const std::vector<std::string>& part_paths, size_t num_partition, const std::string& output_path);
void write_cms_partitions_and_res(const std::vector<cms_partition>& parts, const std::vector<cms_res>& ress, const std::string& output_path, const std::vector<std::string>& part_paths);

namespace io_utils {

    // 辅助函数：写入基础类型 (POD)
    template <typename T>
    void write_pod(std::ofstream& out, const T& val)
    {
        out.write(reinterpret_cast<const char*>(&val), sizeof(T));
    }

    // 辅助函数：读取基础类型 (POD)
    template <typename T>
    void read_pod(std::ifstream& in, T& val)
    {
        in.read(reinterpret_cast<char*>(&val), sizeof(T));
    }

    // 辅助函数：写入 std::vector
    template <typename T>
    void write_vector(std::ofstream& out, const std::vector<T>& vec)
    {
        size_t size = vec.size();
        write_pod(out, size); // 先写大小
        if (size > 0) {
            out.write(reinterpret_cast<const char*>(vec.data()), size * sizeof(T)); // 再写数据
        }
    }

    // 辅助函数：读取 std::vector
    template <typename T>
    void read_vector(std::ifstream& in, std::vector<T>& vec)
    {
        size_t size = 0;
        read_pod(in, size);
        vec.resize(size);
        if (size > 0) {
            in.read(reinterpret_cast<char*>(vec.data()), size * sizeof(T));
        }
    }

    // 辅助函数：写入 Eigen::MatrixXd
    inline void write_eigen_matrix(std::ofstream& out, const Eigen::MatrixXd& mat)
    {
        // Eigen::Index 可能是 int64_t，为了稳健性，明确存为 int64_t
        int64_t rows = mat.rows();
        int64_t cols = mat.cols();
        write_pod(out, rows);
        write_pod(out, cols);
        if (rows > 0 && cols > 0) {
            // Eigen 默认列优先存储，直接 dump 内存是安全的
            out.write(reinterpret_cast<const char*>(mat.data()), rows * cols * sizeof(double));
        }
    }

    // 辅助函数：读取 Eigen::MatrixXd
    inline void read_eigen_matrix(std::ifstream& in, Eigen::MatrixXd& mat)
    {
        int64_t rows = 0, cols = 0;
        read_pod(in, rows);
        read_pod(in, cols);
        if (rows > 0 && cols > 0) {
            mat.resize(rows, cols);
            in.read(reinterpret_cast<char*>(mat.data()), rows * cols * sizeof(double));
        } else {
            mat.resize(0, 0); // 处理空矩阵
        }
    }

    // Eigen::VectorXd 写入 (特化处理，只存长度)
    inline void write_eigen_vector(std::ofstream& out, const Eigen::VectorXd& vec)
    {
        int64_t size = vec.size();
        write_pod(out, size);
        if (size > 0) {
            out.write(reinterpret_cast<const char*>(vec.data()), size * sizeof(double));
        }
    }

    // Eigen::VectorXd 读取
    inline void read_eigen_vector(std::ifstream& in, Eigen::VectorXd& vec)
    {
        int64_t size = 0;
        read_pod(in, size);
        if (size > 0) {
            vec.resize(size);
            in.read(reinterpret_cast<char*>(vec.data()), size * sizeof(double));
        } else {
            vec.resize(0);
        }
    }
}
// io of interface modes
void write_interface_modes(const std::string& output_path, const std::string& mode_name, const interfaceModes& iM);
interfaceModes read_interface_modes(const std::string& filename);
void write_all_interface_modes(const std::string& interface_modes_dir, const std::vector<interfaceModes>& iMs);
std::vector<interfaceModes> read_all_interface_modes(const std::string& interface_modes_dir);

// io of general modes
void write_modes(const std::string& path, const Modes& modes);
Modes read_modes(const std::string& path);
void write_all_modes(const std::string& modes_dir, const std::vector<Modes>& modes);
std::vector<Modes> read_all_modes(const std::string& modes_dir);

void write_modes_to_vtk(const std::string& path, std::vector<Modes>& modes, const Eigen::Matrix<double, 3, Eigen::Dynamic>& verts, const Eigen::Matrix<size_t, 3, Eigen::Dynamic>& tris);
}
