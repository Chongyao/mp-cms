#pragma once
#include <Eigen/SparseCore>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector> // 添加 vector 头文件

namespace zcy {
namespace io {

    template <int Major, typename INT = int>
    int write_spm(const char* path, const Eigen::SparseMatrix<double, Major, INT>& A)
    {
        std::ofstream ofs(path, std::ios::binary);
        if (ofs.fail()) {
            return __LINE__;
        }
        const int64_t mat_size[4] = { A.rows(), A.cols(), A.nonZeros(), Major };
        ofs.write((const char*)&mat_size[0], 4 * sizeof(int64_t));
        // write value, Innerindex, OuterIndex
        ofs.write((const char*)A.valuePtr(), A.nonZeros() * sizeof(double));
        ofs.write((const char*)A.innerIndexPtr(), A.nonZeros() * sizeof(INT));
        if (Major == Eigen::ColMajor) {
            ofs.write((const char*)A.outerIndexPtr(), (A.cols() + 1) * sizeof(INT));
        } else {
            ofs.write((const char*)A.outerIndexPtr(), (A.rows() + 1) * sizeof(INT));
        }
        ofs.close();
        return 0;
    }

    template <int Major>
    int write_large_spm(const char* path, const Eigen::SparseMatrix<double, Major, std::ptrdiff_t>& A)
    {
        std::ofstream ofs(path, std::ios::binary);
        if (ofs.fail()) {
            return __LINE__;
        }
        const std::ptrdiff_t mat_size[4] = { A.rows(), A.cols(), A.nonZeros(), Major };
        ofs.write((const char*)&mat_size[0], 4 * sizeof(std::ptrdiff_t));
        // write value, Innerindex, OuterIndex
        ofs.write((const char*)A.valuePtr(), A.nonZeros() * sizeof(double));
        ofs.write((const char*)A.innerIndexPtr(), A.nonZeros() * sizeof(std::ptrdiff_t));
        if (Major == Eigen::ColMajor) {
            ofs.write((const char*)A.outerIndexPtr(), (A.cols() + 1) * sizeof(std::ptrdiff_t));
        } else {
            ofs.write((const char*)A.outerIndexPtr(), (A.rows() + 1) * sizeof(std::ptrdiff_t));
        }
        ofs.close();
        return 0;
    }

    template <int Major, typename INT = int>
    int _read_spm(const char* path, Eigen::SparseMatrix<double, Major, INT>& A)
    {
        std::ifstream ifs(path, std::ios::binary);
        if (ifs.fail()) {
            std::cerr << "Open " << path << "failed.\n";
            return 1;
        }
        int64_t mat_size[4];
        ifs.read((char*)&mat_size[0], 4 * sizeof(int64_t));
        A.resize(mat_size[0], mat_size[1]);

        // --- 修改开始 ---
        // 原代码: Eigen::VectorXi idx, offset; (强制为 int，导致错误)
        // 新代码: 使用 std::vector<INT> 随模板参数变化
        std::vector<double> val(mat_size[2]);
        std::vector<INT> idx(mat_size[2]);
        std::vector<INT> offset;
        // --- 修改结束 ---

        if (Major != mat_size[3]) {
            return 2;
        }
        if (Major == Eigen::ColMajor) {
            offset.resize(mat_size[1] + 1);
        } else {
            offset.resize(mat_size[0] + 1);
        }

        // 现在 val/idx/offset 的类型和大小都是正确的，可以安全读取
        ifs.read((char*)val.data(), val.size() * sizeof(double));
        ifs.read((char*)idx.data(), idx.size() * sizeof(INT));
        ifs.read((char*)offset.data(), offset.size() * sizeof(INT));

        // Map 的构造函数现在接收正确的 INT* 指针
        A = Eigen::Map<Eigen::SparseMatrix<double, Major, INT>>(
            mat_size[0], mat_size[1], mat_size[2],
            offset.data(), idx.data(), val.data());

        ifs.close();
        return 0;
    }

    template <int Major>
    constexpr int EigenTheOtherMajor()
    {
        if constexpr (Major == Eigen::RowMajor) {
            return Eigen::ColMajor;
        } else {
            return Eigen::RowMajor;
        }
    }

    template <int Major, typename INT = int>
    int read_spm(const char* path, Eigen::SparseMatrix<double, Major, INT>& A)
    {
        int rtn = _read_spm<Major, INT>(path, A);
        if (rtn == 0 || rtn == 1) {
            return rtn;
        }
        if (rtn == 2) {
            Eigen::SparseMatrix<double, EigenTheOtherMajor<Major>(), INT> _A;
            rtn = _read_spm<EigenTheOtherMajor<Major>(), INT>(path, _A);
            A = _A;
        }
        return rtn;
    }
}
}
// #pragma once
// #include <Eigen/SparseCore>
// #include <cstdint>
// #include <fstream>
// #include <iostream>
// namespace zcy {
// namespace io {
//     template <int Major, typename INT = int>
//     int write_spm(const char* path, const Eigen::SparseMatrix<double, Major, INT>& A)
//     {
//         std::ofstream ofs(path, std::ios::binary);
//         if (ofs.fail()) {
//             return __LINE__;
//         }
//         const int64_t mat_size[4] = { A.rows(), A.cols(), A.nonZeros(), Major };
//         ofs.write((const char*)&mat_size[0], 4 * sizeof(int64_t));
//         // write value, Innerindex, OuterIndex
//         ofs.write((const char*)A.valuePtr(), A.nonZeros() * sizeof(double));
//         ofs.write((const char*)A.innerIndexPtr(), A.nonZeros() * sizeof(INT));
//         if (Major == Eigen::ColMajor) {
//             ofs.write((const char*)A.outerIndexPtr(), (A.cols() + 1) * sizeof(INT));
//         } else {
//             ofs.write((const char*)A.outerIndexPtr(), (A.rows() + 1) * sizeof(INT));
//         }
//         ofs.close();
//         return 0;
//     }

//     template <int Major>
//     int write_large_spm(const char* path, const Eigen::SparseMatrix<double, Major, std::ptrdiff_t>& A)
//     {
//         std::ofstream ofs(path, std::ios::binary);
//         if (ofs.fail()) {
//             return __LINE__;
//         }
//         const std::ptrdiff_t mat_size[4] = { A.rows(), A.cols(), A.nonZeros(), Major };
//         ofs.write((const char*)&mat_size[0], 4 * sizeof(std::ptrdiff_t));
//         // write value, Innerindex, OuterIndex
//         ofs.write((const char*)A.valuePtr(), A.nonZeros() * sizeof(double));
//         ofs.write((const char*)A.innerIndexPtr(), A.nonZeros() * sizeof(std::ptrdiff_t));
//         if (Major == Eigen::ColMajor) {
//             ofs.write((const char*)A.outerIndexPtr(), (A.cols() + 1) * sizeof(std::ptrdiff_t));
//         } else {
//             ofs.write((const char*)A.outerIndexPtr(), (A.rows() + 1) * sizeof(std::ptrdiff_t));
//         }
//         ofs.close();
//         return 0;
//     }

//     template <int Major, typename INT = int>
//     int _read_spm(const char* path, Eigen::SparseMatrix<double, Major, INT>& A)
//     {
//         std::ifstream ifs(path, std::ios::binary);
//         if (ifs.fail()) {
//             std::cerr << "Open " << path << "failed.\n";
//             return 1;
//         }
//         int64_t mat_size[4];
//         ifs.read((char*)&mat_size[0], 4 * sizeof(int64_t));
//         A.resize(mat_size[0], mat_size[1]);
//         Eigen::VectorXd val;
//         Eigen::VectorXi idx, offset;
//         val.resize(mat_size[2]);
//         idx.resize(mat_size[2]);
//         if (Major != mat_size[3]) {
//             return 2;
//         }
//         if (Major == Eigen::ColMajor) {
//             offset.resize(mat_size[1] + 1);
//         } else {
//             offset.resize(mat_size[0] + 1);
//         }
//         ifs.read((char*)val.data(), val.size() * sizeof(double));
//         ifs.read((char*)idx.data(), idx.size() * sizeof(INT));
//         ifs.read((char*)offset.data(), offset.size() * sizeof(INT));
//         A = Eigen::Map<Eigen::SparseMatrix<double, Major, INT>>(mat_size[0], mat_size[1], mat_size[2], offset.data(), idx.data(), val.data());

//         ifs.close();
//         return 0;
//     }
//     template <int Major>
//     constexpr int EigenTheOtherMajor()
//     {
//         if constexpr (Major == Eigen::RowMajor) {
//             return Eigen::ColMajor;
//         } else {
//             return Eigen::RowMajor;
//         }
//     }
//     template <int Major, typename INT = int>
//     int read_spm(const char* path, Eigen::SparseMatrix<double, Major, INT>& A)
//     {
//         int rtn = _read_spm<Major, INT>(path, A);
//         if (rtn == 0 || rtn == 1) {
//             return rtn;
//         }
//         if (rtn == 2) {
//             Eigen::SparseMatrix<double, EigenTheOtherMajor<Major>(), INT> _A;
//             rtn = _read_spm<EigenTheOtherMajor<Major>(), INT>(path, _A);
//             A = _A;
//         }
//         return rtn;
//     }

// }
// }
