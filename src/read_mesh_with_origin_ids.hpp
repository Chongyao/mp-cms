#include "Eigen/src/Core/util/Constants.h"
#include <Eigen/Dense>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// 使用 Eigen 的矩阵类型别名
using MatrixXd = Eigen::MatrixXd;
using MatrixXi = Eigen::MatrixXi;
using VectorXi = Eigen::VectorXi;

/**
 * @brief 从 VTK 文件读取网格和点数据 (高容错版，支持 Legacy VTK 4.2 和 VTK 5.1+)
 * @tparam num_vert 每个单元的节点数 (例如三角形为 3, 四面体为 4)。务必与文件匹配！
 * @tparam dim 空间维度 (默认为 3)
 * @param filename 文件路径
 * @param nods 输出: 节点坐标矩阵 (dim x n_points)
 * @param cells 输出: 单元拓扑矩阵 (num_vert x n_cells)
 * @param point_ids (可选) 输出: 点数据向量，如果不需要传 nullptr
 * @return int 0 表示成功，非 0 表示出错行号
 */
template <size_t num_vert, size_t dim = 3>
int mesh_read_from_vtk(const char* filename, Eigen::Matrix<double, dim, Eigen::Dynamic>& nods, Eigen::Matrix<int, num_vert, Eigen::Dynamic>& cells, VectorXi* point_ids = nullptr)
{
    std::ifstream ifs(filename);
    if (ifs.fail()) {
        std::cerr << "[error] cannot open file " << filename << std::endl;
        return __LINE__;
    }

    std::string str;
    int point_num = 0;

    // 使用 while 循环不断读取字符串 token
    while (ifs >> str) {

        // ---------------------------------------------------------
        // 1. 读取节点坐标 (POINTS)
        // ---------------------------------------------------------
        if (str == "POINTS") {
            ifs >> point_num >> str; // 读取数量和类型
            nods.resize(dim, point_num);
            for (int i = 0; i < point_num; ++i) {
                for (int j = 0; j < dim; ++j) {
                    ifs >> nods(j, i);
                }
            }
            continue;
        }

        // ---------------------------------------------------------
        // 2. 读取单元拓扑 (CELLS)
        // ---------------------------------------------------------
        if (str == "CELLS") {
            int cell_num_header, cell_size_header;
            ifs >> cell_num_header >> cell_size_header;

            // 预读取下一个 token 来判断是否是新格式
            std::string next_token;
            ifs >> next_token;

            // --- 情况 A: 新格式 (OFFSETS & CONNECTIVITY) ---
            if (next_token == "OFFSETS") {
                cell_num_header--;
                std::string type_str;
                ifs >> type_str; // 读取类型 (如 vtktypeint64)

                // 鲁棒性跳过: 读取直到遇到 "CONNECTIVITY"
                while (ifs >> str && str != "CONNECTIVITY") {
                    // pass (跳过偏移量数据)
                }

                if (str == "CONNECTIVITY") {
                    ifs >> type_str; // 读取类型

                    cells.resize(num_vert, cell_num_header);
                    for (int c = 0; c < cell_num_header; ++c) {
                        for (size_t v = 0; v < num_vert; ++v) {
                            ifs >> cells(v, c);
                        }
                    }
                }
            }
            // --- 情况 B: 旧格式 (Standard Legacy: n id1 id2 ...) ---
            else {
                // 此时 next_token 存储的是第一个单元的节点数量 (例如 "3" 或 "4")
                // 我们需要手动处理这第一个单元，然后再循环处理剩下的

                // 临时存储所有读取到的有效单元
                // 预分配大小，假设大多数都是同类型单元
                MatrixXi cell_temp(num_vert, cell_num_header);
                int valid_cell_count = 0;

                // 1. 处理第一个单元 (数据在 next_token 中)
                int first_cell_n = 0;
                try {
                    first_cell_n = std::stoi(next_token);
                } catch (...) {
                    first_cell_n = 0;
                }

                if (first_cell_n == num_vert) {
                    // 读取节点索引
                    for (size_t i = 0; i < num_vert; ++i) {
                        ifs >> cell_temp(i, valid_cell_count);
                    }
                    valid_cell_count++;
                } else {
                    // 节点数不匹配，跳过数据
                    std::string dummy;
                    for (int i = 0; i < first_cell_n; ++i)
                        ifs >> dummy;
                }

                // 2. 处理剩余的单元 (从 1 到 cell_num_header - 1)
                for (int c = 1; c < cell_num_header; ++c) {
                    int n_verts_curr;
                    ifs >> n_verts_curr; // 读取当前单元的节点数

                    if (n_verts_curr == num_vert) {
                        for (size_t i = 0; i < num_vert; ++i) {
                            ifs >> cell_temp(i, valid_cell_count);
                        }
                        valid_cell_count++;
                    } else {
                        // 跳过不匹配的单元 (例如混合网格中的线或点)
                        std::string dummy;
                        for (int i = 0; i < n_verts_curr; ++i)
                            ifs >> dummy;
                    }
                }

                // 将有效数据裁剪并赋值给输出矩阵
                // leftCols 对于 Eigen 列优先存储是高效的
                cells = cell_temp.leftCols(valid_cell_count);
            }

            // 【关键修复】强制重置流状态
            ifs.clear();
            continue;
        }

        // ---------------------------------------------------------
        // 3. 处理 CELL_TYPES
        // ---------------------------------------------------------
        if (str == "CELL_TYPES") {
            int n_types;
            ifs >> n_types;
            std::string temp;
            for (int i = 0; i < n_types; ++i) {
                ifs >> temp;
            }
            ifs.clear();
            continue;
        }

        // ---------------------------------------------------------
        // 4. 读取 Point Data
        // ---------------------------------------------------------
        if (str == "POINT_DATA") {
            int n_data;
            ifs >> n_data;

            if (point_ids == nullptr)
                continue;

            int max_seek = 100;
            while (ifs >> str && str != "SCALARS" && max_seek-- > 0) { }

            if (str == "SCALARS") {
                std::string name, type;
                ifs >> name >> type;

                while (ifs >> str && str != "LOOKUP_TABLE") { }

                if (str == "LOOKUP_TABLE") {
                    ifs >> str;
                    point_ids->resize(n_data);
                    for (int i = 0; i < n_data; ++i) {
                        ifs >> (*point_ids)(i);
                    }
                    std::cout << "[info] Successfully read " << n_data << " point IDs." << std::endl;
                }
            }
            break;
        }
    }

    ifs.close();
    return 0;
}
