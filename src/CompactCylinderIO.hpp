#ifndef COMPACT_CYLINDER_IO_HPP_
#define COMPACT_CYLINDER_IO_HPP_

#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <Eigen/Core>
#include <Eigen/Geometry>

// ==========================================
// 1. 数据结构定义 (Data Structures)
// ==========================================

// 节点拓扑标记 (位掩码)
// 用于标记 Unit Cell 中的顶点是否位于几何边界上
enum NodeFlag : uint8_t {
    NODE_INTERNAL  = 0,
    NODE_THETA_MIN = 1 << 0, // 位于 Theta=0 边界 (Left)
    NODE_THETA_MAX = 1 << 1, // 位于 Theta=End 边界 (Right)
    NODE_Z_MIN     = 1 << 2, // 位于 Z=0 边界 (Bottom)
    NODE_Z_MAX     = 1 << 3  // 位于 Z=Height 边界 (Top)
};

// 单个实例的变换信息
// 每个 Instance 代表全环结构中的一块 (Sector, Layer)
struct InstanceTransform {
    int sectorIdx;        // 扇区索引 (0 to N_theta-1)
    int layerIdx;         // 层索引 (0 to N_z-1)
    float rotation[9];    // 3x3 旋转矩阵 (RowMajor: r00, r01, r02, r10...)
    float translation[3]; // 3x1 平移向量 (x, y, z)
};

// 紧凑模型容器
class CompactCylinderModel {
public:
    // --- 单胞数据 (Unit Cell Geometry) ---
    std::vector<Eigen::Vector3f> unitVertices; // 局部坐标
    std::vector<Eigen::Vector4i> unitTets;     // 拓扑连接

    // --- 拓扑缝合信息 (Topology Stitching Info) ---
    std::vector<uint8_t> nodeFlags; // 每个点的边界标记

    // 缝合映射表：用于 O(1) 查找对偶边界点
    // 如果点 u 是 ThetaMin (Left)，则 periodicMapTheta[u] = 对应的 ThetaMax (Right) 点的索引
    // 如果点 u 是 ZMin (Bottom)，  则 periodicMapZ[u]     = 对应的 ZMax (Top) 点的索引
    // 值为 -1 表示无对应点
    std::vector<int> periodicMapTheta;
    std::vector<int> periodicMapZ;

    // --- 实例数据 (Instance Data) ---
    std::vector<InstanceTransform> instances;

    // 元数据 (Metadata)
    int numSectors = 0;
    int numLayers = 0;
    bool isFullCircle = false; // 是否首尾相接 (Theta方向闭环)

public:
    // ==========================================
    // 2. 二进制 IO (Binary IO)
    // ==========================================

    // 保存到文件
    bool save(const std::string& filename) const {
        std::ofstream out(filename, std::ios::binary);
        if (!out) {
            std::cerr << "Error: Failed to open file for writing: " << filename << std::endl;
            return false;
        }

        // 1. Header & Metadata
        char magic[4] = {'C', 'M', 'S', '1'}; // Format Identifier: CMS Version 1
        out.write(magic, 4);
        out.write((char*)&numSectors, sizeof(int));
        out.write((char*)&numLayers, sizeof(int));
        out.write((char*)&isFullCircle, sizeof(bool));

        // 2. Unit Cell Sizes
        int nV = static_cast<int>(unitVertices.size());
        int nT = static_cast<int>(unitTets.size());
        int nI = static_cast<int>(instances.size());
        out.write((char*)&nV, sizeof(int));
        out.write((char*)&nT, sizeof(int));
        out.write((char*)&nI, sizeof(int));

        // 3. Unit Vertices (3 * float * nV)
        // Check for empty to avoid null pointer write
        if (nV > 0) out.write((char*)unitVertices.data(), nV * 3 * sizeof(float));

        // 4. Unit Tets (4 * int * nT)
        if (nT > 0) out.write((char*)unitTets.data(), nT * 4 * sizeof(int));

        // 5. Node Flags (1 * byte * nV)
        if (nV > 0) out.write((char*)nodeFlags.data(), nV * sizeof(uint8_t));

        // 6. Periodic Maps (int * nV)
        if (nV > 0) {
            out.write((char*)periodicMapTheta.data(), nV * sizeof(int));
            out.write((char*)periodicMapZ.data(), nV * sizeof(int));
        }

        // 7. Instances
        if (nI > 0) out.write((char*)instances.data(), nI * sizeof(InstanceTransform));

        out.close();
        if (!out) {
             std::cerr << "Error: Write failure occurred." << std::endl;
             return false;
        }
        return true;
    }

    // 从文件读取
    bool load(const std::string& filename) {
        std::ifstream in(filename, std::ios::binary);
        if (!in) {
            std::cerr << "Error: Failed to open file for reading: " << filename << std::endl;
            return false;
        }

        // 1. Header
        char magic[4];
        in.read(magic, 4);
        if (magic[0] != 'C' || magic[1] != 'M' || magic[2] != 'S' || magic[3] != '1') {
             std::cerr << "Error: Invalid file format or version." << std::endl;
             return false;
        }

        in.read((char*)&numSectors, sizeof(int));
        in.read((char*)&numLayers, sizeof(int));
        in.read((char*)&isFullCircle, sizeof(bool));

        // 2. Sizes
        int nV, nT, nI;
        in.read((char*)&nV, sizeof(int));
        in.read((char*)&nT, sizeof(int));
        in.read((char*)&nI, sizeof(int));

        // Resize
        try {
            unitVertices.resize(nV);
            unitTets.resize(nT);
            nodeFlags.resize(nV);
            periodicMapTheta.resize(nV);
            periodicMapZ.resize(nV);
            instances.resize(nI);
        } catch (const std::bad_alloc& e) {
            std::cerr << "Error: Memory allocation failed. File might be corrupted." << std::endl;
            return false;
        }

        // 3. Data
        if (nV > 0) in.read((char*)unitVertices.data(), nV * 3 * sizeof(float));
        if (nT > 0) in.read((char*)unitTets.data(), nT * 4 * sizeof(int));
        if (nV > 0) {
            in.read((char*)nodeFlags.data(), nV * sizeof(uint8_t));
            in.read((char*)periodicMapTheta.data(), nV * sizeof(int));
            in.read((char*)periodicMapZ.data(), nV * sizeof(int));
        }
        if (nI > 0) in.read((char*)instances.data(), nI * sizeof(InstanceTransform));

        if (!in) {
            std::cerr << "Error: Read failure (unexpected end of file)." << std::endl;
            return false;
        }
        return true;
    }

    // ==========================================
    // 3. 复现算法 (Reconstruction)
    // ==========================================

    // 将紧凑表示展开为完整的 Mesh
    // output: outV (Global Vertices), outT (Global Tetrahedra)
    void reconstruct(std::vector<Eigen::Vector3d>& outV, std::vector<Eigen::Vector4i>& outT) {

        int nV = static_cast<int>(unitVertices.size());
        int nI = static_cast<int>(instances.size());

        if (nV == 0 || nI == 0) return;

        // --- 1. 全局节点 ID 映射表 ---
        // Mapping: (InstanceIndex, UnitNodeID) -> GlobalNodeID
        // Index = instance_idx * nV + localID
        std::vector<int> globalIdMap(nI * nV, -1);

        outV.clear();
        outV.reserve(nI * nV); // 预估最大容量 (不做去重时的数量)

        // 为了快速查找 Instance (根据 Layer, Sector 坐标)，建立 grid
        // grid[layer][sector] = instance_index_in_vector
        // 注意：numLayers 和 numSectors 必须正确设置
        if (numLayers <= 0 || numSectors <= 0) return;

        std::vector<std::vector<int>> grid(numLayers, std::vector<int>(numSectors, -1));
        for(int i=0; i<nI; ++i) {
            const auto& inst = instances[i];
            if (inst.layerIdx >= 0 && inst.layerIdx < numLayers &&
                inst.sectorIdx >= 0 && inst.sectorIdx < numSectors) {
                grid[inst.layerIdx][inst.sectorIdx] = i;
            }
        }

        // --- 2. 遍历所有实例生成节点 ---
        // 我们按照 instances 的顺序生成。
        // 对于每一个点，我们判断它是否是 "从属点" (Slave Node)。
        // 规则：
        //   - 如果在 ThetaMin 边界，且前一个 Sector 存在，则它是前一个 Sector ThetaMax 点的从属。
        //   - 如果在 ZMin 边界，且前一层存在，则它是前一层 ZMax 点的从属。
        //   - 只有 "独立点" (Master Node) 才需要创建新的 Global Vertex。

        for (int i = 0; i < nI; ++i) {
            const auto& inst = instances[i];
            int s = inst.sectorIdx;
            int z = inst.layerIdx;

            // 构建变换矩阵 (Eigen Map)
            Eigen::Map<const Eigen::Matrix<float, 3, 3, Eigen::RowMajor>> R(inst.rotation);
            Eigen::Map<const Eigen::Vector3f> T(inst.translation);

            for (int u = 0; u < nV; ++u) {

                int refInstIdx = i; // 默认自己是拥有者
                int refU = u;
                bool isStitched = false;

                // 规则 A: Z 缝合 (当前点是 ZMin，去连下一层的 ZMax)
                // 优先处理 Z，因为 Z 的连续性通常比 Theta 更优先 (或者顺序无所谓，只要一致)
                if ((nodeFlags[u] & NODE_Z_MIN)) {
                    int prevZ = z - 1;
                    if (prevZ >= 0) {
                        int prevInst = grid[prevZ][s];
                        if (prevInst != -1) {
                            // 查找对应的 ZMax 点
                            // 注意：periodicMapZ 存储的是 Min -> Max
                            // 即: u_min 对应的几何位置相同的 u_max
                            int mappedU = periodicMapZ[u];
                            if (mappedU != -1) {
                                // 成功匹配到下层的点
                                refInstIdx = prevInst; // 临时更新，还需要检查这个新点是否又是 Theta 边界
                                refU = mappedU;
                                isStitched = true;

                                // 注意：我们现在跳到了 (prevZ, s, mappedU)。
                                // 这个点本身可能位于 Theta 边界上！所以需要继续检查。
                            }
                        }
                    }
                }

                // 更新当前状态
                // 此时我们不仅要看 u，还要看 refU (如果发生了 Z 缝合)
                // 为了简化，我们使用 while 循环来解析最终的 Master

                // 重置逻辑，使用循环查找最终 Owner
                int currS = s;
                int currZ = z;
                int currU = u;
                bool changed = true;
                int iter = 0;

                while (changed && iter < 5) {
                    changed = false;
                    iter++;

                    // 1. Z Stitching: (z, ZMin) -> (z-1, ZMax)
                    if ((nodeFlags[currU] & NODE_Z_MIN) && currZ > 0) {
                         int prevInst = grid[currZ - 1][currS];
                         if (prevInst != -1) {
                             int mappedU = periodicMapZ[currU];
                             if (mappedU != -1) {
                                 currZ--;
                                 currU = mappedU;
                                 changed = true;
                                 continue;
                             }
                         }
                    }

                    // 2. Theta Stitching: (s, ThetaMin) -> (s-1, ThetaMax)
                    if ((nodeFlags[currU] & NODE_THETA_MIN)) {
                        int prevS = currS - 1;
                        if (prevS < 0 && isFullCircle) prevS = numSectors - 1;

                        if (prevS >= 0) {
                            int prevInst = grid[currZ][prevS];
                            if (prevInst != -1) {
                                int mappedU = periodicMapTheta[currU];
                                if (mappedU != -1) {
                                    currS = prevS;
                                    currU = mappedU;
                                    changed = true;
                                    continue;
                                }
                            }
                        }
                    }
                }

                // 最终的 Owner
                int ownerInstIdx = grid[currZ][currS];
                if (ownerInstIdx == -1) {
                    // Owner 不存在 (这不应该发生，除非 grid 逻辑有误)，回退到自己
                    ownerInstIdx = i;
                    currU = u;
                }

                // 查找 Owner 的 Global ID
                int ownerMapIdx = ownerInstIdx * nV + currU;
                int existingGlobalId = globalIdMap[ownerMapIdx];

                int myMapIdx = i * nV + u;

                if (existingGlobalId != -1) {
                    // 复用已存在的点
                    globalIdMap[myMapIdx] = existingGlobalId;
                } else {
                    // 这是一个全新的 Master 点，创建它
                    // 必须使用 *当前* 实例的变换矩阵 (因为我们是在遍历 i)
                    // 等等，如果我是 Slave，我不应该创建点。
                    // 如果我是 Slave (即 owner 不是我)，且 Master 还没创建 (existingGlobalId == -1)
                    // 这说明遍历顺序不对？或者 Master 在后面？
                    // 我们的遍历顺序是 Layer 0->N, Sector 0->N。
                    // 依赖关系总是指向 (z-1) 或 (s-1)。
                    // 唯一的例外是 FullCircle 的 Sector 0 依赖 Sector N-1。

                    bool isForwardDependency = (ownerInstIdx > i); // 依赖还没遍历到的点

                    // 对于 FullCircle 且 s=0 的情况，它依赖 s=N-1 (Wrap Stitching)。
                    // 这种情况下，s=0 的边界点在处理 s=0 时无法复用 (因为 s=N-1 还没生成)。
                    // 我们必须在这里创建它。
                    // 之后处理 s=N-1 时，它会发现它的 ThetaMax 应该映射到 s=0 的 ThetaMin。
                    // 那时 s=N-1 会复用 s=0 的点吗？
                    // 我们的 Stitching 逻辑是单向的：Min -> Max。
                    // 即 Min 依赖 Max。
                    // 如果 s=0 (Min) 依赖 s=N-1 (Max)。
                    // 那么 s=0 遍历时，s=N-1 还没生成。
                    // 这会导致 s=0 创建新点。
                    // 当 s=N-1 遍历到其 Max 边界时，它没有任何依赖 (它就是 Max)。
                    // 它会创建新点。
                    // 结果：s=0 的左边和 s=N-1 的右边没缝合上。

                    // 修正：对于闭环 (FullCircle)，最后一个 Sector (N-1) 的 Max 应该去找 0 的 Min。
                    // 也就是说，我们需要双向查找，或者强制 Master 总是 index 较小的那个？
                    // 或者更简单的：
                    // 在第一次遍历生成点时，忽略 "后向依赖" (Backwards dependency)。
                    // 并在最后加一步 "Merge"？

                    // 更好的策略：
                    // 总是创建点。记录下 "等价关系"。最后用并查集 (Union-Find) 合并？
                    // 这太慢了。

                    // 回到单向依赖：
                    // 通常约定：Min 侧拥有点，Max 侧复用 Min。
                    // 这样依赖方向是 Max -> Min。
                    // s=1 (Max) -> s=1 (Min) [Internal] ... No.
                    // 应该是：Interface 上的点，归属于某一个 Sector。
                    // 比如归属于 s=0。
                    // 那么 s=1 的 Left (Min) 复用 s=0 的 Right (Max)。
                    // 这样依赖是 1->0。顺序遍历 0, 1 是 OK 的。
                    // 对于闭环：0 的 Left (Min) 复用 N-1 的 Right (Max)。
                    // 依赖是 0 -> N-1。
                    // 这就是问题所在。

                    // 解决方案：
                    // 对于 s=0 的 Min 边界，如果是 FullCircle，它实际上与 s=N-1 的 Max 重合。
                    // 我们可以暂时创建它。
                    // 然后在处理 s=N-1 时，让 s=N-1 的 Max 复用 s=0 的 Min。
                    // 这要求我们在 periodicMap 中有双向映射？或者我们改规则。

                    // 改规则：
                    // 让 ThetaMax 去找 ThetaMin。
                    // (s, ThetaMax) -> (s+1, ThetaMin).
                    // 0 的 Max 连 1 的 Min。
                    // ...
                    // N-1 的 Max 连 0 的 Min。
                    // 这样 0->1, 1->2... N-1->0。
                    // 这也构成了环。无法拓扑排序。

                    // 正确做法：
                    // 必须把物理上重合的点视为同一个。
                    // 对于闭环，这确实是个 "鸡生蛋" 问题。
                    // 但我们可以打破环：
                    // 让 s=0 的 Min 独立 (Master)。
                    // 让 s=N-1 的 Max 复用 s=0 的 Min。
                    // 其他情况：s 的 Min 复用 s-1 的 Max。

                    // 让我们调整 stitch 逻辑：
                    // 1. Z 方向：总是 (z, ZMin) 复用 (z-1, ZMax)。(无环，除非 Z 也闭环)
                    // 2. Theta 方向：
                    //    如果是 (s, ThetaMin) 且 s > 0: 复用 (s-1, ThetaMax)。
                    //    如果是 (s, ThetaMax) 且 s == N-1 且 FullCircle: 复用 (0, ThetaMin)。

                    // 按照这个逻辑：
                    // s=0 Min: 无依赖，创建。
                    // s=0 Max: 无依赖，创建。
                    // s=1 Min: 依赖 s=0 Max。复用。
                    // ...
                    // s=N-1 Min: 依赖 s=N-2 Max。复用。
                    // s=N-1 Max: 依赖 s=0 Min。复用。

                    // 这样所有依赖都解决了！且不需要前瞻。
                    // 唯一需要注意的是 map 必须支持。
                    // 我们现有的 periodicMapTheta 是 Min->Max 还是 Max->Min？
                    // CylinderCellProcessor 有两个 map: MinToMax 和 MaxToMin。
                    // 我们需要在 CompactCylinderModel 中存储两个，或者根据需要存储。
                    // 为了通用，我们存两个？
                    // 或者只存 Min->Max，如果需要 Max->Min，通过搜索？
                    // 实际上，CompactModel 里存了 periodicMapTheta。
                    // 我们可以约定：
                    // periodicMapTheta[u] =
                    //    如果 u 是 Min，存对应的 Max ID。
                    //    如果 u 是 Max，存对应的 Min ID。
                    //    这样同一个数组存双向映射 (互斥的，因为一个点不能既是 Min 又是 Max，除非只有一个点)。

                    // 实施这个 "双向 Map" 策略。

                    // 重新应用规则：
                    // Case 1: (nodeFlags[u] & NODE_THETA_MIN) && s > 0
                    //    Target: (s-1, ThetaMax) -> refU = periodicMapTheta[u] (Min->Max)

                    // Case 2: (nodeFlags[u] & NODE_THETA_MAX) && s == N-1 && FullCircle
                    //    Target: (0, ThetaMin)   -> refU = periodicMapTheta[u] (Max->Min)

                    // 这样就能完美闭环。

                    // 下面是修正后的代码逻辑：

                    int finalRefS = s;
                    int finalRefZ = z;
                    int finalRefU = u;

                    // 这里我们只做一层查找，因为只涉及相邻。
                    // Z 方向 (假设 Z 不闭环)
                    if ((nodeFlags[u] & NODE_Z_MIN) && z > 0) {
                         // ZMin -> ZMax of prev layer
                         if (grid[z-1][s] != -1) {
                             int mapU = periodicMapZ[u]; // Min->Max
                             if (mapU != -1) {
                                 finalRefZ = z - 1;
                                 finalRefU = mapU;
                             }
                         }
                    }

                    // Theta 方向
                    // 注意：可能同时在 Z 和 Theta 边界。
                    // 比如 (ZMin, ThetaMin)。它应该映射到 (z-1, ZMax, ThetaMin)
                    // 然后那个点进一步映射到 (z-1, ZMax, ThetaMax of s-1)?
                    // 或者先 Theta 后 Z?
                    // (s, z, Min, Min) -> (s-1, z, Max, Min) -> (s-1, z-1, Max, Max).
                    // 最终 Master 是 (s-1, z-1, Max, Max).

                    // 为了处理这种链式依赖，我们还是用 while loop。
                    // 但是需要根据 "双向 Map" 调整判断条件。

                    int iter = 0;
                    bool changed = true;
                    while(changed && iter < 5) {
                        changed = false;
                        iter++;

                        // Rule Z: Min -> Prev Layer Max
                        if ((nodeFlags[finalRefU] & NODE_Z_MIN) && finalRefZ > 0) {
                             if (grid[finalRefZ-1][finalRefS] != -1) {
                                 int mapU = periodicMapZ[finalRefU]; // Min->Max logic
                                 if (mapU != -1) {
                                     finalRefZ--;
                                     finalRefU = mapU;
                                     changed = true;
                                     continue;
                                 }
                             }
                        }

                        // Rule Theta:
                        // SubRule A: Min -> Prev Sector Max (if s > 0)
                        if ((nodeFlags[finalRefU] & NODE_THETA_MIN) && finalRefS > 0) {
                             if (grid[finalRefZ][finalRefS-1] != -1) {
                                 int mapU = periodicMapTheta[finalRefU]; // Min->Max logic needed
                                 // Wait, periodicMapTheta stores indices.
                                 // We need to ensure it stores Min->Max for Min nodes.
                                 if (mapU != -1) {
                                     finalRefS--;
                                     finalRefU = mapU;
                                     changed = true;
                                     continue;
                                 }
                             }
                        }

                        // SubRule B: Max -> First Sector Min (if s == N-1 && FullCircle)
                        if ((nodeFlags[finalRefU] & NODE_THETA_MAX) && finalRefS == numSectors-1 && isFullCircle) {
                             if (grid[finalRefZ][0] != -1) {
                                 int mapU = periodicMapTheta[finalRefU]; // Max->Min logic needed
                                 if (mapU != -1) {
                                     finalRefS = 0;
                                     finalRefU = mapU;
                                     changed = true;
                                     continue;
                                 }
                             }
                        }
                    }

                    // End Loop

                    // Check if Owner is valid
                    int ownerIdx = grid[finalRefZ][finalRefS];
                    if (ownerIdx == -1) {
                        // Fallback
                        ownerIdx = i;
                        finalRefU = u;
                    }

                    int ownerGlobalMapIdx = ownerIdx * nV + finalRefU;

                    // 如果 owner 就是我自己 (i)，那肯定要创建 (因为 i 是递增的，ownerIdx==i 意味着还没创建)
                    // 如果 owner < i，说明 owner 已经处理过了，应该已经有 ID 了。
                    // 如果 owner > i，这说明依赖于未来？
                    // 根据我们的规则：
                    // Z: 依赖 z-1。z-1 < z。OK.
                    // Theta A: 依赖 s-1。s-1 < s。OK.
                    // Theta B: (N-1) 依赖 0。 0 < N-1。OK.
                    // 所以 ownerIdx 永远 <= i。
                    // 只要 ownerGlobalMapIdx 里的值有效，我们就复用。
                    // 如果 ownerIdx == i，则 globalIdMap[my] 还是 -1，我们需要创建。

                    if (ownerIdx != i && globalIdMap[ownerGlobalMapIdx] != -1) {
                        globalIdMap[myMapIdx] = globalIdMap[ownerGlobalMapIdx];
                    } else {
                        // Create new
                        Eigen::Vector3f localPos = unitVertices[u];
                        Eigen::Vector3f worldPos = R * localPos + T;

                        int newId = outV.size();
                        outV.emplace_back(worldPos.cast<double>());

                        globalIdMap[myMapIdx] = newId;
                    }
                }
            }
        }

        // --- 3. 生成四面体 ---
        outT.clear();
        outT.reserve(nI * unitTets.size());

        for (int i = 0; i < nI; ++i) {
            int offset = i * nV;
            for (const auto& tet : unitTets) {
                Eigen::Vector4i newTet;
                for(int k=0; k<4; ++k) {
                    newTet[k] = globalIdMap[offset + tet[k]];
                }
                outT.push_back(newTet);
            }
        }
    }
};

#endif
