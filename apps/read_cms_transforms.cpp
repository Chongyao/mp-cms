#include "CompactCylinderIO.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <spdlog/spdlog.h>
#include <spdlog/fmt/ostr.h>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <cms_file>" << std::endl;
        return 1;
    }
    
    std::string filename = argv[1];
    CompactCylinderModel model;
    
    spdlog::info("Loading CMS file: {}", filename);
    if (!model.load(filename)) {
        spdlog::error("Failed to load CMS file.");
        return 1;
    }
    
    spdlog::info("Loaded model with {} sectors, {} layers.", model.numSectors, model.numLayers);
    spdlog::info("Instances: {}", model.instances.size());
    
    for (size_t i = 0; i < model.instances.size(); ++i) {
        const auto& inst = model.instances[i];
        spdlog::info("Instance {}: Sector {}, Layer {}", i, inst.sectorIdx, inst.layerIdx);
        
        Eigen::Map<const Eigen::Matrix<float, 3, 3, Eigen::RowMajor>> R(inst.rotation);
        Eigen::Map<const Eigen::Vector3f> T(inst.translation);
        
        std::cout << "  Rotation:\n" << R << "\n";
        std::cout << "  Translation: " << T.transpose() << "\n";
        
        Eigen::AngleAxisd aa(R.cast<double>());
        std::cout << "  Angle: " << aa.angle() * 180.0 / M_PI << " deg, Axis: " << aa.axis().transpose() << "\n";
    }
    
    return 0;
}
