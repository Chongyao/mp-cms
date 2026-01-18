#include "read_multi_fields.hpp"
#include <iostream>
#include <vector>
#include <map>
#include <Eigen/Core>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <vtk_file>" << std::endl;
        return 1;
    }

    std::string filename = argv[1];
    std::map<std::string, Eigen::VectorXi> fields;
    
    // Initialize fields we want to read
    fields["CellDofId"] = Eigen::VectorXi();
    fields["SectorIndex"] = Eigen::VectorXi();
    fields["LayerIndex"] = Eigen::VectorXi();
    fields["DualSectorIndex"] = Eigen::VectorXi();
    fields["DualLayerIndex"] = Eigen::VectorXi();

    std::cout << "Reading fields from " << filename << "..." << std::endl;
    
    try {
        int n_points = zcy::read_vtk_point_data_fields(filename, fields);
        std::cout << "Read " << n_points << " points." << std::endl;

        for (const auto& pair : fields) {
            const std::string& name = pair.first;
            const Eigen::VectorXi& vec = pair.second;
            
            if (vec.size() > 0) {
                std::cout << "Field " << name << ": size=" << vec.size() 
                          << ", min=" << vec.minCoeff() 
                          << ", max=" << vec.maxCoeff() << std::endl;
                // Print first few values
                std::cout << "  Head: ";
                for (int i = 0; i < std::min((long)10, (long)vec.size()); ++i) std::cout << vec(i) << " ";
                std::cout << "..." << std::endl;
            } else {
                std::cout << "Field " << name << ": not found or empty." << std::endl;
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
