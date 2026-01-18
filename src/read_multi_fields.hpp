#pragma once

#include <vector>
#include <string>
#include <map>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <Eigen/Dense>

namespace zcy {

// Reads specific integer point data fields from a VTK file.
// Necessary docstring: Explain function purpose and parameters for clarity.
// @param filename Path to VTK file
// @param fields_to_read Map of field names to Eigen::VectorXi. Existing vectors will be resized.
// @return Number of points read
inline int read_vtk_point_data_fields(const std::string& filename,
    std::map<std::string, Eigen::VectorXi>& fields_to_read)
{
    std::ifstream ifs(filename);
    if (ifs.fail()) {
        throw std::runtime_error("Cannot open file " + filename);
    }

    std::string str;
    int n_points = 0;
    bool point_data_found = false;

    while (ifs >> str) {
        if (str == "POINT_DATA") {
            ifs >> n_points;
            point_data_found = true;
            break;
        }
    }

    if (!point_data_found) {
        std::cerr << "[warn] No POINT_DATA found in " << filename << std::endl;
        return 0;
    }

    while (ifs >> str) {
        if (str == "SCALARS") {
            std::string name, type;
            int num_comp = 1;
            ifs >> name >> type;

            std::string next_token;
            ifs >> next_token;
            
            if (isdigit(next_token[0])) {
                num_comp = std::stoi(next_token);
                ifs >> next_token; 
            }
            
            if (next_token == "LOOKUP_TABLE") {
                 std::string table_name;
                 ifs >> table_name;
            }

            if (fields_to_read.count(name)) {
                std::cout << "[info] Reading field: " << name << " (" << n_points << " points, " << num_comp << " components)" << std::endl;
                
                auto& vec = fields_to_read[name];
                vec.resize(n_points);
                
                for (int i = 0; i < n_points; ++i) {
                    int val;
                    ifs >> val;
                    vec(i) = val;
                    
                    for(int k=1; k<num_comp; ++k) {
                        int dummy; ifs >> dummy;
                    }
                }
            } else {
                std::string dummy;
                for (int i = 0; i < n_points * num_comp; ++i) {
                    ifs >> dummy;
                }
            }
        } else if (str == "CELL_DATA") {
            break; 
        } else {
             if (str == "FIELD") {
                 std::string fieldName;
                 int numArrays;
                 ifs >> fieldName >> numArrays;
                 for(int k=0; k<numArrays; ++k) {
                     std::string arrayName; 
                     int numComp, numTuples; 
                     std::string typeStr;
                     ifs >> arrayName >> numComp >> numTuples >> typeStr;
                     std::string dummy;
                     for(int i=0; i<numComp*numTuples; ++i) ifs >> dummy;
                 }
             }
        }
    }
    
    return n_points;
}

} 
