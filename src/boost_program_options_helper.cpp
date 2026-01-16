#include "boost_program_options_helper.hpp"
#include <iostream>
namespace po = boost::program_options;
boost::program_options::variables_map gen_vm(int argc, char** argv, const boost::program_options::options_description& desc)
{
    namespace po = boost::program_options;
    po::variables_map vm;
    try {
        po::store(po::parse_command_line(argc, argv, desc), vm);
        if (vm.count("help")) {
            std::cout << desc << "\n";
            exit(0);
        }
        po::notify(vm);
    } catch (const po::error& e) {
        std::cerr << "Error: " << e.what() << "\n";
        std::cerr << desc << "\n";
        exit(1);
    }
    return vm;
}

void arg_eigen_solver_options::add_options(boost::program_options::options_description& desc) const
{
    desc.add_options()("neig", po::value<size_t>()->default_value(10), "number of eigenvalues target")("threshold,t", po::value<double>()->default_value(1e-8), "threshold for eigenvalue solver (default: 1e-8)")("shift,s", po::value<double>()->default_value(0.0), "shift for eigenvalue solver (default: 0.0)");
}
void arg_eigen_solver_options::parse_vm(const boost::program_options::variables_map& vm)
{
    neig = vm["neig"].as<size_t>();
    threshold = vm["threshold"].as<double>();
    shift = vm["shift"].as<double>();
}

void arg_io_options::add_options(boost::program_options::options_description& desc) const
{
    desc.add_options()("input,i", po::value<std::string>()->required(), "input file (required)")("output,o", po::value<std::string>()->default_value("output"), "output directory (default: output)");
}

void arg_io_options::parse_vm(const boost::program_options::variables_map& vm)
{
    input = vm["input"].as<std::string>();
    output = vm["output"].as<std::string>();
}
