#pragma once
#include <boost/program_options.hpp>
#include <boost/program_options/variables_map.hpp>

boost::program_options::variables_map gen_vm(int argc, char** argv, const boost::program_options::options_description& desc);

struct common_arg_options {
    virtual ~common_arg_options() = default;
    virtual void add_options(boost::program_options::options_description& desc) const = 0;
    virtual void parse_vm(const boost::program_options::variables_map& vm) = 0;
};

struct helper_option : public common_arg_options {
    void add_options(boost::program_options::options_description& desc) const override
    {
        desc.add_options()("help,h", "produce help message");
    }
    void parse_vm(const boost::program_options::variables_map& vm) override
    {
    }
};

/*
 * Common options for eigen solver
 * neig: number of eigenvalues target
 * threshold: threshold for eigenvalue solver
 * shift: shift for eigenvalue solver
 */
struct arg_eigen_solver_options : public common_arg_options {
    size_t neig;
    double threshold, shift;
    void add_options(boost::program_options::options_description& desc) const override;
    void parse_vm(const boost::program_options::variables_map& vm) override;
};

/*
 * Common options for input and output
 * input: input file
 * output: output directory
 */
struct arg_io_options : public common_arg_options {
    std::string input, output;
    void add_options(boost::program_options::options_description& desc) const override;
    void parse_vm(const boost::program_options::variables_map& vm) override;
};

/*
  add all options to desc
 */
template <typename... Options>
void add_options(boost::program_options::options_description& desc, Options&... opts)
{
    desc.add_options()("help,h", "produce help message");

    (opts.add_options(desc), ...);
}

/*
 * parse vm to all options
 */

template <typename... Options>
void parse_vm(const boost::program_options::variables_map& vm, Options&... opts)
{
    (opts.parse_vm(vm), ...);
}
