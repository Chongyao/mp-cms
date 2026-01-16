#ifndef ZCY_WEAVING_MACRO
#define ZCY_WEAVING_MACRO
//#include "DEBUG_CONTROL.hpp"
#include <boost/property_tree/ptree.hpp>
#include <iostream>

// #define cout cout << __FILE__ << " " << __LINE__
// boost ptree get
template <typename T>
inline static T pt_get(const std::string& name, const boost::property_tree::ptree& pt, const char* file, const size_t line)
{
    if (pt.get_optional<T>(name).is_initialized()) {
        return pt.get<T>(name);
    } else {
        std::cerr << file << " " << line << std::endl;
        std::cerr << "ptree get " << name << " fail.\n";
        throw -1;
    }
}

#define __PT_GET_WITHOUT_DEFAULT__(pt, type, name) pt_get<type>(name, pt, __FILE__, __LINE__)
#define __PT_GET_WITH_DEFAULT__(pt, type, name, default_value) pt.get<type>(name, default_value)
#define __GET_FIFTH_ARG__(arg1, arg2, arg3, arg4, arg5, ...) arg5
#define __PT_GET_CHOOSER__(...) \
    __GET_FIFTH_ARG__(__VA_ARGS__, __PT_GET_WITH_DEFAULT__, __PT_GET_WITHOUT_DEFAULT__, )
#define PT_GET(...)                 \
    __PT_GET_CHOOSER__(__VA_ARGS__) \
    (__VA_ARGS__)

#define TYPE_DEFINE_PTREE using ptree = boost::property_tree::ptree;

#define TYPE_DEFINE_POINTER_AND_VECTOR          \
    template <typename T>                       \
    using PV = std::shared_ptr<std::vector<T>>; \
    template <typename T>                       \
    using VP = std::vector<std::shared_ptr<T>>; \
    template <typename T>                       \
    using PVP = std::shared_ptr<std::vector<std::shared_ptr<T>>>;

#define TYPE_DEFINE_MAT_PTREE_POINTER_VECTOR \
    TYPE_DEFINE_MAT                          \
    TYPE_DEFINE_PTREE                        \
    TYPE_DEFINE_POINTER_AND_VECTOR

#define IF_OP(op, condition, msg)                                  \
    {                                                              \
        if (condition) {                                           \
            std::cerr << msg << std::endl;                         \
            std::cerr << __FILE__ << " " << __LINE__ << std::endl; \
            op;                                                    \
        }                                                          \
    }

#define CERR std::cerr << __FILE__ << std::endl \
                       << __LINE__ << std::endl;

#define ENSURE_INPUT(con) __ENSURE_INPUT(con, __FILE__, __LINE__)
inline int __ENSURE_INPUT(const bool condition, std::string FILE, size_t LINE)
{
#ifdef DEBUG_CHECK_INPUT
    if (!condition) {
        std::cerr << "Input wrong at FILE: \n"
                  << FILE << "\nLINE: " << LINE << std::endl;
        exit(EXIT_FAILURE);
    }
#endif
    return 0;
}

inline int RUNTIME_ENSURE_INPUT(const bool condition)
{
    if (!condition) {
        std::cerr << "Input wrong at FILE: \n"
                  << __FILE__ << "\nLINE: " << __LINE__ << std::endl;
        exit(EXIT_FAILURE);
    }
    return 0;
}

#define ENSURE_OUTPUT(con) __ENSURE_OUTPUT(con, __FILE__, __LINE__)
inline int __ENSURE_OUTPUT(const bool condition, std::string FILE, size_t LINE)
{
#ifdef DEBUG_CHECK_OUTPUT
    if (!condition) {
        std::cerr << "Input wrong at FILE: \n"
                  << FILE << "\nLINE: " << LINE << std::endl;
        exit(EXIT_FAILURE);
    }
#endif
    return 0;
}

#endif
