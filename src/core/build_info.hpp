#ifndef OPENPRIMER_CORE_BUILD_INFO_HPP
#define OPENPRIMER_CORE_BUILD_INFO_HPP

#include <string>

namespace openprimer {

// how the core was compiled
struct BuildInfo {
    long cpp_standard; // value of __cplusplus
    std::string compiler;
};

BuildInfo build_info();

} // namespace openprimer

#endif
