#include "core/build_info.hpp"

namespace openprimer {

BuildInfo build_info() {
#if defined(__clang__)
    return {__cplusplus, "clang " __VERSION__};
#elif defined(__GNUC__)
    return {__cplusplus, "gcc " __VERSION__};
#else
    return {__cplusplus, "unknown"};
#endif
}

} // namespace openprimer
