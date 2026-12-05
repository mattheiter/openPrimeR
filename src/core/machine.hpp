#ifndef OPENPRIMER_CORE_MACHINE_HPP
#define OPENPRIMER_CORE_MACHINE_HPP

// What the machine offers, and how many threads to use by default: all physical
// cores, fewer if their working memory would not fit into the memory available.

#include <cstdint>
#include <string>
#include <vector>

namespace openprimer {

struct Machine {
    unsigned physical_cores = 1; // that this process may use
    unsigned cpu_quota = 0;      // CPUs granted by a container; 0: no quota
    std::uint64_t available_memory = 0; // bytes; 0: unknown
};

Machine detect_machine();

// Linux detection with the file system below `root` ("" for the real one) and
// the processors the process may run on
Machine detect_linux(const std::string &root,
                     const std::vector<unsigned> &processors);

struct MemoryNeed {
    std::uint64_t shared = 0;     // bytes whatever the number of threads
    std::uint64_t per_thread = 0; // working memory of each thread
};

struct ThreadChoice {
    unsigned threads = 1;
    bool limited_by_memory = false;
};

// a request above 0 is followed; 0 asks for the default
ThreadChoice choose_threads(unsigned requested, const MemoryNeed &need,
                            const Machine &machine);

} // namespace openprimer

#endif
