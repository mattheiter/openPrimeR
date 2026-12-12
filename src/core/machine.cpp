#include "core/machine.hpp"

#include <algorithm>
#include <fstream>
#include <optional>
#include <set>
#include <sstream>
#include <thread>
#include <utility>

#if defined(__linux__)
#include <sched.h>
#elif defined(__APPLE__)
#include <sys/sysctl.h>
#include <sys/types.h>
#elif defined(_WIN32)
// MinGW's C++ library may have defined these already
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace openprimer {

namespace {

constexpr std::uint64_t kib = 1024;
// memory of the available that threads may take up
constexpr std::uint64_t usable_tenths = 8;

std::optional<std::string> first_line(const std::string &path) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in, line)) {
        return std::nullopt;
    }
    return line;
}

std::optional<std::uint64_t> number(const std::string &path) {
    const auto line = first_line(path);
    if (!line) {
        return std::nullopt;
    }
    std::istringstream in(*line);
    std::uint64_t value = 0;
    if (!(in >> value)) {
        return std::nullopt; // for example "max"
    }
    return value;
}

std::uint64_t meminfo_available(const std::string &root) {
    std::ifstream in(root + "/proc/meminfo");
    std::string key;
    std::uint64_t value = 0;
    std::string rest;
    while (in >> key >> value) {
        if (key == "MemAvailable:") {
            return value * kib;
        }
        std::getline(in, rest);
    }
    return 0;
}

// the value of a key in a memory.stat file, 0 if it is not there
std::uint64_t stat_value(const std::string &path, const std::string &name) {
    std::ifstream in(path);
    std::string key;
    std::uint64_t value = 0;
    while (in >> key >> value) {
        if (key == name) {
            return value;
        }
    }
    return 0;
}

// memory in use without the file cache that the kernel gives back on demand
std::uint64_t without_cache(std::uint64_t used, std::uint64_t cache) {
    return used > cache ? used - cache : 0;
}

void limit_memory(Machine &machine, std::uint64_t limit, std::uint64_t used) {
    // a limit reached leaves one byte: known, and too little for more threads
    const std::uint64_t left = limit > used ? limit - used : 1;
    if (machine.available_memory == 0 || left < machine.available_memory) {
        machine.available_memory = left;
    }
}

// limits of the control group and of all groups above it
void apply_cgroup_v2(Machine &machine, const std::string &root,
                     std::string group) {
    const std::string base = root + "/sys/fs/cgroup";
    for (;;) {
        const std::string directory = base + (group == "/" ? "" : group);
        if (const auto limit = number(directory + "/memory.max")) {
            const std::uint64_t used =
                number(directory + "/memory.current").value_or(0);
            const std::uint64_t cache =
                stat_value(directory + "/memory.stat", "inactive_file");
            limit_memory(machine, *limit, without_cache(used, cache));
        }
        if (const auto line = first_line(directory + "/cpu.max")) {
            std::istringstream in(*line);
            std::uint64_t quota = 0;
            std::uint64_t period = 0;
            if (in >> quota >> period && period > 0) {
                const auto cpus = static_cast<unsigned>(
                    std::max<std::uint64_t>((quota + period - 1) / period, 1));
                if (machine.cpu_quota == 0 || cpus < machine.cpu_quota) {
                    machine.cpu_quota = cpus;
                }
            }
        }
        if (group.empty() || group == "/") {
            return;
        }
        const auto slash = group.find_last_of('/');
        if (slash == std::string::npos) {
            return;
        }
        group.erase(slash);
    }
}

void apply_cgroups(Machine &machine, const std::string &root) {
    std::ifstream in(root + "/proc/self/cgroup");
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("0::", 0) == 0) {
            apply_cgroup_v2(machine, root, line.substr(3));
        }
    }
    const std::string v1 = root + "/sys/fs/cgroup/memory";
    if (const auto limit = number(v1 + "/memory.limit_in_bytes")) {
        const std::uint64_t used =
            number(v1 + "/memory.usage_in_bytes").value_or(0);
        const std::uint64_t cache =
            stat_value(v1 + "/memory.stat", "total_inactive_file");
        limit_memory(machine, *limit, without_cache(used, cache));
    }
}

} // namespace

Machine detect_linux(const std::string &root,
                     const std::vector<unsigned> &processors) {
    Machine machine;
    std::set<std::pair<std::uint64_t, std::uint64_t>> cores;
    for (const unsigned processor : processors) {
        const std::string topology = root + "/sys/devices/system/cpu/cpu" +
                                     std::to_string(processor) + "/topology/";
        const auto package = number(topology + "physical_package_id");
        const auto core = number(topology + "core_id");
        if (!package || !core) {
            // without topology every processor counts
            cores.insert({~std::uint64_t{0}, processor});
        } else {
            cores.insert({*package, *core});
        }
    }
    machine.physical_cores = std::max(static_cast<unsigned>(cores.size()), 1U);
    machine.available_memory = meminfo_available(root);
    apply_cgroups(machine, root);
    return machine;
}

Machine detect_machine() {
    const unsigned logical = std::max(std::thread::hardware_concurrency(), 1U);
#if defined(__linux__)
    std::vector<unsigned> processors;
    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof(set), &set) == 0) {
        for (unsigned i = 0; i < CPU_SETSIZE; ++i) {
            if (CPU_ISSET(i, &set)) {
                processors.push_back(i);
            }
        }
    }
    if (processors.empty()) {
        for (unsigned i = 0; i < logical; ++i) {
            processors.push_back(i);
        }
    }
    return detect_linux("", processors);
#elif defined(__APPLE__)
    Machine machine;
    machine.physical_cores = logical;
    int cores = 0;
    std::size_t size = sizeof(cores);
    if (sysctlbyname("hw.physicalcpu", &cores, &size, nullptr, 0) == 0 &&
        cores > 0) {
        machine.physical_cores = static_cast<unsigned>(cores);
    }
    std::uint64_t total = 0;
    size = sizeof(total);
    if (sysctlbyname("hw.memsize", &total, &size, nullptr, 0) == 0) {
        machine.available_memory = total / 2; // what is free is not reported
    }
    return machine;
#elif defined(_WIN32)
    Machine machine;
    machine.physical_cores = logical;
    DWORD length = 0;
    GetLogicalProcessorInformation(nullptr, &length);
    std::vector<SYSTEM_LOGICAL_PROCESSOR_INFORMATION> entries(
        length / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION));
    if (!entries.empty() &&
        GetLogicalProcessorInformation(entries.data(), &length)) {
        unsigned cores = 0;
        for (const auto &entry : entries) {
            cores += entry.Relationship == RelationProcessorCore ? 1U : 0U;
        }
        if (cores > 0) {
            machine.physical_cores = std::min(cores, logical);
        }
    }
    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);
    if (GlobalMemoryStatusEx(&status)) {
        machine.available_memory = status.ullAvailPhys;
    }
    return machine;
#else
    Machine machine;
    machine.physical_cores = logical;
    return machine;
#endif
}

ThreadChoice choose_threads(unsigned requested, const MemoryNeed &need,
                            const Machine &machine) {
    if (requested > 0) {
        return {requested, false};
    }
    unsigned threads = std::max(machine.physical_cores, 1U);
    if (machine.cpu_quota > 0) {
        threads = std::min(threads, machine.cpu_quota);
    }
    if (need.per_thread == 0 || machine.available_memory == 0) {
        return {threads, false};
    }
    const std::uint64_t usable = machine.available_memory / 10 * usable_tenths;
    const std::uint64_t fit =
        usable > need.shared ? (usable - need.shared) / need.per_thread : 0;
    if (fit >= threads) {
        return {threads, false};
    }
    return {static_cast<unsigned>(std::max<std::uint64_t>(fit, 1)), true};
}

} // namespace openprimer
