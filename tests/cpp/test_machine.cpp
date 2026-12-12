#include "core/machine.hpp"
#include "doctest/doctest.h"

#include <filesystem>
#include <fstream>
#include <string>

using openprimer::choose_threads;
using openprimer::detect_linux;
using openprimer::detect_machine;
using openprimer::Machine;
using openprimer::ThreadChoice;

namespace {

constexpr std::uint64_t gib = std::uint64_t{1} << 30U;

// a made up file system, removed afterwards
struct FakeRoot {
    std::filesystem::path path;

    FakeRoot()
        : path(std::filesystem::temp_directory_path() /
               "openprimer_machine_test") {
        std::filesystem::remove_all(path);
    }
    ~FakeRoot() { std::filesystem::remove_all(path); }
    FakeRoot(const FakeRoot &) = delete;
    FakeRoot &operator=(const FakeRoot &) = delete;
    FakeRoot(FakeRoot &&) = delete;
    FakeRoot &operator=(FakeRoot &&) = delete;

    void write(const std::string &file, const std::string &content) const {
        const auto target = path / file;
        std::filesystem::create_directories(target.parent_path());
        std::ofstream(target) << content << '\n';
    }
};

} // namespace

TEST_CASE("the default is the physical cores that fit into memory") {
    const Machine machine{8, 0, 16 * gib};
    CHECK(choose_threads(0, {}, machine).threads == 8);
    CHECK(choose_threads(0, {gib, gib}, machine).threads == 8);

    const ThreadChoice limited = choose_threads(0, {0, 3 * gib}, machine);
    CHECK(limited.threads == 4); // 80% of 16 GiB holds 4 times 3 GiB
    CHECK(limited.limited_by_memory);

    CHECK(choose_threads(0, {20 * gib, gib}, machine).threads == 1);
    CHECK(choose_threads(0, {0, gib}, {8, 0, 0}).threads == 8);
    CHECK(choose_threads(0, {}, {8, 2, 0}).threads == 2);
    // an explicit request is followed
    CHECK(choose_threads(12, {0, 8 * gib}, machine).threads == 12);
}

TEST_CASE("Linux: cores, memory and container limits") {
    const FakeRoot root;
    // two cores with two hyperthreads each
    for (int processor = 0; processor < 4; ++processor) {
        const std::string topology = "sys/devices/system/cpu/cpu" +
                                     std::to_string(processor) + "/topology/";
        root.write(topology + "physical_package_id", "0");
        root.write(topology + "core_id", std::to_string(processor % 2));
    }
    root.write("proc/meminfo", "MemTotal:       16000000 kB\n"
                               "MemFree:         1000000 kB\n"
                               "MemAvailable:    8388608 kB");

    Machine machine = detect_linux(root.path.string(), {0, 1, 2, 3});
    CHECK(machine.physical_cores == 2);
    CHECK(machine.available_memory == 8 * gib);
    CHECK(machine.cpu_quota == 0);
    CHECK(detect_linux(root.path.string(), {0, 2}).physical_cores == 1);

    root.write("proc/self/cgroup", "0::/outer/inner");
    root.write("sys/fs/cgroup/outer/inner/memory.max", "max");
    root.write("sys/fs/cgroup/outer/inner/cpu.max", "150000 100000");
    root.write("sys/fs/cgroup/outer/memory.max", std::to_string(3 * gib));
    root.write("sys/fs/cgroup/outer/memory.current", std::to_string(gib));
    machine = detect_linux(root.path.string(), {0, 1, 2, 3});
    CHECK(machine.available_memory == 2 * gib);
    CHECK(machine.cpu_quota == 2);

    // the file cache is reclaimable: it does not count as used
    root.write("sys/fs/cgroup/outer/memory.current",
               std::to_string(3 * gib - 1000));
    root.write("sys/fs/cgroup/outer/memory.stat",
               "anon 1000\ninactive_file " + std::to_string(2 * gib));
    machine = detect_linux(root.path.string(), {0, 1, 2, 3});
    CHECK(machine.available_memory == 2 * gib + 1000);
    // a group path without a slash ends the walk instead of throwing
    root.write("proc/self/cgroup", "0::odd");
    CHECK_NOTHROW(detect_linux(root.path.string(), {0, 1, 2, 3}));
}

TEST_CASE("this machine is detected") {
    const Machine machine = detect_machine();
    CHECK(machine.physical_cores >= 1);
    CHECK(machine.cpu_quota <= 4096);
}
