# Builds the C++ core on its own, without R, for development and testing. The
# package is built by R with src/Makevars; keep the two source lists in step.
#   cmake -S . -B cmake-build && cmake --build cmake-build
#   ctest --test-dir cmake-build --output-on-failure
# Sanitizer builds: -DOPENPRIMER_SANITIZE=address,undefined or =thread
cmake_minimum_required(VERSION 3.20)
project(openprimer_core LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo)
endif()

set(CORE_SOURCES
    src/core/build_info.cpp
    src/core/coding.cpp
    src/core/coverage.cpp
    src/core/execution.cpp
    src/core/machine.cpp
    src/core/matching.cpp
    src/core/off_target.cpp
    src/core/scan.cpp
    src/core/search.cpp
    src/core/seed_index.cpp
    src/core/sequence.cpp
    src/core/string_properties.cpp
)

set(OPENPRIMER_SANITIZE "" CACHE STRING "sanitizers to build with")
if(OPENPRIMER_SANITIZE)
    add_compile_options(-fsanitize=${OPENPRIMER_SANITIZE}
        -fno-sanitize-recover=all -fno-omit-frame-pointer)
    add_link_options(-fsanitize=${OPENPRIMER_SANITIZE})
endif()

find_package(Threads REQUIRED)

add_library(openprimer_core STATIC ${CORE_SOURCES})
target_link_libraries(openprimer_core PUBLIC Threads::Threads)
target_include_directories(openprimer_core PUBLIC src)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(openprimer_core
        PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror)
endif()

set(TEST_SOURCES
    tests/cpp/main.cpp
    tests/cpp/test_build_info.cpp
    tests/cpp/test_coverage.cpp
    tests/cpp/test_execution.cpp
    tests/cpp/reference_matcher.cpp
    tests/cpp/test_machine.cpp
    tests/cpp/test_matching.cpp
    tests/cpp/test_coding.cpp
    tests/cpp/test_off_target.cpp
    tests/cpp/test_search.cpp
    tests/cpp/test_sequence.cpp
    tests/cpp/test_string_properties.cpp
)

enable_testing()
add_executable(core_tests ${TEST_SOURCES})
target_link_libraries(core_tests PRIVATE openprimer_core)
target_include_directories(core_tests SYSTEM PRIVATE tests/cpp)
# for tests that read the bundled sequences
target_compile_definitions(core_tests
    PRIVATE OPENPRIMER_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME core_tests COMMAND core_tests)
set_tests_properties(core_tests PROPERTIES TIMEOUT 300)
