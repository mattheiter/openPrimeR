#include "core/build_info.hpp"
#include "doctest/doctest.h"

TEST_CASE("the core is built as C++20 or later") {
    const openprimer::BuildInfo info = openprimer::build_info();
    CHECK(info.cpp_standard >= 202002L);
    CHECK_FALSE(info.compiler.empty());
}
