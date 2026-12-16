#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Root CMakeLists.txt adds -std=c++0x to CMAKE_CXX_FLAGS for GCC/Clang;
# strip it in this directory so CMake's CXX_STANDARD 14 applies cleanly.
string(REPLACE "-std=c++0x" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")

add_executable(test_constexpr_sizing
    test_constexpr_sizing.cpp
    runtime_size_oracle.c
)

set_target_properties(test_constexpr_sizing PROPERTIES
    CXX_STANDARD 14
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)

target_link_libraries(test_constexpr_sizing PRIVATE acados)

add_test(NAME test_constexpr_sizing COMMAND test_constexpr_sizing)
