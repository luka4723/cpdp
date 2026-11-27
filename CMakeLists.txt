cmake_minimum_required(VERSION 3.20)
project(cpdp_solver LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Threads REQUIRED)

add_executable(cpdp_solver
    src/main.cpp
    src/instance.cpp
    src/problem.cpp
    src/parallel.cpp
    src/construction.cpp
    src/local_search.cpp
    src/vns.cpp
    src/exact_clique.cpp
    src/ttcs.cpp
    src/solver.cpp
)
target_link_libraries(cpdp_solver PRIVATE Threads::Threads)

if(MSVC)
    target_compile_options(cpdp_solver PRIVATE /W4 /permissive-)
else()
    target_compile_options(cpdp_solver PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CheckIPOSupported)
check_ipo_supported(RESULT ipo_supported OUTPUT ipo_message)
if(ipo_supported)
    set_property(TARGET cpdp_solver PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
endif()
