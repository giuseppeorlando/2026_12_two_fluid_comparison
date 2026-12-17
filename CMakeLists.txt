cmake_minimum_required(VERSION 3.20)

project(two_fluid)

find_package(samurai 0.32.0)
find_package(CLI11)
find_package(nlohmann_json REQUIRED)
find_package(MPI)

set(CMAKE_CXX_STANDARD 17)

add_executable(two_fluid two_fluid.cpp)
set_target_properties(two_fluid PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR})
target_link_libraries(two_fluid samurai::samurai CLI11::CLI11 nlohmann_json::nlohmann_json)
target_include_directories(two_fluid PRIVATE include include/schemes include/test_cases)
