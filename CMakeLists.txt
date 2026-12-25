cmake_minimum_required(VERSION 3.14)
project(FEM3DTransmission LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_compile_options(-Wall -Wextra -Wpedantic)
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    add_compile_options(-O3)
endif()

include_directories(${CMAKE_SOURCE_DIR}/include)

add_executable(analytical_validation src/analytical_validation.cpp)
add_executable(flux_transmission src/flux_transmission.cpp)
