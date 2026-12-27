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
    add_compile_options(-O3 -march=native)
endif()

find_package(OpenMP)
include_directories(${CMAKE_SOURCE_DIR}/include)

add_executable(analytical_validation src/analytical_validation.cpp)
add_executable(flux_transmission src/flux_transmission.cpp)
add_executable(dipole_transmission src/dipole_transmission.cpp)
add_executable(conductivity_jump src/conductivity_jump.cpp)
add_executable(quadrupole_harmonic src/quadrupole_harmonic.cpp)
add_executable(debye_screening src/debye_screening.cpp)

if(OpenMP_CXX_FOUND)
    target_link_libraries(analytical_validation PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(flux_transmission PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(dipole_transmission PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(conductivity_jump PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(quadrupole_harmonic PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(debye_screening PRIVATE OpenMP::OpenMP_CXX)
endif()
