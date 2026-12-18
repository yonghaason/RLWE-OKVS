cmake_minimum_required(VERSION 3.24)
project(RLWEOKVS VERSION 2.0 LANGUAGES CXX)

set(RLWE_VARIANT "prime" CACHE STRING "Plaintext implementation (prime or crt32)")
set_property(CACHE RLWE_VARIANT PROPERTY STRINGS prime crt32)
if(NOT RLWE_VARIANT MATCHES "^(prime|crt32)$")
    message(FATAL_ERROR "RLWE_VARIANT must be prime or crt32.")
endif()
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(SEAL 4.4 CONFIG REQUIRED)
find_package(libOTe CONFIG REQUIRED)
find_path(XXHASH_INCLUDE_DIR xxhash.h HINTS "${xxHash_ROOT}" PATH_SUFFIXES include REQUIRED)
find_library(XXHASH_LIBRARY NAMES xxhash HINTS "${xxHash_ROOT}" PATH_SUFFIXES lib lib64 REQUIRED)
add_library(xxHash::xxhash UNKNOWN IMPORTED)
set_target_properties(xxHash::xxhash PROPERTIES
    IMPORTED_LOCATION "${XXHASH_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${XXHASH_INCLUDE_DIR}"
)

set(variant_dir "${CMAKE_CURRENT_SOURCE_DIR}/src/variants/${RLWE_VARIANT}")
add_library(RLWEOKVS STATIC
    "${variant_dir}/rlwe-okvs/okvs.cpp"
    "${variant_dir}/rlwe-okvs/sspmt.cpp"
    src/rlwe-okvs/sspmt_pairs.cpp
    src/rlwe-okvs/layer_budget.cpp
    src/rlwe-okvs/parameters.cpp
    src/band_okvs/band_okvs.cc
    src/band_okvs/band.cc
    src/band_okvs/oprf.cpp
    src/GMW/Circuit.cpp
    src/GMW/Gmw.cpp
    src/GMW/SilentTripleGen.cpp
    src/PS/benes.cpp
    src/PS/PermuteShare.cpp
    src/pso.cpp
)
target_include_directories(RLWEOKVS PUBLIC "${variant_dir}" "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(RLWEOKVS PUBLIC SEAL::seal oc::libOTe xxHash::xxhash)

add_library(RLWEOKVS_Tests STATIC
    tests/OKVS_tests.cpp
    tests/OPRF_tests.cpp
    tests/SSPMT_tests.cpp
    tests/Dense_tests.cpp
    tests/Dense_HE_tests.cpp
    "${variant_dir}/tests/Noise_tests.cpp"
    tests/PSO_tests.cpp
    tests/GMW_tests.cpp
    tests/SEQ_tests.cpp
    tests/PS_tests.cpp
    tests/UnitTests.cpp
)
target_include_directories(RLWEOKVS_Tests PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests")
target_link_libraries(RLWEOKVS_Tests PUBLIC RLWEOKVS)
if(RLWE_VARIANT STREQUAL "crt32")
    target_sources(RLWEOKVS_Tests PRIVATE "${variant_dir}/tests/CRT_tests.cpp")
    target_include_directories(RLWEOKVS_Tests PRIVATE "${variant_dir}/tests")
    target_compile_definitions(RLWEOKVS PUBLIC RLWE_CRT32=1)
endif()

add_executable(run exec/main.cpp)
target_link_libraries(run PRIVATE RLWEOKVS_Tests)
target_include_directories(run PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

foreach(target IN ITEMS RLWEOKVS RLWEOKVS_Tests run)
    target_compile_options(${target} PRIVATE -Wall -march=native -mavx512f -mavx512dq -mavx512vl)
    set_property(TARGET ${target} PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
endforeach()
