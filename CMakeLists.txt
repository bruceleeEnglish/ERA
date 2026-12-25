cmake_minimum_required(VERSION 3.20)
project(ERA LANGUAGES CXX)

# Every method is compiled into one executable by the same compiler with the same flags and links the same unmodified
# RaBitQ-Library build.  SAQ and E8Q keep their own flags, each in its own shared library (below).
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(RABITQ_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/RaBitQ-Library" CACHE PATH "Unmodified RaBitQ-Library source")
if(NOT EXISTS "${RABITQ_SOURCE_DIR}/CMakeLists.txt")
    message(FATAL_ERROR "RaBitQ-Library not found at ${RABITQ_SOURCE_DIR}; run scripts/setup/get_third_party.sh")
endif()

# Library options: indexes + FastScan, no samples/tests/bindings; its own default -march=native stays ON.
set(RABITQ_BUILD_SAMPLES OFF CACHE BOOL "" FORCE)
set(RABITQ_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(RABITQ_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
set(RABITQ_BUILD_PYTHON_BINDINGS OFF CACHE BOOL "" FORCE)
set(RABITQ_BUILD_INDEX ON CACHE BOOL "" FORCE)
set(RABITQ_BUILD_FASTSCAN ON CACHE BOOL "" FORCE)
set(RABITQ_USE_OPENMP ON CACHE BOOL "" FORCE)
set(RABITQ_ENABLE_NATIVE_OPTIMIZATION ON CACHE BOOL "" FORCE)
add_subdirectory("${RABITQ_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/rabitqlib" EXCLUDE_FROM_ALL)

find_package(OpenMP REQUIRED COMPONENTS CXX)

function(era_executable name source)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE rabitqlib::index OpenMP::OpenMP_CXX)
    target_compile_options(${name} PRIVATE -O3 -march=native)
endfunction()

era_executable(ann_interleaved experiments/ann_interleaved.cpp)
era_executable(test_era tests/test_era.cpp)

# Optional: the unmodified SAQ library (scripts/setup/get_saq.sh fetches it, methods/saq/build_saq.sh builds it and its
# dependencies into third_party/saq_prefix).  It is compiled into its own shared library with SAQ's own flags, C++20 and
# hidden symbols (SAQ bundles Eigen 3.4, RaBitQ-Library Eigen 5.0), and reached through a C interface.
set(SAQ_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/SAQ" CACHE PATH "Unmodified SAQ source (optional)")
if(EXISTS "${SAQ_SOURCE_DIR}/saqlib/index/ivf.hpp" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/third_party/saq_prefix/include/fmt/core.h")
    list(APPEND CMAKE_PREFIX_PATH "${CMAKE_CURRENT_SOURCE_DIR}/third_party/saq_prefix")
    find_package(gflags REQUIRED)
    find_package(glog REQUIRED)
    find_package(fmt REQUIRED)
    add_library(saqarm SHARED methods/saq/saq_arm.cpp)
    set_target_properties(saqarm PROPERTIES CXX_STANDARD 20 CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON
                          BUILD_RPATH "${CMAKE_CURRENT_SOURCE_DIR}/third_party/saq_prefix/lib")
    target_include_directories(saqarm PRIVATE "${SAQ_SOURCE_DIR}/saqlib" "${CMAKE_CURRENT_SOURCE_DIR}/methods/saq")
    # exactly the flags of SAQ's own CMakeLists (Release)
    target_compile_options(saqarm PRIVATE -Ofast -march=native -mavx512f -mavx512dq -mavx512bw -mavx512vl -fpic
                           -ftree-vectorize -fexceptions -ffp-contract=off -fno-finite-math-only)
    target_link_libraries(saqarm PRIVATE glog::glog fmt::fmt ${GFLAGS_LIBRARIES})
    target_link_options(saqarm PRIVATE -Wl,-Bsymbolic)
    target_link_libraries(ann_interleaved PRIVATE saqarm)
    # the installed glog has no runpath of its own: give the executable a transitive RPATH to the prefix
    set_target_properties(ann_interleaved PROPERTIES BUILD_RPATH "${CMAKE_CURRENT_SOURCE_DIR}/third_party/saq_prefix/lib")
    target_link_options(ann_interleaved PRIVATE -Wl,--disable-new-dtags)
    target_compile_definitions(ann_interleaved PRIVATE BENCH_WITH_SAQ=1)
    message(STATUS "SAQ arm enabled (${SAQ_SOURCE_DIR})")
else()
    message(STATUS "SAQ arm disabled: third_party/SAQ or third_party/saq_prefix not found or incomplete")
endif()

# Optional: the unmodified E8Q library (scripts/setup/get_e8q.sh fetches it).  Its own CMakeLists.txt builds it, with its flags
# and its choice of the kernel at run time, as a static library.  The arm links that into a shared library that exports only
# the C interface, because E8Q bundles its own Eigen and hnswlib.
set(E8Q_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/E8Q" CACHE PATH "Unmodified E8Q source (optional)")
if(EXISTS "${E8Q_SOURCE_DIR}/include/e8q/ivf_index.hpp")
    set(E8Q_BUILD_EXAMPLE OFF CACHE BOOL "" FORCE)
    set(E8Q_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
    add_subdirectory("${E8Q_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/e8q" EXCLUDE_FROM_ALL)
    add_library(e8qarm SHARED methods/e8q/e8q_arm.cpp)
    set_target_properties(e8qarm PROPERTIES CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
    target_link_libraries(e8qarm PRIVATE e8q::e8q OpenMP::OpenMP_CXX)
    target_link_options(e8qarm PRIVATE -Wl,-Bsymbolic -Wl,--exclude-libs,ALL)
    target_link_libraries(ann_interleaved PRIVATE e8qarm)
    target_compile_definitions(ann_interleaved PRIVATE BENCH_WITH_E8Q=1)
    add_executable(test_e8q tests/test_e8q.cpp)
    target_link_libraries(test_e8q PRIVATE e8qarm e8q::e8q)
    message(STATUS "E8Q arm enabled (${E8Q_SOURCE_DIR})")
else()
    message(STATUS "E8Q arm disabled: third_party/E8Q not found")
endif()

# Optional: Faiss 1.15.0 (PQ and OPQ FastScan).  The library is that of the pip package faiss-cpu in .venv; the headers
# come from the v1.15.0 source tag (scripts/setup/get_third_party.sh puts them in third_party/faiss-1.15.0).
set(FAISS_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/faiss-1.15.0" CACHE PATH "Faiss 1.15.0 source (headers)")
file(GLOB FAISS_LIB_CANDIDATES "${CMAKE_CURRENT_SOURCE_DIR}/.venv/lib/python3*/site-packages/faiss/libfaiss.so")
if(EXISTS "${FAISS_INCLUDE_DIR}/faiss/IndexIVFPQ.h" AND FAISS_LIB_CANDIDATES)
    list(GET FAISS_LIB_CANDIDATES 0 FAISS_LIB)
    get_filename_component(FAISS_LIB_DIR "${FAISS_LIB}" DIRECTORY)
    target_include_directories(ann_interleaved PRIVATE "${FAISS_INCLUDE_DIR}")
    target_link_libraries(ann_interleaved PRIVATE "${FAISS_LIB}")
    set_property(TARGET ann_interleaved APPEND PROPERTY BUILD_RPATH "${FAISS_LIB_DIR}" "${FAISS_LIB_DIR}/../faiss_cpu.libs")
    target_compile_definitions(ann_interleaved PRIVATE BENCH_WITH_FAISS=1)
    message(STATUS "Faiss arm enabled (${FAISS_LIB})")
else()
    message(STATUS "Faiss arm disabled: .venv or third_party/faiss-1.15.0 not found")
endif()
