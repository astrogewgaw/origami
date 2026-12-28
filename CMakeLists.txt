cmake_minimum_required(VERSION 3.18)
project(
  origami
  VERSION 1.0
  LANGUAGES CXX
  DESCRIPTION "A fast FFA search pipeline for slow pulsars"
)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(ConfigSafeGuards)
include(Misc)
include(CPM)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(ORIGAMI_IS_TOP_LEVEL ON)
else()
  set(ORIGAMI_IS_TOP_LEVEL OFF)
endif()

option(ORIGAMI_NATIVE "Compile with -march=native" ON)
option(ORIGAMI_BUILD_TESTS "Build the test suite" ${ORIGAMI_IS_TOP_LEVEL})
option(ORIGAMI_BUILD_BENCH "Build the kernel benchmark executable" ${ORIGAMI_IS_TOP_LEVEL})
option(ENABLE_LTO "Enable link-time optimisation" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED COMPONENTS CXX)

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
CPMAddPackage(
  NAME dmt
  GITHUB_REPOSITORY pravirkr/dmt
  GIT_TAG v0.9.0
  VERSION 0.9.0
  OPTIONS "DMT_GPU OFF"
          "DMT_BUILD_TESTING OFF"
          "DMT_BUILD_PYTHON OFF"
          "DMT_BUILD_BENCHMARKS OFF"
          "DMT_ENABLE_NATIVE_ARCH ${ORIGAMI_NATIVE}"
)
# priwo has no tagged releases yet
CPMAddPackage(
  NAME priwo
  GITHUB_REPOSITORY astrogewgaw/priwo.cpp
  GIT_TAG d63c6e368d03752abcd2e0c234da654ac886eed1
  OPTIONS "PRIWO_BUILD_TESTS OFF"
)
# The release archive: even a shallow clone of the repository takes over 260 MB
CPMAddPackage(
  NAME nlohmann_json
  VERSION 3.12.0
  URL https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz
  URL_HASH SHA256=42f6e95cad6ec532fd372391373363b62a14af6d771056dbfc86160e6dfff7aa
  OPTIONS "JSON_BuildTests OFF" "JSON_Install OFF"
)
CPMAddPackage(
  NAME spdlog
  GITHUB_REPOSITORY gabime/spdlog
  VERSION 1.17.0
  OPTIONS "SPDLOG_USE_STD_FORMAT ON" "SPDLOG_INSTALL OFF"
)
CPMAddPackage(
  NAME tomlplusplus
  GITHUB_REPOSITORY marzer/tomlplusplus
  VERSION 3.5.1
)

# ---------------------------------------------------------------------------
# Core library: everything under src/ except the CLI entry point
# ---------------------------------------------------------------------------
file(GLOB_RECURSE ORIGAMI_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cc")
list(REMOVE_ITEM ORIGAMI_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cc")

add_library(liborigami STATIC ${ORIGAMI_SOURCES})
add_library(origami::origami ALIAS liborigami)
set_target_properties(liborigami PROPERTIES OUTPUT_NAME origami)
target_include_directories(
  liborigami PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                    $<INSTALL_INTERFACE:include/${PROJECT_NAME}-${PROJECT_VERSION}>
)
target_link_libraries(
  liborigami
  PUBLIC OpenMP::OpenMP_CXX priwo::priwo spdlog::spdlog
  PRIVATE dmt::dmt nlohmann_json::nlohmann_json tomlplusplus::tomlplusplus
)
target_compile_options(liborigami PRIVATE -Wall -Wextra)

# riptide's "safe fast-math" flags, which let the compiler vectorise float reductions without
# -freciprocal-math (which makes buffer size calculations inconsistent). They are applied to the
# numerical kernels only: -ffinite-math-only would break isfinite() checks elsewhere.
set(ORIGAMI_KERNEL_FLAGS
    -fassociative-math
    -fno-math-errno
    -ffinite-math-only
    -fno-rounding-math
    -fno-signed-zeros
    -fno-trapping-math
)
set_source_files_properties(
  src/kernels.cc src/ffa.cc src/snratio.cc src/downsample.cc src/periodogram.cc
  PROPERTIES COMPILE_OPTIONS "${ORIGAMI_KERNEL_FLAGS}"
)
if(ORIGAMI_NATIVE)
  target_compile_options(liborigami PUBLIC $<$<NOT:$<CONFIG:Debug>>:-march=native>)
endif()

# ---------------------------------------------------------------------------
# Executable
# ---------------------------------------------------------------------------
add_executable(origami src/main.cc)
target_link_libraries(origami PRIVATE liborigami)
target_include_directories(origami PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_options(origami PRIVATE -Wall -Wextra)

if(ENABLE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(LANGUAGES CXX)
  set_target_properties(liborigami origami PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
endif()

install(TARGETS origami RUNTIME DESTINATION bin)

if(ORIGAMI_BUILD_BENCH AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/bench/CMakeLists.txt")
  add_subdirectory(bench)
endif()

if(ORIGAMI_BUILD_TESTS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt")
  enable_testing()
  add_subdirectory(tests)
endif()
