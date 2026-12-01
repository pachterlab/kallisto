cmake_minimum_required(VERSION 3.23.1)

project(kallisto LANGUAGES CXX CUDA)

include(GNUInstallDirs)

if(NOT MAX_KMER_SIZE)
    set(MAX_KMER_SIZE "32")
endif()

set(DO_ENABLE_AVX2 "")
set(DO_ENABLE_COMPILATION_ARCH "")

if(ENABLE_AVX2 MATCHES "OFF")
    add_compile_definitions("ENABLE_AVX2=OFF")
    set(DO_ENABLE_AVX2 "-DENABLE_AVX2=OFF")
endif(ENABLE_AVX2 MATCHES "OFF")

if(COMPILATION_ARCH MATCHES "OFF")
    add_compile_definitions("COMPILATION_ARCH=OFF")
    set(DO_ENABLE_COMPILATION_ARCH "-DCOMPILATION_ARCH=OFF")
endif(COMPILATION_ARCH MATCHES "OFF")

add_compile_definitions("MAX_KMER_SIZE=${MAX_KMER_SIZE}")


option(USE_HDF5 "Compile with HDF5 support" OFF) #OFF by default
option(USE_BAM "Compile with HTSLIB support" OFF) # OFF by default

if(USE_HDF5)
    cmake_policy(SET CMP0074 NEW)
    add_compile_definitions("USE_HDF5=ON")
endif(USE_HDF5)

option(USE_KALLISTO_NAIVE_MATCH "Use naive match implementation in KmerIndex::match()" OFF) #OFF by default

if(USE_KALLISTO_NAIVE_MATCH)
    add_compile_definitions("USE_KALLISTO_NAIVE_MATCH")
endif(USE_KALLISTO_NAIVE_MATCH)

if(NOT USE_BAM)
    add_compile_definitions("NO_HTSLIB=ON")
endif()

set(EXT_PROJECTS_DIR ${PROJECT_SOURCE_DIR}/ext)
set(CMAKE_CXX_FLAGS_PROFILE "-g")

# Set Release type for builds where CMAKE_BUILD_TYPE is unset
# This is usually a good default as this implictly enables
#
#   CXXFLAGS = -O3 -DNDEBUG
#
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release")
endif()

if(CMAKE_BUILD_TYPE MATCHES "Debug")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0 -g")
endif()

if(${CMAKE_VERSION} VERSION_LESS 3.1)
    # CMake versions before 3.1 do not understand CMAKE_CXX_STANDARD
    # remove this block once CMake >=3.1 has fixated in the ecosystem
    add_compile_options(-std=c++11)
else()
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-std=c++17 COMPILER_SUPPORTS_CXX17)
    if(COMPILER_SUPPORTS_CXX17)
        set(CMAKE_CXX_STANDARD 17)
    else()
        set(CMAKE_CXX_STANDARD 11)
    endif()

    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)
endif()

#add_compile_options(-Wall -Wno-unused-function)
add_compile_options(-Wno-deprecated-declarations -Wno-subobject-linkage) # Suppress bifrost warning
set(PROJECT_BIFROST_CMAKE_CXX_FLAGS "-Wno-subobject-linkage -Wno-return-type") # Suppress bifrost warning

if(LINK MATCHES static)
    message("static build")
ELSE(LINK MATCHES shared)
    message("shared build")
ENDIF(LINK MATCHES static)


# Enable CUDA and set architecture
enable_language(CUDA)
find_package(CUDAToolkit REQUIRED)
if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 70 75 80 86 89 90)
endif()

# Add cuCollections as header-only library (using simplified CMakeLists)
# We use a simplified version to avoid RAPIDS cmake requirements (CMake 3.30+)
include(ext/cuda/cuCollections/SimpleCMakeLists.txt)

include(ExternalProject)
if (USE_BAM)
ExternalProject_Add(htslib
    PREFIX ${PROJECT_SOURCE_DIR}/ext/htslib
    SOURCE_DIR ${PROJECT_SOURCE_DIR}/ext/htslib
    BUILD_IN_SOURCE 1
    CONFIGURE_COMMAND "" #autoreconf -i && autoheader &&  autoconf && ${PROJECT_SOURCE_DIR}/ext/htslib/configure
        #--prefix=${PREFIX} --disable-bz2 --disable-lzma --disable-libcurl
    BUILD_COMMAND "" #make lib-static
    INSTALL_COMMAND ""
)
endif(USE_BAM)

# bifrost is built inside this build directory (not in ext/bifrost) so that
# several build directories, e.g. one with -DMAX_KMER_SIZE=64, can coexist
# without sharing a bifrost library compiled for a different k-mer size.
set(BIFROST_BUILD_DIR ${CMAKE_BINARY_DIR}/bifrost-build)
ExternalProject_Add(bifrost
    PREFIX ${CMAKE_BINARY_DIR}/bifrost-prefix
    SOURCE_DIR ${PROJECT_SOURCE_DIR}/ext/bifrost
    BINARY_DIR ${BIFROST_BUILD_DIR}
    CONFIGURE_COMMAND ${CMAKE_COMMAND} ${PROJECT_SOURCE_DIR}/ext/bifrost -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DMAX_KMER_SIZE=${MAX_KMER_SIZE} -DCMAKE_INSTALL_PREFIX=${PREFIX} -DCMAKE_CXX_FLAGS=${PROJECT_BIFROST_CMAKE_CXX_FLAGS} ${DO_ENABLE_AVX2} ${DO_ENABLE_COMPILATION_ARCH}
    BUILD_COMMAND make
    INSTALL_COMMAND ""
)

if (ZLIBNG)
    message("zlib-ng enabled.")
    ExternalProject_Add(zlib-ng
    PREFIX ${PROJECT_SOURCE_DIR}/ext/zlib-ng
    SOURCE_DIR ${PROJECT_SOURCE_DIR}/ext/zlib-ng
    BUILD_IN_SOURCE 1
    CONFIGURE_COMMAND mkdir -p zlib-ng && cd zlib-ng && cmake .. -DZLIB_COMPAT=ON -DZLIB_ENABLE_TESTS=OFF -DCMAKE_INSTALL_PREFIX=${PREFIX}
    BUILD_COMMAND cd zlib-ng && make
    INSTALL_COMMAND ""
    )
endif(ZLIBNG)

if (USE_BAM)
    include_directories(${htslib_PREFIX}/src/htslib)
endif(USE_BAM)

include_directories(${BIFROST_BUILD_DIR}/src)
include_directories(${EXT_PROJECTS_DIR}/bifrost/src)

option(USE_RAPIDGZIP "Use rapidgzip for multithreaded gzip decompression" ON)

set(GPUKALLISTO_RAPIDGZIP_ENABLED OFF)
if(USE_RAPIDGZIP)
    set(_LRA_DIR "${CMAKE_SOURCE_DIR}/ext/librapidarchive")
    set(_LRA_DEPS_OK TRUE)
    if(NOT EXISTS "${_LRA_DIR}/CMakeLists.txt")
        message(STATUS "rapidgzip: ext/librapidarchive not found")
        set(_LRA_DEPS_OK FALSE)
    elseif(NOT EXISTS "${_LRA_DIR}/src/external/zlib-ng/inflate.h")
        message(STATUS "rapidgzip: vendored zlib-ng missing")
        set(_LRA_DEPS_OK FALSE)
    elseif(NOT EXISTS "${_LRA_DIR}/src/external/rpmalloc/rpmalloc/rpmalloc.h")
        message(STATUS "rapidgzip: vendored rpmalloc missing")
        set(_LRA_DEPS_OK FALSE)
    elseif(NOT EXISTS "${_LRA_DIR}/src/external/cxxopts/include/cxxopts.hpp")
        message(STATUS "rapidgzip: vendored cxxopts missing")
        set(_LRA_DEPS_OK FALSE)
    endif()

    if(_LRA_DEPS_OK)
        set(LIBRAPIDARCHIVE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
        set(LIBRAPIDARCHIVE_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
        set(LIBRAPIDARCHIVE_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
        set(LIBRAPIDARCHIVE_WITH_RPMALLOC ON CACHE BOOL "" FORCE)
        find_program(NASM_EXECUTABLE nasm)
        if(NASM_EXECUTABLE)
            set(LIBRAPIDARCHIVE_WITH_ISAL ON CACHE BOOL "" FORCE)
        else()
            message(STATUS "nasm not found; building rapidgzip without ISA-L")
            set(LIBRAPIDARCHIVE_WITH_ISAL OFF CACHE BOOL "" FORCE)
        endif()
        if(NOT TARGET rapidgzip::rapidgzip)
            add_subdirectory(ext/librapidarchive EXCLUDE_FROM_ALL)
        endif()
        if(TARGET rapidgzip::rapidgzip)
            set(GPUKALLISTO_RAPIDGZIP_ENABLED ON)
        else()
            message(STATUS "rapidgzip: rapidgzip::rapidgzip target unavailable after configure")
        endif()
    endif()

    if(NOT GPUKALLISTO_RAPIDGZIP_ENABLED)
        message(STATUS "USE_RAPIDGZIP=ON but rapidgzip unavailable; falling back to zlib gzip")
        set(USE_RAPIDGZIP OFF CACHE BOOL "Use rapidgzip for multithreaded gzip decompression" FORCE)
    endif()
endif()

add_subdirectory(src)
include_directories(${EXT_PROJECTS_DIR})

option(BUILD_TESTING "Build unit tests." OFF)
include(CTest)

if (BUILD_TESTING)
    add_subdirectory(${EXT_PROJECTS_DIR}/catch)

    # Includes Catch in the project:
    include_directories(${CATCH_INCLUDE_DIR} ${COMMON_INCLUDES})

    add_subdirectory(unit_tests)
endif(BUILD_TESTING)

option(BUILD_FUNCTESTING "Build functional tests." OFF)

if (BUILD_FUNCTESTING)
    add_subdirectory(func_tests)
    message("Functional testing enabled.")
    add_custom_target(test
    COMMAND /bin/bash ./func_tests/runtests.sh
    DEPENDS ./src/kallisto
    )
endif(BUILD_FUNCTESTING)

# enable_testing()
# add_test(MainTest test/tests)
