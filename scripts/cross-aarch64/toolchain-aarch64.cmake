# CMake toolchain: cross-compile for aarch64 Linux (Raspberry Pi 5 / Cortex-A76)
# from an x86_64 Ubuntu 24.04 host with arm64 multiarch packages installed.
set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR aarch64)

set(CMAKE_C_COMPILER   aarch64-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER aarch64-linux-gnu-g++)

set(CMAKE_LIBRARY_ARCHITECTURE aarch64-linux-gnu)

set(MPI_C_COMPILER   /usr/local/bin/aarch64-linux-gnu-mpicc)
set(MPI_CXX_COMPILER /usr/local/bin/aarch64-linux-gnu-mpicxx)

# Search target libraries/headers only; programs from the host.
set(CMAKE_FIND_ROOT_PATH /usr/aarch64-linux-gnu)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY BOTH)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE BOTH)
set(CMAKE_FIND_ROOT_PATH_MODE_PACKAGE BOTH)

# Test binaries cannot run on the build host: let ctest discover gtest cases on the target.
set(CMAKE_GTEST_DISCOVER_TESTS_DISCOVERY_MODE PRE_TEST)
