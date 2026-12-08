cmake_minimum_required(VERSION 3.17)

# AeroBulk with CMake, next to the Makefile (which stays the reference build):
#
#   Fortran library:  cmake -S . -B build && cmake --build build && ctest --test-dir build
#                     install: cmake --install build --prefix <dir>
#                     then in a CMake project: find_package(aerobulk) and link aerobulk::aerobulk
#                     (or add_subdirectory(<path_to_aerobulk>), same target)
#   C++ interface:    -DAEROBULK_CXX=ON (library aerobulk::aerobulk_cxx, include/aerobulk.hpp)
#   Python package:   pip install .   (scikit-build-core sets AEROBULK_PYTHON=ON; see python/README.md)
#
# CMake must build in a directory of its own (-B build): in the source directory it would
# overwrite AeroBulk's Makefile with its own.

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_CURRENT_BINARY_DIR)
  message(FATAL_ERROR
    "AeroBulk: no CMake builds in the source directory, they would overwrite AeroBulk's Makefile.\n"
    "Use a build directory, e.g.:  cmake -S . -B build\n"
    "and remove what this attempt left behind:  rm -rf CMakeCache.txt CMakeFiles")
endif()

# The version below is AeroBulk's, and also the Python package's (pyproject.toml reads it from here)
project(aerobulk
  VERSION 1.0.0
  DESCRIPTION "Turbulent air-sea fluxes from aerodynamic bulk formulae"
  HOMEPAGE_URL "https://github.com/brodeau/aerobulk"
  LANGUAGES Fortran
)

option(AEROBULK_CXX "Build the C++ interface (library aerobulk_cxx)" OFF)
option(AEROBULK_PYTHON "Build the Python extension (set by pip install)" OFF)
option(AEROBULK_TESTS "Build the example programs and run them as tests" ${PROJECT_IS_TOP_LEVEL})
option(BUILD_SHARED_LIBS "Build shared libraries" OFF)
if(AEROBULK_PYTHON)
  set(BUILD_SHARED_LIBS OFF)   # AeroBulk goes into the Python extension itself
endif()

include(GNUInstallDirs)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# The same sources as lib/libaerobulk.a in the Makefile
set(AEROBULK_SOURCES
  src/mod_const.f90
  src/mod_phymbl.f90
  src/mod_skin_coare.f90
  src/mod_skin_ecmwf.f90
  src/mod_common_coare.f90
  src/mod_blk_coare3p0.f90
  src/mod_blk_coare3p6.f90
  src/mod_blk_ncar.f90
  src/mod_blk_ecmwf.f90
  src/mod_blk_grachev07.f90
  src/mod_blk_andreas.f90
  src/mod_blk_neutral_10m.f90
  src/mod_aerobulk_compute.f90
  src/mod_aerobulk.f90
  src/ice/mod_cdn_form_ice.f90
  src/ice/mod_blk_ice_nemo.f90
  src/ice/mod_blk_ice_nanuq.f90
  src/ice/mod_blk_ice_an05.f90
  src/ice/mod_blk_ice_lu12.f90
  src/ice/mod_blk_ice_lg15.f90
  src/ice/mod_blk_ice_lg15_io.f90
  src/ice/mod_blk_ice_best.f90
)

# The flags of the arch/make.macro_* templates that change results: default REAL is 8 bytes
set(AEROBULK_Fortran_OPTIONS
  $<$<Fortran_COMPILER_ID:GNU>:-fdefault-real-8 -ffree-line-length-none>
  $<$<Fortran_COMPILER_ID:LLVMFlang,Flang>:-fdefault-real-8 -fdefault-double-8>
  $<$<Fortran_COMPILER_ID:Intel,IntelLLVM,NVHPC,PGI>:-r8>
)

# AeroBulk's modules have generic names (mod_const, mod_phymbl, ...): they get a directory of their own
set(AEROBULK_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")

add_library(aerobulk ${AEROBULK_SOURCES})
add_library(aerobulk::aerobulk ALIAS aerobulk)
target_compile_options(aerobulk PRIVATE ${AEROBULK_Fortran_OPTIONS})
set_target_properties(aerobulk PROPERTIES
  Fortran_MODULE_DIRECTORY "${AEROBULK_MODULE_DIRECTORY}"
  VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
target_include_directories(aerobulk PUBLIC
  $<BUILD_INTERFACE:${AEROBULK_MODULE_DIRECTORY}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/aerobulk>
)

if(AEROBULK_CXX)
  enable_language(CXX)
  add_library(aerobulk_cxx src/aerobulk.cpp src/mod_aerobulk_cxx.f90)
  add_library(aerobulk::aerobulk_cxx ALIAS aerobulk_cxx)
  target_compile_options(aerobulk_cxx PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:${AEROBULK_Fortran_OPTIONS}>)
  target_compile_features(aerobulk_cxx PUBLIC cxx_std_11)
  set_target_properties(aerobulk_cxx PROPERTIES
    Fortran_MODULE_DIRECTORY "${AEROBULK_MODULE_DIRECTORY}"
    VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
  target_include_directories(aerobulk_cxx PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  )
  target_link_libraries(aerobulk_cxx PUBLIC aerobulk)
endif()

if(AEROBULK_PYTHON)
  # The extension module aerobulk._aerobulk: Cython (python/aerobulk/_aerobulk.pyx) calling the
  # C interface in src/mod_aerobulk_c.f90; AeroBulk is linked in statically.
  enable_language(C)
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module NumPy)
  add_library(aerobulk_c OBJECT src/mod_aerobulk_c.f90)
  target_compile_options(aerobulk_c PRIVATE ${AEROBULK_Fortran_OPTIONS})
  set_target_properties(aerobulk_c PROPERTIES Fortran_MODULE_DIRECTORY "${AEROBULK_MODULE_DIRECTORY}")
  target_link_libraries(aerobulk_c PRIVATE aerobulk)
  add_custom_command(OUTPUT _aerobulk.c
    COMMENT "Cython: _aerobulk.pyx -> _aerobulk.c"
    COMMAND Python3::Interpreter -m cython "${CMAKE_CURRENT_SOURCE_DIR}/python/aerobulk/_aerobulk.pyx"
            -o "${CMAKE_CURRENT_BINARY_DIR}/_aerobulk.c"
    DEPENDS python/aerobulk/_aerobulk.pyx
    VERBATIM
  )
  Python3_add_library(_aerobulk MODULE WITH_SOABI "${CMAKE_CURRENT_BINARY_DIR}/_aerobulk.c")
  target_link_libraries(_aerobulk PRIVATE aerobulk_c aerobulk Python3::NumPy)
  install(TARGETS _aerobulk DESTINATION aerobulk)
else()
  set(_targets aerobulk)
  if(AEROBULK_CXX)
    list(APPEND _targets aerobulk_cxx)
    install(FILES include/aerobulk.hpp DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
  endif()
  install(TARGETS ${_targets} EXPORT aerobulkTargets)
  install(DIRECTORY "${AEROBULK_MODULE_DIRECTORY}/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/aerobulk"
    FILES_MATCHING PATTERN "*.mod")
  install(EXPORT aerobulkTargets NAMESPACE aerobulk:: FILE aerobulkConfig.cmake
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/aerobulk")
endif()

if(AEROBULK_TESTS AND NOT AEROBULK_PYTHON)
  enable_testing()
  foreach(t aerobulk_toy example_call_aerobulk)
    add_executable(${t} src/tests/${t}.f90)
    target_compile_options(${t} PRIVATE ${AEROBULK_Fortran_OPTIONS})
    set_target_properties(${t} PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules_${t}")
    target_link_libraries(${t} PRIVATE aerobulk)
  endforeach()
  add_test(NAME example_call_aerobulk COMMAND example_call_aerobulk)
  if(AEROBULK_CXX)
    add_executable(example_call_aerobulk_cxx src/tests/example_call_aerobulk.cpp)
    target_link_libraries(example_call_aerobulk_cxx PRIVATE aerobulk_cxx)
    add_test(NAME example_call_aerobulk_cxx COMMAND example_call_aerobulk_cxx)
  endif()
endif()
