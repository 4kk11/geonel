# The Python package `geonel`: the engine and the commands of the CAD as a shared library that ctypes loads
# (geonel/_geonel.so|.dylib|.dll), and the command `geonel` (cli/geonel.cpp) beside it. This file is the CMakeLists.txt of
# the tree that bindings/python/release.py puts together (build/pypi/src); it is not used from where it lies.
cmake_minimum_required(VERSION 3.25)
project(geonel LANGUAGES CXX)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# as the CLI and the WebAssembly of the package are built (CMakePresets.json): the same arithmetic, the same answers
set(CMAKE_CXX_FLAGS_RELEASE "-O2")
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
if(MSVC)
  message(FATAL_ERROR "MSVC has not been tried: use llvm-mingw's clang++")
endif()
find_package(Threads REQUIRED)

add_library(geonel_options INTERFACE)
target_include_directories(geonel_options INTERFACE include)
target_compile_options(geonel_options INTERFACE -ffp-contract=off)
target_link_libraries(geonel_options INTERFACE Threads::Threads)

# the CAD and its commands, compiled once for the library and the command
add_library(geonel_cad OBJECT bindings/cad/geonel_cad.cpp)
target_link_libraries(geonel_cad PRIVATE geonel_options)
target_compile_definitions(geonel_cad PRIVATE GEONEL_CAD_UNIT GEONEL_SHARED)
set_target_properties(geonel_cad PROPERTIES CXX_VISIBILITY_PRESET hidden)

add_library(geonel_shared SHARED bindings/js/geonel_wasm.cpp $<TARGET_OBJECTS:geonel_cad>)
target_link_libraries(geonel_shared PRIVATE geonel_options)
target_compile_definitions(geonel_shared PRIVATE GEONEL_CAD_UNIT GEONEL_SHARED)
set_target_properties(geonel_shared PROPERTIES OUTPUT_NAME _geonel PREFIX "" CXX_VISIBILITY_PRESET hidden)

add_executable(geonel_cli cli/geonel.cpp $<TARGET_OBJECTS:geonel_cad>)
target_link_libraries(geonel_cli PRIVATE geonel_options)
target_compile_definitions(geonel_cli PRIVATE GEONEL_FAST_ONLY GEONEL_CAD_UNIT)
set_target_properties(geonel_cli PROPERTIES OUTPUT_NAME geonel)

if(WIN32)  # (the runtime of the compiler is linked in, so that nothing has to be beside them; its notices go along)
  target_link_options(geonel_shared PRIVATE -static)
  target_link_options(geonel_cli PRIVATE -static -Wl,--stack,8388608)
  get_filename_component(bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
  get_filename_component(top "${bin}" DIRECTORY)
  file(GLOB_RECURSE found "${top}/*LICENSE*" "${top}/*COPYING*")
  if(NOT found)
    message(FATAL_ERROR "no license file of the compiler under ${top}")
  endif()
  set(notices "")
  foreach(f IN LISTS found)
    file(RELATIVE_PATH name "${top}" "${f}")
    file(READ "${f}" text)
    string(APPEND notices "==============================================================================\n${name}\n\n${text}\n")
  endforeach()
  file(WRITE "${CMAKE_BINARY_DIR}/THIRD_PARTY_NOTICES" "${notices}")
  install(FILES "${CMAKE_BINARY_DIR}/THIRD_PARTY_NOTICES" DESTINATION geonel)
endif()

# SKBUILD_*: set by scikit-build-core; without it (release.py, to ask the library what commands there are) beside each other
if(SKBUILD)
  install(TARGETS geonel_shared LIBRARY DESTINATION geonel RUNTIME DESTINATION geonel)
  install(TARGETS geonel_cli RUNTIME DESTINATION "${SKBUILD_SCRIPTS_DIR}")
endif()
