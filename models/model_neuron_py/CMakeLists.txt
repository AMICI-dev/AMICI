# Build AMICI model
cmake_minimum_required(VERSION 3.22)
cmake_policy(VERSION 3.22...3.31)

# We aren't using C++20 modules, so disable scanning for them to avoid
# clang-scan-deps-notfound errors.
# See also https://discourse.cmake.org/t/cmake-3-28-cmake-cxx-compiler-clang-scan-deps-notfound-not-found/9244/3
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)

project(model_neuron_py LANGUAGES CXX)

message(STATUS "CMAKE_CURRENT_SOURCE_DIR: ${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "CMAKE_BINARY_DIR: ${CMAKE_BINARY_DIR}")
message(STATUS "CMAKE_INSTALL_PREFIX: ${CMAKE_INSTALL_PREFIX}")
message(STATUS "CMAKE_VERSION: ${CMAKE_VERSION}")
message(STATUS "CMAKE_COMMAND: ${CMAKE_COMMAND}")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# -Wall/-Wno-unused-* are supported by every GCC/Clang version AMICI
# targets, so skip the check_cxx_compiler_flag() probing (a full
# try_compile() per flag, on every single model configure) and just gate
# on the compiler family.
if(CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
  string(APPEND CMAKE_CXX_FLAGS
         " -Wall -Wno-unused-function -Wno-unused-variable")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    string(APPEND CMAKE_CXX_FLAGS " -Wno-unused-but-set-variable")
  endif()
endif()

# Options for all targets built in this project (model library, Python
# extension, executable). Not exported.
add_library(amici_model_build_options INTERFACE)

if(DEFINED ENV{AMICI_CXXFLAGS})
  message(STATUS "Appending flags from AMICI_CXXFLAGS: $ENV{AMICI_CXXFLAGS}")
  target_compile_options(amici_model_build_options
                         INTERFACE "$ENV{AMICI_CXXFLAGS}")
endif()
if(DEFINED ENV{AMICI_LDFLAGS})
  message(STATUS "Appending flags from AMICI_LDFLAGS: $ENV{AMICI_LDFLAGS}")
  # Not target_link_options: library flags (`-l...`) must follow the objects
  target_link_libraries(amici_model_build_options
                        INTERFACE "$ENV{AMICI_LDFLAGS}")
endif()

find_package(Amici 1.3.0 REQUIRED HINTS
             ${CMAKE_CURRENT_LIST_DIR}/../../build)
message(STATUS "Found AMICI ${Amici_DIR}")
set_target_properties(
  Upstream::amici
  PROPERTIES MAP_IMPORTED_CONFIG_RELWITHDEBINFO RelWithDebInfo;Release;
             MAP_IMPORTED_CONFIG_RELEASE Release
             MAP_IMPORTED_CONFIG_DEBUG Debug;RelWithDebInfo;)
if(TARGET Upstream::amici_model_swig)
  set_target_properties(
    Upstream::amici_model_swig
    PROPERTIES MAP_IMPORTED_CONFIG_RELWITHDEBINFO RelWithDebInfo;Release;
               MAP_IMPORTED_CONFIG_RELEASE Release
               MAP_IMPORTED_CONFIG_DEBUG Debug;RelWithDebInfo;)
endif()

# Debug build?
if("$ENV{ENABLE_AMICI_DEBUGGING}" OR "$ENV{ENABLE_GCOV_COVERAGE}")
  target_compile_options(amici_model_build_options INTERFACE -UNDEBUG)
  if(MSVC)
    target_compile_options(amici_model_build_options INTERFACE -DEBUG)
  elseif("$ENV{ENABLE_AMICI_DEBUGGING}")
    target_compile_options(amici_model_build_options INTERFACE -O0 -g)
  else()
    # Coverage only: without debug info (also overriding the -g of the Debug
    #  configuration). It is not needed for coverage (see below) and makes the
    #  object files several times larger (compiler cache size).
    target_compile_options(amici_model_build_options INTERFACE -O0 -g0)
  endif()
endif()

# coverage options
if($ENV{ENABLE_GCOV_COVERAGE})
  # Only link with --coverage, for the instrumented amici library.
  # The model sources are not instrumented: their coverage is not collected,
  # and instrumentation would prevent compiler cache (ccache) hits across
  # build directories.
  target_link_options(amici_model_build_options INTERFACE
                      $<$<CONFIG:Debug>:--coverage>)
endif()

set(MODEL_DIR ${CMAKE_CURRENT_LIST_DIR})

set(SRC_LIST_LIB Jrz.cpp 
Jy.cpp 
Jz.cpp 
create_splines.cpp 
dJrzdrz.cpp 
dJrzdsigmaz.cpp 
dJydsigmay.cpp 
dJydy.cpp 
dJzdsigmaz.cpp 
dJzdz.cpp 
deltaqB.cpp 
deltasx.cpp 
deltax.cpp 
deltaxB.cpp 
drootdt_total_or_nan.cpp 
drootdx.cpp 
drzdx.cpp 
dtaudx.cpp 
dxdotdp_explicit.cpp 
dxdotdx_explicit.cpp 
dydx.cpp 
dzdt.cpp 
generic_model.cpp 
model_neuron_py.cpp 
model_neuron_py.h 
root.cpp 
rz.cpp 
sigmay.cpp 
sigmaz.cpp 
stau.cpp 
stauB.cpp 
sx0.cpp 
sx0_fixedParameters.cpp 
x0.cpp 
x0_fixedParameters.cpp 
x_rdata.cpp 
x_solver.cpp 
xdot.cpp 
y.cpp 
z.cpp )

add_library(${PROJECT_NAME} ${SRC_LIST_LIB})

# ${PROJECT_NAME} might already be "model"
if(NOT TARGET model)
  add_library(model ALIAS ${PROJECT_NAME})
endif()

# Some special functions require boost
#
# TODO: set some flag during code generation whether the given model requires
# boost. for now, try to find it, add include directories and link against it.
# let the compiler/linker error if it is required but not found
find_package(Boost)

target_include_directories(${PROJECT_NAME} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")

target_link_libraries(
  ${PROJECT_NAME}
  PUBLIC Upstream::amici
  PRIVATE $<$<BOOL:${Boost_FOUND}>:Boost::boost>)
# Not via target_link_libraries, which would require exporting
# amici_model_build_options
foreach(_prop COMPILE_OPTIONS COMPILE_DEFINITIONS LINK_OPTIONS)
  set_property(
    TARGET ${PROJECT_NAME}
    APPEND
    PROPERTY ${_prop}
             $<TARGET_PROPERTY:amici_model_build_options,INTERFACE_${_prop}>)
endforeach()

if("${AMICI_PYTHON_BUILD_EXT_ONLY}")
  # same as for the amici library
  target_compile_definitions(
    amici_model_build_options
    INTERFACE gsl_CONFIG_CONTRACT_VIOLATION_THROWS
              gsl_CONFIG_NARROW_THROWS_ON_TRUNCATION=1)
endif()

if(NOT "${AMICI_PYTHON_BUILD_EXT_ONLY}")
  set(SRC_LIST_EXE main.cpp)
  add_executable(simulate_${PROJECT_NAME} ${SRC_LIST_EXE})
  target_link_libraries(simulate_${PROJECT_NAME} ${PROJECT_NAME}
                        amici_model_build_options)
endif()

# Python extension (requires AMICI built with ENABLE_SWIG)
if(TARGET Upstream::amici_model_swig)
  set(_enable_swig_default ON)
else()
  set(_enable_swig_default OFF)
endif()
option(ENABLE_SWIG "Build swig/python library?" ${_enable_swig_default})
if(ENABLE_SWIG)
  add_subdirectory(swig)
endif()

# <Export cmake configuration>
include(GNUInstallDirs)
install(
  TARGETS ${PROJECT_NAME}
  EXPORT ${PROJECT_NAME}Targets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
export(
  EXPORT ${PROJECT_NAME}Targets
  FILE ${PROJECT_NAME}Config.cmake
  NAMESPACE Upstream::)
# </Export cmake configuration>
