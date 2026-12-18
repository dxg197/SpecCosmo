cmake_minimum_required(VERSION 3.18)
if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
  # some gfortran builds derive an invalid default target from very new Darwin kernels
  set(CMAKE_OSX_DEPLOYMENT_TARGET "14.0" CACHE STRING "macOS deployment target")
endif()
project(SpecCosmo VERSION 1.2.0 LANGUAGES C CXX Fortran)

# ---------------------------------------------------------------------------
# SpecCosmo standalone build.
#   The physics thorns in thorns/ are compiled unmodified against a small
#   Cactus-compatible runtime (runtime/), whose bindings are generated from the
#   thorns' *.ccl files by tools/cclgen.py at configure time.
# ---------------------------------------------------------------------------

set(SPECCOSMO_THORNS MHD_Analysis MHD_INIT MoL SpecGRMHD CACHE STRING "Physics thorns to build")
# Where the thorns live: ./thorns if present, otherwise the parent directory
# (the SpecCosmo repository keeps the thorns at its top level and this app in standalone/).
if(EXISTS ${CMAKE_SOURCE_DIR}/thorns/SpecGRMHD)
  set(_thorn_default ${CMAKE_SOURCE_DIR}/thorns)
else()
  get_filename_component(_thorn_default ${CMAKE_SOURCE_DIR}/.. ABSOLUTE)
endif()
set(SPECCOSMO_THORN_DIR ${_thorn_default} CACHE PATH "Directory containing the physics thorns")
foreach(t ${SPECCOSMO_THORNS})
  if(NOT EXISTS ${SPECCOSMO_THORN_DIR}/${t}/interface.ccl)
    message(FATAL_ERROR "Thorn ${t} not found in ${SPECCOSMO_THORN_DIR}; set -DSPECCOSMO_THORN_DIR=<dir>")
  endif()
endforeach()
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(MPI REQUIRED COMPONENTS C CXX Fortran)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

# FFTW3 with MPI support -----------------------------------------------------
# Fedora/RHEL keep the MPI build of FFTW beside Open MPI (/usr/include/openmpi-<arch>,
# /usr/lib64/openmpi/lib), so the MPI include and library directories are searched too.
set(_mpi_libdirs "")
foreach(_l ${MPI_C_LIBRARIES})
  get_filename_component(_d "${_l}" DIRECTORY)
  list(APPEND _mpi_libdirs "${_d}")
endforeach()
find_path(FFTW_INCLUDE_DIR fftw3-mpi.h HINTS ENV FFTW_DIR ENV FFTW_ROOT ENV FFTW_HOME PATH_SUFFIXES include
          PATHS ${MPI_C_INCLUDE_DIRS})
find_library(FFTW_LIB fftw3 HINTS ENV FFTW_DIR ENV FFTW_ROOT ENV FFTW_HOME PATH_SUFFIXES lib lib64)
find_library(FFTW_MPI_LIB fftw3_mpi HINTS ENV FFTW_DIR ENV FFTW_ROOT ENV FFTW_HOME PATH_SUFFIXES lib lib64
             PATHS ${_mpi_libdirs})
if(NOT FFTW_INCLUDE_DIR OR NOT FFTW_LIB OR NOT FFTW_MPI_LIB)
  message(FATAL_ERROR "FFTW3 with MPI support (fftw3-mpi.h, libfftw3, libfftw3_mpi) not found. "
                      "Set FFTW_DIR to its installation prefix (e.g. module load fftw; or brew install fftw open-mpi).")
endif()
message(STATUS "FFTW: ${FFTW_LIB} ${FFTW_MPI_LIB}")

# Generated bindings -----------------------------------------------------------
set(GEN ${CMAKE_BINARY_DIR}/generated)
set(THORN_DIRS)
foreach(t ${SPECCOSMO_THORNS})
  list(APPEND THORN_DIRS ${SPECCOSMO_THORN_DIR}/${t})
endforeach()
file(GLOB INFRA_DIRS LIST_DIRECTORIES true ${CMAKE_SOURCE_DIR}/runtime/ccl/*)
set(CCL_FILES)
foreach(d ${THORN_DIRS})
  file(GLOB _c ${d}/*.ccl)
  list(APPEND CCL_FILES ${_c})
endforeach()
file(GLOB_RECURSE _c ${CMAKE_SOURCE_DIR}/runtime/ccl/*.ccl)
list(APPEND CCL_FILES ${_c})
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CCL_FILES} ${CMAKE_SOURCE_DIR}/tools/cclgen.py)
execute_process(
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/cclgen.py ${GEN} ${THORN_DIRS} --infra ${INFRA_DIRS}
  RESULT_VARIABLE GEN_RESULT)
if(NOT GEN_RESULT EQUAL 0)
  message(FATAL_ERROR "cclgen.py failed")
endif()

# Common flags -----------------------------------------------------------------
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_EXTENSIONS ON)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_POSITION_INDEPENDENT_CODE OFF)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(FORTRAN_FLAGS -cpp -ffree-line-length-none -fno-range-check -fbacktrace)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  set(FORTRAN_FLAGS -fpp)
else()
  set(FORTRAN_FLAGS -cpp)
endif()
if(CMAKE_C_COMPILER_ID MATCHES "Clang|GNU")
  set(C_WARN_FLAGS -Wno-unused-variable -Wno-unused-but-set-variable -Wno-unused-parameter)
endif()

# Runtime library ----------------------------------------------------------------
add_library(speccosmo_runtime STATIC
  runtime/src/flesh.c runtime/src/params.c runtime/src/schedule.c runtime/src/grid.c
  runtime/src/util.c runtime/src/reduce.c runtime/src/io.c runtime/src/fortran.c runtime/src/specderiv.c
  runtime/src/spectrum.c
  runtime/src/gpu.c
  runtime/fortran/cctk_Parameter.F90
  ${GEN}/common/cctki_params.c ${GEN}/common/cctki_thorns.c ${GEN}/common/cctki_aliases.c)
target_include_directories(speccosmo_runtime PUBLIC
  ${CMAKE_SOURCE_DIR}/runtime/include ${GEN}/common ${FFTW_INCLUDE_DIR})
# runtime sources use a neutral thorn identity
target_include_directories(speccosmo_runtime PRIVATE ${CMAKE_SOURCE_DIR}/runtime/include/runtime_thorn)
set_target_properties(speccosmo_runtime PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/fmod/runtime)
target_include_directories(speccosmo_runtime PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:${CMAKE_BINARY_DIR}/fmod/runtime>)
target_link_libraries(speccosmo_runtime PUBLIC MPI::MPI_C ${HDF5_C_LIBRARIES} ${FFTW_MPI_LIB} ${FFTW_LIB} m)
target_include_directories(speccosmo_runtime PUBLIC ${HDF5_C_INCLUDE_DIRS})
target_compile_definitions(speccosmo_runtime PUBLIC ${HDF5_C_DEFINITIONS} PRIVATE SPECCOSMO_VERSION="${PROJECT_VERSION}")

# NVIDIA GPU support (cuFFT spectral derivatives) ---------------------------------
# auto: build it when a CUDA compiler is found; the program uses the GPU only if one is present.
set(SPECCOSMO_CUDA "auto" CACHE STRING "Build NVIDIA GPU support: auto, on or off")
set(_want_cuda OFF)
if(SPECCOSMO_CUDA STREQUAL "on" OR SPECCOSMO_CUDA STREQUAL "ON")
  set(_want_cuda ON)
elseif(SPECCOSMO_CUDA STREQUAL "auto" AND NOT APPLE)
  include(CheckLanguage)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    set(_want_cuda ON)
  endif()
endif()
if(_want_cuda)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    # every major architecture the CUDA toolkit supports (sm_80 code also runs on A10/L4/RTX
    # 30xx/40xx), plus PTX for newer GPUs; set -DCMAKE_CUDA_ARCHITECTURES=80 etc. for just one
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.23)
      set(CMAKE_CUDA_ARCHITECTURES all-major)
    else()
      set(CMAKE_CUDA_ARCHITECTURES "80-real;90")
    endif()
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  target_sources(speccosmo_runtime PRIVATE runtime/src/specderiv_cuda.cu)
  # the target exists before CUDA is enabled, so it did not pick up the default
  set_property(TARGET speccosmo_runtime PROPERTY CUDA_ARCHITECTURES ${CMAKE_CUDA_ARCHITECTURES})
  # no fused multiply-adds, as for the thorns: GPU RK updates round like the CPU's
  target_compile_options(speccosmo_runtime PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>)
  set_source_files_properties(runtime/src/specderiv.c runtime/src/gpu.c runtime/src/flesh.c runtime/src/grid.c
                              PROPERTIES COMPILE_DEFINITIONS SPECCOSMO_CUDA)
  target_link_libraries(speccosmo_runtime PUBLIC CUDA::cufft CUDA::cudart)
  message(STATUS "GPU support: CUDA ${CUDAToolkit_VERSION}, architectures ${CMAKE_CUDA_ARCHITECTURES}")
else()
  message(STATUS "GPU support: off")
endif()

# Bindings of the infrastructure pseudo-thorns (parameters/groups of driver, IO, ...)
foreach(d ${INFRA_DIRS})
  get_filename_component(it ${d} NAME)
  set(f ${GEN}/${it}/cctki_bindings_${it}.c)
  target_sources(speccosmo_runtime PRIVATE ${f})
  set_source_files_properties(${f} PROPERTIES INCLUDE_DIRECTORIES ${GEN}/${it}/include)
endforeach()

# Thorns -------------------------------------------------------------------------
set(THORN_LIBS)
foreach(t ${SPECCOSMO_THORNS})
  file(STRINGS ${GEN}/${t}/sources.txt srcs)
  set(files)
  foreach(s ${srcs})
    if(s)
      list(APPEND files ${SPECCOSMO_THORN_DIR}/${t}/src/${s})
    endif()
  endforeach()
  list(APPEND files ${GEN}/${t}/cctki_bindings_${t}.c)
  if(_want_cuda AND t STREQUAL "SpecGRMHD")
    # The files whose loops (SC_LOOP3, see SpecGRMHD/src/sc_parfor.h) can run on the GPU are
    # compiled together as one CUDA file, so the helper functions they share are in the same
    # unit. Each file's own macros are undefined after it, as they would be in separate files.
    set(_gpu_cu ${CMAKE_BINARY_DIR}/gpu/SpecGRMHD_gpu.cu)
    set(_txt "/* Generated by CMakeLists.txt: SpecGRMHD files compiled for the GPU. */\n")
    string(APPEND _txt "#define OMPI_SKIP_MPICXX 1\n#define MPICH_SKIP_MPICXX 1\n")
    string(APPEND _txt "#include <assert.h>\n#include <math.h>\n#include <stdio.h>\n#include <stdlib.h>\n#include <string.h>\n#include <mpi.h>\n")
    string(APPEND _txt "#include \"cctk.h\"\n#include \"speccosmo_gpu.h\"\nextern \"C\" {\n")
    foreach(g Evolution-BSSN.c Evolution-MHD.c Evolution-Dark.c BSSN-2-ADM.c matrix.c)
      set(_f ${SPECCOSMO_THORN_DIR}/${t}/src/${g})
      list(REMOVE_ITEM files ${_f})
      string(APPEND _txt "#include \"${_f}\"\n")
      file(STRINGS ${_f} _defs REGEX "^[ \t]*#[ \t]*define[ \t]+[A-Za-z_]")
      foreach(_d ${_defs})
        string(REGEX REPLACE "^[ \t]*#[ \t]*define[ \t]+([A-Za-z_0-9]+).*" "\\1" _n "${_d}")
        string(APPEND _txt "#undef ${_n}\n")
      endforeach()
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_f})
    endforeach()
    string(APPEND _txt "}\n")
    file(GENERATE OUTPUT ${_gpu_cu} CONTENT "${_txt}")
    list(APPEND files ${_gpu_cu})
  endif()
  add_library(thorn_${t} OBJECT ${files})
  if(t STREQUAL "SpecGRMHD" AND CMAKE_C_COMPILER_ID STREQUAL "GNU")
    # GCC's -O2/-O3 passes take over 20 minutes and more than 2.5 GB of memory on this file (one
    # very large function), enough to get a build killed on a cluster login node. -O1 compiles it
    # in a second. Clang has no such problem.
    set_source_files_properties(${SPECCOSMO_THORN_DIR}/SpecGRMHD/src/SpecDeriv_Tensor2_4D.c
                                PROPERTIES COMPILE_OPTIONS "-O1")
  endif()
  target_include_directories(thorn_${t} PRIVATE
    ${GEN}/${t}/include ${SPECCOSMO_THORN_DIR}/${t}/src ${CMAKE_SOURCE_DIR}/runtime/include
    ${GEN}/common ${FFTW_INCLUDE_DIR} ${HDF5_C_INCLUDE_DIRS})
  set_target_properties(thorn_${t} PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/fmod/${t})
  target_compile_options(thorn_${t} PRIVATE
    $<$<COMPILE_LANGUAGE:Fortran>:${FORTRAN_FLAGS} -DFCODE>
    $<$<COMPILE_LANGUAGE:C>:${C_WARN_FLAGS}>
    $<$<COMPILE_LANGUAGE:CXX>:${C_WARN_FLAGS}>
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda --expt-relaxed-constexpr --fmad=false --diag-suppress=177,550,1650,20012>)
  if(_want_cuda)
    set_property(TARGET thorn_${t} PROPERTY CUDA_ARCHITECTURES ${CMAKE_CUDA_ARCHITECTURES})
    set_property(TARGET thorn_${t} PROPERTY CUDA_STANDARD 17)
  endif()
  target_compile_definitions(thorn_${t} PRIVATE THORN_IS_${t} CCODE SPECCOSMO_STANDALONE)
  add_dependencies(thorn_${t} speccosmo_runtime)
  target_include_directories(thorn_${t} PRIVATE ${CMAKE_BINARY_DIR}/fmod/runtime)
  target_link_libraries(thorn_${t} PRIVATE MPI::MPI_C MPI::MPI_CXX MPI::MPI_Fortran)
  list(APPEND THORN_LIBS $<TARGET_OBJECTS:thorn_${t}>)
endforeach()

add_executable(speccosmo runtime/src/main.c ${THORN_LIBS})
target_include_directories(speccosmo PRIVATE ${CMAKE_SOURCE_DIR}/runtime/include/runtime_thorn)
target_compile_definitions(speccosmo PRIVATE SPECCOSMO_VERSION="${PROJECT_VERSION}" SPECCOSMO_MPIEXEC="${MPIEXEC_EXECUTABLE}")
# tell the GUI which MPI launcher belongs to this build
file(WRITE ${CMAKE_BINARY_DIR}/speccosmo_config.json
  "{\n  \"mpiexec\": \"${MPIEXEC_EXECUTABLE}\",\n  \"version\": \"${PROJECT_VERSION}\"\n}\n")
install(FILES ${CMAKE_BINARY_DIR}/speccosmo_config.json DESTINATION share/speccosmo)
target_link_libraries(speccosmo PRIVATE speccosmo_runtime MPI::MPI_C MPI::MPI_CXX MPI::MPI_Fortran)
set_target_properties(speccosmo PROPERTIES LINKER_LANGUAGE Fortran)

install(TARGETS speccosmo RUNTIME DESTINATION bin)
install(DIRECTORY gui/ DESTINATION share/speccosmo/gui)
install(DIRECTORY examples/ DESTINATION share/speccosmo/examples)
install(FILES ${GEN}/params_schema.json DESTINATION share/speccosmo)
