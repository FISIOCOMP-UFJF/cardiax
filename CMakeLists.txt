# CARDIAX
# author: Bernardo Martins Rocha
# mail: bernardomartinsrocha@gmail.com

cmake_minimum_required(VERSION 3.12)
project(Cardiax C CXX)

if(POLICY CMP0144)
  cmake_policy(SET CMP0144 OLD)
endif()

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 OLD)
endif()

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the build type: Debug, Release, RelWithDebInfo, MinSizeRel")
  message(STATUS "No build type specified, defaulting to 'Release'.")
  message(STATUS "Use -DCMAKE_BUILD_TYPE=Debug for debugging.")
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# --- Custom Installation Paths ---
set(PETSC_DIR "" CACHE PATH "Manual path to PETSc installation")
set(AMGX_DIR "" CACHE PATH "Manual path to AMGX installation")
set(ARMADILLO_DIR "" CACHE PATH "Manual path to Armadillo installation")
set(CUDA_DIR "" CACHE PATH "Manual path to CUDA Toolkit")
set(MATH_LIBS_DIR "" CACHE PATH "Manual path to BLAS/LAPACK")

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake/Modules)


# --- Create Interface library ---
add_library(ext_libs INTERFACE)

find_package(OpenMP REQUIRED)

# --- PETSC (via pkg-config) ---
find_package(PkgConfig REQUIRED)

if(PETSC_DIR)
  # Se o usuário passou um diretório manual, injeta ele no pkg-config
  set(ENV{PKG_CONFIG_PATH} "${PETSC_DIR}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
  message(STATUS "Using custom PETSC_DIR: ${PETSC_DIR}")
elseif(DEFINED ENV{CONDA_PREFIX})
  # Fallback para o Conda se existir
  set(ENV{PKG_CONFIG_PATH} "$ENV{CONDA_PREFIX}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()

pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)

message(STATUS "PETSc found via pkg-config:")
message(STATUS "  Version  : ${PETSC_VERSION}")
message(STATUS "  Includes : ${PETSC_INCLUDE_DIRS}")
message(STATUS "  Libraries: ${PETSC_LINK_LIBRARIES}")

set(PETSC_INCLUDES    ${PETSC_INCLUDE_DIRS})
set(PETSC_LIBRARIES   ${PETSC_LINK_LIBRARIES})
set(PETSC_DEFINITIONS ${PETSC_CFLAGS_OTHER})

# --- MPI ---
find_package(MPI REQUIRED)

# --- HDF5 ---
find_package(HDF5 REQUIRED)

# --- thirdparty/highfive ---
add_subdirectory(src/thirdparty/highfive)
add_subdirectory(src/thirdparty/kdtree)

if(TARGET HighFive::HighFive)
  message(STATUS "HighFive found (vendored):")
  if(DEFINED HighFive_VERSION)
    message(STATUS "  Version  : ${HighFive_VERSION}")
  endif()
  message(STATUS "  Source   : ${PROJECT_SOURCE_DIR}/src/thirdparty/highfive")
  message(STATUS "  Target   : HighFive::HighFive")
else()
  message(FATAL_ERROR "HighFive target not found. Did you run "
                      "'git submodule update --init --recursive'?")
endif()

# --- BLAS/LAPACK (conda Netlib — must match Armadillo's build) ---
find_library(BLAS_LIBRARY
  NAMES blas
  HINTS ${MATH_LIBS_DIR} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES lib lib64
  NO_CMAKE_SYSTEM_PATH)

find_library(LAPACK_LIBRARY
  NAMES lapack
  HINTS ${MATH_LIBS_DIR} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES lib lib64
  NO_CMAKE_SYSTEM_PATH)

if(BLAS_LIBRARY AND LAPACK_LIBRARY)
  message(STATUS "BLAS   (conda): ${BLAS_LIBRARY}")
  message(STATUS "LAPACK (conda): ${LAPACK_LIBRARY}")
  set(BLAS_LIBRARIES   ${BLAS_LIBRARY})
  set(LAPACK_LIBRARIES ${LAPACK_LIBRARY})
else()
  message(FATAL_ERROR "conda BLAS/LAPACK not found. Run: conda install -c conda-forge blas lapack")
endif()

# --- ScaLAPACK (optional) ---
find_package(ScaLAPACK QUIET)
if(NOT ScaLAPACK_FOUND)
  set(ScaLAPACK_LIBRARIES "")
  message(STATUS "ScaLAPACK not found — linking without it.")
endif()

# --- Armadillo ---
find_library(ARMADILLO_LIBRARY
  NAMES armadillo
  HINTS ${ARMADILLO_DIR} $ENV{ARMADILLO_ROOT} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES lib lib64)
find_path(ARMADILLO_INCLUDE_DIR armadillo
  HINTS ${ARMADILLO_DIR} $ENV{ARMADILLO_ROOT} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES include)
if(NOT ARMADILLO_LIBRARY)
  message(FATAL_ERROR "Armadillo not found. Set ARMADILLO_ROOT or run: conda install -c conda-forge armadillo")
else()
  message(STATUS "Armadillo: ${ARMADILLO_LIBRARY}")
endif()

# --- AmgX ---
find_library(AMGX_LIBRARY
  NAMES amgx
  HINTS ${AMGX_DIR} $ENV{AMGX_ROOT} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES lib lib64)
find_path(AMGX_INCLUDE_DIR amgx_c.h
  HINTS ${AMGX_DIR} $ENV{AMGX_ROOT} $ENV{CONDA_PREFIX}
  PATH_SUFFIXES include)

# --- CUDA ---
find_library(CUDART_LIB   cudart     HINTS ${CUDA_DIR} $ENV{CUDAToolkit_ROOT} PATH_SUFFIXES lib lib64)
find_library(CUSPARSE_LIB cusparse   HINTS ${CUDA_DIR} $ENV{CUDAToolkit_ROOT} PATH_SUFFIXES lib lib64)
find_library(CUSOLVER_LIB cusolver   HINTS ${CUDA_DIR} $ENV{CUDAToolkit_ROOT} PATH_SUFFIXES lib lib64)
find_library(NVTX_LIB     nvToolsExt HINTS ${CUDA_DIR} $ENV{CUDAToolkit_ROOT} PATH_SUFFIXES lib lib64)
find_library(CUBLAS_LIB   cublas     HINTS ${CUDA_DIR} $ENV{CUDAToolkit_ROOT} PATH_SUFFIXES lib lib64)
set(CUDA_LIBRARIES ${CUDART_LIB} ${CUSPARSE_LIB} ${CUSOLVER_LIB} ${NVTX_LIB} ${CUBLAS_LIB})

option(FORCE_PETSC_SOLVER "Force PETSc solver even if AMGX is found" OFF)

# All cuda libraries found?
if(CUDART_LIB AND CUSPARSE_LIB AND CUSOLVER_LIB AND NVTX_LIB AND CUBLAS_LIB)
    set(CUDA_FOUND_MANUAL TRUE)
else()
    set(CUDA_FOUND_MANUAL FALSE)
endif()

# --- Defining Solver ---
# O solver PETSc (KSP) e sempre compilado. AMGX_SOLVER apenas indica que o AMGX
# tambem esta disponivel; a escolha entre os dois e feita em runtime
# (-linsolver auto|petsc|amgx, ver src/linalg/petsc_linear_solver.cpp).
if(FORCE_PETSC_SOLVER)
    # Se a flag foi ativada, ignora o AMGx completamente
    message(STATUS "FORCE_PETSC_SOLVER is ON. Building without AMGx (PETSc only).")
elseif(AMGX_LIBRARY AND AMGX_INCLUDE_DIR)
    # AMGx foi found. What about CUDA?
    message(STATUS "AMGx found: ")
    message(STATUS "  Includes : ${AMGX_INCLUDE_DIR}")
    message(STATUS "  Libraries: ${AMGX_LIBRARY} ")

    if(CUDA_FOUND_MANUAL)
        message(STATUS "AmgX and CUDA found. Enabling AMGX_SOLVER (PETSc remains available at runtime).")
        
        # Define AMGX_SOLVER 
        add_compile_definitions(AMGX_SOLVER)

        target_include_directories(ext_libs INTERFACE 
            ${AMGX_INCLUDE_DIR}
        )
        target_link_libraries(ext_libs INTERFACE 
            ${AMGX_LIBRARY} 
            ${CUDA_LIBRARIES}
        )
        
    else()
        message(WARNING "AMGx was found, but CUDA libraries are missing! AMGx requires CUDA to work properly. Building PETSc only.")
    endif()
else()
    # AMGx not founded. Fallback to PETSC_SOLVER.
    message(STATUS "AmgX not found. Building PETSc only.")
endif()


# --- Build Interface library --- 
target_include_directories(ext_libs INTERFACE
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/src/thirdparty          # <-- add this
    ${MPI_C_INCLUDE_DIRS}
    ${PETSC_INCLUDES}
    ${HDF5_INCLUDE_DIRS}
    ${ARMADILLO_INCLUDE_DIR}
    $ENV{ARMADILLO_ROOT}/include
    # ${EIGEN3_INCLUDE_DIR}
)


target_link_directories(ext_libs INTERFACE
    ${PETSC_LIBRARY_DIRS}
)

target_link_libraries(ext_libs INTERFACE
    ${PETSC_LIBRARIES}
    ${MPI_C_LIBRARIES}
    ${HDF5_LIBRARIES}
    ${ARMADILLO_LIBRARY}
    ${BLAS_LIBRARIES}
    ${LAPACK_LIBRARIES}
    ${ScaLAPACK_LIBRARIES}
    HighFive::HighFive
    OpenMP::OpenMP_CXX
)

# PETSC_CFLAGS_OTHER mistura -D com outras flags (o PETSc com OpenMP traz -fopenmp):
# as -D viram definicoes e o resto vira opcao de compilacao.
set(PETSC_DEFS_ONLY "")
set(PETSC_OPTS_ONLY "")
foreach(f ${PETSC_DEFINITIONS})
  if(f MATCHES "^-D")
    string(REGEX REPLACE "^-D" "" f "${f}")
    list(APPEND PETSC_DEFS_ONLY "${f}")
  else()
    list(APPEND PETSC_OPTS_ONLY "${f}")
  endif()
endforeach()
target_compile_definitions(ext_libs INTERFACE ${PETSC_DEFS_ONLY})
target_compile_options(ext_libs INTERFACE ${PETSC_OPTS_ONLY})

# --- Kokkos (montagem da mecanica, src/pdes/kokkos) ---
# Usa o MESMO Kokkos que o PETSc instalou no cardiax_env (--download-kokkos), para
# nao ter dois Kokkos no mesmo processo. So a biblioteca MechKokkos (compartilhada)
# e compilada com nvcc_wrapper; o resto do Cardiax continua com o compilador normal.
option(ENABLE_KOKKOS "Build the Kokkos mechanics assembly (-mech_kokkos)" ON)
set(CARDIAX_KOKKOS OFF)
if(ENABLE_KOKKOS)
  # O KokkosConfig.cmake do PETSc so cria CUDA::cudart/CUDA::cuda_driver se ainda nao
  # existirem, e com caminhos do env de build do conda. O CUDAToolkit cria antes.
  find_package(CUDAToolkit QUIET)
  find_package(Kokkos QUIET HINTS ${PETSC_DIR} $ENV{CONDA_PREFIX})
  if(Kokkos_FOUND)
    message(STATUS "Kokkos ${Kokkos_VERSION} found: devices ${Kokkos_DEVICES}")
    set(CARDIAX_KOKKOS ON)
    if(Kokkos_ENABLE_CUDA)
      find_program(Kokkos_NVCC_WRAPPER nvcc_wrapper HINTS ${Kokkos_DIR}/../../../bin $ENV{CONDA_PREFIX}/bin)
      find_program(CARDIAX_NVCC nvcc HINTS $ENV{CONDA_PREFIX}/bin)
      if(NOT Kokkos_NVCC_WRAPPER OR NOT CARDIAX_NVCC)
        message(WARNING "Kokkos has CUDA but nvcc/nvcc_wrapper were not found "
                        "(conda install -n cardiax_env cuda-nvcc). Building without -mech_kokkos.")
        set(CARDIAX_KOKKOS OFF)
      endif()
    endif()
  else()
    message(STATUS "Kokkos not found: -mech_kokkos disabled (OpenMP assembly only).")
  endif()
endif()

# --- Subdirectories ---
option(BUILD_TESTS "Build tests" ON)
option(USE_AGOS "Use AGOS for ODE solvers" OFF)

add_subdirectory(src/util)
add_subdirectory(src/linalg)
add_subdirectory(src/mesh)
add_subdirectory(src/fem)
add_subdirectory(src/odes)
add_subdirectory(src/pdes)
add_subdirectory(src/cardiac)
add_subdirectory(src/nls)

add_subdirectory(app)

# --- Test suite (tests/README.md) ---
# Not part of `all`: ./build.sh stays as it was, ./run_tests.sh builds and runs it.
enable_testing()
add_subdirectory(tests EXCLUDE_FROM_ALL)
