# CmakeLists.txt in src/pde dir
# Adds a library called PDE from the source files

set(
  PDE_SRC 
  poisson.cpp 
  laplace.cpp 
  elasticity.cpp 
  mech_utils.cpp
  nonlinear_elasticity.cpp
  total_lagrangian.cpp
  updated_lagrangian.cpp 
  eikonal.cpp
  materials/hyperelastic_material.cpp
  materials/incompressible_material.cpp
  materials/material_data.cpp
  materials/saint_venant_kirchoff.cpp
  materials/compressible_neo_hookean.cpp
  materials/neo_hookean.cpp
  materials/guccione.cpp
  materials/exponential.cpp
  materials/holzapfel_ogden.cpp
)

# Definição da biblioteca (Isto está perfeito)
add_library(PDE ${PDE_SRC})

# [NOVO] Exporta os headers do PDE para outros módulos
target_include_directories(PDE PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# [MODIFICADO] Linka as dependências como PUBLIC
# Isso garante que qualquer alvo que linkar 'PDE' (como 'Cardiac')
# também receba as propriedades de 'FEM', 'ODE', e 'LinAlg'.
target_link_libraries(PDE PUBLIC
    Mesh      # GmshIO, WriterHDF5
    NLS       # NewtonLineSearch
    FEM
    ODE
    LinAlg
)
# Montagem da mecanica em Kokkos (UL + Guccione), ver kokkos/mech_kokkos.hpp.
# Biblioteca compartilhada com o Kokkos PRIVATE: as opcoes de link do Kokkos
# (-arch=sm_XX) nao vazam para os executaveis, que continuam linkando com g++.
if(CARDIAX_KOKKOS)
  add_library(MechKokkos SHARED kokkos/mech_kokkos.cpp)
  target_include_directories(MechKokkos PRIVATE ${PETSC_INCLUDES} ${MPI_C_INCLUDE_DIRS})
  target_link_directories(MechKokkos PRIVATE ${PETSC_LIBRARY_DIRS})
  target_link_libraries(MechKokkos PRIVATE Kokkos::kokkos ${PETSC_LIBRARIES})
  if(Kokkos_ENABLE_CUDA)
    kokkos_compilation(TARGET MechKokkos COMPILER ${Kokkos_NVCC_WRAPPER})
  endif()
  target_link_libraries(PDE PUBLIC MechKokkos)
  target_compile_definitions(PDE PUBLIC CARDIAX_KOKKOS)
endif()
