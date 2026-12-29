cmake_minimum_required(VERSION 3.15)
project(PhaseFieldFerro 
    VERSION 1.6.0 
    LANGUAGES CXX
)

# Supprime le Warning CMP0144 pour MIMALLOC_ROOT
if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)

add_compile_definitions(_USE_MATH_DEFINES)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Type de build par defaut : Release" FORCE)
endif()

# ==============================================================================
# GESTION CENTRALISEE DES DEPENDANCES
# ==============================================================================
if(DEFINED ENV{DEPS_ROOT})
    set(DEPS_ROOT_DEFAULT "$ENV{DEPS_ROOT}")
elseif(EXISTS "$ENV{HOME}/dependances_pour_serveur")
    set(DEPS_ROOT_DEFAULT "$ENV{HOME}/dependances_pour_serveur")
else()
    set(DEPS_ROOT_DEFAULT "")
endif()

set(DEPS_ROOT "${DEPS_ROOT_DEFAULT}" 
    CACHE PATH "Racine absolue du dossier des dependances (optionnel si installees dans le systeme)")

if(NOT TRACY_DIR)
    if(DEFINED ENV{TRACY_DIR} AND EXISTS "$ENV{TRACY_DIR}")
        set(TRACY_DIR "$ENV{TRACY_DIR}")
    elseif(DEPS_ROOT AND EXISTS "${DEPS_ROOT}/src/tracy-0.13.1-src")
        set(TRACY_DIR "${DEPS_ROOT}/src/tracy-0.13.1-src")
    elseif(EXISTS "C:/Users/amorvan/Documents/Logiciel/Tracy/tracy")
        set(TRACY_DIR "C:/Users/amorvan/Documents/Logiciel/Tracy/tracy")
    endif()
endif()

if(DEPS_ROOT)
    set(GMSH_ROOT "${DEPS_ROOT}/install/gmsh-sdk")
    set(SUITESPARSE_ROOT "${DEPS_ROOT}/install/suitesparse-install")
    set(MIMALLOC_ROOT "${DEPS_ROOT}/install/mimalloc-install")
    set(EIGEN_ROOT "${DEPS_ROOT}/install/eigen/include")
    set(PETSC_ROOT "${DEPS_ROOT}/install/petsc")
endif()

# ==============================================================================
# OPTIONS DE COMPILATION
# ==============================================================================
option(ENABLE_PROFILING "Activer le profilage avec Tracy" OFF)
option(USE_PARDISO "Utiliser Intel MKL PARDISO pour les solveurs symetriques" OFF)
option(USE_PETSC "Utiliser PETSc/Hypre (BoomerAMG) pour les solveurs symetriques" OFF)

# ==============================================================================
# RECHERCHE DES LIBRAIRIES EXTERNES
# ==============================================================================
find_package(OpenMP REQUIRED)

# 1. Eigen3
find_package(Eigen3 3.3 QUIET CONFIG HINTS "${EIGEN_ROOT}" "$ENV{EIGEN_ROOT}")
if(NOT TARGET Eigen3::Eigen)
    find_path(EIGEN3_INCLUDE_DIR NAMES Eigen/Core
        HINTS
            "${EIGEN_ROOT}"
            "${DEPS_ROOT}/install/eigen/include"
            "$ENV{EIGEN_ROOT}"
            "$ENV{EIGEN3_ROOT}"
        PATH_SUFFIXES
            eigen3
            include/eigen3
    )
    if(NOT EIGEN3_INCLUDE_DIR)
        message(FATAL_ERROR "Eigen introuvable. Veuillez verifier votre installation ou specifier EIGEN_ROOT.")
    endif()
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}"
    )
endif()

# 2. Gmsh
find_path(GMSH_INCLUDE_DIR NAMES gmsh.h 
    HINTS "${GMSH_ROOT}/include" "$ENV{GMSH_ROOT}/include" 
    REQUIRED)
find_library(GMSH_LIBRARY NAMES gmsh libgmsh gmsh-sdk 
    HINTS "${GMSH_ROOT}/lib" "$ENV{GMSH_ROOT}/lib" 
    REQUIRED)

# 3. SuiteSparse (CHOLMOD)
find_package(CHOLMOD CONFIG QUIET HINTS "${SUITESPARSE_ROOT}" "$ENV{SUITESPARSE_ROOT}")
if(CHOLMOD_FOUND AND TARGET SuiteSparse::CHOLMOD)
    if(NOT TARGET PkgConfig::CHOLMOD)
        add_library(PkgConfig::CHOLMOD INTERFACE IMPORTED)
        set_target_properties(PkgConfig::CHOLMOD PROPERTIES
            INTERFACE_LINK_LIBRARIES SuiteSparse::CHOLMOD
        )
    endif()
    get_target_property(CHOLMOD_INCLUDE_DIR SuiteSparse::CHOLMOD INTERFACE_INCLUDE_DIRECTORIES)
    if(NOT CHOLMOD_INCLUDE_DIR)
        find_path(CHOLMOD_INCLUDE_DIR NAMES cholmod.h 
            HINTS "${SUITESPARSE_ROOT}/include" "${SUITESPARSE_ROOT}/include/suitesparse" "$ENV{SUITESPARSE_ROOT}/include"
            PATH_SUFFIXES suitesparse
        )
    endif()
else()
    find_path(CHOLMOD_INCLUDE_DIR NAMES cholmod.h 
        HINTS "${SUITESPARSE_ROOT}/include" "${SUITESPARSE_ROOT}/include/suitesparse" "$ENV{SUITESPARSE_ROOT}/include"
        PATH_SUFFIXES suitesparse
        REQUIRED)

    find_library(CHOLMOD_LIBRARY NAMES cholmod libcholmod HINTS "${SUITESPARSE_ROOT}/lib" "$ENV{SUITESPARSE_ROOT}/lib" REQUIRED)
    find_library(AMD_LIBRARY NAMES amd libamd HINTS "${SUITESPARSE_ROOT}/lib" "$ENV{SUITESPARSE_ROOT}/lib" REQUIRED)
    find_library(COLAMD_LIBRARY NAMES colamd libcolamd HINTS "${SUITESPARSE_ROOT}/lib" "$ENV{SUITESPARSE_ROOT}/lib" REQUIRED)
    find_library(SUITESPARSECONFIG_LIBRARY NAMES suitesparseconfig libsuitesparseconfig HINTS "${SUITESPARSE_ROOT}/lib" "$ENV{SUITESPARSE_ROOT}/lib" REQUIRED)

    # Creation d'une cible virtuelle propre pour CHOLMOD
    if(NOT TARGET PkgConfig::CHOLMOD)
        add_library(PkgConfig::CHOLMOD INTERFACE IMPORTED)
        set_target_properties(PkgConfig::CHOLMOD PROPERTIES
            INTERFACE_INCLUDE_DIRECTORIES "${CHOLMOD_INCLUDE_DIR}"
            INTERFACE_LINK_LIBRARIES "${CHOLMOD_LIBRARY};${AMD_LIBRARY};${COLAMD_LIBRARY};${SUITESPARSECONFIG_LIBRARY}"
        )
    endif()
endif()

# 4. mimalloc
find_package(mimalloc CONFIG QUIET HINTS 
    "${MIMALLOC_ROOT}/lib/cmake/mimalloc-2.4" 
    "${MIMALLOC_ROOT}/lib/cmake/mimalloc-2.2"
    "${MIMALLOC_ROOT}/lib/cmake/mimalloc-2.1"
    "${MIMALLOC_ROOT}/lib/cmake/mimalloc-2.0"
    "${MIMALLOC_ROOT}/lib/cmake/mimalloc"
    "${MIMALLOC_ROOT}"
)
if(NOT mimalloc_FOUND)
    find_library(MIMALLOC_LIBRARY NAMES mimalloc libmimalloc HINTS "${MIMALLOC_ROOT}/lib")
    if(MIMALLOC_LIBRARY)
        add_library(mimalloc UNKNOWN IMPORTED)
        set_target_properties(mimalloc PROPERTIES IMPORTED_LOCATION "${MIMALLOC_LIBRARY}")
    else()
        find_package(mimalloc REQUIRED)
    endif()
endif()

# ==============================================================================
# SOURCES DU CORE (Sans main.cpp, qui ira dans l'exécutable)
# ==============================================================================
set(CORE_SOURCES
    core/Core/src/SimulationManager.cpp
    core/Core/src/SimulationApp.cpp
    core/Core/src/TimeManager.cpp

    core/IO/src/IOManager.cpp
    core/IO/src/Datafile.cpp
    core/IO/src/ConfigTypes.cpp
    core/IO/src/ResultsExporter.cpp
    core/IO/src/internal/Diagnostics.cpp

    core/Mesh/src/Mesh.cpp
    core/Mesh/src/MeshGenerators.cpp

    core/Physics/src/Core/BoundaryManager.cpp
    core/Physics/src/Core/PhysicsManager.cpp
    core/Physics/src/Core/SystemMetrics.cpp
)

set(TEST_SOURCES
    # --- Integration & Safety ---
    core/Tests/src/test_integration_safety.cpp
    core/Tests/src/test_validation_level3_domain_wall.cpp
    
    # --- Core & Utils ---
    core/Core/tests/test_simulation_manager.cpp
    core/Core/tests/test_time_manager.cpp
    core/Utils/tests/test_rotation2d.cpp
    
    # --- IO ---
    core/IO/tests/test_datafile.cpp
    
    # --- Mesh ---
    core/Mesh/tests/test_mesh.cpp
    core/Mesh/tests/test_gmsh_reader.cpp
    core/Mesh/tests/test_fem.cpp
    core/Mesh/tests/test_bc.cpp
    
    # --- Materials & Microstructure ---
    core/Materials/tests/test_voronoi.cpp
    core/Materials/tests/test_oriented_material.cpp
    core/Materials/tests/test_material_formulas.cpp
    core/Materials/tests/test_material_factory.cpp
    core/Materials/tests/test_materials_manager.cpp
    core/Materials/tests/test_paper_physics.cpp
    core/Materials/tests/test_validation_level0_derivatives.cpp
    core/Materials/tests/test_validation_level1_local_dynamics.cpp
    core/Materials/tests/test_validation_level2_fracture_coupling.cpp
    
    # --- Physics & Equations ---
    core/Physics/tests/test_system_assembler.cpp
    core/Physics/tests/test_polarization_equation.cpp
    core/Physics/tests/test_mechanics_equation.cpp
    core/Physics/tests/test_electrostatics_equation.cpp
    core/Physics/tests/test_fracture_equation.cpp
    core/Physics/tests/test_anderson_accelerator.cpp
)

# ==============================================================================
# CONFIGURATION DE LA LIBRAIRIE CORE
# ==============================================================================
if(ENABLE_PROFILING)
    list(APPEND CORE_SOURCES "${TRACY_DIR}/public/TracyClient.cpp")
    set_source_files_properties("${TRACY_DIR}/public/TracyClient.cpp" PROPERTIES COMPILE_OPTIONS "-w")
endif()

if(USE_PETSC)
    list(APPEND CORE_SOURCES core/Utils/src/PetscKspWrapper.cpp)
endif()

add_library(CoreLib STATIC ${CORE_SOURCES})
set_target_properties(CoreLib PROPERTIES LINKER_LANGUAGE CXX)

target_include_directories(CoreLib PUBLIC 
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/core
    ${GMSH_INCLUDE_DIR}
)

if(CHOLMOD_INCLUDE_DIR)
    target_include_directories(CoreLib PUBLIC ${CHOLMOD_INCLUDE_DIR})
endif()

if(ENABLE_PROFILING AND TRACY_DIR)
    target_include_directories(CoreLib SYSTEM PUBLIC
        "${TRACY_DIR}/public"
    )
endif()

if(SUITESPARSE_ROOT AND EXISTS "${SUITESPARSE_ROOT}/lib")
    target_link_directories(CoreLib PUBLIC "${SUITESPARSE_ROOT}/lib")
endif()

target_compile_definitions(CoreLib PUBLIC 
    EIGEN_USE_CHOLMOD 
    EIGEN_NO_DEBUG
)

if(USE_PARDISO)
    if(DEFINED ENV{MKLROOT} AND EXISTS "$ENV{MKLROOT}/include/mkl.h")
        set(MKL_INCLUDE_DIR "$ENV{MKLROOT}/include")
        set(MKL_LIB_DIR "$ENV{MKLROOT}/lib/intel64")
        message(STATUS "PARDISO active via MKLROOT = $ENV{MKLROOT}")
        target_compile_definitions(CoreLib PUBLIC USE_PARDISO)
        target_include_directories(CoreLib PUBLIC "${MKL_INCLUDE_DIR}")
        target_link_directories(CoreLib PUBLIC "${MKL_LIB_DIR}")
        target_link_libraries(CoreLib PUBLIC
            mkl_intel_lp64
            mkl_gnu_thread
            mkl_core
            gomp
            pthread
            m
            dl
        )
    else()
        find_path(MKL_INCLUDE_DIR NAMES mkl.h PATH_SUFFIXES mkl REQUIRED)
        find_library(MKL_INTEL_LP64 NAMES mkl_intel_lp64 REQUIRED)
        find_library(MKL_GNU_THREAD NAMES mkl_gnu_thread REQUIRED)
        find_library(MKL_CORE NAMES mkl_core REQUIRED)
        message(STATUS "PARDISO active via system MKL (${MKL_INCLUDE_DIR})")
        target_compile_definitions(CoreLib PUBLIC USE_PARDISO)
        target_include_directories(CoreLib PUBLIC "${MKL_INCLUDE_DIR}")
        target_link_libraries(CoreLib PUBLIC
            ${MKL_INTEL_LP64}
            ${MKL_GNU_THREAD}
            ${MKL_CORE}
            gomp
            pthread
            m
            dl
        )
    endif()
endif()

if(USE_PETSC)
    if(NOT EXISTS "${PETSC_ROOT}/include/petscksp.h")
        message(FATAL_ERROR "USE_PETSC=ON mais PETSc introuvable dans ${PETSC_ROOT}. Lancer scripts/build_petsc.sh d'abord.")
    endif()
    message(STATUS "PETSc/Hypre active - PETSC_ROOT = ${PETSC_ROOT}")

    find_library(PETSC_LIBRARY NAMES petsc HINTS "${PETSC_ROOT}/lib" REQUIRED)

    # ---> La détection officielle de CMake pour MPI <---
    find_package(MPI REQUIRED)

    target_compile_definitions(CoreLib PUBLIC USE_PETSC)
    target_include_directories(CoreLib PUBLIC "${PETSC_ROOT}/include")
    target_link_directories(CoreLib PUBLIC "${PETSC_ROOT}/lib")
    
    # On lie PETSc ET la librairie MPI C++
    target_link_libraries(CoreLib PUBLIC 
        ${PETSC_LIBRARY} 
        MPI::MPI_CXX
    )
endif()

if(ENABLE_PROFILING)
    target_compile_definitions(CoreLib PUBLIC TRACY_ENABLE)
    if(WIN32)
        target_link_libraries(CoreLib PUBLIC ws2_32 dbghelp)
    endif()
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(CoreLib PUBLIC OpenMP::OpenMP_CXX)
endif()

target_link_libraries(CoreLib PUBLIC 
    mimalloc
    ${GMSH_LIBRARY}
    PkgConfig::CHOLMOD
    Eigen3::Eigen
) 

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(CoreLib PUBLIC -Wall -Wextra -Wpedantic)
    target_compile_options(CoreLib PUBLIC
        $<$<CONFIG:Debug>:-O0 -g -fno-omit-frame-pointer>
        $<$<CONFIG:Release>:-O3 -march=native -ffast-math>
        $<$<CONFIG:RelWithDebInfo>:-O3 -march=native -ffast-math -g>
    )
endif()

include(CheckIPOSupported)
check_ipo_supported(RESULT ipo_supported)
set(ipo_enabled_configs "Release" "RelWithDebInfo")
if(ipo_supported AND CMAKE_BUILD_TYPE IN_LIST ipo_enabled_configs)
    set_target_properties(CoreLib PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)
endif()

# ==============================================================================
# CREATION DES EXECUTABLES (PRODUCTION ET TESTS)
# ==============================================================================
# 1. Exécutable de production (simulation pure, sans code de test)
add_executable(PhaseFieldFerro core/Core/src/main.cpp)
target_link_libraries(PhaseFieldFerro PRIVATE CoreLib)

if(NOT WIN32)
    set_target_properties(PhaseFieldFerro PROPERTIES
        BUILD_RPATH "${GMSH_ROOT}/lib;${SUITESPARSE_ROOT}/lib;${MIMALLOC_ROOT}/lib;${PETSC_ROOT}/lib"
        INSTALL_RPATH "${GMSH_ROOT}/lib;${SUITESPARSE_ROOT}/lib;${MIMALLOC_ROOT}/lib;${PETSC_ROOT}/lib"
    )
endif()

if(ipo_supported AND CMAKE_BUILD_TYPE IN_LIST ipo_enabled_configs)
    set_target_properties(PhaseFieldFerro PROPERTIES INTERPROCEDURAL_OPTIMIZATION TRUE)
endif()

# 2. Exécutable de tests dédié & intégration CTest
enable_testing()
add_executable(RunTests core/Tests/src/main_test.cpp ${TEST_SOURCES})
target_link_libraries(RunTests PRIVATE CoreLib)

if(NOT WIN32)
    set_target_properties(RunTests PROPERTIES
        BUILD_RPATH "${GMSH_ROOT}/lib;${SUITESPARSE_ROOT}/lib;${MIMALLOC_ROOT}/lib;${PETSC_ROOT}/lib"
        INSTALL_RPATH "${GMSH_ROOT}/lib;${SUITESPARSE_ROOT}/lib;${MIMALLOC_ROOT}/lib;${PETSC_ROOT}/lib"
    )
endif()

# Suite complète
add_test(NAME AllUnitTests COMMAND RunTests)

# Suites modulaires granulaires (filtrage par mot-clé)
add_test(NAME Test_Mesh COMMAND RunTests --filter Mesh)
add_test(NAME Test_ShapeFunctions COMMAND RunTests --filter ShapeFunctions)
add_test(NAME Test_Quadrature COMMAND RunTests --filter Quadrature)
add_test(NAME Test_GmshReader COMMAND RunTests --filter GmshReader)
add_test(NAME Test_Materials COMMAND RunTests --filter Material)
add_test(NAME Test_Polycrystal COMMAND RunTests --filter Polycrystal)
add_test(NAME Test_Voronoi COMMAND RunTests --filter Voronoi)
add_test(NAME Test_Physics_Equations COMMAND RunTests --filter Equation)
add_test(NAME Test_SystemAssembler COMMAND RunTests --filter SystemAssembler)
add_test(NAME Test_BoundaryManager COMMAND RunTests --filter BoundaryManager)
add_test(NAME Test_Validation_Level0 COMMAND RunTests --filter "Validation Niv0")
add_test(NAME Test_Validation_Level1 COMMAND RunTests --filter "Validation Niv1")
add_test(NAME Test_Validation_Level2 COMMAND RunTests --filter "Validation Niv2")
add_test(NAME Test_Validation_Level3 COMMAND RunTests --filter "Validation Niv3")
add_test(NAME Test_TimeManager COMMAND RunTests --filter TimeManager)
add_test(NAME Test_Solvers_V16 COMMAND RunTests --filter "v1.6")

# ==============================================================================
# INSTALLATION & PACKAGING
# ==============================================================================
include(GNUInstallDirs)
install(TARGETS PhaseFieldFerro
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(DIRECTORY input/ DESTINATION ${CMAKE_INSTALL_DATADIR}/PhaseFieldFerro/input OPTIONAL)

add_custom_target(clean-output
    COMMAND ${CMAKE_COMMAND} -E remove_directory "${CMAKE_SOURCE_DIR}/output"
    COMMAND ${CMAKE_COMMAND} -E remove_directory "${CMAKE_BINARY_DIR}/output"
    COMMENT "Nettoyage des dossiers de resultats termine !"
)
add_custom_target(clean-export
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target clean-output
    COMMENT "Alias de clean-output"
)
