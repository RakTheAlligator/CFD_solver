cmake_minimum_required(VERSION 3.20)

project(
    CFD_solver
    VERSION 0.1.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# -----------------------------------------------------------------------------
# Eigen
# -----------------------------------------------------------------------------

find_package(Eigen3 3.4 REQUIRED NO_MODULE)

# Python is used only by the RPA CAD adapter, never for mesh generation.
find_package(Python3 COMPONENTS Interpreter REQUIRED)

# -----------------------------------------------------------------------------
# Gmsh
# -----------------------------------------------------------------------------

find_path(
    GMSH_INCLUDE_DIR
    NAMES gmsh.h
    REQUIRED
)

find_library(
    GMSH_LIBRARY
    NAMES gmsh
    REQUIRED
)

add_library(Gmsh::Gmsh UNKNOWN IMPORTED)

set_target_properties(
    Gmsh::Gmsh
    PROPERTIES
        IMPORTED_LOCATION "${GMSH_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${GMSH_INCLUDE_DIR}"
)

# -----------------------------------------------------------------------------
# Compiler warnings
# -----------------------------------------------------------------------------

function(cfd_enable_warnings target_name)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(
            ${target_name}
            PRIVATE
                -Wall
                -Wextra
                -Wpedantic
        )
    endif()
endfunction()

# -----------------------------------------------------------------------------
# CFD core library
# -----------------------------------------------------------------------------

add_library(
    cfd_core
    STATIC

    src/geometry/AxisymmetricGeometry.cpp
    src/geometry/AxisymmetricReconstructionGeometry.cpp

    src/input/OpenFOAMCaseReader.cpp

    src/io/MeshReport.cpp
    src/io/SimpleConvergenceCsvWriter.cpp
    src/io/VtkWriter.cpp

    src/linear_algebra/EigenBiCGSTABSolver.cpp
    src/linear_algebra/EigenConjugateGradientSolver.cpp
    src/linear_algebra/EigenSparseMatrixPattern.cpp
    src/linear_algebra/ScalarLinearSystem.cpp

    src/mesh/BorrowedMesh.cpp
    src/mesh/MeshBuilder.cpp
    src/mesh/MeshStatistics.cpp

    src/meshing/GmshMesher.cpp
    src/meshing/BackwardFacingStepLayout.cpp
    src/meshing/MeshSizeField.cpp
    src/meshing/RpaMeshDiagnostics.cpp
    src/meshing/RpaRegionLayout.cpp
    src/meshing/RpaMeshDiscretization.cpp
    src/meshing/RpaNozzleGeometry.cpp
    src/meshing/RawMeshValidation.cpp

    src/mesh/detail/GeometryBuilder.cpp
    src/mesh/detail/GeometryValidation.cpp
    src/mesh/detail/TopologyBuilder.cpp
    src/mesh/detail/TopologyValidation.cpp

    src/numerics/CellFieldTransfer.cpp
    src/geometry/FiniteVolumeFaceGeometry.cpp
    src/incompressible/spatial/IncompressibleMomentumAssembler.cpp
    src/incompressible/pressure_velocity/IncompressiblePressureCorrectionAssembler.cpp
    src/incompressible/pressure_velocity/IncompressiblePressureVelocityCorrection.cpp
    src/incompressible/solvers/IncompressibleSimpleSolver.cpp
    src/numerics/LeastSquaresGradient.cpp
    src/numerics/MassFluxBalance.cpp
    src/incompressible/pressure_velocity/MomentumPressureResponse.cpp
    src/incompressible/pressure_velocity/PressureCorrectionReference.cpp
    src/incompressible/pressure_velocity/RhieChowBoundaryFaceInterpolation.cpp
    src/incompressible/pressure_velocity/RhieChowInternalFaceInterpolation.cpp
    src/numerics/transport/ScalarConvectionOperator.cpp
    src/numerics/transport/ScalarDiffusionOperator.cpp
    src/numerics/transport/ScalarTransportAssembler.cpp
    src/numerics/transport/SteadyScalarTransportSolver.cpp
    src/numerics/limiters/ReconstructionLimiter.cpp
)

target_include_directories(
    cfd_core

    PUBLIC
        ${PROJECT_SOURCE_DIR}/include

    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(
    cfd_core
    PUBLIC
        Eigen3::Eigen

    PRIVATE
        Gmsh::Gmsh
)

cfd_enable_warnings(cfd_core)

target_compile_definitions(cfd_core PRIVATE
    CFD_RPA_PYTHON_EXECUTABLE="${Python3_EXECUTABLE}"
    CFD_RPA_DXF_ADAPTER="${PROJECT_SOURCE_DIR}/tools/import_rpa_dxf.py"
)

# -----------------------------------------------------------------------------
# Compressible building blocks
# -----------------------------------------------------------------------------

add_library(
    cfd_compressible
    STATIC
    src/compressible/state/ConservativeField.cpp
    src/compressible/state/CaloricallyPerfectGas.cpp
    src/compressible/transport/ConstantMolecularTransport.cpp
    src/compressible/viscous/AxisymmetricViscousAssembly.cpp
    src/compressible/viscous/AxisymmetricViscousWalls.cpp
    src/compressible/viscous/AxisymmetricPhysicalGradients.cpp
    src/compressible/viscous/AxisymmetricViscousConstitutiveLaws.cpp
    src/compressible/fluxes/EulerFlux.cpp
    src/compressible/pseudo_time/EulerLuSgs.cpp
    src/compressible/pseudo_time/EulerScalarLuSgs.cpp
    src/compressible/fluxes/EulerHllcFlux.cpp
    src/compressible/fluxes/EulerHlleFlux.cpp
    src/compressible/fluxes/EulerSlau2Flux.cpp
    src/compressible/fluxes/EulerAusmPlusUpFlux.cpp
    src/compressible/reconstruction/AxisymmetricEulerQuadrature.cpp
    src/compressible/reconstruction/AxisymmetricEulerReconstruction.cpp
    src/compressible/reconstruction/AxisymmetricEulerWallReconstruction.cpp
    src/compressible/limiters/AxisymmetricEulerLimiter.cpp
    src/compressible/positivity/AxisymmetricEulerPositivity.cpp
    src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp
    src/compressible/solvers/AxisymmetricEulerSolver.cpp
    src/compressible/solvers/NavierStokesTime.cpp
    src/compressible/solvers/AxisymmetricSteadyViscousSolver.cpp
    src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp
    src/compressible/residual_smoothing/EulerImplicitResidualSmoothing.cpp
    src/compressible/monitoring/EulerLocalSteadyMonitor.cpp
    src/compressible/boundary/EulerSlipWallFlux.cpp
    src/compressible/boundary/EulerBoundaryConditions.cpp
    src/compressible/boundary/EulerCharacteristicBoundaryFlux.cpp
    src/compressible/monitoring/EulerSteadyMonitor.cpp
    src/compressible/boundary/EulerFarfieldBoundaryFlux.cpp
    src/io/EulerSteadyCsvWriter.cpp
    src/io/EulerCheckpoint.cpp
    src/io/EulerCheckpointFormat.cpp
    src/io/EulerContinuationCheckpoint.cpp
    src/io/NavierStokesCheckpoint.cpp
)
target_link_libraries(cfd_compressible PUBLIC cfd_core)
cfd_enable_warnings(cfd_compressible)

add_library(cfd_euler_configuration STATIC
    src/configuration/EulerCase.cpp
    src/configuration/EulerCaseReport.cpp
)
target_link_libraries(cfd_euler_configuration PUBLIC cfd_compressible)
target_include_directories(cfd_euler_configuration PRIVATE ${PROJECT_SOURCE_DIR}/src)
cfd_enable_warnings(cfd_euler_configuration)

execute_process(COMMAND git rev-parse --short HEAD WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    OUTPUT_VARIABLE CFD_CASE_GIT_REVISION OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET
    RESULT_VARIABLE CFD_CASE_GIT_RESULT)
set(CFD_CASE_GIT_STATE "unknown")
if(CFD_CASE_GIT_RESULT EQUAL 0)
    execute_process(COMMAND git --no-optional-locks status --porcelain WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        OUTPUT_VARIABLE CFD_CASE_GIT_STATUS OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET
        RESULT_VARIABLE CFD_CASE_GIT_STATUS_RESULT)
    if(CFD_CASE_GIT_STATUS_RESULT EQUAL 0)
        if(CFD_CASE_GIT_STATUS STREQUAL "")
            set(CFD_CASE_GIT_STATE "clean")
        else()
            set(CFD_CASE_GIT_STATE "modified")
        endif()
    endif()
else()
    set(CFD_CASE_GIT_REVISION "unknown")
endif()
target_compile_definitions(cfd_euler_configuration PRIVATE
    CFD_CASE_VERSION="${PROJECT_VERSION}"
    CFD_CASE_REVISION="${CFD_CASE_GIT_REVISION}"
    CFD_CASE_GIT_STATE="${CFD_CASE_GIT_STATE}"
    CFD_CASE_BUILD_CONFIGURATION="$<CONFIG>"
    CFD_CASE_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
)

add_library(cfd_compressible_case_app STATIC
    src/app/CompressibleCaseApp.cpp
    src/app/CompressibleRunOutput.cpp
    src/app/NavierStokesCase.cpp
    src/app/NavierStokesSteadyCase.cpp
    src/app/SimpleRunOutput.cpp
)
target_include_directories(cfd_compressible_case_app PUBLIC ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(cfd_compressible_case_app PUBLIC cfd_euler_configuration)
cfd_enable_warnings(cfd_compressible_case_app)

add_executable(cfd_euler_case src/app/EulerCaseMain.cpp)
target_link_libraries(cfd_euler_case PRIVATE cfd_compressible_case_app)
cfd_enable_warnings(cfd_euler_case)

add_executable(cfd_compressible_case src/app/CompressibleCaseMain.cpp)
target_link_libraries(cfd_compressible_case PRIVATE cfd_compressible_case_app)
cfd_enable_warnings(cfd_compressible_case)

# -----------------------------------------------------------------------------
# Main executable
# -----------------------------------------------------------------------------

add_executable(
    CFD_solver
    src/app/SimpleMain.cpp
    src/app/BoundaryBasedInitialization.cpp
    src/app/IncompressibleCaseInitialization.cpp
    src/app/LiveConvergenceLauncher.cpp
    src/app/SimpleRunOutput.cpp
)

target_include_directories(
    CFD_solver
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(
    CFD_solver
    PRIVATE
        cfd_core
)

cfd_enable_warnings(CFD_solver)

add_executable(
    cfd_mesh_preview
    src/app/MeshPreview.cpp
)

target_link_libraries(
    cfd_mesh_preview
    PRIVATE
        cfd_core
)

cfd_enable_warnings(cfd_mesh_preview)

# -----------------------------------------------------------------------------
# Numerical verification
# -----------------------------------------------------------------------------

option(
    BUILD_VERIFICATION
    "Build numerical verification studies"
    OFF
)

include(CTest)

if(BUILD_VERIFICATION OR BUILD_TESTING)
    add_library(cfd_euler_lusgs_experiment STATIC
        verification/compressible/support/EulerLuSgs.cpp
        verification/compressible/support/EulerLuSgsSteady.cpp
    )
    target_link_libraries(cfd_euler_lusgs_experiment PUBLIC cfd_compressible)
    cfd_enable_warnings(cfd_euler_lusgs_experiment)
endif()

if(BUILD_VERIFICATION)
    function(cfd_add_verification target_name source_file)
        add_executable(
            ${target_name}
            ${source_file}
        )

        target_link_libraries(
            ${target_name}
            PRIVATE
                cfd_core
        )

        cfd_enable_warnings(${target_name})
    endfunction()

    cfd_add_verification(cfd_axisymmetric_euler_sod verification/compressible/AxisymmetricEulerSod.cpp)
    target_link_libraries(cfd_axisymmetric_euler_sod PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_discontinuities verification/compressible/AxisymmetricEulerDiscontinuities.cpp)
    target_link_libraries(cfd_axisymmetric_euler_discontinuities PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_all_mach_flux_probe verification/compressible/EulerAllMachFluxProbe.cpp)
    target_link_libraries(cfd_euler_all_mach_flux_probe PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_all_mach verification/compressible/AxisymmetricEulerAllMach.cpp)
    target_link_libraries(cfd_axisymmetric_euler_all_mach PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_low_mach_boundaries verification/compressible/EulerLowMachBoundaryStudy.cpp)
    target_link_libraries(cfd_euler_low_mach_boundaries PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_low_mach_wall_dynamics verification/compressible/EulerLowMachWallDynamics.cpp)
    target_link_libraries(cfd_euler_low_mach_wall_dynamics PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_axial_wall_reconstruction verification/compressible/EulerAxialWallReconstruction.cpp)
    target_link_libraries(cfd_euler_axial_wall_reconstruction PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_geometric_wall_reconstruction verification/compressible/EulerGeometricWallReconstruction.cpp)
    target_link_libraries(cfd_euler_geometric_wall_reconstruction PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_geometric_wall_dynamics verification/compressible/EulerGeometricWallDynamics.cpp)
    target_link_libraries(cfd_euler_geometric_wall_dynamics PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_boundary_aware verification/compressible/EulerBoundaryAwareVerification.cpp)
    target_link_libraries(cfd_euler_boundary_aware PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_boundary_aware_evolution verification/compressible/EulerBoundaryAwareEvolution.cpp)
    target_link_libraries(cfd_euler_boundary_aware_evolution PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_boundary_corner_qualification verification/compressible/EulerBoundaryCornerQualification.cpp)
    target_link_libraries(cfd_euler_boundary_corner_qualification PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_boundary_wall_impact verification/compressible/EulerBoundaryWallImpact.cpp)
    target_link_libraries(cfd_euler_boundary_wall_impact PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_venkatakrishnan verification/compressible/EulerVenkatakrishnanVerification.cpp)
    target_link_libraries(cfd_euler_venkatakrishnan PRIVATE cfd_compressible)
    cfd_add_verification(cfd_viscous_assembly_study verification/compressible/ViscousAssemblyStudy.cpp)
    target_link_libraries(cfd_viscous_assembly_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_navier_stokes_explicit_study verification/compressible/NavierStokesExplicitStudy.cpp)
    target_link_libraries(cfd_navier_stokes_explicit_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_viscous_wall_study verification/compressible/ViscousWallStudy.cpp)
    target_link_libraries(cfd_viscous_wall_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_physical_gradient_study verification/compressible/PhysicalGradientStudy.cpp)
    target_link_libraries(cfd_physical_gradient_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_thermal_reconstruction_study verification/compressible/ThermalReconstructionStudy.cpp)
    target_link_libraries(cfd_thermal_reconstruction_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_primitive_mean_study verification/compressible/PrimitiveMeanStudy.cpp)
    target_link_libraries(cfd_primitive_mean_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_viscous_spatial_study verification/compressible/ViscousSpatialStudy.cpp)
    target_link_libraries(cfd_viscous_spatial_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_variable_transport_study verification/compressible/VariableTransportStudy.cpp)
    target_link_libraries(cfd_variable_transport_study PRIVATE cfd_compressible)
    cfd_add_verification(cfd_steady_viscous_pilot verification/compressible/SteadyViscousPilot.cpp)
    target_link_libraries(cfd_steady_viscous_pilot PRIVATE cfd_euler_configuration)

    cfd_add_verification(cfd_euler_wall_integration verification/compressible/EulerWallIntegration.cpp)
    target_link_libraries(cfd_euler_wall_integration PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_wall_inventory verification/compressible/EulerWallInventory.cpp)
    target_link_libraries(cfd_euler_wall_inventory PRIVATE cfd_euler_lusgs_experiment)

    cfd_add_verification(cfd_euler_axial_wall_steady verification/compressible/EulerAxialWallSteady.cpp)
    target_link_libraries(cfd_euler_axial_wall_steady PRIVATE cfd_euler_lusgs_experiment)

    cfd_add_verification(cfd_axisymmetric_euler_radial_flux verification/compressible/AxisymmetricEulerRadialFlux.cpp)
    target_link_libraries(cfd_axisymmetric_euler_radial_flux PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_radial_expansion verification/compressible/AxisymmetricEulerRadialExpansion.cpp)
    target_link_libraries(cfd_axisymmetric_euler_radial_expansion PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_mms verification/compressible/AxisymmetricEulerManufactured.cpp)
    target_sources(cfd_axisymmetric_euler_mms PRIVATE
        verification/compressible/AxisymmetricEulerDiagnostics.cpp
        verification/compressible/AxisymmetricEulerCorner.cpp
    )
    target_link_libraries(cfd_axisymmetric_euler_mms PRIVATE cfd_euler_lusgs_experiment)

    cfd_add_verification(cfd_axisymmetric_euler_axis verification/compressible/AxisymmetricEulerAxis.cpp)
    target_link_libraries(cfd_axisymmetric_euler_axis PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_boundary_demo verification/compressible/AxisymmetricEulerBoundaryDemo.cpp)
    target_link_libraries(cfd_axisymmetric_euler_boundary_demo PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_nozzle verification/compressible/AxisymmetricEulerNozzle.cpp)
    target_link_libraries(cfd_axisymmetric_euler_nozzle PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_steady verification/compressible/AxisymmetricEulerSteady.cpp)
    target_link_libraries(cfd_axisymmetric_euler_steady PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_steady_shock verification/compressible/AxisymmetricEulerSteadyShock.cpp)
    target_link_libraries(cfd_axisymmetric_euler_steady_shock PRIVATE cfd_euler_lusgs_experiment)

    cfd_add_verification(cfd_axisymmetric_euler_cdv verification/compressible/AxisymmetricEulerCDV.cpp)
    target_sources(cfd_axisymmetric_euler_cdv PRIVATE verification/compressible/AxisymmetricEulerCDVDiagnostics.cpp)
    target_link_libraries(cfd_axisymmetric_euler_cdv PRIVATE cfd_euler_lusgs_experiment)

    cfd_add_verification(cfd_axisymmetric_euler_farfield verification/compressible/AxisymmetricEulerFarfield.cpp)
    target_link_libraries(cfd_axisymmetric_euler_farfield PRIVATE cfd_compressible)

    cfd_add_verification(cfd_euler_farfield_performance verification/compressible/EulerFarfieldPerformance.cpp)
    target_link_libraries(cfd_euler_farfield_performance PRIVATE cfd_compressible)

    cfd_add_verification(cfd_axisymmetric_euler_rpa_exploratory verification/compressible/AxisymmetricEulerRpaExploratory.cpp)
    target_link_libraries(cfd_axisymmetric_euler_rpa_exploratory PRIVATE cfd_compressible)
    cfd_add_verification(cfd_rpa_hybrid_mesh verification/mesh/RpaHybridMesh.cpp)
    target_link_libraries(cfd_rpa_hybrid_mesh PRIVATE cfd_compressible)

    cfd_add_verification(
        cfd_least_squares_gradient_convergence
        verification/numerics/LeastSquaresGradientConvergence.cpp
    )

    cfd_add_verification(
        cfd_structured_least_squares_gradient_convergence
        verification/numerics/StructuredLeastSquaresGradientConvergence.cpp
    )

    cfd_add_verification(
        cfd_controlled_quad_transition_convergence
        verification/numerics/ControlledQuadTransitionConvergence.cpp
    )

    cfd_add_verification(
        cfd_scalar_diffusion_operator_convergence
        verification/numerics/ScalarDiffusionOperatorConvergence.cpp
    )

    cfd_add_verification(
        cfd_scalar_diffusion_solution_convergence
        verification/numerics/ScalarDiffusionSolutionConvergence.cpp
    )

    cfd_add_verification(
        cfd_scalar_convection_diffusion_solution_convergence
        verification/numerics/ScalarConvectionDiffusionSolutionConvergence.cpp
    )

    cfd_add_verification(
        cfd_steady_scalar_transport_convergence
        verification/numerics/SteadyScalarTransportConvergence.cpp
    )

    cfd_add_verification(
        cfd_incompressible_momentum_solution_convergence
        verification/incompressible/IncompressibleMomentumSolutionConvergence.cpp
    )

    cfd_add_verification(
        cfd_incompressible_simple_poiseuille
        verification/incompressible/IncompressibleSimplePoiseuille.cpp
    )

    cfd_add_verification(
        cfd_incompressible_simple_rotated_poiseuille
        verification/incompressible/IncompressibleSimpleRotatedPoiseuille.cpp
    )

    cfd_add_verification(
        cfd_incompressible_simple_kovasznay
        verification/incompressible/IncompressibleSimpleKovasznay.cpp
    )

    cfd_add_verification(
        cfd_verify_backward_facing_step
        verification/incompressible/IncompressibleSimpleBackwardFacingStep.cpp
    )

    cfd_add_verification(
        cfd_incompressible_simple_gmsh_poiseuille
        verification/incompressible/IncompressibleSimpleGmshPoiseuille.cpp
    )

    cfd_add_verification(
        cfd_incompressible_simple_performance
        verification/incompressible/IncompressibleSimplePerformance.cpp
    )

    cfd_add_verification(
        cfd_unstructured_scalar_diffusion_convergence
        verification/numerics/UnstructuredScalarDiffusionConvergence.cpp
    )
endif()

# -----------------------------------------------------------------------------
# Tests
# -----------------------------------------------------------------------------

if(BUILD_TESTING)
    add_test(NAME simple_run_output COMMAND "${Python3_EXECUTABLE}" -B
        "${PROJECT_SOURCE_DIR}/tests/app/SimpleRunOutputTests.py"
        $<TARGET_FILE:CFD_solver> "${PROJECT_SOURCE_DIR}/cases/poiseuille")
    set_tests_properties(simple_run_output PROPERTIES TIMEOUT 90 LABELS "io;integration")
    add_test(NAME euler_rpa_output COMMAND "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/tests/compressible/EulerRpaOutputTests.py")
    set_tests_properties(euler_rpa_output PROPERTIES LABELS "io;python")
    add_test(NAME rpa_mesh_topology_report COMMAND "${Python3_EXECUTABLE}" -B
        "${PROJECT_SOURCE_DIR}/tests/mesh/RpaMeshTopologyReportTests.py")
    set_tests_properties(rpa_mesh_topology_report PROPERTIES TIMEOUT 30 LABELS "io;python")
    function(cfd_add_test target_name test_name source_file)
        add_executable(
            ${target_name}
            ${source_file}
        )

        target_include_directories(
            ${target_name}
            PRIVATE
                ${PROJECT_SOURCE_DIR}/tests
        )

        target_link_libraries(
            ${target_name}
            PRIVATE
                cfd_core
        )

        cfd_enable_warnings(${target_name})

        add_test(
            NAME ${test_name}
            COMMAND ${target_name}
        )
    endfunction()

    cfd_add_test(cfd_euler_checkpoint_tests euler_checkpoint tests/io/EulerCheckpointTests.cpp)
    target_link_libraries(cfd_euler_checkpoint_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_checkpoint_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_navier_stokes_checkpoint_tests navier_stokes_checkpoint tests/io/NavierStokesCheckpointTests.cpp)
    target_link_libraries(cfd_navier_stokes_checkpoint_tests PRIVATE cfd_euler_configuration)
    target_include_directories(cfd_navier_stokes_checkpoint_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")
    target_compile_definitions(cfd_navier_stokes_checkpoint_tests PRIVATE
        CFD_NS_CHECKPOINT_CASE="${PROJECT_SOURCE_DIR}/tests/app/fixtures/compressible/closed")

    add_executable(cfd_euler_case_reference tests/app/EulerCaseReference.cpp)
    target_link_libraries(cfd_euler_case_reference PRIVATE cfd_euler_configuration)
    cfd_enable_warnings(cfd_euler_case_reference)
    foreach(suite IN ITEMS core hlle slau2 ausm_plus_up wall_reconstruction)
        add_test(NAME euler_case_workflow_${suite} COMMAND "${Python3_EXECUTABLE}" -B
            "${PROJECT_SOURCE_DIR}/tests/app/EulerCaseWorkflowTests.py"
            $<TARGET_FILE:cfd_euler_case> $<TARGET_FILE:cfd_euler_case_reference> "${PROJECT_SOURCE_DIR}" "${suite}")
        set_tests_properties(euler_case_workflow_${suite} PROPERTIES TIMEOUT 25 LABELS "io;integration")
    endforeach()

    add_executable(cfd_compressible_case_reference tests/app/CompressibleCaseReference.cpp)
    target_link_libraries(cfd_compressible_case_reference PRIVATE cfd_euler_configuration)
    cfd_enable_warnings(cfd_compressible_case_reference)
    foreach(suite IN ITEMS configuration preparation execution continuation initialization thermal_policy)
        add_test(NAME compressible_case_workflow_${suite} COMMAND "${Python3_EXECUTABLE}" -B
            "${PROJECT_SOURCE_DIR}/tests/app/CompressibleCaseWorkflowTests.py"
            $<TARGET_FILE:cfd_compressible_case> $<TARGET_FILE:cfd_euler_case>
            $<TARGET_FILE:cfd_compressible_case_reference> "${PROJECT_SOURCE_DIR}" "${suite}")
        set_tests_properties(compressible_case_workflow_${suite} PROPERTIES TIMEOUT 25 LABELS "io;integration")
    endforeach()

    cfd_add_test(cfd_compressible_case_tests compressible_case_configuration tests/app/CompressibleCaseTests.cpp)
    target_link_libraries(cfd_compressible_case_tests PRIVATE cfd_euler_configuration)
    target_compile_definitions(cfd_compressible_case_tests PRIVATE
        CFD_COMPRESSIBLE_CASE_FIXTURES="${PROJECT_SOURCE_DIR}/tests/app/fixtures/compressible"
        CFD_EULER_TRANSIENT_CASE="${PROJECT_SOURCE_DIR}/cases/eulerTubeTransient")

    cfd_add_test(
        cfd_incompressible_case_initialization_tests
        incompressible_case_initialization
        tests/app/IncompressibleCaseInitializationTests.cpp
    )
    target_sources(
        cfd_incompressible_case_initialization_tests
        PRIVATE src/app/IncompressibleCaseInitialization.cpp src/app/BoundaryBasedInitialization.cpp
    )
    target_include_directories(
        cfd_incompressible_case_initialization_tests
        PRIVATE ${PROJECT_SOURCE_DIR}/src
    )

    cfd_add_test(
        cfd_boundary_based_initialization_tests
        boundary_based_initialization
        tests/app/BoundaryBasedInitializationTests.cpp
    )
    target_sources(
        cfd_boundary_based_initialization_tests
        PRIVATE src/app/BoundaryBasedInitialization.cpp
    )
    target_include_directories(
        cfd_boundary_based_initialization_tests
        PRIVATE ${PROJECT_SOURCE_DIR}/src
    )

    set_tests_properties(incompressible_case_initialization PROPERTIES LABELS "integration")

    cfd_add_test(
        cfd_conservative_field_tests
        conservative_field
        tests/compressible/ConservativeFieldTests.cpp
    )
    target_link_libraries(cfd_conservative_field_tests PRIVATE cfd_compressible)

    cfd_add_test(
        cfd_compressible_thermodynamics_tests
        compressible_thermodynamics
        tests/compressible/CompressibleThermodynamicsTests.cpp
    )
    target_link_libraries(cfd_compressible_thermodynamics_tests PRIVATE cfd_compressible)

    cfd_add_test(
        cfd_constant_molecular_transport_tests
        constant_molecular_transport
        tests/compressible/ConstantMolecularTransportTests.cpp
    )
    target_link_libraries(cfd_constant_molecular_transport_tests PRIVATE cfd_compressible)

    cfd_add_test(cfd_axisymmetric_physical_gradient_tests axisymmetric_physical_gradients
        tests/compressible/AxisymmetricPhysicalGradientTests.cpp)
    target_link_libraries(cfd_axisymmetric_physical_gradient_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_physical_gradient_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")

    cfd_add_test(cfd_axisymmetric_viscous_assembly_tests axisymmetric_viscous_assembly
        tests/compressible/AxisymmetricViscousAssemblyTests.cpp)
    target_link_libraries(cfd_axisymmetric_viscous_assembly_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_viscous_assembly_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")
    if(TARGET cfd_thermal_reconstruction_study)
        add_test(NAME axisymmetric_thermal_reconstruction COMMAND cfd_thermal_reconstruction_study controls)
        set_tests_properties(axisymmetric_thermal_reconstruction PROPERTIES TIMEOUT 10 LABELS "verification")
    endif()
    if(TARGET cfd_primitive_mean_study)
        add_test(NAME axisymmetric_primitive_mean_reconstruction COMMAND cfd_primitive_mean_study controls)
        set_tests_properties(axisymmetric_primitive_mean_reconstruction PROPERTIES TIMEOUT 10 LABELS "verification")
    endif()
    if(TARGET cfd_viscous_spatial_study)
        add_test(NAME axisymmetric_viscous_spatial_qualification COMMAND cfd_viscous_spatial_study controls)
        set_tests_properties(axisymmetric_viscous_spatial_qualification PROPERTIES TIMEOUT 10 LABELS "verification")
    endif()

    if(TARGET cfd_variable_transport_study)
        add_test(NAME axisymmetric_variable_transport_qualification COMMAND cfd_variable_transport_study controls)
        set_tests_properties(axisymmetric_variable_transport_qualification PROPERTIES TIMEOUT 10 LABELS "verification")
    endif()

    if(TARGET cfd_steady_viscous_pilot)
        add_test(NAME axisymmetric_steady_viscous_pilot COMMAND cfd_steady_viscous_pilot controls)
        add_test(NAME axisymmetric_steady_viscous_scaling COMMAND cfd_steady_viscous_pilot scaling-controls)
        add_test(NAME axisymmetric_steady_viscous_variable COMMAND cfd_steady_viscous_pilot variable-controls)
        add_test(NAME axisymmetric_steady_viscous_ports COMMAND cfd_steady_viscous_pilot shear-controls)
        set_tests_properties(axisymmetric_steady_viscous_ports PROPERTIES TIMEOUT 25 LABELS "verification")
        add_test(NAME axisymmetric_steady_viscous_sparse COMMAND cfd_steady_viscous_pilot sparse-controls)
        add_test(NAME compressible_case_steady_shear COMMAND "${Python3_EXECUTABLE}" -B
            "${PROJECT_SOURCE_DIR}/tests/app/SteadyAnnulusShearCaseTests.py"
            $<TARGET_FILE:cfd_compressible_case> $<TARGET_FILE:cfd_steady_viscous_pilot>
            "${PROJECT_SOURCE_DIR}/cases/navierStokesAnnularSteadyShear")
        set_tests_properties(compressible_case_steady_shear PROPERTIES TIMEOUT 65 LABELS "io;integration")
        add_test(NAME compressible_case_steady_viscous COMMAND "${Python3_EXECUTABLE}" -B
            "${PROJECT_SOURCE_DIR}/tests/app/SteadyViscousCaseTests.py"
            $<TARGET_FILE:cfd_compressible_case> $<TARGET_FILE:cfd_steady_viscous_pilot>
            "${PROJECT_SOURCE_DIR}/cases/navierStokesAnnularSteadyConduction")
        set_tests_properties(compressible_case_steady_viscous PROPERTIES TIMEOUT 25 LABELS "io;integration")
        set_tests_properties(axisymmetric_steady_viscous_pilot axisymmetric_steady_viscous_scaling
            PROPERTIES TIMEOUT 20 LABELS "verification")
        set_tests_properties(axisymmetric_steady_viscous_variable PROPERTIES TIMEOUT 25 LABELS "verification")
        set_tests_properties(axisymmetric_steady_viscous_sparse PROPERTIES TIMEOUT 25 LABELS "verification")
    endif()

    cfd_add_test(cfd_navier_stokes_open_boundary_tests navier_stokes_open_boundaries
        tests/compressible/NavierStokesOpenBoundaryTests.cpp)
    target_link_libraries(cfd_navier_stokes_open_boundary_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_navier_stokes_open_boundary_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")

    cfd_add_test(cfd_axisymmetric_navier_stokes_time_tests axisymmetric_navier_stokes_time
        tests/compressible/AxisymmetricNavierStokesTimeTests.cpp)
    target_link_libraries(cfd_axisymmetric_navier_stokes_time_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_navier_stokes_time_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")

    cfd_add_test(cfd_axisymmetric_viscous_wall_tests axisymmetric_viscous_walls
        tests/compressible/AxisymmetricViscousWallTests.cpp)
    target_link_libraries(cfd_axisymmetric_viscous_wall_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_viscous_wall_tests PRIVATE "${PROJECT_SOURCE_DIR}/verification")

    cfd_add_test(cfd_axisymmetric_viscous_constitutive_tests axisymmetric_viscous_constitutive
        tests/compressible/AxisymmetricViscousConstitutiveTests.cpp)
    target_link_libraries(cfd_axisymmetric_viscous_constitutive_tests PRIVATE cfd_compressible)

    cfd_add_test(
        cfd_euler_flux_tests
        euler_flux
        tests/compressible/EulerFluxTests.cpp
    )
    target_link_libraries(cfd_euler_flux_tests PRIVATE cfd_compressible)

    if(BUILD_VERIFICATION)
        add_test(NAME euler_slau2_reference
            COMMAND "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/verification/compressible/verify_euler_slau2.py"
                    $<TARGET_FILE:cfd_euler_all_mach_flux_probe>)
        set_tests_properties(euler_slau2_reference PROPERTIES LABELS "python;verification")
        add_test(NAME euler_ausm_plus_up_reference
            COMMAND "${Python3_EXECUTABLE}" -B
                    "${PROJECT_SOURCE_DIR}/verification/compressible/verify_euler_ausm_plus_up.py"
                    $<TARGET_FILE:cfd_euler_all_mach_flux_probe>)
        set_tests_properties(euler_ausm_plus_up_reference PROPERTIES TIMEOUT 15 LABELS "python;verification")
        add_test(NAME axisymmetric_euler_all_mach_frozen COMMAND cfd_axisymmetric_euler_all_mach mms .03 4)
        set_tests_properties(axisymmetric_euler_all_mach_frozen PROPERTIES LABELS "verification")
        add_test(NAME euler_low_mach_boundary_budget COMMAND cfd_euler_low_mach_boundaries closed .01 4 quad)
        set_tests_properties(euler_low_mach_boundary_budget PROPERTIES LABELS "verification")
        add_test(NAME euler_low_mach_wall_contract COMMAND cfd_euler_low_mach_wall_dynamics local)
        set_tests_properties(euler_low_mach_wall_contract PROPERTIES LABELS "verification")
        add_test(NAME euler_axial_wall_reconstruction COMMAND cfd_euler_axial_wall_reconstruction local)
        set_tests_properties(euler_axial_wall_reconstruction PROPERTIES LABELS "verification" TIMEOUT 10)
        add_test(NAME euler_axial_wall_invariance COMMAND cfd_euler_axial_wall_reconstruction qualify-local)
        set_tests_properties(euler_axial_wall_invariance PROPERTIES LABELS "verification" TIMEOUT 10)
        add_test(NAME euler_geometric_wall_reconstruction COMMAND cfd_euler_geometric_wall_reconstruction)
        add_test(NAME euler_boundary_aware COMMAND cfd_euler_boundary_aware)
        set_tests_properties(euler_boundary_aware PROPERTIES LABELS "verification" TIMEOUT 10)
        add_test(NAME euler_boundary_corner_qualification COMMAND cfd_euler_boundary_corner_qualification local)
        set_tests_properties(euler_boundary_corner_qualification PROPERTIES LABELS "verification" TIMEOUT 10)
        add_test(NAME euler_venkatakrishnan COMMAND cfd_euler_venkatakrishnan)
        set_tests_properties(euler_venkatakrishnan PROPERTIES LABELS "verification" TIMEOUT 10)
        add_test(NAME euler_wall_inventory COMMAND cfd_euler_wall_inventory)
        set_tests_properties(euler_geometric_wall_reconstruction euler_wall_inventory PROPERTIES LABELS "verification" TIMEOUT 10)
    endif()

    cfd_add_test(cfd_euler_slip_wall_flux_tests euler_slip_wall_flux tests/compressible/EulerSlipWallFluxTests.cpp)
    target_link_libraries(cfd_euler_slip_wall_flux_tests PRIVATE cfd_compressible)

    cfd_add_test(cfd_euler_cdv_tests euler_cdv tests/compressible/EulerCDVTests.cpp)
    target_link_libraries(cfd_euler_cdv_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_cdv_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_lusgs_tests euler_lusgs tests/compressible/EulerLuSgsTests.cpp)
    target_sources(cfd_euler_lusgs_tests PRIVATE tests/compressible/EulerLuSgsSpectrum.cpp)
    target_link_libraries(cfd_euler_lusgs_tests PRIVATE cfd_euler_lusgs_experiment)
    target_include_directories(cfd_euler_lusgs_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(euler_lusgs PROPERTIES TIMEOUT 10)

    cfd_add_test(cfd_euler_lusgs_steady_tests euler_lusgs_steady tests/compressible/EulerLuSgsSteadyTests.cpp)
    target_link_libraries(cfd_euler_lusgs_steady_tests PRIVATE cfd_euler_lusgs_experiment)
    target_include_directories(cfd_euler_lusgs_steady_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(euler_lusgs_steady PROPERTIES TIMEOUT 10)

    cfd_add_test(cfd_axisymmetric_euler_tests axisymmetric_euler tests/compressible/AxisymmetricEulerTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_axisymmetric_euler_steady_tests axisymmetric_euler_steady tests/compressible/AxisymmetricEulerSteadyTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_steady_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_steady_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    add_test(NAME axisymmetric_euler_steady_reconstructed COMMAND cfd_axisymmetric_euler_steady_tests --reconstructed)

    cfd_add_test(cfd_axisymmetric_euler_steady_history_tests axisymmetric_euler_steady_history tests/compressible/AxisymmetricEulerSteadyHistoryTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_steady_history_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_steady_history_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_axisymmetric_euler_sod_tests axisymmetric_euler_sod tests/compressible/AxisymmetricEulerSodTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_sod_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_sod_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_radial_expansion_tests radial_expansion tests/compressible/RadialExpansionTests.cpp)
    target_link_libraries(cfd_radial_expansion_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_radial_expansion_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_axisymmetric_euler_verification_tests axisymmetric_euler_verification
        tests/compressible/AxisymmetricEulerVerificationTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_verification_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_verification_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(axisymmetric_euler_verification PROPERTIES TIMEOUT 40)

    cfd_add_test(cfd_axisymmetric_euler_reconstruction_tests axisymmetric_euler_reconstruction
        tests/compressible/AxisymmetricEulerReconstructionTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_reconstruction_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_reconstruction_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(axisymmetric_euler_reconstruction PROPERTIES TIMEOUT 20)

    cfd_add_test(cfd_axisymmetric_euler_spatial_tests axisymmetric_euler_spatial tests/compressible/AxisymmetricEulerSpatialTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_spatial_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_spatial_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(axisymmetric_euler_spatial PROPERTIES TIMEOUT 12)

    cfd_add_test(cfd_reconstruction_limiter_tests reconstruction_limiter tests/numerics/ReconstructionLimiterTests.cpp)
    cfd_add_test(cfd_axisymmetric_euler_limiter_tests axisymmetric_euler_limiter tests/compressible/AxisymmetricEulerLimiterTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_limiter_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_limiter_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_axisymmetric_euler_positivity_tests axisymmetric_euler_positivity tests/compressible/AxisymmetricEulerPositivityTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_positivity_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_positivity_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_axisymmetric_euler_time_tests axisymmetric_euler_time tests/compressible/AxisymmetricEulerTimeIntegrationTests.cpp)
    target_link_libraries(cfd_axisymmetric_euler_time_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_axisymmetric_euler_time_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)
    set_tests_properties(axisymmetric_euler_time PROPERTIES TIMEOUT 12)

    cfd_add_test(cfd_euler_characteristic_boundary_tests euler_characteristic_boundary tests/compressible/EulerCharacteristicBoundaryTests.cpp)
    target_link_libraries(cfd_euler_characteristic_boundary_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_characteristic_boundary_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_steady_monitor_tests euler_steady_monitor tests/compressible/EulerSteadyMonitorTests.cpp)
    target_link_libraries(cfd_euler_steady_monitor_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_steady_monitor_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_nozzle_tests euler_nozzle tests/compressible/EulerNozzleTests.cpp)
    target_link_libraries(cfd_euler_nozzle_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_nozzle_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_farfield_tests euler_farfield tests/compressible/EulerFarfieldTests.cpp)
    target_link_libraries(cfd_euler_farfield_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_farfield_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_rpa_initialization_tests euler_rpa_initialization tests/compressible/EulerRpaInitializationTests.cpp)
    target_link_libraries(cfd_euler_rpa_initialization_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_rpa_initialization_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(cfd_euler_rpa_exploratory_tests euler_rpa_exploratory tests/compressible/EulerRpaExploratoryTests.cpp)
    target_link_libraries(cfd_euler_rpa_exploratory_tests PRIVATE cfd_compressible)
    target_include_directories(cfd_euler_rpa_exploratory_tests PRIVATE ${PROJECT_SOURCE_DIR}/verification)

    cfd_add_test(
        cfd_axisymmetric_geometry_tests
        axisymmetric_geometry
        tests/mesh/AxisymmetricGeometryTests.cpp
    )

    cfd_add_test(
        cfd_cell_field_transfer_tests
        cell_field_transfer
        tests/numerics/CellFieldTransferTests.cpp
    )

    cfd_add_test(
        cfd_cell_scalar_field_tests
        cell_scalar_field
        tests/field/CellScalarFieldTests.cpp
    )

    cfd_add_test(
        cfd_cell_velocity_field_tests
        cell_velocity_field
        tests/field/CellVelocityFieldTests.cpp
    )

    cfd_add_test(
        cfd_cell_momentum_pressure_response_tests
        cell_momentum_pressure_response
        tests/incompressible/CellMomentumPressureResponseTests.cpp
    )

    cfd_add_test(
        cfd_cell_vector_field_tests
        cell_vector_field
        tests/field/CellVectorFieldTests.cpp
    )

    cfd_add_test(
        cfd_face_flux_field_tests
        face_flux_field
        tests/field/FaceFluxFieldTests.cpp
    )

    cfd_add_test(
        cfd_face_pressure_response_field_tests
        face_pressure_response_field
        tests/incompressible/FacePressureResponseFieldTests.cpp
    )

    cfd_add_test(
        cfd_scalar_boundary_conditions_tests
        scalar_boundary_conditions
        tests/field/ScalarBoundaryConditionsTests.cpp
    )

    cfd_add_test(
        cfd_openfoam_case_reader_tests
        openfoam_case_reader
        tests/app/OpenFOAMCaseReaderTests.cpp
    )

    cfd_add_test(
        cfd_least_squares_gradient_tests
        least_squares_gradient
        tests/numerics/LeastSquaresGradientTests.cpp
    )

    cfd_add_test(
        cfd_rhie_chow_boundary_face_interpolation_tests
        rhie_chow_boundary_face_interpolation
        tests/incompressible/RhieChowBoundaryFaceInterpolationTests.cpp
    )

    cfd_add_test(
        cfd_rhie_chow_internal_face_interpolation_tests
        rhie_chow_internal_face_interpolation
        tests/incompressible/RhieChowInternalFaceInterpolationTests.cpp
    )

    cfd_add_test(
        cfd_finite_volume_face_geometry_tests
        finite_volume_face_geometry
        tests/mesh/FiniteVolumeFaceGeometryTests.cpp
    )

    cfd_add_test(
        cfd_scalar_diffusion_operator_tests
        scalar_diffusion_operator
        tests/numerics/ScalarDiffusionOperatorTests.cpp
    )

    cfd_add_test(
        cfd_scalar_convection_operator_tests
        scalar_convection_operator
        tests/numerics/ScalarConvectionOperatorTests.cpp
    )

    cfd_add_test(
        cfd_incompressible_momentum_assembler_tests
        incompressible_momentum_assembler
        tests/incompressible/IncompressibleMomentumAssemblerTests.cpp
    )

    cfd_add_test(
        cfd_incompressible_pressure_correction_assembler_tests
        incompressible_pressure_correction_assembler
        tests/incompressible/IncompressiblePressureCorrectionAssemblerTests.cpp
    )

    cfd_add_test(
        cfd_incompressible_pressure_velocity_correction_tests
        incompressible_pressure_velocity_correction
        tests/incompressible/IncompressiblePressureVelocityCorrectionTests.cpp
    )

    cfd_add_test(
        cfd_incompressible_simple_solver_tests
        incompressible_simple_solver
        tests/incompressible/IncompressibleSimpleSolverTests.cpp
    )

    cfd_add_test(
        cfd_mass_flux_balance_tests
        mass_flux_balance
        tests/numerics/MassFluxBalanceTests.cpp
    )

    cfd_add_test(
        cfd_pressure_correction_reference_tests
        pressure_correction_reference
        tests/incompressible/PressureCorrectionReferenceTests.cpp
    )

    cfd_add_test(
        cfd_scalar_linear_system_tests
        scalar_linear_system
        tests/numerics/ScalarLinearSystemTests.cpp
    )

    cfd_add_test(
        cfd_eigen_sparse_matrix_pattern_tests
        eigen_sparse_matrix_pattern
        tests/numerics/EigenSparseMatrixPatternTests.cpp
    )

    cfd_add_test(
        cfd_eigen_bicgstab_solver_tests
        eigen_bicgstab_solver
        tests/numerics/EigenBiCGSTABSolverTests.cpp
    )

    cfd_add_test(
        cfd_scalar_transport_assembler_tests
        scalar_transport_assembler
        tests/numerics/ScalarTransportAssemblerTests.cpp
    )

    cfd_add_test(
        cfd_steady_scalar_transport_solver_tests
        steady_scalar_transport_solver
        tests/numerics/SteadyScalarTransportSolverTests.cpp
    )

    cfd_add_test(
        cfd_eigen_conjugate_gradient_solver_tests
        eigen_conjugate_gradient_solver
        tests/numerics/EigenConjugateGradientSolverTests.cpp
    )

    cfd_add_test(
        cfd_gmsh_mesher_tests
        gmsh_mesher
        tests/mesh/GmshMesherTests.cpp
    )

    execute_process(COMMAND "${Python3_EXECUTABLE}" -c "import ezdxf"
        RESULT_VARIABLE CFD_CAD_AVAILABLE OUTPUT_QUIET ERROR_QUIET)
    if(CFD_CAD_AVAILABLE EQUAL 0)
        execute_process(COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/mesh/RpaDxfImportTests.py"
            --write-fixtures "${PROJECT_BINARY_DIR}/rpa-test-fixtures"
            COMMAND_ERROR_IS_FATAL ANY)
        cfd_add_test(cfd_rpa_nozzle_tests rpa_nozzle tests/mesh/RpaNozzleTests.cpp)
        set_tests_properties(rpa_nozzle PROPERTIES LABELS "rpa;cad;integration")
        add_test(NAME rpa_nozzle_integration COMMAND cfd_rpa_nozzle_tests --integration)
        set_tests_properties(rpa_nozzle_integration PROPERTIES LABELS "rpa;cad;integration")
        option(BUILD_RPA_PARAMETRIC_TESTS "Enable the extended RPA Gmsh parameter matrix in CTest" OFF)
        if(BUILD_RPA_PARAMETRIC_TESTS)
            add_test(NAME rpa_nozzle_parametric COMMAND cfd_rpa_nozzle_tests --parametric)
            set_tests_properties(rpa_nozzle_parametric PROPERTIES LABELS "rpa;cad;parametric")
        endif()
        target_include_directories(cfd_rpa_nozzle_tests PRIVATE src/meshing)
        target_compile_definitions(cfd_rpa_nozzle_tests PRIVATE
            CFD_RPA_REFERENCE_DXF="${PROJECT_SOURCE_DIR}/cases/rpaNozzle/constant/geometry/engine.dxf"
            CFD_RPA_TEST_FIXTURES="${PROJECT_BINARY_DIR}/rpa-test-fixtures")
        add_test(NAME rpa_dxf_import COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/mesh/RpaDxfImportTests.py")
        set_tests_properties(rpa_dxf_import PROPERTIES LABELS "rpa;cad")
    else()
        message(WARNING "ezdxf is unavailable in ${Python3_EXECUTABLE}: RPA CAD tests are not enabled. See tools/requirements-cad.txt.")
    endif()

    cfd_add_test(
        cfd_mesh_topology_tests
        mesh_topology
        tests/mesh/MeshTopologyTests.cpp
    )

    cfd_add_test(
        cfd_mesh_geometry_tests
        mesh_geometry
        tests/mesh/MeshGeometryTests.cpp
    )

    cfd_add_test(
        cfd_mesh_validation_tests
        mesh_validation
        tests/mesh/MeshValidationTests.cpp
    )

    cfd_add_test(
        cfd_mesh_report_tests
        mesh_report
        tests/io/MeshReportTests.cpp
    )

    cfd_add_test(
        cfd_vtk_writer_tests
        vtk_writer
        tests/io/VtkWriterTests.cpp
    )

    cfd_add_test(
        cfd_simple_convergence_csv_writer_tests
        simple_convergence_csv_writer
        tests/io/SimpleConvergenceCsvWriterTests.cpp
    )

    cfd_add_test(
        cfd_verification_statistics_tests
        verification_statistics
        tests/numerics/VerificationStatisticsTests.cpp
    )

    cfd_add_test(
        cfd_backward_facing_step_verification_tests
        backward_facing_step_verification
        tests/incompressible/BackwardFacingStepVerificationTests.cpp
    )

    target_include_directories(
        cfd_verification_statistics_tests
        PRIVATE
            ${PROJECT_SOURCE_DIR}/verification
    )

    target_include_directories(
        cfd_backward_facing_step_verification_tests
        PRIVATE
            ${PROJECT_SOURCE_DIR}/verification
    )
endif()
