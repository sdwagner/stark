cmake_minimum_required(VERSION 3.10)

# Default to Release build if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build (Debug or Release)" FORCE)
endif()

# SIMD options
set(STARK_ENABLE_AVX2 "AUTO" CACHE STRING "Enable AVX2+FMA SIMD: AUTO, ON, or OFF. AUTO enables on x86/x86_64/AMD64.")
set_property(CACHE STARK_ENABLE_AVX2 PROPERTY STRINGS "AUTO" "ON" "OFF")
string(TOUPPER "${STARK_ENABLE_AVX2}" _STARK_AVX2)
if(NOT _STARK_AVX2 MATCHES "^(AUTO|ON|OFF)$")
	message(FATAL_ERROR "STARK_ENABLE_AVX2 must be AUTO, ON, or OFF (got: ${STARK_ENABLE_AVX2})")
endif()
if(_STARK_AVX2 STREQUAL "AUTO")
	if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|X86_64|amd64|AMD64|i[3-6]86)$")
		set(_STARK_AVX2 "ON")
	else()
		set(_STARK_AVX2 "OFF")
	endif()
endif()
message(STATUS "Stark: AVX2 = ${_STARK_AVX2} (STARK_ENABLE_AVX2=${STARK_ENABLE_AVX2}, processor=${CMAKE_SYSTEM_PROCESSOR})")

if(NOT _STARK_AVX2 STREQUAL "ON")
	set(SYMX_ENABLE_AVX2 OFF CACHE BOOL "Flag to enable AVX for symx" FORCE)
	set(TMCD_ENABLE_AVX2 OFF CACHE BOOL "Flag to enable AVX for tmcd" FORCE)
endif()

# Parallel compilation in MSVC
if (CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
	add_compile_options("/MP")
endif()

# Enable SIMD and suppress compiler warnings
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
	add_compile_options("-march=native")
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
	add_compile_options("/arch:AVX")
elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
	add_compile_options("-march=native")
endif()

# ---- IPC-Toolkit (optional replacement for tmcd at runtime) ------------------
option(STARK_IPC_TOOLKIT_CONTACT
    "Use ipc-toolkit for broad-phase, intersection detection and CCD (replaces tmcd at runtime)"
    OFF)

# Dependencies
set(SYMX_EIGEN_PUBLIC ON)
set(SYMX_FMT_PUBLIC   OFF)
set(SYMX_HESS_STORAGE_FLOAT "double" CACHE STRING "Storage type for Hessian matrices (float or double)" FORCE)

if(NOT TARGET Eigen3::Eigen)
    find_package(Eigen3 REQUIRED NO_CMAKE_PACKAGE_REGISTRY)
    message(STATUS "Stark: Eigen3 unified across SymX and IPC-Toolkit (v${Eigen3_VERSION})")
endif()

add_subdirectory(extern/symx)
add_subdirectory(extern/TriangleMeshCollisionDetection)

set(OPENUSD_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../../OpenUSD/install")
list(APPEND CMAKE_PREFIX_PATH "${OPENUSD_ROOT}")
find_package(pxr REQUIRED COMPONENTS usd usdGeom)

if(STARK_IPC_TOOLKIT_CONTACT)
    add_subdirectory(extern/ipc-toolkit)
endif()

# Source files
set(CORE_FILES
	src/core/Callbacks.h
	src/core/Settings.cpp
	src/core/Settings.h
	src/core/EventDrivenScript.cpp
	src/core/EventDrivenScript.h
	src/core/Stark.cpp
	src/core/Stark.h
	)

set(MODELS_DEFORMABLES_FILES
	src/models/deformables/point/EnergyLumpedInertia.cpp
	src/models/deformables/point/EnergyLumpedInertia.h
	src/models/deformables/point/EnergyPrescribedPositions.cpp
	src/models/deformables/point/EnergyPrescribedPositions.h
	
	src/models/deformables/line/EnergySegmentStrain.cpp
	src/models/deformables/line/EnergySegmentStrain.h

	src/models/deformables/surface/EnergyTriangleStrain.cpp
	src/models/deformables/surface/EnergyTriangleStrain.h
	src/models/deformables/surface/EnergyTriangleOrthotropicStVK.cpp
	src/models/deformables/surface/EnergyTriangleOrthotropicStVK.h
	src/models/deformables/surface/EnergyEpidermis.cpp
	src/models/deformables/surface/EnergyEpidermis.h
	src/models/deformables/surface/EnergyDiscreteShells.cpp
	src/models/deformables/surface/EnergyDiscreteShells.h
	src/models/deformables/surface/EnergyQuadraticBending.cpp
	src/models/deformables/surface/EnergyQuadraticBending.h
	src/models/deformables/surface/EnergyTriangleArea.cpp
	src/models/deformables/surface/EnergyTriangleArea.h
	src/models/deformables/surface/EnergyTriangleStretching.cpp
	src/models/deformables/surface/EnergyTriangleStretching.h

	src/models/deformables/volume/EnergyTetStrain.cpp
	src/models/deformables/volume/EnergyTetStrain.h
	src/models/deformables/volume/EnergyTetAnisotropicARAP.cpp
	src/models/deformables/volume/EnergyTetAnisotropicARAP.h
	src/models/deformables/volume/EnergyPrescribedPositionsTetBarycentric.cpp
	src/models/deformables/volume/EnergyPrescribedPositionsTetBarycentric.h

	src/models/deformables/deformable_tools.cpp
	src/models/deformables/deformable_tools.h
	src/models/deformables/deformables_energies_include.h
	src/models/deformables/PointDynamics.cpp
	src/models/deformables/PointDynamics.h
	src/models/deformables/PointSetHandler.cpp
	src/models/deformables/PointSetHandler.h
	src/models/deformables/Deformables.cpp
	src/models/deformables/Deformables.h
	src/models/deformables/DeformablesMeshOutput.cpp
	src/models/deformables/DeformablesMeshOutput.h
)

set(MODELS_RIGIDBODIES_FILES
	src/models/rigidbodies/EnergyRigidBodyConstraints.cpp
	src/models/rigidbodies/EnergyRigidBodyConstraints.h
	src/models/rigidbodies/EnergyRigidBodyInertia.cpp
	src/models/rigidbodies/EnergyRigidBodyInertia.h
	src/models/rigidbodies/inertia_tensors.cpp
	src/models/rigidbodies/inertia_tensors.h
	src/models/rigidbodies/rigid_body_constraint_utils.h
	src/models/rigidbodies/RigidBodies.cpp
	src/models/rigidbodies/RigidBodies.h
	src/models/rigidbodies/RigidBodyConstraints.h
	src/models/rigidbodies/RigidBodyDynamics.cpp
	src/models/rigidbodies/RigidBodyDynamics.h
	src/models/rigidbodies/RigidBodyHandler.cpp
	src/models/rigidbodies/RigidBodyHandler.h
	src/models/rigidbodies/rigidbody_constraints_ui.h
	src/models/rigidbodies/rigidbody_transformations.cpp
	src/models/rigidbodies/rigidbody_transformations.h
	src/models/rigidbodies/RigidBodiesMeshOutput.cpp
	src/models/rigidbodies/RigidBodiesMeshOutput.h
)

set(MODELS_INTERACTIONS_FILES
	src/models/interactions/contact_and_friction_data.h
	src/models/interactions/friction_geometry.cpp
	src/models/interactions/friction_geometry.h
	src/models/interactions/EnergyFrictionalContact.cpp
	src/models/interactions/EnergyFrictionalContact.h
	src/models/interactions/EnergyAttachments.cpp
	src/models/interactions/EnergyAttachments.h
	src/models/interactions/Interactions.cpp
	src/models/interactions/Interactions.h
)
if(STARK_IPC_TOOLKIT_CONTACT)
    list(APPEND MODELS_INTERACTIONS_FILES
        src/models/interactions/EnergyFrictionalContactIPC.cpp
        src/models/interactions/EnergyFrictionalContactIPC.h
    )
endif()

set(MODELS_PRESETS_FILES
	src/models/presets/Presets.cpp
	src/models/presets/Presets.h
	src/models/presets/DeformablesPresets.cpp
	src/models/presets/DeformablesPresets.h
	src/models/presets/deformables_preset_types.cpp
	src/models/presets/deformables_preset_types.h
	src/models/presets/RigidBodyPresets.cpp
	src/models/presets/RigidBodyPresets.h
)

set(MODELS_FILES
	${MODELS_DEFORMABLES_FILES}
	${MODELS_RIGIDBODIES_FILES}
	${MODELS_INTERACTIONS_FILES}
	${MODELS_PRESETS_FILES}

	src/models/include.h
	src/models/types.h
	src/models/distances.cpp
	src/models/distances.h
	src/models/IntervalVector.h
	src/models/MeshOutputGroups.cpp
	src/models/MeshOutputGroups.h
	src/models/Simulation.cpp
	src/models/Simulation.h
	src/models/time_integration.cpp
	src/models/time_integration.h
	)

set(UTILS_FILES
	src/utils/Mesh.h
	src/utils/mesh_utils.h
	src/utils/mesh_utils.cpp
	src/utils/mesh_generators.cpp
	src/utils/mesh_generators.h
	src/utils/mesh_usd_exporter.cpp
	src/utils/mesh_usd_exporter.h
	src/utils/unordered_array_set_and_map.h
	src/utils/blends.cpp
	src/utils/blends.h
	src/utils/include.h
	)

set(ALL_FILES
	include/stark
	${CORE_FILES} 
	${MODELS_FILES} 
	${UTILS_FILES}
)

# Create library
add_library(stark ${ALL_FILES})

# Include/link dependencies
## OpenMP
find_package(OpenMP REQUIRED)
target_link_libraries(stark OpenMP::OpenMP_CXX)

## SymX
target_link_libraries(stark symx)
target_include_directories(stark PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern/symx/include)

## TriangleMeshCollisionDetection
target_link_libraries(stark TriangleMeshCollisionDetection)
target_include_directories(stark PUBLIC extern/TriangleMeshCollisionDetection/include)

## vtkio
target_include_directories(stark PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern/vtkio/include)

target_link_libraries(stark usd usdGeom)
target_include_directories(stark SYSTEM BEFORE PRIVATE "${OPENUSD_ROOT}/include")

## TriangleMeshDistance
target_include_directories(stark PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern/TriangleMeshDistance/include)

## IPC-Toolkit (optional)
if(STARK_IPC_TOOLKIT_CONTACT)
    target_link_libraries(stark ipc::toolkit)
    target_compile_definitions(stark PUBLIC STARK_USE_IPC_TOOLKIT)
    message(STATUS "Stark: IPC-Toolkit contact back-end ENABLED")
endif()

## fmt (provided by symx transitively)
## Eigen (provided by symx transitively)

## par_shapes
target_include_directories(stark PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern/par_shapes/include)

## tinyobjloader
target_include_directories(stark PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/extern/tinyobjloader/include)

# Group files
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${ALL_FILES})

# Add /EHsc for exception handling (avoids warnings from vtkio)
if(MSVC)
    target_compile_options(stark INTERFACE /EHsc)
endif()
