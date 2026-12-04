cmake_minimum_required(VERSION 3.22...4.0)

if(NOT DEFINED MPIR_MAJOR)
	set(MPIR_MAJOR 0)
	set(MPIR_MINOR 2)
	set(MPIR_PATCH 0)
endif()

project(mp_ir
	DESCRIPTION "Mixed-precision iterative refinement: MTL5 linear algebra + Universal number systems"
	VERSION "${MPIR_MAJOR}.${MPIR_MINOR}.${MPIR_PATCH}"
	LANGUAGES CXX
	HOMEPAGE_URL "https://github.com/stillwater-sc/mp-ir"
)

set(PROJECT_VERSION_MAJOR ${MPIR_MAJOR})
set(PROJECT_VERSION_MINOR ${MPIR_MINOR})
set(PROJECT_VERSION_PATCH ${MPIR_PATCH})

# Header-only interface library that composes MTL5 + Universal.
add_library(${PROJECT_NAME} INTERFACE)
add_library(sw::mp_ir ALIAS ${PROJECT_NAME})

target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_20)

# Defines CMAKE_INSTALL_INCLUDEDIR, which the INSTALL_INTERFACE below needs.
include(GNUInstallDirs)
target_include_directories(${PROJECT_NAME} INTERFACE
	$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
	$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

####
# Dependencies
#
# Strategy: try find_package first (for system/installed copies), then fall
# back to FetchContent from GitHub (both dependencies are header-only). Local
# checkouts can be used without network via, e.g.:
#   -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=/path/to/universal
#   -DFETCHCONTENT_SOURCE_DIR_MTL5=/path/to/mtl5
include(FetchContent)

# Whether each dependency came from an installed package, for the
# find_dependency() calls in cmake/mp_irConfig.cmake.in.
set(MPIR_DEPENDS_ON_UNIVERSAL_PACKAGE FALSE)
set(MPIR_DEPENDS_ON_MTL5_PACKAGE FALSE)

# Universal number arithmetic library (header-only)
find_package(universal CONFIG QUIET)
if(universal_FOUND)
	target_link_libraries(${PROJECT_NAME} INTERFACE universal::universal)
	set(MPIR_DEPENDS_ON_UNIVERSAL_PACKAGE TRUE)
	message(STATUS "Found Universal via find_package")
else()
	message(STATUS "Universal not found via find_package, fetching headers from GitHub")
	FetchContent_Declare(universal
		GIT_REPOSITORY https://github.com/stillwater-sc/universal.git
		GIT_TAG        main
		GIT_SHALLOW    TRUE
		# Header-only: point SOURCE_SUBDIR at a directory without a CMakeLists.txt
		# so MakeAvailable populates but does NOT add_subdirectory (avoids
		# building the dependency's own targets and tests).
		SOURCE_SUBDIR  _header_only_
	)
	FetchContent_MakeAvailable(universal)
	# Universal headers use two include conventions:
	#   - External: #include <sw/universal/...>  (needs include/)
	#   - Internal: #include <universal/...>     (needs include/sw/)
	target_include_directories(${PROJECT_NAME} INTERFACE
		$<BUILD_INTERFACE:${universal_SOURCE_DIR}/include>
		$<BUILD_INTERFACE:${universal_SOURCE_DIR}/include/sw>)
endif()

# MTL5 linear algebra library (header-only)
find_package(MTL5 CONFIG QUIET)
if(MTL5_FOUND)
	target_link_libraries(${PROJECT_NAME} INTERFACE MTL5::mtl5)
	set(MPIR_DEPENDS_ON_MTL5_PACKAGE TRUE)
	message(STATUS "Found MTL5 via find_package")
else()
	message(STATUS "MTL5 not found via find_package, fetching headers from GitHub")
	FetchContent_Declare(mtl5
		GIT_REPOSITORY https://github.com/stillwater-sc/mtl5.git
		GIT_TAG        main
		GIT_SHALLOW    TRUE
		# Header-only: point SOURCE_SUBDIR at a directory without a CMakeLists.txt
		# so MakeAvailable populates but does NOT add_subdirectory (avoids
		# building the dependency's own targets and tests).
		SOURCE_SUBDIR  _header_only_
	)
	FetchContent_MakeAvailable(mtl5)
	target_include_directories(${PROJECT_NAME} INTERFACE
		$<BUILD_INTERFACE:${mtl5_SOURCE_DIR}/include>)
endif()

####
# Compiler-specific settings
target_compile_options(${PROJECT_NAME} INTERFACE
	$<$<CXX_COMPILER_ID:MSVC>:/W4 /permissive->
	$<$<CXX_COMPILER_ID:GNU>:-Wall -Wextra -Wpedantic>
	$<$<CXX_COMPILER_ID:Clang>:-Wall -Wextra -Wpedantic>
	$<$<CXX_COMPILER_ID:AppleClang>:-Wall -Wextra -Wpedantic>
)

####
# Build options
option(MPIR_BUILD_APPLICATIONS "Build demonstration applications" ON)
option(MPIR_BUILD_TESTS        "Build unit tests"                 ON)
option(MPIR_BUILD_BENCHMARKS   "Build accuracy/performance benchmarks" ON)

if(MPIR_BUILD_APPLICATIONS)
	add_subdirectory(applications)
endif()

if(MPIR_BUILD_TESTS)
	enable_testing()
	add_subdirectory(tests)
endif()

if(MPIR_BUILD_BENCHMARKS)
	add_subdirectory(benchmarks)
endif()

####
# Install
install(TARGETS ${PROJECT_NAME} EXPORT mp_irTargets)

install(DIRECTORY include/
	DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
	FILES_MATCHING PATTERN "*.hpp"
)

install(EXPORT mp_irTargets
	FILE mp_irTargets.cmake
	NAMESPACE sw::
	DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mp_ir
)

include(CMakePackageConfigHelpers)

configure_package_config_file(
	${CMAKE_CURRENT_SOURCE_DIR}/cmake/mp_irConfig.cmake.in
	${CMAKE_CURRENT_BINARY_DIR}/mp_irConfig.cmake
	INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mp_ir
)

write_basic_package_version_file(
	${CMAKE_CURRENT_BINARY_DIR}/mp_irConfigVersion.cmake
	VERSION ${PROJECT_VERSION}
	COMPATIBILITY SameMajorVersion
)

install(FILES
	${CMAKE_CURRENT_BINARY_DIR}/mp_irConfig.cmake
	${CMAKE_CURRENT_BINARY_DIR}/mp_irConfigVersion.cmake
	DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/mp_ir
)
