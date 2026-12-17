cmake_minimum_required(VERSION 3.20)
project(itk_spline LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(ITK_SPLINE_BUILD_ITK "Download and build ITK when ITK_DIR is not set" ON)
option(ITK_SPLINE_NATIVE "Compile Release builds of ITK and the bridge for the build machine" ON)
option(ITK_SPLINE_REASSOCIATE "Allow floating-point reassociation in GCC/Clang Release builds" OFF)
option(ITK_SPLINE_FAST_MATH "Allow fast floating-point optimizations" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}/install" CACHE PATH "Install directory" FORCE)
endif()

include("${CMAKE_CURRENT_SOURCE_DIR}/CompilerOptions.cmake")

if(ITK_SPLINE_BUILD_ITK AND (NOT ITK_DIR OR ITK_DIR MATCHES "-NOTFOUND$"))
    include("${CMAKE_CURRENT_SOURCE_DIR}/Superbuild.cmake")
    return()
endif()

find_package(ITK REQUIRED COMPONENTS ITKImageFunction)
# ITK 5 uses this file to supply include paths and compiler settings.
if(ITK_USE_FILE)
    include("${ITK_USE_FILE}")
endif()

add_library(itk_spline_shim SHARED spline.cpp)
target_compile_features(itk_spline_shim PRIVATE cxx_std_17)
target_link_libraries(itk_spline_shim PRIVATE ${ITK_LIBRARIES})
set_target_properties(itk_spline_shim PROPERTIES
    WINDOWS_EXPORT_ALL_SYMBOLS ON
    INSTALL_RPATH_USE_LINK_PATH TRUE
)

target_compile_options(itk_spline_shim PRIVATE
    ${itk_spline_compile_options}
    "$<$<CONFIG:Release>:${itk_spline_release_options}>"
)

if(MSVC)
    target_compile_options(itk_spline_shim PRIVATE /WX)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(itk_spline_shim PRIVATE -Werror)
endif()

# LLD can abort intermittently while linking on Android hosts.
# https://github.com/llvm/llvm-project/issues/62165
if(ANDROID AND CMAKE_HOST_SYSTEM_NAME STREQUAL "Android" AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    target_link_options(itk_spline_shim PRIVATE "LINKER:--threads=1")
endif()

install(TARGETS itk_spline_shim
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)
