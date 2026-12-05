# ITK documents ExternalProject superbuilds in section 2.5 of its Software Guide:
# https://itk.org/ItkSoftwareGuide.pdf
include(ExternalProject)

set(itk_build_dir "${CMAKE_BINARY_DIR}/_deps/itk-build")
set(wrapper_build_dir "${CMAKE_BINARY_DIR}/wrapper")

string(JOIN " " itk_compile_flags ${itk_spline_compile_options})
string(JOIN " " itk_release_flags ${itk_spline_release_options})

set(common_args
    "-DCMAKE_BUILD_TYPE:STRING=${CMAKE_BUILD_TYPE}"
    "-DCMAKE_C_COMPILER:FILEPATH=${CMAKE_C_COMPILER}"
    "-DCMAKE_CXX_COMPILER:FILEPATH=${CMAKE_CXX_COMPILER}"
    "-DCMAKE_C_FLAGS:STRING=${CMAKE_C_FLAGS}"
    "-DCMAKE_CXX_FLAGS:STRING=${CMAKE_CXX_FLAGS}"
    "-DCMAKE_C_FLAGS_RELEASE:STRING=${CMAKE_C_FLAGS_RELEASE}"
    "-DCMAKE_CXX_FLAGS_RELEASE:STRING=${CMAKE_CXX_FLAGS_RELEASE}"
)
if(CMAKE_TOOLCHAIN_FILE)
    list(APPEND common_args "-DCMAKE_TOOLCHAIN_FILE:FILEPATH=${CMAKE_TOOLCHAIN_FILE}")
endif()

ExternalProject_Add(itk
    PREFIX "${CMAKE_BINARY_DIR}/_deps/itk"
    GIT_REPOSITORY https://github.com/InsightSoftwareConsortium/ITK.git
    GIT_TAG v5.4.8
    GIT_SHALLOW TRUE
    UPDATE_DISCONNECTED TRUE
    BINARY_DIR "${itk_build_dir}"
    CMAKE_ARGS
        ${common_args}
        "-DCMAKE_C_FLAGS:STRING=${CMAKE_C_FLAGS} ${itk_compile_flags}"
        "-DCMAKE_CXX_FLAGS:STRING=${CMAKE_CXX_FLAGS} ${itk_compile_flags}"
        "-DCMAKE_C_FLAGS_RELEASE:STRING=${CMAKE_C_FLAGS_RELEASE} ${itk_release_flags}"
        "-DCMAKE_CXX_FLAGS_RELEASE:STRING=${CMAKE_CXX_FLAGS_RELEASE} ${itk_release_flags}"
        -DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON
        -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=ON
        -DBUILD_SHARED_LIBS:BOOL=OFF
        -DBUILD_TESTING:BOOL=OFF
        -DBUILD_EXAMPLES:BOOL=OFF
        -DITK_BUILD_DEFAULT_MODULES:BOOL=OFF
        -DITKGroup_Core:BOOL=OFF
        -DModule_ITKImageFunction:BOOL=ON
    INSTALL_COMMAND ""
)

# Configure the bridge only after ITKConfig.cmake and the libraries exist.
ExternalProject_Add(itk_spline_wrapper
    PREFIX "${CMAKE_BINARY_DIR}/_deps/wrapper"
    SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
    BINARY_DIR "${wrapper_build_dir}"
    DOWNLOAD_COMMAND ""
    CMAKE_ARGS
        ${common_args}
        "-DITK_DIR:PATH=${itk_build_dir}"
        -DITK_SPLINE_BUILD_ITK:BOOL=OFF
        "-DITK_SPLINE_NATIVE:BOOL=${ITK_SPLINE_NATIVE}"
        "-DITK_SPLINE_REASSOCIATE:BOOL=${ITK_SPLINE_REASSOCIATE}"
        "-DITK_SPLINE_FAST_MATH:BOOL=${ITK_SPLINE_FAST_MATH}"
        "-DCMAKE_INSTALL_PREFIX:PATH=${CMAKE_INSTALL_PREFIX}"
    BUILD_ALWAYS TRUE
    DEPENDS itk
)

if(CMAKE_GENERATOR MATCHES "Makefiles|Ninja")
    ExternalProject_Add_Step(itk_spline_wrapper compile_commands
        COMMAND "${CMAKE_COMMAND}" -E copy_if_different
            "${wrapper_build_dir}/compile_commands.json"
            "${CMAKE_BINARY_DIR}/compile_commands.json"
        DEPENDEES configure
        DEPENDERS build
    )
endif()

# ExternalProject installs the bridge during its build. Keep an install target
# for the Rust cmake crate, which invokes that target rather than ALL_BUILD.
install(CODE "")
