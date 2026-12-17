# Shared by the ITK build and the bridge.
set(itk_spline_compile_options "")
set(itk_spline_release_options "")

if(MSVC)
    if(ITK_SPLINE_FAST_MATH)
        list(APPEND itk_spline_compile_options /fp:fast)
    elseif(MSVC_VERSION GREATER_EQUAL 1930)
        list(APPEND itk_spline_compile_options /fp:precise /fp:contract)
    endif()
    if(ITK_SPLINE_NATIVE AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|amd64|x86_64|X86|x86)$")
        list(APPEND itk_spline_release_options /arch:AVX2)
    endif()
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    list(APPEND itk_spline_compile_options -ffp-contract=fast)
    if(ITK_SPLINE_FAST_MATH)
        list(APPEND itk_spline_compile_options -ffast-math)
    endif()
    if(ITK_SPLINE_REASSOCIATE)
        list(APPEND itk_spline_release_options
            -fno-signed-zeros
            -fno-trapping-math
            -fassociative-math
        )
    endif()
    if(ITK_SPLINE_NATIVE)
        list(APPEND itk_spline_release_options -march=native)
    endif()
endif()
