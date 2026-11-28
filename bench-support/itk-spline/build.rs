#[cfg(not(feature = "itk"))]
fn main() {}

#[cfg(feature = "itk")]
fn main() {
    println!("cargo:rerun-if-changed=cpp/CMakeLists.txt");
    println!("cargo:rerun-if-changed=cpp/CompilerOptions.cmake");
    println!("cargo:rerun-if-changed=cpp/Superbuild.cmake");
    println!("cargo:rerun-if-changed=cpp/spline.cpp");
    for variable in [
        "ITK_DIR",
        "CMAKE_PREFIX_PATH",
        "ITK_SPLINE_BUILD_ITK",
        "ITK_SPLINE_NATIVE",
        "ITK_SPLINE_FAST_MATH",
    ] {
        println!("cargo:rerun-if-env-changed={variable}");
    }

    let mut config = cmake::Config::new("cpp");
    if let Some(directory) = std::env::var_os("ITK_DIR") {
        config.define("ITK_DIR", directory);
    }
    for option in [
        "ITK_SPLINE_BUILD_ITK",
        "ITK_SPLINE_NATIVE",
        "ITK_SPLINE_FAST_MATH",
    ] {
        if let Some(value) = std::env::var_os(option) {
            config.define(option, value);
        }
    }
    let destination = config.build();

    println!(
        "cargo:rustc-link-search=native={}",
        destination.join("lib").display()
    );
    // The bridge is shared so CMake handles its ITK and C++ runtime dependencies.
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        println!(
            "cargo:rustc-link-search=native={}",
            destination.join("bin").display()
        );
    }
    println!("cargo:rustc-link-lib=dylib=itk_spline_shim");
}
