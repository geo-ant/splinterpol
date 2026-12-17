#[cfg(not(feature = "itk"))]
fn main() {}

#[cfg(feature = "itk")]
fn main() {
    println!("cargo:rerun-if-changed=cpp/CMakeLists.txt");
    println!("cargo:rerun-if-changed=cpp/CompilerOptions.cmake");
    println!("cargo:rerun-if-changed=cpp/Superbuild.cmake");
    println!("cargo:rerun-if-changed=cpp/spline.cpp");
    println!("cargo:rerun-if-changed=cpp/spline.h");
    for variable in [
        "ITK_DIR",
        "CMAKE_PREFIX_PATH",
        "ITK_SPLINE_BUILD_ITK",
        "ITK_SPLINE_NATIVE",
        "ITK_SPLINE_REASSOCIATE",
        "ITK_SPLINE_FAST_MATH",
    ] {
        println!("cargo:rerun-if-env-changed={variable}");
    }

    bindgen::Builder::default()
        .header("cpp/spline.h")
        .allowlist_type("ItkImage[12]d_f64")
        .allowlist_type("ItkSplineInterpolator[12]d_f64")
        .allowlist_function("ItkImage[12]d_.*")
        .allowlist_function("ItkSplineInterpolator[12]d_f64_.*")
        .parse_callbacks(Box::new(bindgen::CargoCallbacks::new()))
        .generate()
        .expect("failed to generate ITK spline bindings")
        .write_to_file(
            std::path::PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("bindings.rs"),
        )
        .expect("failed to write ITK spline bindings");

    let mut config = cmake::Config::new("cpp");
    if let Some(directory) = std::env::var_os("ITK_DIR") {
        config.define("ITK_DIR", directory);
    }
    // Set the default explicitly so a previous Cargo build cannot cache ON.
    config.define(
        "ITK_SPLINE_REASSOCIATE",
        std::env::var_os("ITK_SPLINE_REASSOCIATE").unwrap_or_else(|| "OFF".into()),
    );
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
