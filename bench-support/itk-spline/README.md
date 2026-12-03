# ITK benchmark support

* Thin C++ wrapper for comparing splinterpol against ITK. No interpolation code yet.
* Without the `itk` feature this crate is empty and doesn't build or link ITK.
* If `ITK_DIR` isn't set, CMake clones ITK at the `v5.4.8` Git tag and builds
  `ITKImageFunction` and its dependencies. The checkout and compiled libraries
  stay in the build directory and are reused on subsequent builds. The pinned
  checkout isn't refreshed from GitHub on every build.
* This uses the `ExternalProject` superbuild described in section 2.5 of the
  [ITK Software Guide](https://itk.org/ItkSoftwareGuide.pdf).
* The downloaded ITK libraries are static and built with position-independent
  code, so they can be linked into the shared bridge.

To configure and build directly from the splinterpol directory:

```sh
cmake -S bench-support/itk-spline/cpp -B bench-support/itk-spline/cpp/build \
  -DCMAKE_BUILD_TYPE=Release \
  -DITK_SPLINE_NATIVE=ON
cmake --build bench-support/itk-spline/cpp/build --parallel 4
```

The first build takes longer because it builds ITK. The bridge is installed
under `build/install` by default. With Makefiles or Ninja, the bridge's
`compile_commands.json` is copied to the top-level build directory.

Cargo can also drive the whole build:

```sh
ITK_SPLINE_NATIVE=ON \
cargo build --manifest-path bench-support/itk-spline/Cargo.toml --features itk --release
```

To reuse an existing ITK installation or build, set `ITK_DIR` to the directory
containing `ITKConfig.cmake` (`-DITK_DIR=...` for direct CMake builds).
`ITK_SPLINE_BUILD_ITK=OFF` disables downloading and requires CMake to find ITK.

The CMake build follows Cargo's profile, so `--release` and `cargo bench` build
the bridge in release mode. `ITK_SPLINE_NATIVE` defaults to `ON` and enables
`-march=native` with GCC/Clang, or `/arch:AVX2` with MSVC on x86, only for the
`Release` configuration. Debug builds don't get these native flags.
FMA contraction is enabled with GCC/Clang and MSVC 2022 or newer.
`ITK_SPLINE_REASSOCIATE` defaults to `ON` and permits reassociation in
GCC/Clang `Release` builds. Set `ITK_SPLINE_REASSOCIATE=OFF` in the Cargo
environment or pass `-DITK_SPLINE_REASSOCIATE=OFF` to CMake for the baseline
with FMA contraction alone.
`ITK_SPLINE_FAST_MATH=ON` additionally enables
`-ffast-math` or `/fp:fast`. For a downloaded ITK build, these options apply to ITK
as well as the bridge. They don't change an existing installation supplied via
`ITK_DIR`.

The bridge is a shared library. Cargo supplies its library search directory when
running tests and benchmarks. Running an executable directly may require adding
the bridge and ITK library directories to `LD_LIBRARY_PATH` (Linux),
`DYLD_LIBRARY_PATH` (macOS), or `PATH` (Windows).
