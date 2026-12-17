#![doc=include_str!("../README.md")]
//!
//! ## Accuracy
//!
//! The coefficient calculation methods take a parameter `epsilon`, which determines
//! the _relative accuracry_ of how faithfully the function values are reproduced
//! _on the sample grid_. That means for a given epsilon, the maximum error will
//! be less than `epsilon * f_absmax`, where `f_absmax` is the biggest absolute
//! function value, see also [here](inplace::coefficients::coefficients2d) for
//! more documentation. This inequality holds for `epsilon` as low a `1e-12`
//! (for `f64` values), but after that this strict guarantee breaks down due to
//! floating point errors.
//!
//! **NOTE**: this _doesn't_ give us the _interpolation_ accuracy between grid
//! points which is determined much more by how faithfully the splines can
//! approximate the true underlying function.
//!
//! [ITK](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1BSplineDecompositionImageFilter.html)
//! uses a very similar approximation as `splinterpol` but it doesn't make it
//! configurable. [Intel MKL](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2026-2/data-fitting-usage-examples.html#C-EXAMPLE-OF-CUBIC-SPLINE-BASED-INTERPOLATION)
//! and [interpn](https://docs.rs/interpn/latest/interpn/multibspline/regular/struct.MultiBsplineRegular.html)
//! do not use approximations in their interpolation conditions and can thus
//! deliver more exact results at the expense of significantly higher calculation
//! times for the coefficients (than _this_ crate).
//!
//! ## Runtime Benchmarks
//!
//! The following results are representative excerpts of the benchmark suite
//! distributed with this crate. I encourage anyone to run the benchmarks themselves.
//! All benchmarks compare **single-threaded** implementations only using **cubic splines**.
//! They were run on a Desktop PC with a modern and decently powerful x64 processor
//! as well as a 5 year old Android tablet with a mobile aarch64 processor running termux.
//! The following benchmarks were run:
//!
//! * **Coefficient Generation**: Precompute the coefficients for a given workload.
//! * **Interpolation**: Perform interpolation at random floating point coordinates
//!   for the workload. The number of coordinates on which to interpolate is the
//!   same as the original workload size.
//!
//! This crate is benchmarked against [Intel MKL 2026.2](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl-download.html),
//! [ITK 5.4.8](https://itk.org/), and [interpn 0.11.2](https://crates.io/crates/interpn).
//! MKL only supports 1D workloads and [Intel processors](https://www.intel.com/content/www/us/en/developer/articles/system-requirements/oneapi-math-kernel-library-system-requirements.html),
//! while the other libraries are platform-independent.
//!
//! Boundary condtitions for MKL and ITK libraries were matched to the whole-symmetric
//! boundary condition in this crate. The interpn crate uses a different boundary
//! condition that cannot be configured.
//!
//! All benchmarks use `f64` precision and splinterpol uses blocking of `8`, or
//! `8x8` respectively. The somewhat weird data size of `127` and `4097` is due
//! to cache effects making the measurements more noisy in the `4096` case but
//! it doesn't change how the libraries compare to each other.
//!
//! ### TL;DR
//!
//! * `splinterpol` beats `interpn` and `ITK` for both coefficient calculation
//!   and interpolation on the tested workloads, making it the fastest
//!   for end-to-end workloads.
//! * `splinterpol` is much faster at coefficient calculation than MKL and still competitive
//!   but measurably slower in the interpolation workload. Still, for the same-size
//!   end-to-end workload splinterpol beats MKL due to the fact that the coefficient
//!   calculation is so much faster.
//!
//! ### Desktop PC: Intel Core Ultra 7 155H
//!
//! #### Commands
//!
//! These are the commands I used to run the benchmarks on my machine. Benchmarks
//! were pinned on processor 3.
//!
//! ```sh
//! RUSTFLAGS="-C target-cpu=native -C target-feature=+fma" taskset -c 3 cargo bench --bench coefficients --features "fma,interpn/fma,__compare_mkl,__compare_itk" -- '/(127|4097|127x127|4097x4097)$'
//! RUSTFLAGS="-C target-cpu=native -C target-feature=+fma" taskset -c 3 cargo bench --bench interpolation --features "fma,interpn/fma,__compare_mkl,__compare_itk" -- '/(127|4097|127x127|4097x4097)$'
//! ```
//!
//! #### 1D coefficient generation
//!
//! | Backend     | Time for 127 samples | Time for 4097 samples |
//! | ----------- | -------------------: | --------------------: |
//! | splinterpol | **0.1015 us**        | **2.728 us**          |
//! | interpn     | 0.7306 us            | 23.92 us              |
//! | ITK         | 0.8922 us            | 26.5 us               |
//! | Intel MKL   | 0.7237 us            | 27.48 us              |
//!
//! #### 2D coefficient generation
//!
//! | Backend     | Time for 127x127 grid | Time for 4097x4097 grid |
//! | ----------- | --------------------: | ----------------------: |
//! | splinterpol | **46.55 us**          | **106.9 ms**            |
//! | interpn     | 185.4 us              | 265.4 ms                |
//! | ITK         | 200 us                | 277.5 ms                |
//!
//! #### 1D interpolation with precomputed coefficients
//!
//! | Backend     | Time for 127 samples | Time for 4097 samples |
//! | ----------- | -------------------: | --------------------: |
//! | splinterpol | 0.2917 us            | 9.194 us              |
//! | interpn     | 0.9099 us            | 28.4 us               |
//! | ITK         | 1.565 us             | 50.79 us              |
//! | Intel MKL   | **0.2413 us**        | **6.405 us**          |
//!
//! #### 2D interpolation with precomputed coefficients
//!
//! | Backend     | Time for 127x127 grid | Time for 4097x4097 grid |
//! | ----------- | --------------------: | ----------------------: |
//! | splinterpol | **200.7 us**          | **1.216 s**             |
//! | interpn     | 381.6 us              | 1.513 s                 |
//! | ITK         | 536.1 us              | 3.115 s                 |
//!
//!
//! ### Xiaomi Pad 5: Qualcomm Snapdragon 860, CPU 5
//!
//! The benchmark process was pinned to logical CPU 5.
//!
//! #### Commands
//!
//! ```sh
//! RUSTFLAGS="-C target-cpu=native" RAYON_NUM_THREADS=1 taskset -c 5 cargo bench --bench coefficients --features "fma,interpn/fma,__compare_itk" -- '/(127|4097|127x127|4097x4097)$' --sample-size 10
//! RUSTFLAGS="-C target-cpu=native" RAYON_NUM_THREADS=1 taskset -c 5 cargo bench --bench interpolation --features "fma,interpn/fma,__compare_itk" -- '/(127|4097|127x127|4097x4097)$' --sample-size 10
//! ```
//!
//! #### 1D coefficient generation
//!
//! | Backend     | Time for 127 samples | Time for 4097 samples |
//! | ----------- | -------------------: | --------------------: |
//! | splinterpol | **0.3839 us**        | **11.56 us**          |
//! | interpn     | 1.732 us             | 56.74 us              |
//! | ITK         | 1.202 us             | 27.03 us              |
//!
//! #### 2D coefficient generation
//!
//! | Backend     | Time for 127x127 grid | Time for 4097x4097 grid |
//! | ----------- | --------------------: | ----------------------: |
//! | splinterpol | **123.9 us**          | **499.5 ms**            |
//! | interpn     | 441.4 us              | 831.5 ms                |
//! | ITK         | 220.4 us              | 702.7 ms                |
//!
//! #### 1D interpolation with precomputed coefficients
//!
//! | Backend     | Time for 127 samples | Time for 4097 samples |
//! | ----------- | -------------------: | --------------------: |
//! | splinterpol | **857.9 ns**         | **27.80 us**          |
//! | interpn     | 3.777 us             | 121.9 us              |
//! | ITK         | 4.062 us             | 131.7 us              |
//!
//! #### 2D interpolation with precomputed coefficients
//!
//! | Backend     | Time for 127x127 grid | Time for 4097x4097 grid |
//! | ----------- | --------------------: | ----------------------: |
//! | splinterpol | **497.1 us**          | **5.673 s**             |
//! | interpn     | 977.9 us              | 5.777 s                 |
//! | ITK         | 1.212 ms              | 12.90 s                 |
//!
//! ## Goals and Non-Goals
//!
//! ### Goals
//!
//! Open goals are ordered very roughly in the order that I want to finish them.
//!
//! * [x] Fast
//! * [x] Friendly user interface
//! * [x] Accurate results
//! * [x] No-std and no-alloc
//! * [x] Safe by default
//! * [ ] Calculate derivatives
//! * [ ] Faster special-purpose interpolation
//!   * [ ] Upscale
//!   * [ ] Shift
//!   * [ ] others ?
//! * [ ] Python release
//! * [ ] Parallel calculations
//! * [ ] Out-of-place calculations
//! * [ ] GPU acceleration
//!
//! ### Non-Goals
//!
//! * N-dimensional interpolation
//! * Basis functions other than splines
//!
//! ## LLM Usage
//!
//! This project is my brainchild and I care about it because I've spent
//! countless hours of _my actual human brain_ making this into the state that it
//! is today. I'm not finished with it by a long shot, but I'm
//! already damn proud of it and I wouldn't care about this project if
//! I'd just prompted an LLM to write it for me.
//!
//! Having said that, I've got net positive use out of LLMs for this project.
//! I've used them e.g. for:
//!
//! * Explaining and rephrasing parts of the Briand and Monasse paper, when
//!   I running into a section I found hard to understand.
//! * Write Python code for pretty printing and rewriting the spline evalulation
//!   function and doing the tedious work of writing the horner chains in Rust
//!   with `fma` instructions. But I've written the actual logic myself using
//!   my own crappy python skills.
//! * Reading through my docs and fixing spelling errors, grammatical goofs,
//!   broken links. But not writing my documentation. I'd like _you_ to read the
//!   docs, and I that's why I owe it to you to write them _myself_.
//! * Writing the build infrastructure for my ITK comparison (`CMakeLists.txt`,
//!   `build.rs`), but not the interpolation code itself.
//!
//! ## Acknowledgements and References
//!
//! * **The B&M paper**: T. Briand & P. Monasse "Theory and Practice of Image
//!   B-Spline Interpolation", [IPOL 2018](https://www.ipol.im/pub/art/2018/221/).
//!   Absolute masterclass on just what it says in the title. Must read.
//! * **interpn**: A brilliant [crate](https://docs.rs/interpn/latest/interpn/)
//!   that inspired much of this interface, as well as the allocation-free
//!   and no-std design. Check out the illuminating [writeup](https://jlogan.dev/blog/#2025-11-10-interpn-fast-interpolation).
#![warn(missing_docs)]
// lesson learned from interpn: needless range loops can sometimes be pretty
// neat for performance
#![allow(clippy::needless_range_loop)]
#![cfg_attr(not(any(test, feature = "std")), no_std)]
#![deny(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::panic_in_result_fn,
    clippy::panicking_unwrap,
    unsafe_code,
    clippy::alloc_instead_of_core
)]

// the `no_std` feature isn't actually used in the code, but it has significance
// for the dependency selection in the toml file. On `no_std` we use the `libm`
// feature of the `num_traits` crate whereas on `std` we use the `std` feature
// of that crate. Since `no_std` is a default feature of _this_ crate, we
// can't simply pass `features = ["std"]` when adding this crate as a dependency
// in a downstream `Cargo.toml` file. That's why we have to pass
// `default-features=false` as well. Hope that clears things up.
#[cfg(all(feature = "std", feature = "no_std"))]
compile_error!(
    "The `std` and `no_std` feature must not be used together. Use `default-features=false` and enable the desired feature explicitly."
);

use core::num::NonZero;

// test the absolute accuracy of this crate's interpolation on a couple
// of test images (from ImageJ/FIJI) against interpn.
#[cfg(test)]
mod interpn_accuracy;

#[cfg(feature = "__bench_internal")]
#[doc(hidden)]
pub mod bench_exports;

pub mod inplace;
pub(crate) mod shared;
pub use shared::ColBlockSize;
pub use shared::Coord;
pub use shared::RowBlockSize;
pub use shared::RowMajor;
pub use shared::UnfinishedCoord;

mod internal;
mod iter_utils;
mod util;

mod sealed;

/// B-Splines for interpolation
pub mod bspline;

#[cfg(test)]
#[macro_use]
mod test_utils;

mod numerics;
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
/// This crate's error type.
pub enum Error {
    /// not enough data to perform the interpolation with the required precision
    NotEnoughData,
    /// no data at all
    NoData,
    /// some given indices or lengths imply out of bounds access to the signal
    OutOfBounds,
    /// data size limits exceeded
    Limits,
    /// internal logic error
    Internal,
    /// data doesn't match the given dimensions
    Dimensions,
    /// overflow occurred
    Overflow,
    /// precision set to a unreasonably small (or forbidden) value
    Precision,
    /// given number is unrepresentable as a float or integer in the
    /// current number type
    Unrepresentable,
}

/// re-export some dependencies with significance for the public interface
/// to this crate
pub mod reexports {
    /// the `num-traits` crate
    pub use num_traits;
}

#[inline(never)]
#[allow(clippy::unwrap_used, missing_docs)]
pub fn blocked_expf64_strided_iter(
    // the pole, -1 < alpha < 0
    alpha: f64,
    signal: &mut [f64],
    stride: NonZero<usize>,
    // NOTE: in theory, this N can be larger than the amount of elements
    // but we're restricting it here
    // TODO: if we want to allow this to be larger, we would have to have
    // temporary storage for the original elements and implement some wraparound,
    // which makes things annoying and complicated I think and defeats the purpose
    // of keeping all this nice and in place. As-is, we can just use one variable
    // for temporary storage.
    // NOTE: in the Briand and Monasse paper N is the truncation INDEX,
    // not the number of elements to be truncated. The element at index N is
    // counted for the initialization.
    truncation_idx: usize,
    boundary_extension: inplace::InplaceBoundaryExtension,
) -> Result<(), Error> {
    let col = iter_utils::BlockedStridedSliceMut::<8, f64>::new(
        signal,
        crate::iter_utils::StridedAccessArgs {
            offset: 0,
            stride,
            count: NonZero::new(signal.len() / stride).unwrap(),
        },
    )
    .ok_or(Error::Dimensions)?;
    // inplace::apply_exponential_filter_in_place_1d(alpha, signal, truncation_idx, boundary_extension)
    inplace::coefficients::apply_exponential_filter_in_place_1d_iter_vector(
        alpha,
        col,
        truncation_idx,
        boundary_extension,
    )
}

#[inline(never)]
#[allow(clippy::unwrap_used, missing_docs)]
pub fn expf64_strided_iter(
    // the pole, -1 < alpha < 0
    alpha: f64,
    signal: &mut [f64],
    stride: NonZero<usize>,
    //NOTE: in theory, this N can be larger than the amount of elements
    // but we're restricting it here
    // TODO: if we want to allow this to be larger, we would have to have
    // temporary storage for the original elements and implement some wraparound,
    // which makes things annoying and complicated I think and defeats the purpose
    // of keeping all this nice and in place. As-is, we can just use one variable
    // for temporary storage.
    // NOTE: in the Briand and Monasse paper N is the truncation INDEX,
    // not the number of elements to be truncated. The element at index N is
    // counted for the initialization.
    truncation_idx: usize,
    boundary_extension: inplace::InplaceBoundaryExtension,
) -> Result<(), Error> {
    let col = iter_utils::StridedSliceMut::new(
        signal,
        crate::iter_utils::StridedAccessArgs {
            offset: 0,
            stride,
            count: NonZero::new(signal.len() / stride).unwrap(),
        },
    )
    .ok_or(Error::Dimensions)?;
    // inplace::apply_exponential_filter_in_place_1d(alpha, signal, truncation_idx, boundary_extension)
    inplace::coefficients::apply_exponential_filter_in_place_1d_iter(
        alpha,
        col,
        truncation_idx,
        boundary_extension,
    )
}
