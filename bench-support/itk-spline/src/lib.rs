//! Minimal C bindings for benchmarking ITK spline interpolation.
#![cfg(feature = "itk")]

#[allow(
    dead_code,
    non_camel_case_types,
    non_snake_case,
    non_upper_case_globals
)]
mod bindings {
    include!(concat!(env!("OUT_DIR"), "/bindings.rs"));
}

// TODO: add the Rust wrapper around the C interface.
