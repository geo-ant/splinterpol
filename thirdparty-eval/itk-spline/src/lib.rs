//! Minimal C bindings for benchmarking ITK spline interpolation.
#![cfg(feature = "itk")]

use std::ptr::null_mut;

use crate::bindings::ItkSplineInterpolator2d_f64_interp_multi;

#[allow(
    dead_code,
    non_camel_case_types,
    non_snake_case,
    non_upper_case_globals
)]
mod bindings {
    include!(concat!(env!("OUT_DIR"), "/bindings.rs"));
}

/// error type
#[derive(Debug)]
pub struct Error(&'static str);

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Error: {}", self.0)
    }
}

impl std::error::Error for Error {}

pub type Coord2d = bindings::Coord2d_f64;

#[derive(Debug)]
/// 2D float64 itk image
///
/// ## Boundary Conditions
///
/// The documentation of ITK states that ITK uses mirror boundary condidtions,
/// which translates to whole-symmetric boundary conditions in splinterpol:
///
/// https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1BSplineDecompositionImageFilter.html#details
pub struct ItkImage2d {
    inner: bindings::ItkImage2d_f64,
}

impl ItkImage2d {
    /// copy the row major image data into an itk image structure
    pub fn new(data: &[f64], width: usize, height: usize) -> Result<Self, Error> {
        let mut inner = bindings::ItkImage2d_f64 { handle: null_mut() };
        if width.checked_mul(height) != Some(data.len()) {
            return Err(Error("incorrect dims"));
        }

        unsafe {
            if !bindings::ItkImage2d_f64_create(&mut inner, data.as_ptr(), width, height) {
                return Err(Error("failed to create image"));
            }
        }
        Ok(Self { inner })
    }
}

impl Drop for ItkImage2d {
    fn drop(&mut self) {
        unsafe {
            bindings::ItkImage2d_f64_destroy(&mut self.inner);
        }
    }
}

/// thin wrapper around the 1D image type of itk
pub struct ItkImage1d {
    inner: bindings::ItkImage1d_f64,
}

impl Drop for ItkImage1d {
    fn drop(&mut self) {
        unsafe {
            bindings::ItkImage1d_f64_destroy(&mut self.inner);
        }
    }
}

impl ItkImage1d {
    /// copy the data into the image
    pub fn new(data: &[f64]) -> Result<Self, Error> {
        let mut inner = bindings::ItkImage1d_f64 { handle: null_mut() };
        unsafe {
            if !bindings::ItkImage1d_f64_create(&mut inner, data.as_ptr(), data.len()) {
                return Err(Error("failed to create image"));
            }
        }
        Ok(Self { inner })
    }
}

/// 2d interpolator. Computing coefficients must be done manually
/// at least once before using it for interpolation
pub struct ItkSplineInterpolator2d<'a> {
    inner: bindings::ItkSplineInterpolator2d_f64,
    #[expect(dead_code)]
    image: &'a ItkImage2d,
}

impl<'a> ItkSplineInterpolator2d<'a> {
    /// just prepares the downstream processing but does not yet calculate the
    /// coefficients!
    pub fn new(spline_order: u8, image: &'a ItkImage2d) -> Result<Self, Error> {
        let mut inner = bindings::ItkSplineInterpolator2d_f64 { state: null_mut() };

        unsafe {
            if !bindings::ItkSplineInterpolator2d_f64_create(&mut inner, spline_order, image.inner)
            {
                return Err(Error("failed creating interpolator 2d"));
            }
        }

        Ok(Self { inner, image })
    }

    /// compute the actual spline coefficients. This has to be done manually
    /// before using this for interpolation
    pub fn compute_coefficients(&mut self) -> Result<(), Error> {
        unsafe {
            if !bindings::ItkSplineInterpolator2d_f64_compute_coefficients(self.inner) {
                return Err(Error("computing coefficients failed"));
            }
        }
        Ok(())
    }

    /// interpolate at the given multiple sites
    pub fn interp_multi(&mut self, sites: &[Coord2d], out: &mut [f64]) -> Result<(), Error> {
        if sites.len() != out.len() {
            return Err(Error("sites and output length don't match"));
        }

        unsafe {
            if !ItkSplineInterpolator2d_f64_interp_multi(
                self.inner,
                sites.as_ptr(),
                sites.len(),
                out.as_mut_ptr(),
            ) {
                return Err(Error("error interpolating"));
            }
        }
        Ok(())
    }
}

impl<'a> Drop for ItkSplineInterpolator2d<'a> {
    fn drop(&mut self) {
        unsafe {
            bindings::ItkSplineInterpolator2d_f64_destroy(&mut self.inner);
        }
    }
}

/// 1d interpolator. Computing coefficients must be done manually
/// at least once before using it for interpolation
pub struct ItkSplineInterpolator1d<'a> {
    inner: bindings::ItkSplineInterpolator1d_f64,
    #[expect(dead_code)]
    image: &'a ItkImage1d,
}

impl<'a> Drop for ItkSplineInterpolator1d<'a> {
    fn drop(&mut self) {
        unsafe {
            bindings::ItkSplineInterpolator1d_f64_destroy(&mut self.inner);
        }
    }
}

impl<'a> ItkSplineInterpolator1d<'a> {
    /// just prepares the downstream processing but does not yet calculate the
    /// coefficients!
    pub fn new(spline_order: u8, image: &'a ItkImage1d) -> Result<Self, Error> {
        let mut inner = bindings::ItkSplineInterpolator1d_f64 { state: null_mut() };

        unsafe {
            if !bindings::ItkSplineInterpolator1d_f64_create(&mut inner, spline_order, image.inner)
            {
                return Err(Error("failed creating interpolator 1d"));
            }
        }

        Ok(Self { inner, image })
    }

    /// compute the actual spline coefficients. This has to be done manually
    /// before using this for interpolation
    pub fn compute_coefficients(&mut self) -> Result<(), Error> {
        unsafe {
            if !bindings::ItkSplineInterpolator1d_f64_compute_coefficients(self.inner) {
                return Err(Error("computing coefficients failed"));
            }
        }
        Ok(())
    }

    /// interpolate at the given multiple sites
    pub fn interp_multi(&mut self, sites: &[f64], out: &mut [f64]) -> Result<(), Error> {
        if sites.len() != out.len() {
            return Err(Error("sites and output length don't match"));
        }

        unsafe {
            if !bindings::ItkSplineInterpolator1d_f64_interp_multi(
                self.inner,
                sites.as_ptr(),
                sites.len(),
                out.as_mut_ptr(),
            ) {
                return Err(Error("error interpolating"));
            }
        }
        Ok(())
    }
}
