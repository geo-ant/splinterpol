#include "spline.h"
#include <algorithm>
#include <cstdint>
#include <itkBSplineDecompositionImageFilter.h>
#include <itkImage.h>
#include <itkImageBufferRange.h>
#include <itkSize.h>

#include <array>
#include <cstddef>

template <typename T> using Image1d = itk::Image<T, 1>;
template <typename T> using Image2d = itk::Image<T, 2>;

template <typename T>
using Prefilter1d =
    itk::BSplineDecompositionImageFilter<Image1d<T>, Image1d<T>>;
template <typename T>
using Prefilter2d =
    itk::BSplineDecompositionImageFilter<Image2d<T>, Image2d<T>>;

template <typename T, size_t N>
typename itk::Image<double, N>::Pointer create_image(T const *const data,
                                                     itk::Size<N> dims) {
  using Img = itk::Image<T, N>;

  try {
    auto ptr = Img::New();
    if (!ptr) {
      return nullptr;
    }
    ptr->SetRegions(dims);
    ptr->Allocate();

    itk::ImageBufferRange<Img> pixels(*ptr);
    std::size_t count = 1;
    for (size_t idx = 0; idx < N; ++idx) {
      count *= dims[idx];
    }

    std::copy_n(data, count, pixels.begin());

    return ptr;
  } catch (...) {
    return nullptr;
  }
}

template <typename T, size_t N>
using Decomposition =
    itk::BSplineDecompositionImageFilter<itk::Image<T, N>, itk::Image<T, N>>;

template <typename T, size_t N>
typename Decomposition<T, N>::Pointer
create_decomposition(typename itk::Image<T, N>::Pointer img,
                     uint8_t spline_order) {
  try {
    auto decomp = Decomposition<T, N>::New();
    if (!decomp) {
      return nullptr;
    }

    decomp->SetSplineOrder(spline_order);
    decomp->SetInput(img);
    // I think that makes it so that the new update doesn't always reallocate
    decomp->SetReleaseDataBeforeUpdateFlag(false);

    // and I think that helps us to preallocate the output before calling
    // modified and update
    auto output = decomp->GetOutput();
    output->SetRequestedRegionToLargestPossibleRegion();
    output->SetBufferedRegion(output->GetRequestedRegion());
    output->Allocate();

    return decomp;
  } catch (...) {
    return nullptr;
  }
}

EXTERNC bool ItkImageF64_create(struct ItkImage1d *handle,
                                double const *const data) {

  return true;
}

TODO
* create image as pointer C api
* create interpolator _with_image using this image pointer
* this is because the api below is fine for the coeff and interpolation tests
  becaues the interpolator is created on the outside which copies the data into
  the image.
  But for the end2end test we want to create the image (which requires copying
                                                        the the data on the outside)


EXTERNC bool
ItkSplineInterpolator2d_f6_create(struct ItkSplineInterpolator2D_f64 *interp,
                               // 1-5 allowed
                               uint8_t const spline_order,
                               // data in row major layout
                               double const *const data, std::size_t width,
                               std::size_t height) {

  // interp must not be null, but its handle must be
  if (!interp || interp->handle) {
    return false;
  }

  try {
    auto image = create_image<double, 2>(data, {width, height});
    // NOTE: this is a bit annoying because I'm heap allocating a smart pointer
    //  which is two levels of indirection. I don't know if there's a better
    //  way to do that. I could maybe try Decomposition::Pointer sized array of bytes (or
    //  a void* because smart ptr is actually pointer size) as the handle in the
    //  image data types for the C-interface and check here that
    //  the size and alignment of the types are the same. Not sure if that's a
    //  wise idea...
    auto decomp_ptr = new typename Decomposition<double, 2>::Pointer(
        create_decomposition<double, 2>(image, spline_order));

    if (!decomp_ptr) {
      return false;
    }

    interp->handle = decomp_ptr;

    return true;
  } catch (...) {
    return false;
  }
}

EXTERNC void
ItkSplineInterpolator2d_f64_destroy(struct ItkSplineInterpolator2D_f64 *interp) {
  if (interp && interp->handle) {
    delete reinterpret_cast<Decomposition<double,2>>()
  }
}
