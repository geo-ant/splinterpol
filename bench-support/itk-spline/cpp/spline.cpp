#include "spline.h"
#include "itkSize.h"
#include <itkBSplineDecompositionImageFilter.h>
#include <itkImage.h>

#ifdef __cplusplus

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
typename itk::Image<double, N>::Pointer *create_image(T const *const data,
                                                      itk::Size<N> dims) {
  using Img = itk::Image<T, N>;

  // NOTE: this is a bit annoying because I'm heap allocating a smart pointer
  //  which is two levels of indirection. I don't know if there's a better
  //  way to do that. I could maybe try Img::Pointer sized array of bytes (or a
  //  void* because smart ptr is actually pointer size) as the handle in the
  //  image data types for the C-interface and check here that
  //  the size and alignment of the types are the same. Not sure if that's a
  //  wise idea...
  try {
    auto ptr = new typename Img::Pointer(Img::New());
    if (!ptr) {
      return nullptr;
    }
    ptr->SetRegions(dims);
    ptr->Allocate();
  } catch (...) {
    return nullptr;
  }
}

template <typename T, size_t N>
void *destroy_image(typename itk::Image<T, N>::Pointer *&ptr) {
  if (ptr) {
    delete ptr;
    ptr = nullptr;
  }
}
#endif

EXTERNC bool ItkImageF64_create(struct ItkImage1d *handle,
                                double const *const data) {

  return true;
}

EXTERNC bool
ItkSplineInterpolatorF64_new2d(struct ItkSplineInterpolator_f64 *interp,
                               double const *const image, std::size_t width,
                               std::size_t height) {

  // must be null, just to be safe
  if (interp->handle) {
    return false;
  }

  return true;
}

EXTERNC void
ItkSplineInterpolator_f64_destroy(struct ItkSplineInterpolator_f64 *interp) {
  if (interp) {
    if (interp->dims == 1) {
      // TODO
    } else if (interp->dims == 2) {
      // TODO
    } else {
      // should not happen
    }
  }
}
