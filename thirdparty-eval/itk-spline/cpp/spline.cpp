#include "spline.h"
#include <algorithm>
#include <cstdint>
#include <itkBSplineDecompositionImageFilter.h>
#include <itkBSplineResampleImageFunction.h>
#include <itkImage.h>
#include <itkImageBufferRange.h>
#include <itkSize.h>

#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>

// sorry this is a fucking mess, but I stuck all the cpp "backend" code in there
// so I can just write super slim C wrappers around it and don't have to
// duplicate that much code.
namespace internal {

template <typename T, size_t N>
using Resampler = itk::BSplineResampleImageFunction<itk::Image<T, N>, T>;

template <typename T, size_t N>
using Decomposition =
    itk::BSplineDecompositionImageFilter<itk::Image<T, N>, itk::Image<T, N>>;

template <typename T, size_t N> struct InterpolatorState {
  typename Decomposition<T, N>::Pointer decomp;
  typename Resampler<T, N>::Pointer resampler;
};

template <typename T, size_t N>
typename Decomposition<T, N>::Pointer static create_decomposition(
    typename itk::Image<T, N>::Pointer img, uint8_t spline_order) {
  auto decomp = Decomposition<T, N>::New();
  if (!decomp) {
    return nullptr;
  }

  decomp->SetSplineOrder(spline_order);
  decomp->SetInput(img);
  // I think that makes it so that the output isn't deleted before the update
  // so we can reuse the buffer
  decomp->SetReleaseDataBeforeUpdateFlag(false);

  // this should allocate the internal buffers, so that the actual
  // later calls to update don't have to reallocate.
  decomp->UpdateOutputInformation();
  auto output = decomp->GetOutput();
  output->SetRequestedRegionToLargestPossibleRegion();
  output->SetBufferedRegion(output->GetRequestedRegion());
  output->Allocate();

  return decomp;
}

template <typename T, size_t N>
static typename itk::Image<T, N>::Pointer create_image(T const *const data,
                                                       itk::Size<N> dims) {
  using Img = itk::Image<T, N>;

  if (!data) {
    return nullptr;
  }

  // just some paranoid extra safety
  const auto max_pixels = std::min<std::uintmax_t>(
      std::numeric_limits<typename Img::OffsetValueType>::max(),
      std::numeric_limits<std::size_t>::max() / sizeof(T));

  std::size_t count = 1;
  for (std::size_t i = 0; i < N; ++i) {
    const auto dim = dims[i];
    if (dim == 0 || dim > max_pixels / count) {
      return nullptr;
    }
    count *= dim;
  }

  try {
    auto ptr = Img::New();
    if (!ptr) {
      return nullptr;
    }
    ptr->SetRegions(dims);
    ptr->Allocate();

    itk::ImageBufferRange<Img> pixels(*ptr);
    std::copy_n(data, count, pixels.begin());

    return ptr;
  } catch (...) {
    return nullptr;
  }
}

// TODO
// * create image as pointer C api
// * create interpolator _with_image using this image pointer
// * this is because the api below is fine for the coeff and interpolation tests
//   becaues the interpolator is created on the outside which copies the data
//   into the image. But for the end2end test we want to create the image (which
//   requires copying
//                                                         the the data on the
//                                                         outside)

template <typename T, size_t N>
static bool ItkImage_create_impl(void *&handle, T const *const data,
                                 itk::Size<N> size) {

  if (handle) {
    return false;
  }

  try {
    auto image_ptr = create_image<T, N>(data, size);
    if (!image_ptr) {
      return false;
    }
    handle = new typename itk::Image<T, N>::Pointer(std::move(image_ptr));
    return true;
  } catch (...) {
    return false;
  }
}

template <typename T, size_t DIM>
static void *ItkSplineInterpolatorNd_create_impl( // 1-5 allowed
    uint8_t const spline_order, void *image_handle) {

  static_assert(DIM == 1 || DIM == 2, "dimension must be either 1 or 2");

  // interp must not be null, but its handle must be
  if (!image_handle) {
    return nullptr;
  }

  try {
    auto image_ptr =
        *static_cast<typename itk::Image<T, DIM>::Pointer *>(image_handle);
    // NOTE: this is a bit annoying because I'm heap allocating a smart pointer
    //  which is two levels of indirection. I don't know if there's a better
    //  way to do that. I could maybe try Decomposition::Pointer sized array of
    //  bytes (or a void* because smart ptr is actually pointer size) as the
    //  handle in the image data types for the C-interface and check here that
    //  the size and alignment of the types are the same. Not sure if that's a
    //  wise idea...
    auto decomp =
        internal::create_decomposition<T, DIM>(image_ptr, spline_order);

    if (!decomp) {
      return nullptr;
    }

    auto resampler = internal::Resampler<T, DIM>::New();
    resampler->SetSplineOrder(decomp->GetSplineOrder());
    // this is good only for single threaded processing
    resampler->SetNumberOfWorkUnits(1);
    // NOTE I'm not sure this is 100% correct, but it should be the fastest,
    // which is to put the output image into the interpolator here rather than
    // only after the update, even though the coefficients aren't yet
    // calculated. Hopefully the interpolator reads the current image at the
    // time when performing the interpolation
    resampler->SetInputImage(decomp->GetOutput());

    return new internal::InterpolatorState<T, DIM>{decomp, resampler};
  } catch (...) {
    return nullptr;
  }
}

template <typename T, size_t DIM>
static bool ItkSplineInterpolatorNd_compute_coefficients_impl(void *state) {
  if (!state) {
    return false;
  }

  auto pstate = static_cast<internal::InterpolatorState<T, DIM> *>(state);
  try {
    // I think this only works because we're fixing input and output already
    pstate->decomp->UpdateOutputData(pstate->decomp->GetOutput());
  } catch (...) {
    return false;
  }

  return true;
}

template <typename T, size_t DIM> struct InterpolationSite {
  static_assert(
      DIM == 1 || (DIM == 2 && std::is_same_v<T, double>),
      "No interpolation coordinate type for this scalar and dimension");
  using type = std::conditional_t<DIM == 1, T, Coord2d_f64>;
};

template <typename T, size_t DIM>
static bool ItkSplineInterpolatorNd_interp_multi_impl(
    void *state, typename InterpolationSite<T, DIM>::type const *const sites,
    size_t const num_sites, T *const out_values) {
  if (!state || !out_values || !sites) {
    return false;
  }

  auto pstate = static_cast<internal::InterpolatorState<T, DIM> *>(state);

  typename internal::Resampler<T, DIM>::ContinuousIndexType interp_idx;

  for (size_t j = 0; j < num_sites; ++j) {
    if constexpr (DIM == 1) {
      interp_idx[0] = sites[j];
    } else {
      interp_idx[0] = sites[j].col;
      interp_idx[1] = sites[j].row;
    }

#ifndef NDEBUG
    if (!pstate->resampler->IsInsideBuffer(interp_idx)) {
      return false;
    }
#endif

    // the thread id makes it so that the work buffer from the
    // number of work units creates above is reused.
    // This should allow ITK to avoid useless allocations
    out_values[j] = pstate->resampler->EvaluateAtContinuousIndex(interp_idx, 0);
  }

  return true;
}

} // namespace internal

EXTERNC bool ItkImage2d_f64_create(struct ItkImage2d_f64 *img,
                                   double const *data, size_t width,
                                   size_t height) {
  if (!img) {
    return false;
  }
  return internal::ItkImage_create_impl<double, 2>(img->handle, data,
                                                   {width, height});
}

EXTERNC void ItkImage2d_f64_destroy(struct ItkImage2d_f64 *img) {
  if (img) {
    delete static_cast<itk::Image<double, 2>::Pointer *>(img->handle);
    img->handle = nullptr;
  }
}

EXTERNC bool ItkImage1d_f64_create(struct ItkImage1d_f64 *img,
                                   double const *data, size_t len) {
  if (!img) {
    return false;
  }
  return internal::ItkImage_create_impl<double, 1>(img->handle, data, {len});
}

EXTERNC void ItkImage1d_f64_destroy(struct ItkImage1d_f64 *img) {
  if (img) {
    delete static_cast<itk::Image<double, 1>::Pointer *>(img->handle);
    img->handle = nullptr;
  }
}

EXTERNC bool
ItkSplineInterpolator2d_f64_create(struct ItkSplineInterpolator2d_f64 *interp,
                                   // 1-5 allowed
                                   uint8_t const spline_order,
                                   struct ItkImage2d_f64 image) {
  if (!interp || interp->state) {
    return false;
  }

  void *const state = internal::ItkSplineInterpolatorNd_create_impl<double, 2>(
      spline_order, image.handle);
  if (!state) {
    return false;
  }

  interp->state = state;
  return true;
}

EXTERNC bool
ItkSplineInterpolator1d_f64_create(struct ItkSplineInterpolator1d_f64 *interp,
                                   // 1-5 allowed
                                   uint8_t const spline_order,
                                   struct ItkImage1d_f64 image) {
  if (!interp || interp->state) {
    return false;
  }

  void *const state = internal::ItkSplineInterpolatorNd_create_impl<double, 1>(
      spline_order, image.handle);
  if (!state) {
    return false;
  }

  interp->state = state;
  return true;
}

EXTERNC bool ItkSplineInterpolator2d_f64_compute_coefficients(
    struct ItkSplineInterpolator2d_f64 interp) {

  return internal::ItkSplineInterpolatorNd_compute_coefficients_impl<double, 2>(
      interp.state);
}

EXTERNC bool ItkSplineInterpolator1d_f64_compute_coefficients(
    struct ItkSplineInterpolator1d_f64 interp) {

  return internal::ItkSplineInterpolatorNd_compute_coefficients_impl<double, 1>(
      interp.state);
}

EXTERNC bool ItkSplineInterpolator2d_f64_interp_multi(
    struct ItkSplineInterpolator2d_f64 const interp,
    struct Coord2d_f64 const *const sites, size_t const num_sites,
    double *const out_values) {

  return internal::ItkSplineInterpolatorNd_interp_multi_impl<double, 2>(
      interp.state, sites, num_sites, out_values);
}

EXTERNC bool ItkSplineInterpolator1d_f64_interp_multi(
    struct ItkSplineInterpolator1d_f64 interp, double const *sites,
    size_t num_sites, double *out_values) {
  return internal::ItkSplineInterpolatorNd_interp_multi_impl<double, 1>(
      interp.state, sites, num_sites, out_values);
}

EXTERNC void ItkSplineInterpolator2d_f64_destroy(
    struct ItkSplineInterpolator2d_f64 *interp) {
  if (interp && interp->state) {
    delete static_cast<internal::InterpolatorState<double, 2> *>(interp->state);
    interp->state = nullptr;
  }
}

EXTERNC void ItkSplineInterpolator1d_f64_destroy(
    struct ItkSplineInterpolator1d_f64 *interp) {
  if (interp && interp->state) {
    delete static_cast<internal::InterpolatorState<double, 1> *>(interp->state);
    interp->state = nullptr;
  }
}
