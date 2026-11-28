#include "spline.h"
#include <cstddef>
#include <itkBSplineDecompositionImageFilter.h>
#include <itkImage.h>

#ifdef __cplusplus

#endif

EXTERNC bool ItkSplineInterpolatorF64_new2d(struct ItkSplineInterpolator_f64 *interp,
                                  double const *const image, std::size_t width, std::size_t height) {

  // must be null, just to be safe
  if (interp->handle) {
    return false;
  }

  return true;
}

EXTERNC void ItkSplineInterpolator_f64_destroy(
    struct ItkSplineInterpolator_f64 *interp) {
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
