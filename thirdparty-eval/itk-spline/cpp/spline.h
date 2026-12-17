#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
#define EXTERNC extern "C"
#else
#define EXTERNC
#endif

struct ItkImage2d_f64 {
  void *handle;
};

struct ItkImage1d_f64 {
  void *handle;
};

struct ItkSplineInterpolator2d_f64 {
  // internal handle
  void *state;
};

struct ItkSplineInterpolator1d_f64 {
  // internal handle
  void *state;
};

struct Coord2d_f64 {
  double row;
  double col;
};

// image 1D/2D
EXTERNC bool ItkImage2d_f64_create(struct ItkImage2d_f64 *img, double const *data,
                               size_t width, size_t height);
EXTERNC void ItkImage2d_f64_destroy(struct ItkImage2d_f64 *img);

EXTERNC bool ItkImage1d_f64_create(struct ItkImage1d_f64 *img, double const *data,
                               size_t len);

EXTERNC void ItkImage1d_f64_destroy(struct ItkImage1d_f64 *img);

// interpolation 1D/2D
 
EXTERNC bool
ItkSplineInterpolator2d_f64_create(struct ItkSplineInterpolator2d_f64 *interp,
                                   uint8_t const spline_order,
                                   struct ItkImage2d_f64 image);


EXTERNC void
ItkSplineInterpolator2d_f64_destroy(struct ItkSplineInterpolator2d_f64 *interp);

EXTERNC bool ItkSplineInterpolator2d_f64_compute_coefficients(
    struct ItkSplineInterpolator2d_f64 interp);


EXTERNC bool ItkSplineInterpolator2d_f64_interp_multi(
    struct ItkSplineInterpolator2d_f64 interp, struct Coord2d_f64 const*sites,
    size_t num_sites, double* out_values);

EXTERNC bool
ItkSplineInterpolator1d_f64_create(struct ItkSplineInterpolator1d_f64 *interp,
                                   uint8_t const spline_order,
                                   struct ItkImage1d_f64 image);

EXTERNC void
ItkSplineInterpolator1d_f64_destroy(struct ItkSplineInterpolator1d_f64 *interp);

EXTERNC bool ItkSplineInterpolator1d_f64_compute_coefficients(
    struct ItkSplineInterpolator1d_f64 interp);


EXTERNC bool ItkSplineInterpolator1d_f64_interp_multi(
    struct ItkSplineInterpolator1d_f64 interp, double const*sites,
    size_t num_sites, double* out_values);

