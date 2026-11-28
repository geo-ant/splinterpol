#ifdef __cplusplus
  #define EXTERNC extern "C"
#else
  #define EXTERNC
#endif

#include <cstdint>

struct ItkImage2d {
  void* handle;
};

struct ItkImage1d {
  void* handle;
};

struct ItkSplineInterpolator_f64{
  // internal handle
  void * handle;
  // just to make sure that this was generated with the correct dims
  uint8_t dims;
};


