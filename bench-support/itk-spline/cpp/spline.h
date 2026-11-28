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

struct ItkSplineInterpolator2D_f64{
  // internal handle
  void * handle;
};


